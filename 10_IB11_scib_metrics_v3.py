#!/usr/bin/env python
# ---------------------------------------------------------------------------
# 11_scib_metrics.py -- metricas de integracion (marco de Luecken et al. 2022)
#
#   conda activate scib_env
#   python 11_scib_metrics.py 2>&1 | tee scib.log
#   # o para dejarlo corriendo:
#   nohup python 11_scib_metrics.py > scib.log 2>&1 &
#
# DISENO A PRUEBA DE FALLOS:
#   - Los resultados brutos de cada variante se escriben a disco INMEDIATAMENTE
#     despues de bm.benchmark(), antes de construir ninguna tabla. Ningun error
#     posterior puede costar tiempo de calculo.
#   - Si el CSV bruto de una variante ya existe, NO se recalcula: se carga.
#     Relanzar el script es seguro y barato.
#   - Las tablas y las figuras se construyen a partir de esos CSV, asi que se
#     pueden regenerar sin GPU y sin recalcular nada (--solo-figuras).
#   - Cada figura va en su propio try/except: un fallo de dibujo no tumba nada.
#
# Metricas: las 11 que expone la version instalada de scib-metrics.
#   Bio (5)  : NMI, ARI (Leiden), ASW label, isolated label silhouette, cLISI
#   Batch (6): iLISI, kBET, graph connectivity, PCR comparison, BRAS, sBEE
#   ASW batch no esta disponible via Benchmarker en esta version.
# ---------------------------------------------------------------------------

import argparse
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

# --------------------------------------------------------------------------- #
# CONFIGURACION -- ajusta OUT
# --------------------------------------------------------------------------- #
OUT = Path("results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/"
           "Manual_Annot/INTEGRATION_BENCH")
EXP = OUT / "export"
RES = OUT / "scib_metrics"
FIG = RES / "figures"

BATCH_KEY = "sample"
LABEL_KEY = "Annotation_L1"
N_JOBS    = -1
VARIANTS  = ["full", "no_baja", "prolif_tumor"]

BIO_COL, BATCH_COL, TOTAL_COL = "Bio conservation", "Batch correction", "Total"

# Escalado min-max entre metodos. Luecken lo aplica; ponerlo a False deja los
# valores en su escala natural, a costa de que las metricas con rango amplio
# pesen mas en la media del bloque (una metrica que varia 0.1-0.9 mueve el
# agregado mucho mas que una que varia 0.90-0.95).
MIN_MAX_SCALE = False

# Metricas excluidas de las tablas y figuras. PCR comparison sale 0 en todos los
# metodos (se trunca a 0 cuando la varianza de batch aumenta tras integrar), asi
# que no discrimina y solo lastra por igual el bloque de batch.
DROP_METRICS = ["pcr"]
C_UNSUP, C_SUP, C_BASE = "#3F6C9E", "#C2703D", "#9AA0A6"

plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
})


# --------------------------------------------------------------------------- #
# 1. Datos
# --------------------------------------------------------------------------- #
def build_adata():
    """AnnData minimo: obs (etiquetas) + obsm (embeddings). X es un placeholder;
    las metricas no usan la matriz de expresion y PCR usa el embedding sin
    integrar como referencia."""
    meta  = pd.read_csv(EXP / "meta_bench.csv", index_col=0)
    cells = list(meta.index)

    adata = ad.AnnData(X=np.zeros((len(cells), 1), dtype=np.float32), obs=meta.copy())
    adata.obs_names = cells
    adata.var_names = ["placeholder"]

    summary = pd.read_csv(EXP / "methods_summary.csv")
    sup = dict(zip(summary["method"], summary["supervised"]))

    for m in summary["method"]:
        f = EXP / f"emb_{m}.csv"
        if not f.exists():
            print(f"  FALTA {f.name} -- se omite")
            continue
        emb = pd.read_csv(f, index_col=0)
        assert list(emb.index) == cells, f"{m}: barcodes desalineados"
        assert np.isfinite(emb.values).all(), f"{m}: valores no finitos"
        adata.obsm[f"X_{m}"] = emb.values.astype(np.float32)
        print(f"  {m:<14} {emb.shape}  supervisado={sup[m]}")

    for c in [BATCH_KEY, LABEL_KEY, "Annotation_conf"]:
        if c in adata.obs:
            adata.obs[c] = adata.obs[c].astype("category")

    return adata, summary, sup


def subset_variant(adata, variant):
    ad_v = adata.copy()
    if variant == "no_baja":
        keep = ad_v.obs["Annotation_conf"].astype(str) != "baja"
        print(f"  excluidas {(~keep).sum()} celulas ({100*(~keep).mean():.1f}%)")
        ad_v = ad_v[keep].copy()
    elif variant == "prolif_tumor":
        lab = ad_v.obs[LABEL_KEY].astype(str)
        n = (lab == "Proliferating").sum()
        ad_v.obs[LABEL_KEY] = pd.Categorical(lab.replace({"Proliferating": "Tumor"}))
        print(f"  {n} celulas Proliferating -> Tumor")
    if hasattr(ad_v.obs[LABEL_KEY], "cat"):
        ad_v.obs[LABEL_KEY] = ad_v.obs[LABEL_KEY].cat.remove_unused_categories()
    return ad_v


# --------------------------------------------------------------------------- #
# 2. Calculo (con checkpoint inmediato)
# --------------------------------------------------------------------------- #
def compute_variant(adata, variant, emb_keys, pre_key):
    """Devuelve el DataFrame bruto de bm._results. Lo carga de disco si existe."""
    raw_path = RES / f"scib_results_brutos_{variant}.csv"

    if raw_path.exists():
        print(f"  [{variant}] ya calculado, cargando {raw_path.name}")
        return pd.read_csv(raw_path, index_col=0)

    from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

    bio = BioConservation(
        isolated_labels=True,
        nmi_ari_cluster_labels_leiden=True,
        nmi_ari_cluster_labels_kmeans=False,
        silhouette_label=True,
        clisi_knn=True,
    )
    batch = BatchCorrection(
        ilisi_knn=True,
        kbet_per_label=True,
        graph_connectivity=True,
        pcr_comparison=False,   # ver DROP_METRICS
        bras=True,
        sbee=True,
    )

    ad_v = subset_variant(adata, variant)

    bm = Benchmarker(
        ad_v, batch_key=BATCH_KEY, label_key=LABEL_KEY,
        embedding_obsm_keys=emb_keys, pre_integrated_embedding_obsm_key=pre_key,
        bio_conservation_metrics=bio, batch_correction_metrics=batch, n_jobs=N_JOBS,
    )
    bm.prepare()
    bm.benchmark()

    # >>> A DISCO ANTES DE NADA MAS <<<
    bm._results.to_csv(raw_path)
    print(f"  [{variant}] resultados brutos guardados en {raw_path.name}")
    return pd.read_csv(raw_path, index_col=0)


# --------------------------------------------------------------------------- #
# 3. Tablas
# --------------------------------------------------------------------------- #
def find_metric_type_axis(raw):
    """bm._results tiene index=metricas y una columna con el tipo de metrica.
    Se localiza sin depender del nombre exacto de esa columna."""
    for col in raw.columns:
        vals = raw[col].astype(str).str.lower()
        if vals.str.contains("bio").any() and vals.str.contains("batch").any():
            return "columns", col
    for idx in raw.index:
        vals = raw.loc[idx].astype(str).str.lower()
        if vals.str.contains("bio").any() and vals.str.contains("batch").any():
            return "index", idx
    raise RuntimeError("no encuentro la fila/columna con el tipo de metrica")


def drop_metrics(df, mt):
    """Quita las metricas listadas en DROP_METRICS (comparacion por subcadena)."""
    bad = [c for c in df.columns
           if any(k.lower() in str(c).lower() for k in DROP_METRICS)]
    if bad:
        print(f"  metricas descartadas: {bad}")
        df = df.drop(columns=bad)
        mt = mt.drop(index=[b for b in bad if b in mt.index], errors="ignore")
    return df, mt


def build_tables(raw, min_max_scale=MIN_MAX_SCALE):
    """Escalado min-max por metrica entre metodos, medias por bloque y
    Total = 0.6*Bio + 0.4*Batch. Devuelve (tabla metodos x metricas, tipos)."""
    axis, key = find_metric_type_axis(raw)
    if axis == "columns":
        mt   = raw[key]
        vals = raw.drop(columns=[key])
        df   = vals.astype(float).T
    else:
        mt   = raw.loc[key]
        vals = raw.drop(index=[key])
        df   = vals.astype(float)

    df, mt = drop_metrics(df, pd.Series(mt))

    if min_max_scale:
        rng = (df.max() - df.min()).replace(0, np.nan)
        df = ((df - df.min()) / rng).fillna(0.0)

    bio_cols   = [c for c in df.columns if str(mt.get(c, "")).lower().startswith("bio")]
    batch_cols = [c for c in df.columns if str(mt.get(c, "")).lower().startswith("batch")]
    if not bio_cols or not batch_cols:
        raise RuntimeError(f"bloques vacios: bio={bio_cols} batch={batch_cols}")

    df[BIO_COL]   = df[bio_cols].mean(axis=1, skipna=True)
    df[BATCH_COL] = df[batch_cols].mean(axis=1, skipna=True)
    df[TOTAL_COL] = 0.6 * df[BIO_COL] + 0.4 * df[BATCH_COL]

    mt_full = pd.concat([
        mt,
        pd.Series({BIO_COL: "Aggregate", BATCH_COL: "Aggregate", TOTAL_COL: "Aggregate"}),
    ])
    return df, mt_full, bio_cols, batch_cols


def clean_names(df):
    df = df.copy()
    df.index = [str(i)[2:] if str(i).startswith("X_") else str(i) for i in df.index]
    return df


# --------------------------------------------------------------------------- #
# 4. Figuras
# --------------------------------------------------------------------------- #
BASE_NAMES = ("unintegrated", "sin_integrar", "baseline")


def is_baseline(name):
    return str(name).lower().replace("x_", "", 1).startswith(BASE_NAMES)


def _prep(tab, sup):
    d = tab.sort_values(TOTAL_COL, ascending=False).copy()
    d["supervised"] = [bool(sup.get(i, False)) and not is_baseline(i) for i in d.index]
    d["is_base"]    = [is_baseline(i) for i in d.index]
    return d


def _colors(d):
    return [C_BASE if b else (C_SUP if s else C_UNSUP)
            for s, b in zip(d["supervised"], d["is_base"])]


LEGEND = [Line2D([0], [0], marker="s", ls="", color=C_UNSUP, label="no supervisado"),
          Line2D([0], [0], marker="s", ls="", color=C_SUP,   label="supervisado"),
          Line2D([0], [0], marker="s", ls="", color=C_BASE,  label="sin integrar")]


def save(fig, name):
    fig.savefig(FIG / f"{name}.png")
    fig.savefig(FIG / f"{name}.svg")
    plt.close(fig)
    print(f"  figura: {name}")


def fig_total(d):
    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(d) + 1.4))
    y = np.arange(len(d))[::-1]
    ax.barh(y, d[TOTAL_COL], color=_colors(d), height=0.68)
    for yi, v in zip(y, d[TOTAL_COL]):
        ax.text(v + 0.008, yi, f"{v:.3f}", va="center", fontsize=9)
    ax.set_yticks(y); ax.set_yticklabels(d.index)
    ax.set_xlabel("Total  (0.6 x Bio + 0.4 x Batch)"
                  + ("" if MIN_MAX_SCALE else ", sin escalar"))
    ax.set_xlim(0, float(d[TOTAL_COL].max()) * 1.18)
    base = d.index[d["is_base"]]
    if len(base):
        yb = int(np.where(d.index == base[0])[0][0])
        ax.axvline(float(d.loc[base[0], TOTAL_COL]), color=C_BASE, ls="--", lw=1.2, zorder=0)
        ax.text(float(d.loc[base[0], TOTAL_COL]), len(d) - 0.2, " sin integrar",
                color=C_BASE, fontsize=8, va="bottom")
    ax.set_title("Ranking de metodos de integracion", fontweight="bold", loc="left", pad=12)
    ax.legend(handles=LEGEND, frameon=False, loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)
    save(fig, "01_total_ranking")


def fig_bio_batch_bars(d):
    fig, ax = plt.subplots(figsize=(8.4, 0.42 * len(d) + 1.6))
    y = np.arange(len(d))[::-1]; h = 0.36
    ax.barh(y + h/2, d[BIO_COL],   height=h, color="#4C7FB0", label=BIO_COL)
    ax.barh(y - h/2, d[BATCH_COL], height=h, color="#D19A66", label=BATCH_COL)
    ax.set_yticks(y); ax.set_yticklabels(d.index)
    ax.set_xlabel("puntuacion escalada")
    ax.set_title("Conservacion biologica frente a correccion de batch",
                 fontweight="bold", loc="left", pad=12)
    ax.legend(frameon=False, loc="lower right", fontsize=9)
    ax.grid(axis="y", visible=False)
    save(fig, "02_bio_vs_batch")


def fig_plane(d):
    fig, ax = plt.subplots(figsize=(6.6, 6.0))
    xlo, xhi = float(d[BIO_COL].min()), float(d[BIO_COL].max())
    ylo, yhi = float(d[BATCH_COL].min()), float(d[BATCH_COL].max())
    mx, my = 0.08 * max(xhi - xlo, 1e-3), 0.08 * max(yhi - ylo, 1e-3)
    xlo, xhi, ylo, yhi = xlo - mx, xhi + mx, ylo - my, yhi + my

    step = max(round((0.6 * (xhi - xlo) + 0.4 * (yhi - ylo)) / 6, 2), 0.01)
    t0 = np.floor((0.6 * xlo + 0.4 * ylo) / step) * step
    t1 = np.ceil((0.6 * xhi + 0.4 * yhi) / step) * step
    for t in np.arange(t0, t1 + step, step):
        xs = np.linspace(xlo, xhi, 60); ys = (t - 0.6 * xs) / 0.4
        ok = (ys >= ylo) & (ys <= yhi)
        if ok.sum() > 1:
            ax.plot(xs[ok], ys[ok], color="0.85", lw=0.8, zorder=0)
    for name, row in d.iterrows():
        c = C_BASE if row["is_base"] else (C_SUP if row["supervised"] else C_UNSUP)
        ax.scatter(row[BIO_COL], row[BATCH_COL], s=110, color=c,
                   edgecolor="white", lw=1.2, zorder=3)
        ax.annotate(name, (row[BIO_COL], row[BATCH_COL]), fontsize=9,
                    xytext=(7, 5), textcoords="offset points", zorder=4)
    base = d.index[d["is_base"]]
    if len(base):
        ax.axvline(float(d.loc[base[0], BIO_COL]),   color=C_BASE, ls="--", lw=1.0, zorder=1)
        ax.axhline(float(d.loc[base[0], BATCH_COL]), color=C_BASE, ls="--", lw=1.0, zorder=1)
    ax.set_xlabel(BIO_COL); ax.set_ylabel(BATCH_COL)
    ax.set_xlim(xlo, xhi); ax.set_ylim(ylo, yhi)
    ax.set_title("Compromiso bio-batch\n(diagonales = isolineas de Total)",
                 fontweight="bold", loc="left", pad=12)
    ax.legend(handles=LEGEND, frameon=False, loc="lower left", fontsize=9)
    save(fig, "03_bio_batch_plane")


def fig_heatmap(d, bio_cols, batch_cols):
    order = bio_cols + batch_cols + [BIO_COL, BATCH_COL, TOTAL_COL]
    order = [c for c in order if c in d.columns]
    M = d[order]
    cmap = LinearSegmentedColormap.from_list("scib", ["#F7F7F7", "#C6D9E8", "#3F6C9E"])
    fig, ax = plt.subplots(figsize=(0.66 * len(order) + 3.2, 0.44 * len(M) + 2.2))
    V = M.values.astype(float)
    vmin, vmax = np.nanmin(V), np.nanmax(V)
    if MIN_MAX_SCALE:
        vmin, vmax = 0.0, 1.0
    im = ax.imshow(V, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    thr = vmin + 0.62 * (vmax - vmin)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = float(M.values[i, j])
            if np.isfinite(v):
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5,
                        color="white" if v > thr else "0.25")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=45, ha="right", fontsize=8.5)
    ax.set_yticks(range(len(M))); ax.set_yticklabels(M.index, fontsize=9.5)
    for x in [len(bio_cols) - 0.5, len(bio_cols) + len(batch_cols) - 0.5]:
        if 0 < x < len(order) - 0.5:
            ax.axvline(x, color="white", lw=2.5)
    ax.set_title("Metricas scIB " + ("escaladas (min-max entre metodos)"
                 if MIN_MAX_SCALE else "(valores sin escalar)"),
                 fontweight="bold", loc="left", pad=12)
    ax.grid(False)
    fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02)
    save(fig, "04_heatmap_metrics")


def fig_stability(tables, sup):
    present = {v: t for v, t in tables.items() if t is not None}
    if len(present) < 2:
        print("  (estabilidad omitida: hace falta mas de una variante)")
        return None
    ranks = pd.DataFrame({v: t[TOTAL_COL].rank(ascending=False) for v, t in present.items()})
    ranks["max_shift"] = ranks[list(present)].max(axis=1) - ranks[list(present)].min(axis=1)
    ranks = ranks.sort_values(list(present)[0])
    ranks.to_csv(RES / "ranking_across_variants.csv")

    fig, ax = plt.subplots(figsize=(7.6, 0.45 * len(ranks) + 1.6))
    xs = np.arange(len(present))
    for name, row in ranks.iterrows():
        c = C_BASE if is_baseline(name) else \
            (C_SUP if sup.get(name, False) else C_UNSUP)
        lw = 2.6 if row["max_shift"] >= 2 else 1.4
        ax.plot(xs, row[list(present)].values, "-o", color=c, lw=lw, ms=6, alpha=0.9)
        ax.annotate(name, (xs[-1], row[list(present)].values[-1]), fontsize=9,
                    xytext=(8, 0), textcoords="offset points", va="center")
    ax.set_xticks(xs); ax.set_xticklabels(list(present))
    ax.invert_yaxis(); ax.set_ylabel("posicion (1 = mejor)")
    ax.set_xlim(-0.25, len(present) - 0.25 + 1.4)
    ax.set_title("Estabilidad del ranking entre variantes de anotacion\n"
                 "(linea gruesa = salta 2 o mas posiciones)",
                 fontweight="bold", loc="left", pad=12)
    ax.grid(axis="x", visible=False)
    save(fig, "05_rank_stability")
    return ranks


# --------------------------------------------------------------------------- #
# 5. Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solo-figuras", action="store_true",
                    help="no calcula nada; usa los CSV brutos ya guardados")
    ap.add_argument("--variantes", nargs="*", default=VARIANTS)
    ap.add_argument("--escalar", action="store_true",
                    help="aplica escalado min-max entre metodos (como Luecken)")
    args = ap.parse_args()

    global MIN_MAX_SCALE
    if args.escalar:
        MIN_MAX_SCALE = True
    print(f"escalado min-max: {MIN_MAX_SCALE} | metricas descartadas: {DROP_METRICS}")

    RES.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)

    print("== Montando AnnData ==")
    adata, summary, sup = build_adata()
    pre_key = "X_unintegrated"
    assert pre_key in adata.obsm, "falta el embedding sin integrar (baseline de PCR)"

    # El sin-integrar entra en DOS roles a la vez:
    #   - referencia para PCR comparison (pre_integrated_embedding_obsm_key)
    #   - un "metodo" mas, puntuado como los demas
    # Sin la segunda parte no hay linea base y no se puede afirmar cuanto mejora
    # cada metodo respecto a no hacer nada. scib-metrics lo admite sin problema.
    emb_keys = [k for k in adata.obsm if k.startswith("X_")]
    emb_keys = [pre_key] + [k for k in emb_keys if k != pre_key]   # primero el baseline
    print("metodos evaluados (incluye baseline):", [k[2:] for k in emb_keys])
    print(adata.obs[LABEL_KEY].value_counts().to_string())
    nb = adata.obs.groupby(LABEL_KEY, observed=True)[BATCH_KEY].nunique().sort_values()
    print("\nmuestras por etiqueta:\n" + nb.to_string())

    raws, tables = {}, {}
    for v in args.variantes:
        print(f"\n{'='*60}\nVariante: {v}\n{'='*60}")
        raw_path = RES / f"scib_results_brutos_{v}.csv"
        if args.solo_figuras and not raw_path.exists():
            print(f"  sin {raw_path.name}, se omite")
            tables[v] = None
            continue
        if args.solo_figuras:
            raws[v] = pd.read_csv(raw_path, index_col=0)
        else:
            raws[v] = compute_variant(adata, v, emb_keys, pre_key)

        tables[v] = None
        try:
            sin_escalar, mt, bio_cols, batch_cols = build_tables(raws[v], min_max_scale=False)
            escalada,    _,  _,        _          = build_tables(raws[v], min_max_scale=True)
            sin_escalar = clean_names(sin_escalar)
            escalada    = clean_names(escalada)
            sin_escalar.to_csv(RES / f"scib_raw_{v}.csv")
            escalada.to_csv(RES / f"scib_scaled_{v}.csv")
            # la tabla que va a figuras y ranking depende de MIN_MAX_SCALE
            tables[v] = escalada if MIN_MAX_SCALE else sin_escalar
        except Exception:
            print(f"  ERROR construyendo tablas de {v} (el bruto esta a salvo en "
                  f"scib_results_brutos_{v}.csv):")
            traceback.print_exc()

        # El resumen por pantalla va FUERA del try: si falla al imprimir, no puede
        # invalidar una tabla que ya se ha construido y guardado correctamente.
        if tables[v] is not None:
            try:
                print(tables[v].sort_values(TOTAL_COL, ascending=False)[
                    [BIO_COL, BATCH_COL, TOTAL_COL]].round(4).to_string())
            except Exception:
                print("  (no se pudo imprimir el resumen; la tabla esta guardada)")
                traceback.print_exc()

    # variante de referencia para las figuras: la primera que TENGA tabla
    ref = next((v for v in args.variantes if tables.get(v) is not None), None)
    if ref is None:
        print("\nNinguna variante produjo tabla; no se generan figuras.")
        print("Los resultados brutos siguen en", RES)
        return
    if ref != args.variantes[0]:
        print(f"\n(figuras generadas con la variante '{ref}'; '{args.variantes[0]}' no produjo tabla)")

    _, mt, bio_cols, batch_cols = build_tables(raws[ref])
    d = _prep(tables[ref], sup)

    print("\n== Figuras ==")
    for fn, a in [(fig_total, (d,)), (fig_bio_batch_bars, (d,)), (fig_plane, (d,)),
                  (fig_heatmap, (d, bio_cols, batch_cols))]:
        try:
            fn(*a)
        except Exception:
            print(f"  fallo en {fn.__name__}:")
            traceback.print_exc()

    try:
        ranks = fig_stability(tables, sup)
        if ranks is not None:
            print("\n== Estabilidad del ranking ==")
            print(ranks.to_string())
    except Exception:
        traceback.print_exc()

    final = d[[BIO_COL, BATCH_COL, TOTAL_COL, "supervised"]].copy()
    final["rank"] = np.arange(1, len(final) + 1)

    base = d.index[d["is_base"]]
    if len(base):
        b = d.loc[base[0]]
        for col in (BIO_COL, BATCH_COL, TOTAL_COL):
            final[f"d_{col}"] = final[col] - float(b[col])
        print(f"\n(deltas calculados respecto a '{base[0]}')")
    try:
        final = final.join(summary.set_index("method")[["n_dims", "input"]])
    except Exception:
        pass
    final.to_csv(RES / "tabla_final.csv")
    print("\n== Tabla final ==")
    print(final.to_string())

    (RES / "NOTES.txt").write_text(
        f"Benchmark de integracion - {len(emb_keys)} metodos + baseline sin integrar\n"
        f"Etiqueta: {LABEL_KEY} | batch: {BATCH_KEY} | {adata.n_obs} celulas\n\n"
        "11 metricas.\n"
        "  Bio (5)  : NMI, ARI (Leiden), ASW label, isolated label silhouette, cLISI\n"
        "  Batch (5): iLISI, kBET, graph connectivity, BRAS, sBEE\n\n"
        "PCR comparison excluida: sale 0 en todos los metodos (se trunca a 0 cuando\n"
        "la varianza atribuible al batch aumenta tras integrar), no discrimina.\n\n"
        f"Escalado min-max entre metodos: {MIN_MAX_SCALE}\n"
        "Con MIN_MAX_SCALE=False los valores estan en su escala natural; las\n"
        "metricas de rango amplio pesan mas en la media del bloque.\n\n"
        "Diferencias respecto a Luecken et al. 2022:\n"
        "  - ASW batch no se calcula: silhouette_batch ya no es campo de\n"
        "    BatchCorrection en esta version de scib-metrics.\n"
        "  - BRAS (Rautenstrauch 2025) y sBEE (Myradov 2026) son metricas de batch\n"
        "    posteriores al paper original.\n"
        "  - No aplican a salidas tipo embedding, en ningun metodo: HVG overlap,\n"
        "    cell cycle conservation, trajectory conservation, isolated label F1.\n"
        "  - kBET y LISI son reimplementaciones en JAX.\n\n"
        f"Supervisados (entrenan con {LABEL_KEY}): {[m for m in sup if sup[m]]}\n"
        "Compiten con ventaja en NMI, ARI, ASW label y cLISI.\n\n"
        "Desviaciones por metodo:\n"
        "  LIGER    seleccion de genes nativa (selectGenes), no los HVGs de SCT\n"
        "  scPoli   recon_loss='nb', latent_dim=30 (no es el default)\n"
        "  scGen    via scarches.models.scgen\n"
        "  SCALEX   normalizacion y escalado nativos del paquete\n"
    )
    print("\nListo. Resultados en", RES)


if __name__ == "__main__":
    sys.exit(main())
