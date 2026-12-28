#!/usr/bin/env Rscript
# ============================================================
# AtlasHB — Normalize + CellCycle + HVG (x2) + PCA + UMAP (SIN integrar)
# ------------------------------------------------------------
# Entrada : objeto filtrado (.rds).
# Salida  : objeto con 2 PCAs y 2 UMAPs + plots/CSVs de comparación.
#
# Se calculan DOS universos de HVG y sus PCAs/UMAPs, para comparar:
#   (A) "common"  : HVG restringidos a genes detectados en los 8 datasets.
#   (B) "all"     : HVG sin restringir (todo el universo de ~44k genes).
# La comparación muestra si los ceros estructurales (genes ausentes de
# algunas referencias) se cuelan como "variables" e inflan el batch.
#
# CRÍTICO (memoria): ScaleData SÓLO sobre los HVG, nunca sobre los 44k
# genes -> matriz densa que revienta la RAM.
#
# Esto es el embedding SIN integrar (muestra el batch tal cual). La
# integración va en el paso siguiente.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(patchwork)
  library(tidyverse)          # ÚLTIMO
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

if (!identical(environmentName(environment(count)), "namespace:dplyr"))
  warning("count() enmascarado por: ", find("count")[1], ". Se usa dplyr:: explícito.")

# ============================================================
# 0. CONFIGURACIÓN
# ============================================================

in_rds  <- "./results/filt/AtlasHB_filtered.rds"
out_rds <- "./results/prev_integra/AtlasHB_hvg_pca_unintegrated.rds"
out_dir <- "./results/prev_integra"

group_var <- "Dataset"        # los 8 datasets (unidad para 'genes comunes')

n_hvg   <- 2000               # nº de HVG en cada universo
n_pcs   <- 30                 # PCs para UMAP
species <- "human"

# 'Común' = detectado (>=det_min_cells células con count>0) en >= min_datasets.
det_min_cells <- 3
min_datasets  <- NA           # NA = todos los datasets; o pon p.ej. 7 (de 8)

# Regresión en ScaleData: NULL = ninguna (baseline limpio). Alternativas:
#   c("CC.Difference")  para regresar ciclo celular
#   c("percent.mt")     para regresar mito
vars_to_regress <- NULL

img_dpi <- 300
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) { message(format(Sys.time(), "[%H:%M:%S] "), ...); flush.console() }
mem_report <- function(tag = "") {
  invisible(gc(verbose = FALSE))
  used_gb <- sum(gc(verbose = FALSE)[, "used"] * c(8, 8)) / 1e9
  log_msg(sprintf("RAM%s: ~%.1f GB", if (nzchar(tag)) paste0(" (", tag, ")") else "", used_gb))
}
save_png <- function(plot, filename, width, height) {
  path <- file.path(out_dir, paste0(filename, ".png"))
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(path, plot, width = width, height = height, dpi = img_dpi,
           units = "in", limitsize = FALSE, device = ragg::agg_png, bg = "white")
  } else {
    ggsave(path, plot, width = width, height = height, dpi = img_dpi,
           units = "in", limitsize = FALSE, type = "cairo", bg = "white")
  }
  log_msg("  -> ", path); invisible(path)
}

# ============================================================
# 1. CARGA + JoinLayers
# ============================================================

log_msg("Leyendo ", in_rds)
obj <- readRDS(in_rds)
stopifnot(inherits(obj, "Seurat"))
DefaultAssay(obj) <- "RNA"
stopifnot(group_var %in% colnames(obj@meta.data))

# Para el análisis SIN integrar trabajamos con una sola capa de counts.
# if (length(Layers(obj, search = "counts")) > 1) {
#   log_msg("JoinLayers...")
#   obj <- JoinLayers(obj)
# }
n_datasets <- dplyr::n_distinct(obj@meta.data[[group_var]])
if (is.na(min_datasets)) min_datasets <- n_datasets
log_msg(sprintf("Objeto: %d células x %d genes, %d datasets",
                ncol(obj), nrow(obj), n_datasets))
mem_report("tras cargar")

# ============================================================
# 2. NORMALIZACIÓN + CELL CYCLE
# ============================================================

log_msg("NormalizeData (LogNormalize)...")
obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                     scale.factor = 1e4, verbose = FALSE)

s.genes   <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes
n_s   <- length(intersect(s.genes,   rownames(obj)))
n_g2m <- length(intersect(g2m.genes, rownames(obj)))
log_msg(sprintf("Genes de ciclo: S %d/%d, G2M %d/%d",
                n_s, length(s.genes), n_g2m, length(g2m.genes)))
if (n_s < 10 || n_g2m < 10)
  warning("Muy pocos genes de ciclo encontrados. ¿Nomenclatura (Ensembl)?")

log_msg("CellCycleScoring...")
obj <- CellCycleScoring(obj, s.features = s.genes, g2m.features = g2m.genes,
                        set.ident = FALSE)
obj$CC.Difference <- obj$S.Score - obj$G2M.Score
mem_report("tras normalizar + ciclo")

# ============================================================
# 3. GENES COMUNES (detección por dataset)
# ============================================================
# 'Presente' en un dataset = count>0 en al menos det_min_cells células.
# Un gen es 'común' si está presente en >= min_datasets datasets.

log_msg("Calculando detección por dataset...")
counts_l <- LayerData(obj, assay = "RNA", layer = "counts")
datasets <- unique(as.character(obj@meta.data[[group_var]]))

present_count <- integer(nrow(counts_l)); names(present_count) <- rownames(counts_l)
det_by_ds <- matrix(FALSE, nrow(counts_l), length(datasets),
                    dimnames = list(rownames(counts_l), datasets))
for (d in datasets) {
  cells <- colnames(obj)[as.character(obj@meta.data[[group_var]]) == d]
  det <- Matrix::rowSums(counts_l[, cells, drop = FALSE] > 0) >= det_min_cells
  det_by_ds[, d] <- det
  present_count <- present_count + as.integer(det)
  log_msg(sprintf("  %s: %d genes detectados (>= %d células)", d, sum(det), det_min_cells))
}
rm(counts_l); invisible(gc(verbose = FALSE))

common_genes <- names(present_count)[present_count >= min_datasets]
log_msg(sprintf("Genes comunes (presentes en >= %d/%d datasets): %d de %d (%.1f%%)",
                min_datasets, n_datasets, length(common_genes), nrow(obj),
                100 * length(common_genes) / nrow(obj)))

write_csv(tibble(gene = names(present_count), n_datasets_present = present_count),
          file.path(out_dir, "gene_detection_by_dataset.csv"))
writeLines(common_genes, file.path(out_dir, "common_genes.txt"))

# ============================================================
# 4. HVG EN LOS DOS UNIVERSOS
# ============================================================
# vst calcula la varianza estandarizada de TODOS los genes; de ahí
# elegimos top-n_hvg en cada universo -> comparación limpia (misma métrica).

log_msg("FindVariableFeatures (vst)...")
obj <- FindVariableFeatures(obj, selection.method = "vst",
                            nfeatures = n_hvg, verbose = FALSE)

hvf <- HVFInfo(obj) %>% as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::arrange(dplyr::desc(variance.standardized))

# (B) todos los genes
hvg_all <- hvf$gene[seq_len(n_hvg)]
# (A) sólo genes comunes
hvg_common <- hvf %>% dplyr::filter(gene %in% common_genes) %>%
  dplyr::slice(seq_len(n_hvg)) %>% dplyr::pull(gene)

log_msg(sprintf("HVG all: %d | HVG common: %d", length(hvg_all), length(hvg_common)))

# --- Diagnóstico de composición -----------------------------
# ¿Cuántos HVG del universo 'all' NO son comunes? Ésos son los
# sospechosos de estar guiados por ceros estructurales.
hvg_all_noncommon <- setdiff(hvg_all, common_genes)
comp <- tibble(
  metric = c("HVG compartidos (A∩B)",
             "HVG sólo en 'all'",
             "HVG 'all' que NO son comunes",
             "  -> % de 'all' no comunes"),
  value = c(length(intersect(hvg_all, hvg_common)),
            length(setdiff(hvg_all, hvg_common)),
            length(hvg_all_noncommon),
            round(100 * length(hvg_all_noncommon) / n_hvg, 1))
)
log_msg("=== Composición de HVG ===")
print(as.data.frame(comp))
write_csv(comp, file.path(out_dir, "hvg_composition.csv"))
write_csv(hvf[, c("gene","mean","variance.standardized")],
          file.path(out_dir, "hvf_info_all_genes.csv"))
write_csv(tibble(hvg_all = c(hvg_all, rep(NA, max(0, length(hvg_common)-length(hvg_all)))),
                 hvg_common = c(hvg_common, rep(NA, max(0, length(hvg_all)-length(hvg_common))))),
          file.path(out_dir, "hvg_lists.csv"))

# En cuántos datasets está presente cada HVG 'all' (cuantifica el sesgo)
hvg_all_presence <- tibble(gene = hvg_all,
                           n_datasets_present = present_count[hvg_all])
p_pres <- ggplot(hvg_all_presence, aes(n_datasets_present)) +
  geom_bar(fill = "grey35") + theme_classic() +
  labs(x = paste0("nº datasets donde está presente (de ", n_datasets, ")"),
       y = "HVG (universo 'all')",
       title = "¿En cuántos datasets existe cada HVG del universo 'all'?")
save_png(p_pres, "hvg_all_dataset_presence", width = 7, height = 5)

# ============================================================
# 5. SCALE (sólo HVG) + PCA x2
# ============================================================
# Escalamos SÓLO la unión de ambos sets de HVG (unos pocos miles),
# nunca los 44k. Ambos PCA leen de esa misma scale.data.

hvg_union <- union(hvg_all, hvg_common)
log_msg(sprintf("ScaleData sobre %d genes (unión de HVG)...", length(hvg_union)))
#obj <- ScaleData(obj, features = hvg_union,
  #               vars.to.regress = vars_to_regress, verbose = FALSE)
#saveRDS(obj, "results/filt/AtlasHB_filt_norm_scaled.rds")
#obj <- readRDS("results/filt/AtlasHB_filt_norm_scaled.rds")
obj <- DietSeurat(obj, layers = c("scale.data"), dimreducs = c("pca_all","pca_common"))
#obj@assays$RNA@layers$counts <- NULL
#obj@assays$RNA@layers$data <- NULL
mem_report("tras ScaleData")

log_msg("RunPCA (all)...")
obj <- RunPCA(obj, features = hvg_all, npcs = n_pcs, verbose = FALSE,
              reduction.name = "pca_all", reduction.key = "PCall_")
saveRDS(obj[["pca_all"]],"results/filt/AtlasHB_filt_norm_scaled_pca_all.rds")
log_msg("RunPCA (common)...")
obj <- RunPCA(obj, features = hvg_common, npcs = n_pcs, verbose = FALSE,
              reduction.name = "pca_common", reduction.key = "PCcommon_")
saveRDS(obj[["pca_common"]],"results/filt/AtlasHB_filt_norm_scaled_pca_common.rds")
# Varianza (relativa a los PCs calculados)
var_expl <- function(red, tag) {
  sd <- Stdev(obj, reduction = red)
  tibble(reduction = tag, PC = seq_along(sd),
         var_pct = round(100 * sd^2 / sum(sd^2), 3)) %>%
    dplyr::mutate(cum_pct = cumsum(var_pct))
}
ve <- dplyr::bind_rows(var_expl("pca_all", "all"), var_expl("pca_common", "common"))
write_csv(ve, file.path(out_dir, "pca_variance_explained.csv"))

p_elbow <- ggplot(ve, aes(PC, var_pct, colour = reduction)) +
  geom_line() + geom_point(size = 1) + theme_classic() +
  labs(y = "% varianza (de PCs calculados)", title = "Elbow: all vs common")
save_png(p_elbow, "pca_elbow_compare", width = 8, height = 5)
mem_report("tras PCA")


# ============================================================
# 6. UMAP x2 (SIN integrar)
# ============================================================

log_msg("RunUMAP (all)...")
obj <- RunUMAP(obj, reduction = "pca_all", dims = 1:n_pcs, verbose = FALSE,
               reduction.name = "umap_all", reduction.key = "UMAPall_")
log_msg("RunUMAP (common)...")
obj <- RunUMAP(obj, reduction = "pca_common", dims = 1:n_pcs, 
               reduction.name = "umap_common", reduction.key = "UMAPcommon_")
mem_report("tras UMAP")

# --- Plots comparativos (raster: muchas células) ------------
umap_by <- function(gv, tag) {
  p1 <- DimPlot(obj, reduction = "umap_all", group.by = gv, raster = TRUE,
                raster.dpi = c(1024,1024)) + ggtitle("HVG: todos los genes") + NoLegend()
  p2 <- DimPlot(obj, reduction = "umap_common", group.by = gv, raster = TRUE,
                raster.dpi = c(1024,1024)) + ggtitle("HVG: genes comunes")
  save_png(p1 | p2, paste0("umap_compare_by_", tag), width = 15, height = 6.5)
}
umap_by(group_var, group_var)   # <- la comparación clave: ¿se separa el batch?
umap_by("Phase", "Phase")       # ciclo celular
umap_by("is_snRNA", "is_snRNA")
# ============================================================
# 7. GUARDAR
# ============================================================

VariableFeatures(obj) <- hvg_common   # por defecto dejamos el set 'common'
Misc(obj, "hvg_all")    <- hvg_all
Misc(obj, "hvg_common") <- hvg_common
Misc(obj, "common_genes") <- common_genes

log_msg("Guardando ", out_rds, " ...")
saveRDS(obj, out_rds)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_hvg_pca.txt"))
mem_report("final")
log_msg("HECHO. Reducciones: pca_all/pca_common, umap_all/umap_common.")

# ============================================================
# 8. CÓMO LEER LA COMPARACIÓN
# ============================================================
# - umap_compare_by_Dataset.png: si el UMAP 'all' separa los datasets MÁS
#   que el 'common', los ceros estructurales están metiendo batch. En ese
#   caso, restringir HVG a genes comunes es lo correcto para la integración.
# - hvg_all_dataset_presence.png: si muchos HVG del universo 'all' existen
#   en pocos datasets, confirma el sesgo.
# - hvg_composition.csv: el % de HVG 'all' que no son comunes.
