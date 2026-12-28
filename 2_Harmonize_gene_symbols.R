#!/usr/bin/env Rscript
# ============================================================
# AtlasHB — Armonización de nomenclatura de genes (pre-JoinLayers)
# ------------------------------------------------------------
# PROBLEMA: merge() hace la UNIÓN de features. Si el dataset A anota
# TP53 como "ENSG00000141510" y el B como "TP53", en el merged son DOS
# filas distintas (cada una con ceros en las células del otro dataset).
# Lo mismo con símbolos antiguos: "FAM46C" (A) vs "TENT5C" (B).
# Eso infla el número de genes (tus 44k).
#
# QUÉ HACE:
#   1. Diagnostica el espacio de nombres de CADA layer por separado.
#   2. Cuantifica cuánto de los 44k es solapamiento fallido vs. unión
#      de anotaciones distintas (que NO se arregla renombrando).
#   3. Traduce cada layer a un espacio de nombres canónico (símbolo HGNC).
#   4. Suma las filas que colapsan al mismo gen (agregación matricial).
#   5. Reconstruye el objeto multi-layer, listo para JoinLayers.
#
# NO toca sufijos .1/.2 de make.unique ni renombra nada por estética.
# Sólo unifica filas que son EL MISMO GEN con distinto nombre.
#
# Anotación OFFLINE (org.Hs.eg.db): no usa biomaRt, que necesitaría
# salida a internet desde el nodo de cómputo.
#   BiocManager::install("org.Hs.eg.db")
# ============================================================
names(table(obj$Dataset))
names(table(obj$patient.id))
suppressPackageStartupMessages({
  library(Seurat)              # v5
  library(tidyverse)
  library(patchwork)
  library(scDblFinder)         # Bioconductor: BiocManager::install("scDblFinder")
  library(SingleCellExperiment)
})
# ============================================================
# 0. CONFIGURACIÓN
# ============================================================
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/results/qc/merged.rds")
#in_rds  <- "merged.rds"                       # merged SIN JoinLayers
out_rds <- "merged.rds"
out_dir <- "./results/qc"

species <- "human"        # "human" o "mouse"
# --- ORDEN DE CARGA: IMPORTA ---------------------------------
# org.Hs.eg.db arrastra AnnotationDbi -> Biobase -> BiocGenerics/matrixStats,
# que ENMASCARAN verbos de dplyr (count, filter, select, slice, first...).
# Se cargan PRIMERO para que tidyverse quede encima y gane.
# Aun así, abajo se usa dplyr::/base:: explícito en los puntos críticos.
suppressPackageStartupMessages({
  if (species == "human") library(org.Hs.eg.db) else library(org.Mm.eg.db)
  library(Seurat)              # v5
  library(Matrix)
  library(tidyverse)           # ÚLTIMO a propósito
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

# Chequeo de enmascaramiento: si 'count' no viene de dplyr, avisa.
if (!identical(environmentName(environment(count)), "namespace:dplyr")) {
  warning("count() está enmascarado por: ", find("count")[1],
          ". El script usa dplyr:: explícito, pero revisa si añades código.")
}

# Remapear símbolos ANTIGUOS/alias al símbolo oficial actual
# (p.ej. FAM46C -> TENT5C). Ver aviso de ambigüedad más abajo.
do_alias_mapping <- TRUE

# Si TRUE, sólo diagnostica y escribe informes; no reconstruye ni guarda.
dry_run <- FALSE

#dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

log_msg <- function(...) {
  message(format(Sys.time(), "[%H:%M:%S] "), ...); flush.console()
}

if (species == "human") {
  orgdb  <- org.Hs.eg.db
  ens_re <- "^ENSG[0-9]{11}"
} else {
  orgdb  <- org.Mm.eg.db
  ens_re <- "^ENSMUSG[0-9]{11}"
}

# ============================================================
# 1. CARGA Y VALIDACIÓN
# ============================================================

log_msg("Leyendo ", in_rds)
#obj <- readRDS(in_rds)
stopifnot(inherits(obj, "Seurat"))
DefaultAssay(obj) <- "RNA"


count_layers <- Layers(obj, search = "counts")
log_msg("Layers de counts encontrados: ", length(count_layers))
print(count_layers)

if (length(count_layers) < 2) {
  stop("Sólo hay ", length(count_layers), " layer de counts.\n",
       "  Este script necesita el objeto ANTES de JoinLayers, con un layer\n",
       "  por dataset. Si ya hiciste JoinLayers, los espacios de nombres ya\n",
       "  están fusionados y no se pueden separar: hay que volver al merge.")
}

log_msg(sprintf("Objeto: %d células x %d genes (unión)", ncol(obj), nrow(obj)))

# ============================================================
# 2. DIAGNÓSTICO POR LAYER
# ============================================================
# Clave: mirar cada layer POR SEPARADO. La unión global mezcla los
# espacios de nombres y no deja ver quién usa qué.

classify_ns <- function(g) {
  ens  <- grepl(ens_re, g)
  # Símbolos con nombre de clon (AC012345.1, AL139287.2): lncRNA legítimos,
  # miles en GRCh38. NO son artefactos de make.unique.
  clone <- grepl("^(AC|AL|AP|BX|CR|CT|FP|Z)[0-9]{6}\\.[0-9]+$", g)
  tibble(
    n_features   = length(g),
    n_ensembl    = sum(ens),
    n_clone_name = sum(clone),
    n_symbol     = sum(!ens & !clone),
    pct_ensembl  = round(100 * sum(ens) / length(g), 1)
  )
}

layer_feats <- list()
diag_tbl <- map_dfr(count_layers, function(l) {
  m <- LayerData(obj, assay = "RNA", layer = l)
  g <- rownames(m)
  layer_feats[[l]] <<- g
  bind_cols(tibble(layer = l, n_cells = ncol(m)), classify_ns(g))
})

log_msg("=== Espacio de nombres por layer ===")
print(as.data.frame(diag_tbl))
write_csv(diag_tbl, "01_namespace_per_layer.csv")

mixed_ns <- any(diag_tbl$pct_ensembl > 5) && any(diag_tbl$pct_ensembl < 95)
if (mixed_ns) {
  log_msg(">>> DIAGNÓSTICO: hay layers en Ensembl y layers en símbolo.")
  log_msg("    Ésta es la causa principal de la inflación de genes.")
} else if (all(diag_tbl$pct_ensembl > 95)) {
  log_msg(">>> Todos los layers usan Ensembl IDs. La inflación NO es por")
  log_msg("    mezcla de nomenclaturas (ver sección 3).")
} else {
  log_msg(">>> Todos los layers usan símbolos. La inflación probablemente sea")
  log_msg("    por alias/versiones de anotación distintas (ver sección 3).")
}

# --- Solapamiento entre layers ------------------------------
# Si dos datasets comparten pocos genes, o no hablan el mismo idioma
# o vienen de anotaciones muy distintas.
ov <- outer(seq_along(layer_feats), seq_along(layer_feats),
            Vectorize(function(i, j) length(base::intersect(layer_feats[[i]], layer_feats[[j]]))))
dimnames(ov) <- list(names(layer_feats), names(layer_feats))
log_msg("=== Genes compartidos entre layers (ANTES) ===")
# Con muchos layers la matriz completa es ilegible en el log: sólo al CSV.
if (length(layer_feats) <= 10) print(ov) else log_msg("  (", length(layer_feats),
    " layers: matriz completa en 02_overlap_before.csv)")
write.csv(ov, "02_overlap_before.csv")

core_before <- Reduce(base::intersect, layer_feats)
log_msg(sprintf("Genes en TODOS los layers (antes): %d de %d en la unión",
                length(core_before), nrow(obj)))

# ============================================================
# 3. ¿DE DÓNDE SALEN LOS 44k?
# ============================================================
# Genes exclusivos de un solo layer: si son muchos, la unión está
# inflada por anotaciones distintas, no sólo por nomenclatura.

feat_counts <- table(unlist(layer_feats))
excl_tbl <- tibble(
  n_layers_present = as.integer(feat_counts),
  gene = names(feat_counts)
) %>%
  dplyr::count(n_layers_present, name = "n_genes") %>%
  dplyr::arrange(n_layers_present) %>%
  dplyr::mutate(pct = round(100 * n_genes / sum(n_genes), 1))

n_layers_total <- length(layer_feats)
log_msg("Total de layers: ", n_layers_total)

log_msg("=== En cuántos layers aparece cada gen (ANTES) ===")
print(as.data.frame(excl_tbl))
write_csv(excl_tbl, "03_gene_presence_before.csv")

# ============================================================
# 4. MAPA CANÓNICO
# ============================================================
# Objetivo: llevar TODO a símbolo oficial.
#   - Ensembl ID -> símbolo (quitando la versión: ENSG00000141510.17).
#     Ojo: esto NO es quitar un sufijo de make.unique. La versión de
#     Ensembl es parte del formato del ID y es seguro quitarla.
#   - Alias/símbolo antiguo -> símbolo oficial, sólo si es inequívoco.
#   - Lo que no mapee: SE QUEDA COMO ESTÁ (nunca se pierde una fila).

all_feats <- unique(unlist(layer_feats))
log_msg("Construyendo mapa canónico para ", length(all_feats), " nombres únicos...")

official <- keys(orgdb, keytype = "SYMBOL")
log_msg("  Nombres que YA son símbolo oficial: ",
        length(base::intersect(all_feats, official)), " / ", length(all_feats))

# --- 4a. Ensembl -> símbolo ---------------------------------
is_ens   <- grepl(ens_re, all_feats)
ens_base <- sub("\\..*$", "", all_feats)          # quita versión y _PAR_Y
ens_base <- sub("_PAR_Y$", "", ens_base)

ens_map <- suppressMessages(
  AnnotationDbi::select(orgdb,
                        keys = unique(ens_base[is_ens]),
                        keytype = "ENSEMBL",
                        columns = "SYMBOL")
) %>%
  dplyr::filter(!is.na(SYMBOL)) %>%
  # Un ENSG puede mapear a varios símbolos: nos quedamos con el primero
  # y lo dejamos registrado en el informe.
  dplyr::group_by(ENSEMBL) %>% dplyr::slice(1) %>% dplyr::ungroup()

ens_lookup <- setNames(ens_map$SYMBOL, ens_map$ENSEMBL)

# --- 4b. Alias -> símbolo oficial ---------------------------
# AVISO: los alias son ambiguos. Regla conservadora: sólo se remapea si
#   (a) el nombre NO es ya un símbolo oficial, y
#   (b) el alias apunta a UN ÚNICO símbolo oficial.
# Si un alias apunta a varios genes, se deja intacto.
alias_lookup <- character(0)
if (do_alias_mapping) {
  cand <- all_feats[!is_ens & !(all_feats %in% official)]
  cand <- cand[!grepl("^(AC|AL|AP|BX|CR|CT|FP|Z)[0-9]{6}\\.[0-9]+$", cand)]
  cand <- base::intersect(cand, keys(orgdb, keytype = "ALIAS"))
  if (length(cand)) {
    al <- suppressMessages(
      AnnotationDbi::select(orgdb, keys = cand, keytype = "ALIAS",
                            columns = "SYMBOL")
    ) %>% dplyr::filter(!is.na(SYMBOL)) %>% dplyr::distinct()

    ambiguous <- al %>% dplyr::count(ALIAS) %>%
      dplyr::filter(n > 1) %>% dplyr::pull(ALIAS)
    if (length(ambiguous)) {
      log_msg("  ", length(ambiguous), " alias ambiguos (mapean a >1 gen): se dejan intactos.")
      write_csv(dplyr::filter(al, ALIAS %in% ambiguous),"04_ambiguous_aliases_skipped.csv")
    }
    al <- dplyr::filter(al, !ALIAS %in% ambiguous)
    alias_lookup <- setNames(al$SYMBOL, al$ALIAS)
  }
  log_msg("  Alias remapeados inequívocamente: ", length(alias_lookup))
}

# --- 4c. Mapa final -----------------------------------------
canonical <- all_feats                     # por defecto: sin cambios
hit_ens   <- is_ens & ens_base %in% names(ens_lookup)
canonical[hit_ens] <- unname(ens_lookup[ens_base[hit_ens]])

hit_alias <- !is_ens & all_feats %in% names(alias_lookup)
canonical[hit_alias] <- unname(alias_lookup[all_feats[hit_alias]])

map_tbl <- tibble(
  original  = all_feats,
  canonical = canonical,
  type = case_when(hit_ens   ~ "ensembl_to_symbol",
                   hit_alias ~ "alias_to_symbol",
                   is_ens    ~ "ensembl_unmapped_kept",
                   TRUE      ~ "unchanged"),
  changed = original != canonical
)

log_msg("=== Resumen del mapeo ===")
print(as.data.frame(dplyr::count(map_tbl, type)))
write_csv(map_tbl, "05_gene_mapping_full.csv")
write_csv(dplyr::filter(map_tbl, changed),"06_gene_mapping_changed.csv")

n_unmapped_ens <- sum(map_tbl$type == "ensembl_unmapped_kept")
if (n_unmapped_ens > 0) {
  log_msg("  ", n_unmapped_ens, " Ensembl IDs sin símbolo conocido: se CONSERVAN")
  log_msg("  con su ID original (no se pierde ninguna fila).")
}

global_map <- setNames(map_tbl$canonical, map_tbl$original)

if (dry_run) {
  log_msg("dry_run = TRUE: informes escritos en ", out_dir, ". No se reconstruye.")
  quit(save = "no")
}

# ============================================================
# 5. AGREGACIÓN MATRICIAL POR LAYER
# ============================================================
# Tras renombrar, varias filas de un mismo layer pueden colapsar al mismo
# gen (p.ej. dos ENSG readthrough con el mismo símbolo). Se SUMAN.
# Sumar es correcto: son counts del mismo gen medidos en las mismas células.
#
# Se hace con multiplicación por una matriz indicadora dispersa, que no
# densifica la matriz (rowsum() la rompería en RAM con un atlas grande).

agg_rows <- function(mat, groups) {
  groups <- factor(groups)
  if (nlevels(groups) == length(groups)) {     # sin colisiones: sólo renombrar
    rownames(mat) <- as.character(groups)
    return(mat)
  }
  S <- sparseMatrix(i = as.integer(groups), j = seq_along(groups), x = 1,
                    dims = c(nlevels(groups), length(groups)),
                    dimnames = list(levels(groups), NULL))
  out <- S %*% mat
  as(out, "CsparseMatrix")
}

new_layers <- list()
collapse_log <- list()

for (l in count_layers) {
  m <- LayerData(obj, assay = "RNA", layer = l)
  g_old <- rownames(m)
  g_new <- unname(global_map[g_old])
  g_new[is.na(g_new)] <- g_old[is.na(g_new)]   # cinturón y tirantes

  n_collapsed <- length(g_new) - length(unique(g_new))
  log_msg(sprintf("Layer %s: %d -> %d genes (%d filas fusionadas)",
                  l, length(g_old), length(unique(g_new)), n_collapsed))

  if (n_collapsed > 0) {
    dup_syms <- unique(g_new[duplicated(g_new)])
    collapse_log[[l]] <- tibble(
      layer = l,
      canonical = g_new[g_new %in% dup_syms],
      original  = g_old[g_new %in% dup_syms]
    )
  }

  new_layers[[sub("^counts\\.?", "", l)]] <- agg_rows(m, g_new)
  rm(m); invisible(gc(verbose = FALSE))
}

if (length(collapse_log)) {
  write_csv(bind_rows(collapse_log),  "07_collapsed_rows.csv")
}

# Nombres de layer: si sólo había uno sin sufijo, evita colisión de nombres
names(new_layers) <- make.unique(ifelse(nzchar(names(new_layers)),
                                        names(new_layers),
                                        paste0("layer", seq_along(new_layers))))

# ============================================================
# 6. RECONSTRUCCIÓN DEL OBJETO
# ============================================================

log_msg("Reconstruyendo el assay...")
assay5 <- CreateAssay5Object(counts = new_layers)
rm(new_layers)
new_obj <- CreateSeuratObject(assay5, project = Project(obj))

# Recuperar los metadatos originales, reordenados a las células nuevas
stopifnot(setequal(colnames(new_obj), colnames(obj)))
new_obj@meta.data <- obj@meta.data[colnames(new_obj), , drop = FALSE]

log_msg(sprintf("ANTES:   %d genes x %d células", nrow(obj), ncol(obj)))
log_msg(sprintf("DESPUÉS: %d genes x %d células", nrow(new_obj), ncol(new_obj)))
log_msg(sprintf("Reducción: %d genes (%.1f%%)",
                nrow(obj) - nrow(new_obj),
                100 * (nrow(obj) - nrow(new_obj)) / nrow(obj)))

# --- Solapamiento DESPUÉS -----------------------------------
new_feats <- map(Layers(new_obj, search = "counts"),
                 ~ rownames(LayerData(new_obj, layer = .x)))
names(new_feats) <- Layers(new_obj, search = "counts")

ov2 <- outer(seq_along(new_feats), seq_along(new_feats),
             Vectorize(function(i, j) length(base::intersect(new_feats[[i]], new_feats[[j]]))))
dimnames(ov2) <- list(names(new_feats), names(new_feats))
log_msg("=== Genes compartidos entre layers (DESPUÉS) ===")
if (length(new_feats) <= 10) print(ov2) else log_msg("  (matriz completa en 08_overlap_after.csv)")
write.csv(ov2, "08_overlap_after.csv")

core_after <- Reduce(base::intersect, new_feats)
log_msg(sprintf("Genes en TODOS los layers: %d (antes: %d)",
                length(core_after), length(core_before)))

# --- Veredicto ----------------------------------------------
# El núcleo común es la métrica que importa: si sigue siendo bajo, el
# problema restante NO es de nomenclatura sino de anotaciones distintas.
frac_core <- length(core_after) / nrow(new_obj)
if (frac_core < 0.7) {
  log_msg("")
  log_msg(">>> ATENCIÓN: sólo el ", round(100 * frac_core, 1), "% de los genes está en")
  log_msg("    TODOS los layers. Renombrar ya no puede arreglar el resto: son")
  log_msg("    genes que sencillamente no existen en algunas anotaciones")
  log_msg("    (versiones de GENCODE distintas). Decisión analítica pendiente:")
  log_msg("    quedarse con la intersección para el atlas, o mantener la unión")
  log_msg("    sabiendo que hay ceros estructurales. Los ceros estructurales")
  log_msg("    sesgan HVGs e integración: la intersección suele ser lo correcto.")
  log_msg("")
  log_msg("    Para quedarte con la intersección (NO aplicado aquí):")
  log_msg("      new_obj <- subset(new_obj, features = core_after)")
}
writeLines(core_after,"09_core_genes_all_layers.txt")

# ============================================================
# 7. GUARDAR
# ============================================================

log_msg("Guardando ", out_rds, " ...")
saveRDS(new_obj, "./results/qc/merged_reduced.rds") ################################
###############################################################################################
######################################################################
###########################################
#################################
########################
##########
########
##### HASTA AQUÍ lo que hace es ver si hay genes que tienen dos entradas y son los mismos dentro del mismo dataset
#y hace un merge de estos y lo guardamos como reduced.

###############3A PARIR DE AQUÍ LO QUE VEMOS ES QUE GENES HAY MAS EN UNOS Y OTROS Y VAMOS A FILTRAR POR LOS OFICIAL
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
log_msg("HECHO. Informes en: ", out_dir)
log_msg("Siguiente paso: JoinLayers sobre ", out_rds)




feats <- list(ds1 = rownames(LayerData(obj, assay = "RNA", layer = "counts.1")),
              ds2 = rownames(LayerData(obj, assay = "RNA", layer = "counts.2")),
              ds3 = rownames(LayerData(obj, assay = "RNA", layer = "counts.3")),
              ds4 = rownames(LayerData(obj, assay = "RNA", layer = "counts.4")),
              ds5 = rownames(LayerData(obj, assay = "RNA", layer = "counts.5")),
              ds6 = rownames(LayerData(obj, assay = "RNA", layer = "counts.6")),
              ds7 = rownames(LayerData(obj, assay = "RNA", layer = "counts.7")),
              ds8 = rownames(LayerData(obj, assay = "RNA", layer = "counts.8")))

length(Reduce(union, feats))        # ¿los 44k?
length(Reduce(intersect, feats))    # el número que de verdad importa
sapply(feats, length)               # ¿un dataset aporta el grueso?

# ¿pinta de nombres de clon / no-codificantes?
sum(grepl("^(RP11|AC[0-9]{6}|AL[0-9]{6}|CTD-|LINC)", Reduce(union, feats)))
# 1. ¿Qué "era" de anotación usó cada dataset?
t(sapply(feats, function(x) c(
  RP11  = sum(grepl("^RP11-", x)),
  AC_AL = sum(grepl("^(AC|AL)[0-9]{6}", x)),
  LINC  = sum(grepl("^LINC", x)),
  total = length(x)
)))
# RP11-dominante = referencia vieja; AC/AL-dominante = era 2020-A

# 2. ¿Qué dataset te está destruyendo la intersección?
sapply(names(feats), function(d)
  length(Reduce(intersect, feats[setdiff(names(feats), d)])))

# 3. ¿La intersección sirve biológicamente?
inter <- Reduce(intersect, feats)
sum(grepl("^(RP11|AC[0-9]{6}|AL[0-9]{6}|CTD-|LINC)", inter))  # ruido restante
markers <- c("AFP","GPC3","DLK1","LIN28B","HNF4A","ALB","CTNNB1",
             "PTPRC","EPCAM","COL1A1","PECAM1","APOA1","SERPINA1")
setdiff(markers, inter)   # si esto no está vacío, alarma
sapply(feats, function(x) "PECAM1" %in% x)
sapply(feats, function(x) c(CDH5 = "CDH5" %in% x, VWF = "VWF" %in% x,
                            KDR = "KDR" %in% x, PTPRC = "PTPRC" %in% x))

##########nos quedamos con los oficiales:
todos.los.genes <- rownames(obj)
# 3. Crea una lista de los genes que SÍ quieres conservar
genes.a.conservar <- intersect(todos.los.genes, official)

# 4. Haz el subset del objeto Seurat conservando solo esos genes
obj <- subset(new_obj, features = genes.a.conservar)
saveRDS(obj,"./results/qc/merged_official_symbol_genes.rds")

