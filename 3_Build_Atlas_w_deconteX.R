#!/usr/bin/env Rscript
# =============================================================================
# 01_build_atlas.R  -  AtlasHB compact build (BSC)  [STAGE 1: up to doublets]
# -----------------------------------------------------------------------------
# 8 Seurat .rds (each = one dataset, metadata has sample.id) -> merge ->
# QC metrics -> cell QC (hard thresholds + 3-MAD per sample.id) ->
# scDblFinder per sample.id -> remove doublets -> SAVE + STOP.
# (DecontX / Normalize / HVG / PCA-UMAP live in the next stage.)
#
# Run once on BSC:  Rscript 01_build_atlas.R
# =============================================================================

# ======================= CONFIG — EDIT THIS BLOCK ============================

DATA_DIR <- "/gpfs/projects/cli98/MN4/cli98/HB/WholeRef/Datasets"
OUT_DIR  <- "/gpfs/projects/cli98/MN4/cli98/HB/WholeRef/out_build/with_bondoc/"
PLOT_DIR <- file.path(OUT_DIR, "plots")
PART_DIR <- file.path(OUT_DIR, "parts")

# The 8 datasets: each a Seurat object in .rds, metadata must contain sample.id
datasets_cfg <- data.frame(
  name = c("crp_b","munteretal_b","munter_sn_b","Peng_pt9_pt13_seurat",
           "Song_raw_just_tissue","ZRossi_CanDiv","ZRossi_b","BondocBondoc_b_raw"),
  path = c("/CRM/crp_b.rds","/Munter/munteretal_b.rds",
           "/Munter_sn/munter_sn_b.rds","/Peng/Peng_pt9_pt13_seurat.rds",
           "/Song/Song_raw_just_tissue.rds","/ZRossi_CanDiv/ZRossi_CanDiv.rds",
           "/ZRossi_NatCom/ZRossi_b.rds","/Bondoc/BondocBondoc_b_raw.rds"),
  stringsAsFactors = FALSE
)

SAMPLE_COL <- "sample.id"   # metadata column with the per-sample id (inside each object)

# --- Cell QC: hard thresholds (all cells), then 3-MAD per sample.id ----------
MIN_COUNT   <- 800     ; MAX_COUNT   <- 20000
MIN_FEATURE <- 350     ; MAX_FEATURE <- 12000
MAX_MT      <- 25      # percent
NMADS       <- 3       # MADs, computed per sample.id on hard-passing cells

MIN_CELLS    <- 3      # gene pre-filter at load
MIN_FEATURES <- 100    # cell pre-filter at load
NCORES       <- 4      # scDblFinder BiocParallel (per-layer loop)
SEED         <- 42

# ============================ END CONFIG =====================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix)
  library(scDblFinder); library(SingleCellExperiment); library(BiocParallel)
  library(ggplot2)
})

options(future.globals.maxSize = 200 * 1024^3)
set.seed(SEED)
for (d in c(OUT_DIR, PLOT_DIR, PART_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ============================ HELPERS ========================================

log_msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
report_mem <- function(stage) { invisible(gc(reset = TRUE))
  log_msg(sprintf("done %-20s | Ncells=%s", stage, ifelse(exists("obj"), ncol(obj), NA))) }

save_png <- function(p, file, width = 11, height = 7, dpi = 150) {
  file <- file.path(PLOT_DIR, file); ok <- FALSE
  if (requireNamespace("ragg", quietly = TRUE))
    tryCatch({ ragg::agg_png(file, width = width, height = height, units = "in", res = dpi)
               print(p); dev.off(); ok <- TRUE },
             error = function(e) message("ragg failed: ", e$message))
  if (!ok) { png(file, width = width, height = height, units = "in", res = dpi, type = "cairo")
             print(p); dev.off() }
  log_msg("plot -> ", basename(file))
}

symbol_genes <- function(genes, official, ens_re) genes %in% official & !grepl(ens_re, genes)

load_dataset <- function(row, official, ens_re) {
  log_msg("Loading ", row$name)
  x <- readRDS(file.path(DATA_DIR, row$path))
  stopifnot(inherits(x, "Seurat"))
  rna <- x[["RNA"]]; if (inherits(rna, "Assay5")) rna <- JoinLayers(rna)
  cts <- LayerData(rna, layer = "counts")
  md  <- x@meta.data
  cts <- cts[symbol_genes(rownames(cts), official, ens_re), , drop = FALSE]
  so  <- CreateSeuratObject(counts = cts, project = row$name,
                            min.cells = MIN_CELLS, min.features = MIN_FEATURES)
  so  <- AddMetaData(so, md[colnames(so), , drop = FALSE])
  if (!SAMPLE_COL %in% colnames(so@meta.data)) stop(row$name, ": no '", SAMPLE_COL, "' in metadata")
  so$dataset    <- row$name
  so$sample_key <- paste(row$name, so@meta.data[[SAMPLE_COL]], sep = "__")  # globally unique
  so
}

mad_outlier <- function(x, nmads = 3, type = c("both","lower","higher"), do_log = FALSE) {
  type <- match.arg(type); if (do_log) x <- log1p(x)
  med <- median(x); m <- mad(x, center = med)
  lo <- med - nmads * m; hi <- med + nmads * m
  switch(type, lower = x < lo, higher = x > hi, both = x < lo | x > hi)
}

# hard thresholds (all cells) then 3-MAD per sample.id on hard-passing cells
qc_keep_mask <- function(meta) {
  keep_hard <- meta$nCount_RNA   > MIN_COUNT   & meta$nCount_RNA   < MAX_COUNT   &
               meta$nFeature_RNA > MIN_FEATURE & meta$nFeature_RNA < MAX_FEATURE &
               meta$percent.mt   < MAX_MT
  keep <- keep_hard
  for (s in unique(meta$sample_key)) {
    idx <- which(meta$sample_key == s & keep_hard)
    if (length(idx) < 3) next
    out <- mad_outlier(meta$nCount_RNA[idx],   NMADS, "both",   TRUE) |
           mad_outlier(meta$nFeature_RNA[idx], NMADS, "both",   TRUE) |
           mad_outlier(meta$percent.mt[idx],   NMADS, "higher", FALSE)
    keep[idx[out]] <- FALSE
  }
  keep
}

join_matrix <- function(obj, kind = c("counts","data","scale.data"), cell_order = NULL) {
  kind <- match.arg(kind)
  if (kind %in% c("counts", "data")) {
    m <- LayerData(JoinLayers(obj[["RNA"]]), layer = kind)   # obj stays split
  } else {
    sel <- grep("^scale.data(\\.|$)", Layers(obj[["RNA"]]), value = TRUE)
    if (length(sel) == 0) return(NULL)
    m <- if (length(sel) == 1) LayerData(obj, layer = sel)
         else do.call(cbind, lapply(sel, function(l) LayerData(obj, layer = l)))
  }
  if (!is.null(cell_order)) m <- m[, cell_order, drop = FALSE]
  m
}

# ============================ 1. LOAD + MERGE ================================

log_msg("=== 1. LOAD 8 DATASETS ===")
ens_re   <- "^ENSG[0-9]{11}"
official <- readRDS(file.path(DATA_DIR, "official_symbols.rds"))  # frozen from up-to-date org.Hs.eg.db

obj_list <- lapply(seq_len(nrow(datasets_cfg)),
                   function(i) load_dataset(datasets_cfg[i, ], official, ens_re))
names(obj_list) <- datasets_cfg$name

# common genes = present in ALL datasets (strict intersection of measured genes)
common_genes <- Reduce(intersect, lapply(obj_list, rownames))
log_msg(sprintf("Common genes (in ALL %d datasets): %d", nrow(datasets_cfg), length(common_genes)))
saveRDS(common_genes, file.path(PART_DIR, "common_genes.rds"))

log_msg("=== MERGE ===")
obj <- merge(obj_list[[1]], y = obj_list[-1], add.cell.ids = datasets_cfg$name)
rm(obj_list); gc()
log_msg(sprintf("Merged: %d genes (union) x %d cells", nrow(obj), ncol(obj)))
report_mem("merge")

# ============================ 2. QC METRICS =================================

log_msg("=== 2. QC METRICS ===")
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
hb_genes <- intersect(c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ"),
                      rownames(obj))
obj[["percent.hb"]] <- if (length(hb_genes)) PercentageFeatureSet(obj, features = hb_genes) else 0
if (all(obj$percent.mt == 0)) log_msg("WARNING: percent.mt == 0 for all cells (check MT- symbols)")

qc_cols <- c("nCount_RNA","nFeature_RNA","percent.mt","percent.ribo","percent.hb")
save_png(VlnPlot(obj, features = qc_cols, group.by = "dataset", pt.size = 0, ncol = 5) &
           theme(axis.text.x = element_text(angle = 45, hjust = 1)),
         "01_qc_prefilter_violin.png", width = 18, height = 5)
save_png(FeatureScatter(obj, "nCount_RNA", "percent.mt", group.by = "dataset"),   "02_scatter_count_mt.png")
save_png(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", group.by = "dataset"), "03_scatter_count_feature.png")
cells_pre <- as.data.frame(table(obj$dataset))
save_png(ggplot(cells_pre, aes(Var1, Freq)) + geom_col() +
           labs(x = "dataset", y = "cells (pre)") +
           theme(axis.text.x = element_text(angle = 45, hjust = 1)),
         "04_cells_prefilter.png", width = 8, height = 5)
report_mem("qc")

# ============================ 3. CELL QC FILTER ============================
# QC filtering BEFORE doublet detection: scDblFinder trains on clean cells.

log_msg("=== 3. CELL QC (hard thresholds + 3-MAD per sample.id) ===")
obj$qc_keep <- qc_keep_mask(obj@meta.data)
n0 <- ncol(obj); obj <- subset(obj, subset = qc_keep == TRUE)
log_msg(sprintf("QC filter removed %d cells (%d -> %d)", n0 - ncol(obj), n0, ncol(obj)))

save_png(VlnPlot(obj, features = qc_cols, group.by = "dataset", pt.size = 0, ncol = 5) &
           theme(axis.text.x = element_text(angle = 45, hjust = 1)),
         "05_qc_postfilter_violin.png", width = 18, height = 5)
cells_post <- as.data.frame(table(obj$dataset))
summ <- merge(cells_pre, cells_post, by = "Var1", suffixes = c("_pre","_post"))
names(summ)[1] <- "dataset"; write.csv(summ, file.path(OUT_DIR, "cell_counts_summary.csv"), row.names = FALSE)
save_png(ggplot(cells_post, aes(Var1, Freq)) + geom_col() +
           labs(x = "dataset", y = "cells (post-QC)") +
           theme(axis.text.x = element_text(angle = 45, hjust = 1)),
         "06_cells_postfilter.png", width = 8, height = 5)
report_mem("qc_filter")

# ============================ 4. scDblFinder ================================
# One call per dataset layer; samples= splits the samples inside it.
# No combined matrix -> native gene set per dataset, low peak memory.

log_msg("=== 4. scDblFinder (per layer, split by sample.id) ===")
bpp <- if (NCORES > 1) MulticoreParam(NCORES, RNGseed = SEED) else SerialParam()

cls <- setNames(rep(NA_character_, ncol(obj)), colnames(obj))
scr <- setNames(rep(NA_real_,      ncol(obj)), colnames(obj))

for (lyr in grep("^counts\\.", Layers(obj[["RNA"]]), value = TRUE)) {
  m     <- LayerData(obj, layer = lyr)          # genes_ds x cells_ds
  cells <- colnames(m)
  smp   <- obj@meta.data[cells, "sample_key"]
  sce   <- scDblFinder(SingleCellExperiment(assays = list(counts = m)),
                       samples = smp, BPPARAM = bpp)
  cls[cells] <- as.character(sce$scDblFinder.class)
  scr[cells] <- sce$scDblFinder.score
  log_msg(sprintf("  %-12s %d samples, %d doublets / %d cells",
                  sub("^counts\\.", "", lyr), length(unique(smp)),
                  sum(sce$scDblFinder.class == "doublet"), length(cells)))
  rm(m, sce); gc()
}
obj$scDblFinder.class <- cls[colnames(obj)]
obj$scDblFinder.score <- scr[colnames(obj)]

save_png(ggplot(as.data.frame(table(obj$dataset, obj$scDblFinder.class)),
                aes(Var1, Freq, fill = Var2)) + geom_col(position = "fill") +
           labs(x = "dataset", y = "fraction", fill = "class") +
           theme(axis.text.x = element_text(angle = 45, hjust = 1)),
         "07_doublet_fraction.png", width = 8, height = 5)

n0 <- ncol(obj); obj <- subset(obj, subset = scDblFinder.class == "singlet")
log_msg(sprintf("Removed %d doublets (%d -> %d)", n0 - ncol(obj), n0, ncol(obj)))
report_mem("doublets")

# ============================ 5. SAVE + STOP ===============================

log_msg("=== 5. SAVE (QC + singlets) and STOP ===")
saveRDS(obj, file.path(OUT_DIR, "merged_qc_singlets.rds"))
saveRDS(join_matrix(obj, "counts", cell_order = colnames(obj)), file.path(PART_DIR, "counts.rds"))
saveRDS(obj@meta.data,                                          file.path(PART_DIR, "metadata.rds"))
print("saved QC + singlets; next stage: ambient RNA (DecontX)")
log_msg("=== DONE (stage 1) ===")
