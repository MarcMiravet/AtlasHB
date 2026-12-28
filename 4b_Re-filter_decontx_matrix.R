#!/usr/bin/env Rscript
# Filtra el objeto ya cargado en memoria y lo guarda.
# Asume que tienes `counts` (matriz) y `meta` (data.frame) en el entorno.
# Si se llaman de otra forma, cambia estas dos lineas:
# counts <- mi_matriz
# meta   <- mi_metadata

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
DimPlot(HBO_final,reduction = "umap",group.by = "ID_Vfinal")
min_feat  <- 400
min_umi   <- 800
sample_col <- "sample.id"
out_rds   <- "./Datasets/Song/parts_build/decontx_out/decontx_filt_Song.rds"
part_dir <- "./Datasets/Song/parts_build/decontx_out/"
counts <- readRDS(file.path(part_dir, "decontex_counts.rds"))
meta   <- readRDS(file.path(part_dir, "decontx_metadata.rds"))
# ---------------------------------------------------------------- alinear
g      <- intersect(colnames(counts), rownames(meta))
counts <- counts[, g, drop = FALSE]
meta   <- meta[g, , drop = FALSE]
#meta <- obj@meta.data
cat("counts:", nrow(counts), "x", ncol(counts), "| metadata:", nrow(meta), "filas\n")
#counts <- obj@assays$RNA@layers$counts
tot  <- as.numeric(Matrix::colSums(counts))
ngen <- as.numeric(Matrix::colSums(counts > 0))

# ---------------------------------------------------------------- filtro
keep <- tot >= min_umi & ngen >= min_feat
cat("antes :", length(keep), "celulas\n")
cat("fuera :", sum(!keep), sprintf("(%.2f%%)", 100 * mean(!keep)), "\n")
cat("  por nCount  <", min_umi, ":", sum(tot < min_umi), "\n")
cat("  por nFeature <", min_feat, ":", sum(ngen < min_feat), "\n")
cat("despues:", sum(keep), "celulas\n\n")

# perdida por sample, para dejar constancia
if (sample_col %in% colnames(meta)) {
  samp <- as.character(meta[[sample_col]])
  loss <- data.frame(
    sample = names(table(samp)),
    n_pre  = as.numeric(table(samp)),
    n_post = as.numeric(tapply(keep, samp, sum)),
    pct_out = round(100 * as.numeric(tapply(!keep, samp, mean)), 1)
  )
  loss <- loss[order(-loss$pct_out), ]
  cat("--- 10 samples con mas perdida ---\n")
  print(head(loss, 10), row.names = FALSE)
  cat("rango de % perdido:", min(loss$pct_out), "-", max(loss$pct_out), "\n\n")
}

counts_f <- counts[, keep, drop = FALSE]
meta_f   <- meta[keep, , drop = FALSE]

# genes que quedan a cero tras quitar celulas (no se eliminan, solo se reportan)
gene_tot <- Matrix::rowSums(counts_f)
cat("genes a 0 tras el filtro:", sum(gene_tot == 0), "de", nrow(counts_f), "\n")

# ---------------------------------------------------------------- objeto
obj <- CreateSeuratObject(counts = counts_f, meta.data = meta_f, min.cells = 3)
stopifnot(all(obj$nCount_RNA >= min_umi), all(obj$nFeature_RNA >= min_feat))
cat("\nobjeto:", nrow(obj), "genes x", ncol(obj), "celulas\n")

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(obj, out_rds)
cat("guardado ->", out_rds, "\n")
