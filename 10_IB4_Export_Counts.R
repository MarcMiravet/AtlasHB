#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 03_export_counts.R
# Exporta del objeto base lo que necesitan los 4 metodos de Python:
#   - counts CRUDOS enteros, subseteados a los HVGs del script 00
#   - metadatos (sample, dataset, Annotation_L1/L2/conf)
# El orden de celulas es EXACTAMENTE el de base_sct.rds: los embeddings que
# vuelvan de Python tienen que alinearse con Harmony/RPCA sin reordenar nada.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

out_dir <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/"
exp_dir <- file.path(out_dir)
dir.create(exp_dir, showWarnings = FALSE, recursive = TRUE)

obj <- readRDS(file.path(out_dir, "base_sct.rds"))
hvg <- readLines(file.path(out_dir, "hvg_ln.txt"))

# counts crudos, layers unidos (una sola matriz), subset a HVG
DefaultAssay(obj) <- "RNA"
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
cts <- LayerData(obj, assay = "RNA", layer = "counts")

hvg <- intersect(hvg, rownames(cts))
message("HVGs presentes en counts: ", length(hvg), " / ", length(readLines(file.path(out_dir, "hvg_ln.txt"))))
cts <- cts[hvg, , drop = FALSE]

# scVI/scANVI/scPoli usan verosimilitud NB: los counts tienen que ser enteros.
# Los objetos vienen de DecontX, asi que esto deberia estar ya redondeado.
mx <- max(cts@x)
frac_non_int <- mean(cts@x != round(cts@x))
message("max(count) = ", mx, " ; fraccion no entera = ", frac_non_int)
if (frac_non_int > 0) {
  warning("Counts no enteros -> redondeando")
  cts@x <- round(cts@x)
}
stopifnot(all(cts@x == round(cts@x)), all(cts@x >= 0))

# alineacion
stopifnot(identical(colnames(cts), colnames(obj)))

writeMM(cts, file.path(exp_dir, "counts_hvg.mtx"))
writeLines(rownames(cts), file.path(exp_dir, "genes.txt"))
writeLines(colnames(cts), file.path(exp_dir, "cells.txt"))

md <- obj@meta.data
#[, c("sample", "dataset", "Annotation_L1", "Annotation_L2", "Annotation_conf")]
md[] <- lapply(md, as.character)
write.csv(md, file.path(exp_dir, "meta.csv"), row.names = TRUE, quote = TRUE)

message("Exportado: ", nrow(cts), " genes x ", ncol(cts), " celulas -> ", exp_dir)
print(table(md$sample))
print(table(md$Annotation_L1))

