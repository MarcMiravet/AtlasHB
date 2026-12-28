#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 01_harmony.R  -- Harmony sobre el PCA de SCT del objeto base
# Salida: bench12/emb_harmony.rds  (matriz celulas x dims, rownames = barcodes)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(ggplot2)
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

out_dir <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/harmony/"
in_dir <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/"
n_dims  <- 30
#obj <- merged
obj <- readRDS(file.path(in_dir, "base_ln.rds"))
DefaultAssay(obj) <- "RNA"
stopifnot("pca" %in% Reductions(obj))

# Harmony corrige el PCA, no la matriz de expresion: lo unico que hereda de
# SCT es el propio PCA. Batch key = sample (una muestra = un capture).
obj <- IntegrateLayers(
  object             = obj,
  method             = HarmonyIntegration,
  orig.reduction     = "pca",
  new.reduction      = "harmony",
  normalization.method = "RNA",
  dims               = 1:n_dims,
  verbose            = TRUE
)

emb <- Embeddings(obj, "harmony")
stopifnot(identical(rownames(emb), colnames(obj)))
saveRDS(emb, file.path(out_dir, "emb_harmony.rds"))
message("Guardado emb_harmony.rds  ", nrow(emb), " x ", ncol(emb))

# --- diagnostico -----------------------------------------------------------
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_dims,
               reduction.name = "umap.harmony", verbose = FALSE)

png(file.path(out_dir, "umap_harmony.png"), width = 2200, height = 1000, res = 150)
print(
  DimPlot(obj, reduction = "umap.harmony", group.by = c("sample", "Annotation_L1"),
          raster = TRUE) & theme(legend.text = element_text(size = 7))
)
dev.off()

saveRDS(Embeddings(obj, "umap.harmony"), file.path(out_dir, "umap_harmony.rds"))
message("Listo.")
