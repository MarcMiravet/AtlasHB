#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 02_rpca.R  -- RPCA (anchors) sobre SCT, mismo objeto base que Harmony
# Salida: bench12/emb_rpca.rds
#
# Nota: con normalization.method="SCT", IntegrateLayers llama internamente a
# PrepSCTIntegration; no hay que hacerlo a mano.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

out_dir <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/rpca/"
n_dims  <- 30

obj <- readRDS(file.path(out_dir, "base_ln.rds"))
DefaultAssay(obj) <- "RNA"
stopifnot("pca" %in% Reductions(obj))

# k.weight por debajo del tamano de la muestra mas pequena, si no RPCA peta
n_min <- min(table(obj$sample))
k_weight <- min(100, n_min - 1)
message("Muestra mas pequena: ", n_min, " celulas -> k.weight = ", k_weight)

obj <- IntegrateLayers(
  object               = obj,
  method               = RPCAIntegration,
  orig.reduction       = "pca",
  new.reduction        = "integrated.rpca",
  normalization.method = "LogNormalize",
  dims                 = 1:n_dims,
  k.anchor             = 5,
  k.weight             = k_weight,
  verbose              = TRUE
)

emb <- Embeddings(obj, "integrated.rpca")
stopifnot(identical(rownames(emb), colnames(obj)))
saveRDS(emb, file.path(out_dir, "emb_rpca.rds"))
message("Guardado emb_rpca.rds  ", nrow(emb), " x ", ncol(emb))

# --- diagnostico -----------------------------------------------------------
obj <- RunUMAP(obj, reduction = "integrated.rpca", dims = 1:n_dims,
               reduction.name = "umap.rpca", verbose = FALSE)

png(file.path(out_dir, "umap_rpca.png"), width = 2200, height = 1000, res = 150)
print(
  DimPlot(obj, reduction = "umap.rpca", group.by = c("sample", "Annotation_L1"),
          raster = TRUE) & theme(legend.text = element_text(size = 7))
)
dev.off()

saveRDS(Embeddings(obj, "umap.rpca"), file.path(out_dir, "umap_rpca.rds"))
message("Listo.")
