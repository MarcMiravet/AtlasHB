#!/usr/bin/env Rscript
# LogNormalize vs SCTransform. Comparacion a nivel global (un solo modelo SCT).
# Subsample: 5% aleatorio del total, sin estratificar por sample.
# Entrada: counts.rds + metadata.rds en parts/

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})
options(future.globals.maxSize = 200 * 1024^3)
part_dir   <- "./results/plots_after_bondoc_correction/decontx_out/"
#counts_rds <- file.path(part_dir, "decontex_counts.rds")
#meta_rds   <- file.path(part_dir, "decontx_metadata.rds")
sample_col <- "sample.id"
frac       <- 0.05
n_pcs      <- 30
res        <- 0.1
out_pdf    <- "normalization_qc.pdf"

set.seed(1)

# ---------------------------------------------------------------- carga
obj <- readRDS(paste0(part_dir,"decontx_filt.rds"))
Idents(obj) <- "sample.id"
obj <- subset(obj, idents = c("CHC2959N", "CHC2960T", "GSM8155165_H128", "hb30-tumor", "hb53-background", "T136",
                              "T161", "T245", "T28", "T58"))
# ---------------------------------------------------------------- normalizaciones
ln <- NormalizeData(obj, verbose = FALSE)
ln <- FindVariableFeatures(ln, nfeatures = 3000, verbose = FALSE)
ln <- ScaleData(ln, verbose = FALSE)
ln <- RunPCA(ln, npcs = n_pcs, verbose = FALSE)
ln <- RunUMAP(ln, dims = 1:n_pcs, verbose = FALSE)
ln <- FindNeighbors(ln, dims = 1:n_pcs, verbose = FALSE)
ln <- FindClusters(ln, resolution = res, verbose = FALSE)

sct <- SCTransform(obj, vst.flavor = "v2", return.only.var.genes = FALSE,
                   verbose = FALSE)

cat("Modelos SCT ajustados:", length(sct[["SCT"]]@SCTModel.list), "(debe ser 1)\n")
cat("Genes tras el filtro min_cells de SCT:", nrow(sct[["SCT"]]),
    "de", nrow(obj), "\n")
sct <- RunPCA(sct, npcs = n_pcs, verbose = FALSE)
sct <- RunUMAP(sct, dims = 1:n_pcs, verbose = FALSE)
sct <- FindNeighbors(sct, dims = 1:n_pcs, verbose = FALSE)
sct <- FindClusters(sct, resolution = res, verbose = FALSE)
gc()

# ================================================================ C1
pc_tech <- function(o, label) {
  emb <- Embeddings(o, "pca")[, 1:n_pcs]
  data.frame(PC = rep(1:n_pcs, 2),
             cov = rep(c("nCount_RNA", "nFeature_RNA"), each = n_pcs),
             r = c(abs(cor(emb, o$nCount_RNA,   method = "spearman")),
                   abs(cor(emb, o$nFeature_RNA, method = "spearman"))),
             method = label)
}
tech <- rbind(pc_tech(ln, "LogNormalize"), pc_tech(sct, "SCTransform"))
p_tech <- ggplot(tech, aes(PC, r, fill = method)) +
  geom_col(position = "dodge") + facet_wrap(~cov, ncol = 1) +
  geom_hline(yintercept = 0.3, linetype = 2, colour = "grey40") +
  labs(y = "|Spearman rho|", title = "C1: PC vs covariable tecnica (menor mejor)") +
  theme_bw()

# ================================================================ C2
sparse_var <- function(m) {
  n <- ncol(m); mu <- Matrix::rowMeans(m)
  (Matrix::rowSums(m^2) - n * mu^2) / (n - 1)
}
raw_mean <- Matrix::rowMeans(GetAssayData(obj, assay = "RNA", layer = "counts"))

d_ln  <- GetAssayData(ln, assay = "RNA", layer = "data")
mv_ln <- data.frame(log_mean = log10(raw_mean[rownames(d_ln)] + 1e-3),
                    variance = as.numeric(sparse_var(d_ln)),
                    method = "LogNormalize")
rm(d_ln); gc()

r_sct  <- GetAssayData(sct, assay = "SCT", layer = "scale.data")
mv_sct <- data.frame(log_mean = log10(raw_mean[rownames(r_sct)] + 1e-3),
                     variance = apply(r_sct, 1, var),
                     method = "SCTransform")
rm(r_sct); gc()

mv <- rbind(mv_ln, mv_sct)
mv <- mv[is.finite(mv$log_mean) & is.finite(mv$variance), ]
p_mv <- ggplot(mv, aes(log_mean, variance)) +
  geom_point(size = .3, alpha = .15) +
  geom_smooth(method = "loess", se = FALSE, colour = "red", formula = y ~ x) +
  facet_wrap(~method, scales = "free_y") +
  scale_y_continuous(trans = "log1p") +
  labs(x = "log10(media counts crudos)", y = "varianza normalizada (log1p)",
       title = "C2: media-varianza (plana = estabilizada; mirar la FORMA)") +
  theme_bw()
mv_slope <- sapply(split(mv, mv$method), function(d)
  as.numeric(coef(lm(scale(variance) ~ log_mean, data = d))[2]))

# ================================================================ C3
sil <- function(space_obj, labels) {
  if (!requireNamespace("cluster", quietly = TRUE)) return(NA_real_)
  cl <- as.integer(droplevels(factor(labels[cells_sub])))
  if (length(unique(cl)) < 2) return(NA_real_)
  d <- dist(Embeddings(space_obj, "pca")[cells_sub, 1:n_pcs])
  mean(cluster::silhouette(cl, d)[, 3])
}

cross <- data.frame(
  space  = rep(c("espacio LN", "espacio SCT"), each = 2),
  labels = rep(c("clusters LN", "clusters SCT"), 2),
  s = c(sil(ln, ln$seurat_clusters),  sil(ln, sct$seurat_clusters),
        sil(sct, ln$seurat_clusters), sil(sct, sct$seurat_clusters)))
p_cross <- ggplot(cross, aes(labels, s, fill = labels)) +
  geom_col() + facet_wrap(~space) +
  labs(y = "silhouette medio", x = NULL,
       title = "C3a: silhouette cruzado (comparable dentro de cada panel)") +
  theme_bw() + theme(legend.position = "none")

depth_bin <- cut(obj$nCount_RNA, quantile(obj$nCount_RNA, seq(0, 1, .2)),
                 include.lowest = TRUE, labels = FALSE)
names(depth_bin) <- colnames(obj)
sil_depth <- c(LogNormalize = sil(ln, depth_bin), SCTransform = sil(sct, depth_bin))
p_depth <- ggplot(data.frame(m = names(sil_depth), s = sil_depth), aes(m, s, fill = m)) +
  geom_col() + geom_hline(yintercept = 0, linetype = 2) +
  labs(y = "silhouette por decil de nCount", x = NULL,
       title = "C3b: control negativo (queremos ~0)") +
  theme_bw() + theme(legend.position = "none")

p_umap <- (DimPlot(ln, label = TRUE, raster = TRUE) + ggtitle("LN") + NoLegend()) +
  (DimPlot(sct, label = TRUE, raster = TRUE) + ggtitle("SCT") + NoLegend())
p_dep  <- (FeaturePlot(ln, "nCount_RNA", raster = TRUE) + ggtitle("LN - nCount")) +
  (FeaturePlot(sct, "nCount_RNA", raster = TRUE) + ggtitle("SCT - nCount"))

pdf(out_pdf, width = 11, height = 8)
print(p_tech); print(p_mv); print(p_cross); print(p_depth)
print(p_umap); print(p_dep)
# UMAP por sample solo si el numero de samples es legible
if (length(n_sub) <= 30) {
  print((DimPlot(ln,  group.by = sample_col, raster = TRUE) + ggtitle("LN - sample")) +
          (DimPlot(sct, group.by = sample_col, raster = TRUE) + ggtitle("SCT - sample")))
}
dev.off()

# ---------------------------------------------------------------- resumen
cat("\n=== C1: |rho| max PC1-10 (menor mejor) ===\n")
print(aggregate(r ~ method + cov, data = tech[tech$PC <= 10, ], FUN = max))
cat("\n=== C2: pendiente media-varianza (cerca de 0 mejor) ===\n")
print(round(mv_slope, 3))
cat("\n=== C3a: silhouette cruzado ===\n"); print(cross)
cat("\n=== C3b: silhouette por decil de nCount (queremos ~0) ===\n")
print(round(sil_depth, 3))
cat("\nclusters LN:", nlevels(ln$seurat_clusters),
    "| clusters SCT:", nlevels(sct$seurat_clusters), "\n")
cat("\nHecho ->", out_pdf, "\n")
which.max(abs(cor(Embeddings(ln, "pca")[,1:10], ln$nCount_RNA)))
which.max(abs(cor(Embeddings(sct,"pca")[,1:10], sct$nCount_RNA)))
table(obj$dataset)