#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 00_build_base.R
# Construye el objeto base compartido por TODOS los metodos de integracion.
# Todo (Harmony, RPCA, scGen, scPoli, scVI, scANVI) parte de aqui: mismas
# celulas, mismo espacio genico, mismos HVGs. Sin esto el benchmark no es justo.
#
# Salidas en out_dir:
#   base_sct.rds      objeto v5 con layers por muestra, RNA (counts+data) + SCT + pca
#   hvg_sct.txt       HVGs (integration features) usados por todos los metodos
#   cells_meta.rds    barcode -> sample / dataset / Annotation_L1 / L2 / conf
#   emb_unintegrated.rds  PCA sin integrar (baseline para scIB)
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(ggplot2)
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

in_dir  <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/InteBenchmarking/Manual_Annot/objects"         # <-- carpeta con los 12 RDS anotados
out_dir <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/"
n_hvg   <- 2000
n_pcs   <- 30
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- 1. cargar -------------------------------------------------------------
files <- list.files(in_dir, pattern = "\\.rds$", full.names = TRUE)
message("Objetos encontrados: ", length(files))
stopifnot(length(files) == 10)

sample_names <- sub("\\.rds$", "", basename(files))
message(paste(sample_names, collapse = ", "))

req_cols <- c("Annotation_L1", "Annotation_L2", "Annotation_conf")

objs <- vector("list", length(files))
names(objs) <- sample_names

for (i in seq_along(files)) {
  s <- sample_names[i]
  o <- readRDS(files[i])

  # las columnas de anotacion tienen que estar en las 12
  miss <- setdiff(req_cols, colnames(o@meta.data))
  if (length(miss)) stop("Faltan columnas en ", s, ": ", paste(miss, collapse = ", "))

  # objeto limpio: solo counts crudos de RNA + metadatos que nos interesan
  DefaultAssay(o) <- "RNA"
  if (inherits(o[["RNA"]], "Assay5")) o[["RNA"]] <- JoinLayers(o[["RNA"]])
  cts <- LayerData(o, assay = "RNA", layer = "counts")

  md <- o@meta.data[, req_cols, drop = FALSE]
  md$sample  <- s
  md$dataset <- if ("dataset" %in% colnames(o@meta.data)) as.character(o$dataset) else NA_character_

  o2 <- CreateSeuratObject(counts = cts, meta.data = md, project = s)
  o2 <- RenameCells(o2, add.cell.id = s)

  objs[[s]] <- o2
  message(sprintf("  %-20s %6d celulas  %6d genes", s, ncol(o2), nrow(o2)))
  rm(o, cts); gc(verbose = FALSE)
}

# --- 2. espacio genico comun ----------------------------------------------
gene_lists <- lapply(objs, rownames)
common <- Reduce(intersect, gene_lists)
message("\nGenes por muestra: ", paste(sapply(gene_lists, length), collapse = " "))
message("Interseccion estricta: ", length(common), " genes")
stopifnot(length(common) > 8000)

# --- 3. merge + layers por muestra ----------------------------------------
merged <- merge(objs[[1]], y = objs[-1])
rm(objs); gc(verbose = FALSE)

#merged <- subset(merged, features = common)
#merged[["RNA"]] <- split(merged[["RNA"]], f = merged$sample)

message("\nObjeto mergeado: ", ncol(merged), " celulas x ", nrow(merged), " genes")
print(table(merged$sample))
print(table(merged$Annotation_L1, useNA = "ifany"))
print(table(merged$Annotation_L1, merged$sample))

# la anotacion como factor con niveles fijos y ordenados (scIB no tolera NAs)
stopifnot(!any(is.na(merged$Annotation_L1)))
merged$Annotation_L1 <- factor(merged$Annotation_L1,
                               levels = sort(unique(as.character(merged$Annotation_L1))))

# --- 4. normalizacion ------------------------------------------------------
# RNA log-normalizado: lo necesita scGen y es util para plots de marcadores.
# counts crudos: los necesitan scVI / scANVI / scPoli.
merged <- NormalizeData(merged, verbose = FALSE)

# SCT por layer (v5 lo hace solo) -> VariableFeatures(SCT) = integration features
#merged <- SCTransform(merged, assay = "RNA", vst.flavor = "v2",
#                      variable.features.n = n_hvg, verbose = FALSE)

DefaultAssay(merged) <- "RNA"
#rm(hvg_sct)
#hvg_sct <- VariableFeatures(merged,assay = "SCT",nfeatures = 2000)
merged <- FindVariableFeatures(merged,assay = "RNA",nfeatures = 2000)
hvg_ln <- VariableFeatures(merged,assay = "RNA",nfeatures = 2000)

message("\nHVGs SCT: ", length(hvg_ln))
writeLines(hvg_ln, file.path(out_dir, "hvg_ln.txt"))
merged <- ScaleData(merged)
# --- 5. PCA sin integrar (baseline) ---------------------------------------
merged <- RunPCA(merged, features = hvg_ln, npcs = n_pcs,
                 reduction.name = "pca", verbose = FALSE)

saveRDS(merged, file.path(out_dir, "base_ln.rds"))
message("\nGuardado base_sct.rds")

# metadatos y embedding baseline por separado (asi los scripts de scIB
# no tienen que cargar el objeto entero)
meta_out <- merged@meta.data[, c("sample", "dataset", req_cols)]
saveRDS(meta_out, file.path(out_dir, "cells_meta.rds"))
saveRDS(Embeddings(merged, "pca"), file.path(out_dir, "emb_unintegrated.rds"))

# --- 6. UMAP de referencia -------------------------------------------------
merged <- RunUMAP(merged, reduction = "pca", dims = 1:30,
                  reduction.name = "umap.unint", verbose = FALSE)

png(file.path(out_dir, "umap_unintegrated.png"), width = 2200, height = 1000, res = 150)
print(
  DimPlot(merged, reduction = "umap.unint", group.by = c("sample", "Annotation_L1"),
          label = FALSE, raster = TRUE) & theme(legend.text = element_text(size = 7))
)
dev.off()

saveRDS(merged, file.path(out_dir, "base_ln.rds"))
message("Listo.")
sessionInfo()
