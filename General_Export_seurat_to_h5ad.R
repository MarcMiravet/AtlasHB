#!/usr/bin/env Rscript
# =============================================================================
# export_seurat_to_h5ad.R
# Exporta el objeto Seurat -> .h5ad para integrar con scvi-tools en Python.
#
# CLAVE: scVI modela COUNTS CRUDOS (verosimilitud NB/ZINB). NO exportamos
# 'data' ni 'scale.data' (scale.data es denso y no lo necesita scVI).
# Solo exportamos: counts crudos de la assay RNA + metadata + la lista de HVG
# (tu inter_pc) como fichero aparte, para no depender del mapeo de var.
#
# Instalar una vez:
#   install.packages("BiocManager")
#   BiocManager::install(c("anndataR", "rhdf5"))
#   install.packages("SeuratObject")
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(anndataR)
})

ts <- function(msg) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), msg))
rm(obj)
obj <- readRDS("results/filt/AtlasHB_filt_norm_scaled.rds")
obj@assays$RNA@layers$data <- NULL
obj@assays$RNA@layers$scale.data <- NULL
obj$ataset <- NULL
obj$nFeature_SCT <- NULL
obj$patient_id <- obj$patient.id
obj$sample_id <- obj$sample.id
obj <- JoinLayers(obj,assay = "RNA")
counts <- LayerData(obj, assay = "RNA", layer = "counts")
meta   <- obj[[]] 
meta$sample_id <- meta$sample

hvg    <- intersect(hvg, rownames(counts))          
counts <- LayerData(obj, assay = "RNA", layer = "counts")[hvg, colnames(obj)]

export <- CreateSeuratObject(counts = counts, meta.data = obj[[]])
DefaultAssay(export) <- "RNA"
write_h5ad(export, out_h5ad)

summary(counts@x)                         # ¿0–miles (counts) o 0–~10 decimal (lognorm)?
head(sort(unique(counts@x)), 20)          # ¿1,2,3,... o 0.69,1.09,1.38,...?
cat(sprintf("fracción no-entera global: %.4f\n", mean(cts@x != round(cts@x))))
ds <- obj$Dataset               # ajusta al nombre real de tu columna
sapply(split(seq_len(ncol(counts)), ds), function(idx){
  sub <- counts[, head(idx, 200)]         # submuestreo por velocidad
  mean(sub@x != round(sub@x))
})
cts_bd <- LayerData(bondoc_b, assay = "RNA", layer = "counts")
summary(cts_bd@x)                         # ¿0–miles (counts) o 0–~10 decimal (lognorm)?
head(sort(unique(cts_bd@x)), 20) 

#mem_report("tras ScaleDatamem_report("tras ScaleDatamem_report("tras ScaleData"))
## ---- Parámetros (AJUSTAR) --------------------------------------------------
in_rds   <- "/mnt/Elements/Hepatoblastoma/AtlasHB/objects/atlas_filtered.rds"  # tu objeto ya filtrado
out_dir  <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/scvi"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out_h5ad <- file.path(out_dir, "atlasHB_for_scvi_v2.h5ad")
out_hvg  <- file.path(out_dir, "atlasHB_hvg.csv")

## ---- Cargar --------------------------------------------------------------
ts("Cargando objeto Seurat...")
obj <- readRDS(in_rds)
ts(sprintf("Objeto cargado: %d genes x %d células", nrow(obj), ncol(obj)))

## ---- Assay y layers ------------------------------------------------------
# OJO: usar RNA con counts crudos. NUNCA la assay SCT para scVI
# (los "counts" de SCT son counts corregidos, no crudos).
DefaultAssay(obj) <- "RNA"

# Consolida las capas partidas (counts.1, counts.2, ... tras merge) en una sola
obj <- tryCatch(JoinLayers(obj, assay = "RNA"),
                error = function(e) { ts("JoinLayers no aplicable (ya unido)."); obj })

## ---- HVG (reutilizamos tu inter_pc) --------------------------------------

hvg <- VariableFeatures(obj)
if (length(hvg) == 0)
  stop("VariableFeatures() está vacío. Fija tu hvg/inter_pc en el objeto antes de exportar.")
ts(sprintf("HVG (inter_pc) a exportar: %d genes", length(hvg)))

## ---- Objeto mínimo solo con counts crudos --------------------------------
# Construimos una assay ligera: solo counts + metadata. Esto evita meter
# scale.data (denso) en el h5ad y deja X = counts crudos.
Assays(obj)                 # ¿hay otra assay además de RNA?
class(obj[["RNA"]])         # Assay vs Assay5
Layers(obj[["RNA"]])  
counts <- LayerData(obj, assay = "RNA", layer = "counts")
meta   <- obj[[]]                      # todo el meta.data -> obs en AnnData
rm(obj)
export <- CreateSeuratObject(counts = counts, meta.data = meta)
DefaultAssay(export) <- "RNA"
ts(sprintf("Objeto de export: %d genes x %d células (solo counts)",
           nrow(export), ncol(export)))
rm(obj, counts); gc()

## ---- Escribir h5ad -------------------------------------------------------
# anndataR transpone (AnnData es células x genes) y mapea meta.data -> obs.
# counts quedará en X; en Python lo movemos a layers['counts'].
ts("Escribiendo .h5ad con anndataR...")
write_h5ad(export, out_h5ad)

## ---- Guardar lista HVG por separado (robusto) ----------------------------
write.csv(data.frame(gene = hvg), out_hvg, row.names = FALSE)

ts(sprintf("LISTO. h5ad: %s", out_h5ad))
ts(sprintf("        hvg : %s", out_hvg))
gc()
#############################################

out_dir  <- "/mnt/Elements/Hepatoblastoma/AtlasHB/results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH/scvi/"
out_h5ad <- file.path(out_dir, "atlasHB_for_scvi_v2_wo_bondoc.h5ad")
out_hvg  <- file.path(out_dir, "atlasHB_hvg_wo_bondoc.csv")
counts <- readRDS("./results/plots_wo_bondoc/counts.rds")
meta <- readRDS("./results/plots_wo_bondoc/metadata.rds")
table(meta$dataset)
export@meta.data <- meta
DefaultAssay(export) <- "RNA"
ts(sprintf("Objeto de export: %d genes x %d células (solo counts)",
           nrow(export), ncol(export)))
rm(obj, counts); gc()
names(table(HBO_final$ID_Vfinal))
## ---- Escribir h5ad -------------------------------------------------------
# anndataR transpone (AnnData es células x genes) y mapea meta.data -> obs.
# counts quedará en X; en Python lo movemos a layers['counts'].
ts("Escribiendo .h5ad con anndataR...")
library(anndataR)
write_h5ad(obj, out_h5ad)
obj$dataset
out_h5ad <- file.path("./Datasets/Song/parts_build/decontx_out/decontx_filt_Song.h5ad")
hvg <- VariableFeatures(obj)
hvg <- readRDS("./results/plots_wo_bondoc/hvg.rds")
## ---- Guardar lista HVG por separado (robusto) ----------------------------
write.csv(data.frame(gene = hvg), out_hvg, row.names = FALSE)

ts(sprintf("LISTO. h5ad: %s", out_h5ad))
ts(sprintf("        hvg : %s", out_hvg))

library(dplyr)
table(meta$dataset)
meta$tech <- recode(meta$dataset,
                                          
                                          "crp_b" = "10X GEM",
                                           "munter_sn_b" = "10X Flex",
                                          "munteretal_b" = "10X GEM",
                    "Peng_pt9_pt13_seurat" = "10X GEM",
                    "song_b" = "10X GEM",
                    "ZRossi_b" = "10x Multiome",
                    "ZRossi_CanDiv" = "10X Flex")

meta$is_snRNA <- recode(meta$dataset,
                        
                        "crp_b" = "scRNA",
                        "munter_sn_b" = "snRNA",
                        "munteretal_b" = "scRNA",
                        "Peng_pt9_pt13_seurat" = "scRNA",
                        "song_b" = "scRNA",
                        "ZRossi_b" = "snRNA",
                        "ZRossi_CanDiv" = "snRNA")
meta$Ref <- recode(meta$dataset,
                        
                        "crp_b" = "GRCh38",
                        "munter_sn_b" = "GRCh38",
                        "munteretal_b" = "GRCh38",
                        "Peng_pt9_pt13_seurat" = "GRCh38",
                        "song_b" = "GRCh37",
                        "ZRossi_b" = "GRCh38",
                        "ZRossi_CanDiv" = "GRCh38")


saveRDS(meta, "./results/plots_wo_bondoc/metadata.rds")
#######################Aqui importar el embedding
sessioninfo::package_info()
names(table(HBO_final$orig.ident))
HBO_final <- RunPCA(HBO_final,reduction.name = "pca.jo",npcs = 50)
HBO_final <- RunUMAP(HBO_final,reduction = "pca.jo",reduction.name = "umap.jo",dims = 1:50)
DimPlot(HBO_final, reduction = "umap.jo",group.by = "ID_Vfinal")

Song_raw_just_tissue$sample.id <- Song_raw_just_tissue$GEO_Accession
Song_raw_just_tissue$tissue.type <- Song_raw_just_tissue$sample_type
Song_raw_just_tissue$patient_id <- Song_raw_just_tissue$patient
saveRDS(Song_raw_just_tissue,"./Datasets/Song/Song_raw_just_tissue.rds")

colnames(ALL_Song_raw_woth_spheroids)
colnames(HBO_final@assays$RNA@counts)
colnames(HBO_final) <- HBO_final$cellname

write.csv(data.frame(cell = colnames(HBO_final),
                     ID_Vfinal = as.character(HBO_final$ID_Vfinal),
                     sample = as.character(HBO_final$orig.ident)),
          "HBO_final_ID_Vfinal.csv", row.names = FALSE)
HBO_final$sample.id <- HBO_final$orig_sample
library(anndataR)
write_h5ad(obj, "./Datasets/Song/Workable_Song.h5ad")
