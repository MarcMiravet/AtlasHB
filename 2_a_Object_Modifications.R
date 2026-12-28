library(Seurat)
library(dplyr)

######ZROssi NAT COM
obj <- ZRossi
obj$Dataset <- rep("ZRossi_NatCom",ncol(obj))
obj$patient.id <- obj$orig.ident
obj$tissue.type <- obj$sample_identity
obj$sample_identity <- NULL  
obj$cell.type <- obj$cell_identity
obj$cell_identity <- NULL
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100

out <- file.path("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi/ZRossi_b.rds")
saveRDS(obj, file = out)
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_NatCom//ZRossi_b.rds")
ref <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Peng/Peng_pt9_pt13_seurat.rds")
ref$sample.id <- ref$patient.id
obj$tissue.type <-recode(obj$tissue.type,
                         "Hepatoblastoma" = "Tumor Tissue",
                         "Non-tumor liver" = "Non-tumor Tissue")

table(obj$sample.id)
obj$sample.id <- obj$patient.id
obj$sample.id <- recode(obj$sample.id,
                        "CHC2959N" = "CHC2959",
                        "CHC2959T" = "CHC2959",
                        "CHC2960T" = "CHC2960",
                        "CHC3133T" = "CHC3133",
                        "CHC3377N" = "CHC3377",
                        "CHC3377T" = "CHC3377",
                        "CHC3610T" = "CHC3610",
                        "CHC3662T" = "CHC3662")
table(obj$patient.id)
obj$orig.ident
obj$patient.id <- obj$sample.id
obj$sample.id <- obj$orig.ident
obj$treatment <- rep("Chemo-treated", ncol(obj))


obj <- Bondoc_counts_publishedids
obj <- subset(obj, features = nCount_RNA > 800)
obj@reductions <- list()
min(obj$nFeature_RNA)

saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_NatCom/ZRossi_b.rds")


############################################### ZROSI CANCER DISCOVERY
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/seurat_objects/seurat_3984T.RDS")
obj2 <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/seurat_objects/seurat_3988T.RDS")

merg <- merge(obj, obj2)
DefaultAssay(merg) <- "RNA"
table(merg$orig.ident)
merg$Dataset <- rep("ZRossi_CanDiv",ncol(merg))
merg$sample.id <- merg$orig.ident
obj <- merg

obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
table(obj$sample.id)
obj$tissue.type <- recode(obj$sample.id,
                        "CHC3984T" = "Tumor Tissue",
                        "CHC3988T" = "Lung Metastasis Tissue")

table(obj$tissue.type)

obj$cell_type <- NULL
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/ZRossi_CanDiv.rds")
obj$treatment <- rep("NA", ncol(obj))
obj$tissue.type
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/ZRossi_CanDiv.rds")
rm(merg,obj2)

################################################BONDOC

obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Bondoc/bondoc_b.rds")

table(obj$sample.id)
table(obj$tissue.type)
table(obj$)
Idents(obj) <- "sample_group"
obj <- subset(obj, idents = c("background","tumor"))
obj$tissue.type <- recode(obj$sample_group,
                        "background" = "Non-tumor Tissue",
                        "tumor" = "Tumor Tissue")
obj$sample.id <- obj$sample
obj$patient.id <- obj$patient_id                        
obj$patient_id <- NULL
obj$orig.ident <- obj$sample
obj$sample <- NULL

obj$treatment <- rep("NA",ncol(obj))
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
table(obj$sample_group)
obj$sample_group <- NULL
obj$TumorStatus <- NULL

saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Bondoc/bondoc_b.rds")

################################################################ MUNTER

obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter/munteretal_b.rds")
obj$tissue.type <- rep("Tumor Tissue",ncol(obj))
obj$sample.id <- obj$sample_id
obj$sample_id <- NULL
obj$patient.id <- obj$patient_id
obj$patient_id <- NULL
obj$orig.ident <- obj$patient.id
obj$Dataset <- rep("Munter",ncol(obj))
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100

table(obj$sample.id)
obj$treatment <- recode(obj$orig.ident,
                        "GSM8155159" = "Chemo-relapsed",
                        "GSM8155160"= "Chemo-treated",
                        "GSM8155161" = "Chemo-treated",
                        "GSM8155162" = "Chemo-treated",
                        "GSM8155163" = "Chemo-naive",
                        "GSM8155164" = "Chemo-relapsed",
                        "GSM8155165" = "Chemo-naive",
                        "GSM8155166" = "Chemo-treated",
                        "GSM8155167" = "Chemo-naive",
                        "GSM8155168" = "Chemo-relapsed")

obj$sample.id <- recode(obj$orig.ident,
                        "GSM8155159" = "GSM8155159_H020",
                        "GSM8155160"= "GSM8155160_H063",
                        "GSM8155161" = "GSM8155161_H095",
                        "GSM8155162" = "GSM8155162_H096",
                        "GSM8155163" = "GSM8155163_H118",
                        "GSM8155164" = "GSM8155164_H121",
                        "GSM8155165" = "GSM8155165_H128",
                        "GSM8155166" = "GSM8155166_H132",
                        "GSM8155167" = "GSM8155167_H133",
                        "GSM8155168" = "GSM8155168_H134")

obj$patient.id <- recode(obj$orig.ident,
                         "GSM8155159" = "Patient_A_scMun",
                         "GSM8155160"= "Patient_F_scMun",
                         "GSM8155161" = "Patient_B_scMun",
                         "GSM8155162" = "Patient_B_scMun",
                         "GSM8155163" = "Patient_E_scMun",
                         "GSM8155164" = "Patient_D_scMun",
                         "GSM8155165" = "Patient_A_scMun",
                         "GSM8155166" = "Patient_A_scMun",
                         "GSM8155167" = "Patient_B_scMun",
                         "GSM8155168" = "Patient_D_scMun")
obj$tissue.type <- recode(obj$orig.ident,
                          "GSM8155159" = "Lung Metastasis Tissue",
                          "GSM8155160"= "Tumor Tissue",
                          "GSM8155161" = "Tumor Tissue",
                          "GSM8155162" = "Tumor Tissue",
                          "GSM8155163" = "Tumor Tissue",
                          "GSM8155164" = "Lung Metastasis Relapse Tissue",
                          "GSM8155165" = "Tumor Tissue",
                          "GSM8155166" = "Tumor Tissue",
                          "GSM8155167" = "Tumor Tissue",
                          "GSM8155168" = "Lung Metastasis Tissue")
obj$sample.id <- recode(obj$orig.ident,
                        "GSM8155159" = "GSM8155159_H020",
                        "GSM8155160"= "GSM8155159_H063",
                        "GSM8155161" = "GSM8155161_H095",
                        "GSM8155162" = "GSM8155162_H096",
                        "GSM8155163" = "GSM8155163_H118",
                        "GSM8155164" = "GSM8155164_H121",
                        "GSM8155165" = "GSM8155165_H128",
                        "GSM8155166" = "GSM8155166_H132",
                        "GSM8155167" = "GSM8155167_H133",
                        "GSM8155168" = "GSM8155168_H134")

saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter/munteretal_b.rds")

################################################################ MUNTER SINGLENUCLEI

obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter_sn/munter_sn_b.rds")
obj$predicted.id <- NULL
obj$tissue.type <- rep("Tumor Tissue",ncol(obj))
obj$sample.id <- obj$sample
obj$sample<- NULL

obj$patient.id <- obj$patient_id

obj$patient_id <- NULL
obj$orig.ident <- obj$patient.id
obj$Dataset <- rep("snMunter",ncol(obj))
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
table(obj$tissue.type)
obj$patient.id <- recode(obj$orig.ident,
                         "GSM8657808_H678" = "Patient_M_snMun",
                         "GSM8657809_H679"= "Patient_N_snMun",
                         "GSM8657810_H691" = "Patient_O_snMun",
                         "GSM8657811_H692" = "Patient_P_scMun",
                         "GSM8657811_H693" = "Patient_Q_scMun")

obj$treatment <- recode(obj$orig.ident,
                         "GSM8657808_H678" = "Chemo-naive",
                         "GSM8657809_H679"= "Chemo-treated",
                         "GSM8657810_H691" = "Chemo-naive",
                         "GSM8657811_H692" = "Chemo-treated",
                         "GSM8657811_H693" = "Chemo-treated")

saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter_sn/munter_sn_b.rds")

table(ref$tissue.type)
ref$treatment <- rep("NA",ncol(obj))
saveRDS(ref,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Peng/Peng_pt9_pt13_seurat.rds")
############################################################## SONGETAL!!!!!!!!!!!!!!!!!!!!

obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Song/song_b.rds")
cols <- names(obj@meta.data)
dput(cols)
table(obj$orig_sample)
table(obj$patientID)
obj$tissue.type <- recode(obj$tumortype,
                          "Normal" = "Non-tumor Tissue",
                          "Tumor" = "Tumor Tissue")
obj$patient.id <- paste0(obj$patientID,"_Song")

main <- c("orig.ident", "nCount_RNA", "nFeature_RNA", "orig_sample", "sample", 
          "cellname", "patient", "ID_final", "tumortype", "patientID", 
          "sampletype","ID_Vfinal","tissue.type","patient.id")
obj@meta.data <- obj@meta.data[, colnames(obj@meta.data) %in% main]
obj$cell.type <- obj$ID_Vfinal
obj$sample.id <- obj$orig_sample
DefaultAssay(obj) <- "RNA"
obj$orig_sample <- NULL
obj$cell.name <- obj$cellname
obj$cellname <- NULL
obj$tumortype <- NULL
obj$sample <- NULL
obj$patient <- NULL
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
obj$treatment <- ifelse(obj$patient.id == "Patient4_Song", "NA", "Chemo-treated")
table(obj$treatment)
obj$Dataset <- rep("Song",ncol(obj))
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Song/song_b.rds")

################################################################ CELL REPORTS MEDICINE

obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/crp.rds")
library(readxl)

# 1. Leer el xlsx y quedarte con las 3 columnas que interesan
meta <- read_excel("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/1-s2.0-S2666379125004744-mmc2.xlsx")
map <- data.frame(
  patient   = meta[[2]],   # col 2 = Patient ID
  sample_id = meta[[3]],   # col 3 = Sample ID
  treatment = meta[[6]]    # col 6 = treatment
)
# 2. Emparejar cada célula (por patient) con su fila en el CSV
idx <- match(obj$patient_id, map$patient)

# 3. Crear las nuevas entradas en la metadata
obj$sample.id <- map$sample_id[idx]
obj$treatment <- map$treatment[idx]

obj$patient.id <- obj$patient_id
table(obj$treatment)
obj$treatment <- recode(obj$treatment,
                        "Post-chemo" = "Chemo-treated",
                        "Pre-chemo" = "Chemo-naive")
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
obj$sample <- NULL

saveRDS(obj, "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/crp_b.rds")

################JOINLAYERS

rds_paths <- c(
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Peng/Peng_pt9_pt13_seurat.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Bondoc/bondoc_b.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/crp_b.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter/munteretal_b.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter_sn/munter_sn_b.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Song/song_b.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/ZRossi_CanDiv.rds",
  "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_NatCom/ZRossi_b.rds"
)
#### PENG OK
#### MODIFIYING BONDOC
obj <-readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Bondoc/bondoc_b.rds")
library(Seurat)
counts <- GetAssayData(obj, assay = "RNA", layer = "data")
meta   <- obj@meta.data
summary(counts@x)                         # ¿0–miles (counts) o 0–~10 decimal (lognorm)?
head(sort(unique(counts@x)), 20)
# Crear el nuevo objeto
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Bondoc/bondoc_b.rds")

####Checking CRM
rm(obj,counts,meta)
obj <-readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/crp_b.rds")
obj <- JoinLayers(obj)
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/CRM/crp_b.rds")

#####Checking munter
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter/munteretal_b.rds")
obj <- JoinLayers(obj)
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter/munteretal_b.rds")

###cHECKING MUNTER SN
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter_sn/munter_sn_b.rds")
obj <- JoinLayers(obj)
obj@assays$RNA@layers$data <- NULL
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Munter_sn/munter_sn_b.rds")

### cHECKING SONG
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Song/song_b.rds")
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
meta   <- obj@meta.data
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Song/song_b.rds")

### chacking can disv
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/ZRossi_CanDiv.rds")
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
meta   <- obj@meta.data
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
obj$ataset <- rep("ZRossi_CanDiv",ncol(obj))
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_CancerDiscovery/ZRossi_CanDiv.rds")

#### Checking Nat Com
obj <- readRDS("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_NatCom/ZRossi_b.rds")
obj@assays$SCT <- NULL
counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
meta   <- obj@meta.data
obj <- CreateSeuratObject(counts = counts, meta.data = meta)
saveRDS(obj,"/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/ZRossi_NatCom/ZRossi_b.rds")


###################BONDOC DESDE 0
# ============================================================================
# Bondoc (GSE180665): recuperar counts crudos enteros para las celulas publicadas
#
# El h5ad publicado solo trae lognorm (uns:log1p, X no entero, layers vacio).
# Los counts enteros estan en las carpetas raw_feature_bc_matrix, pero contienen
# la whitelist entera de barcodes (~6.7M, casi todos vacios). Aqui nos quedamos
# SOLO con los barcodes de las celulas publicadas no-pdx (lista exportada del h5ad).
#
# Layers separadas por sample (no JoinLayers) para IntegrateLayers.
# ============================================================================

suppressPackageStartupMessages(library(Seurat))

# ---- Rutas (rellenar si cambian) ------------------------------------------
DATA_DIR     <- "./Datasets/Bondoc/GSE180665_RAW"           # carpetas *_raw_feature_bc_matrix
CELLS_CSV    <- "./Datasets/Bondoc/bondoc_cells_nonpdx.csv" # salida del Paso A
OUT_DIR      <- "./Datasets/Bondoc"
DATASET_NAME <- "Bondoc"

tissue_full <- c(background = "Non-Tumor Tissue", tumor = "Tumor Tissue")

# ---- Lista de celulas publicadas (no-pdx) ---------------------------------
cells <- read.csv(CELLS_CSV, stringsAsFactors = FALSE)   # cell, sample, barcode, patient, tissue
message(sprintf("Celulas publicadas (no-pdx): %d en %d samples",
                nrow(cells), length(unique(cells$sample))))

# ---- Carpetas de sample (las locales = tumor/background) ------------------
 sample_dirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = TRUE)
 sample_dirs <- sort(sample_dirs[grepl("_raw_feature_bc_matrix$", basename(sample_dirs))])
 stopifnot(length(sample_dirs) > 0)

obj_list <- list()

for (d in sample_dirs) {
  fname <- basename(d)
  m <- regmatches(fname, regexec("^(GSM[0-9]+)_(.+)_(tumor|background)_raw_feature_bc_matrix$",
                                 fname, ignore.case = TRUE))[[1]]
  if (length(m) != 4) stop(sprintf("Nombre no reconocido: %s", fname))
  gsm     <- m[2]
  patient <- m[3]
  token   <- tolower(m[4])
  sid     <- paste0(tolower(patient), "-", token)   # etiqueta del h5ad: hb17-background
  
  cc <- cells[cells$sample == sid, ]
  if (nrow(cc) == 0) { message("Sin celulas para ", sid, " -> salto"); next }
  
  # localizar la carpeta 10x interna (subcarpeta homonima)
  # mtx <- list.files(d, pattern = "^matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  # stopifnot(length(mtx) == 1)
  # tenx_dir <- dirname(mtx)
  
  # leer raw completa (Ensembl como rownames, col 1) y subsetear a barcodes publicados
  mat  <- Read10X(d, gene.column = 1)
  if (is.list(mat)) mat <- mat[["Gene Expression"]]
  
  keep <- cc$barcode[cc$barcode %in% colnames(mat)]
  if (length(keep) != nrow(cc)) {
    warning(sprintf("%s: %d/%d barcodes encontrados en la matriz raw",
                    sid, length(keep), nrow(cc)))
  }
  mat <- mat[, keep, drop = FALSE]
  colnames(mat) <- paste0(sid, "_", keep)   # nombre de celula como en el h5ad
  
  message(sprintf("%s (%s): %d genes x %d celulas | total counts %s | max %d",
                  gsm, sid, nrow(mat), ncol(mat),
                  format(sum(mat), big.mark = ","), max(mat)))
  
  so <- CreateSeuratObject(counts = mat, project = sid)
  so$gsm     <- gsm
  so$patient <- toupper(patient)
  so$tissue  <- tissue_full[[token]]
  so$sample  <- sid
  so$dataset <- DATASET_NAME
  obj_list[[sid]] <- so
  
  rm(mat); gc()
}

# ---- Merge (cell names ya unicos; layers counts.* separadas por sample) ---
merged <- if (length(obj_list) == 1) obj_list[[1]] else
  merge(obj_list[[1]], y = obj_list[-1])

# ---- Guardar ---------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
out_rds <- file.path(OUT_DIR, paste0(DATASET_NAME, "Bondoc_counts.rds"))
saveRDS(merged, out_rds)
message(sprintf("Guardado: %s", out_rds))

# ---- Resumen ---------------------------------------------------------------
print(merged)                    # debe dar ~48986 celulas
print(Layers(merged[["RNA"]]))   # una counts.* por sample
print(table(merged$sample))
print(table(merged$tissue))

#########################################################################
TENX_DIR <- "./Datasets/Bondoc/GSE180665_RAW/GSM5467406_HB17_background_raw_feature_bc_matrix"

mat <- Read10X(TENX_DIR, gene.column = 1)          # Ensembl en rownames
if (is.list(mat)) mat <- mat[["Gene Expression"]]

message(sprintf("Raw: %d genes x %d barcodes", nrow(mat), ncol(mat)))

# quitar barcodes (columnas) sin ninguna cuenta, y de paso genes (filas) a 0
mat <- mat[, Matrix::colSums(mat) > 0, drop = FALSE]
mat <- mat[Matrix::rowSums(mat) > 0, , drop = FALSE]

message(sprintf("Limpio: %d genes x %d barcodes", nrow(mat), ncol(mat)))
colnames(mat)
any(duplicated(colnames(mat)))


#!/usr/bin/env Rscript
# ============================================================================
# Bondoc (GSE180665): por muestra -> limpiar raw, QC plots, filtrar, contar
#
# Por carpeta: lee raw (Ensembl rownames), elimina columnas (barcodes) y filas
# (genes) a 0, calcula percent.mt/ribo/hb, saca plots de QC de esa muestra,
# filtra (percent.mt < 10 & nFeature > 500 & nCount > 800) y registra cuantas
# celulas quedan antes/despues. Al final: merge de las filtradas + tabla resumen.
#
# percent.mt: rownames son Ensembl, asi que se marcan MT/RP/HB por SIMBOLO
# (col 2 de features.tsv) y se pasan sus IDs Ensembl a PercentageFeatureSet.
# ============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(ggplot2); library(patchwork)
})

DATA_DIR     <- "./Datasets/Bondoc/GSE180665_RAW"
OUT_DIR      <- "./Datasets/Bondoc"
DATASET_NAME <- "Bondoc"

MITO_MAX <- 10    # percent.mt <
MIN_FEAT <- 200   # nFeature_RNA >
MIN_UMI  <- 500   # nCount_RNA >

tissue_full <- c(background = "Non Tumor Tissue", tumor = "Tumor Tissue")
hb_symbols  <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
rownames(so)
# ---- Carpetas de sample ----------------------------------------------------
sample_dirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = TRUE)
sample_dirs <- sort(sample_dirs[grepl("_raw_feature_bc_matrix$", basename(sample_dirs))])
stopifnot(length(sample_dirs) > 0)

# ---- Sets MT/RP/HB en Ensembl (misma referencia en las 5) -----------------
first_dir <- dirname(list.files(sample_dirs[1], pattern = "^matrix\\.mtx(\\.gz)?$",
                                recursive = TRUE, full.names = TRUE)[1])
feat <- read.delim(gzfile(file.path(first_dir, "features.tsv.gz")),
                   header = FALSE, stringsAsFactors = FALSE)   # V1=Ensembl V2=simbolo
mito_ens <- feat$V1[grepl("^MT-",    feat$V2)]
ribo_ens <- feat$V1[grepl("^RP[SL]", feat$V2)]
hb_ens   <- feat$V1[feat$V2 %in% hb_symbols]

add_pct <- function(obj, ens, name) {
  ens <- intersect(ens, rownames(obj))
  obj[[name]] <- if (length(ens) == 0) 0 else PercentageFeatureSet(obj, features = ens)
  obj
}

qc_cols  <- c("nCount_RNA","nFeature_RNA","percent.mt","percent.ribo","percent.hb")
obj_list <- list()
report   <- data.frame()

for (d in sample_dirs) {
  fname <- basename(d)
  m <- regmatches(fname, regexec("^(GSM[0-9]+)_(.+)_(tumor|background)_raw_feature_bc_matrix$",
                                 fname, ignore.case = TRUE))[[1]]
  gsm <- m[2]; patient <- m[3]; token <- tolower(m[4])
  sid <- paste0(tolower(patient), "-", token)
  
  # leer y limpiar cols/filas vacias
  tenx_dir <- dirname(list.files(d, pattern = "^matrix\\.mtx(\\.gz)?$",
                                 recursive = TRUE, full.names = TRUE)[1])
  mat <- Read10X(tenx_dir, gene.column = 1)
  if (is.list(mat)) mat <- mat[["Gene Expression"]]
  mat <- mat[, Matrix::colSums(mat) > 0, drop = FALSE]
  mat <- mat[Matrix::rowSums(mat) > 0, , drop = FALSE]
  colnames(mat) <- paste0(sid, "_", colnames(mat))
  
  # objeto + metadatos + QC
  so <- CreateSeuratObject(counts = mat, project = sid)
  so$gsm <- gsm; so$patient <- toupper(patient)
  so$tissue <- tissue_full[[token]]; so$sample <- sid; so$dataset <- DATASET_NAME
  so <- add_pct(so, mito_ens, "percent.mt")
  so <- add_pct(so, ribo_ens, "percent.ribo")
  so <- add_pct(so, hb_ens,   "percent.hb")
  
  n_before <- ncol(so)
  
  # # plots de QC de esta muestra (pre-filtro)
  # p <- (VlnPlot(so, features = qc_cols, group.by = "sample", pt.size = 0, ncol = 5)) /
  #   (FeatureScatter(so, "nCount_RNA", "nFeature_RNA", group.by = "sample", pt.size = 0.2) |
  #      FeatureScatter(so, "nCount_RNA", "percent.mt",   group.by = "sample", pt.size = 0.2))
  # ggsave(file.path(OUT_DIR, paste0("Bondoc_qc_", sid, ".png")), p,
  #        width = 20, height = 9, dpi = 150)
  # 
  # filtrar
  so <- subset(so, subset = percent.mt < MITO_MAX &
                 nFeature_RNA > MIN_FEAT &
                 nCount_RNA  > MIN_UMI)
  n_after <- ncol(so)
  
  message(sprintf("%s (%s): %d -> %d celulas tras filtro", gsm, sid, n_before, n_after))
  report <- rbind(report, data.frame(sample = sid, cells_before = n_before,
                                     cells_after = n_after))
  obj_list[[sid]] <- so
  rm(mat); gc()
}

# ---- Merge filtradas + guardar --------------------------------------------
merged <- if (length(obj_list) == 1) obj_list[[1]] else merge(obj_list[[1]], y = obj_list[-1])
saveRDS(merged, file.path(OUT_DIR, paste0(DATASET_NAME, "_filtered.rds")))
write.csv(report, file.path(OUT_DIR, "Bondoc_cell_counts.csv"), row.names = FALSE)

message("\n== Celulas por muestra ==")
print(report)
print(merged)
print(table(merged$sample))


###############################AHORA HACEMOS EL BONDOC PERO CON LOS DATOS SIN FILTRAR:

#!/usr/bin/env Rscript
# ============================================================================
# Bondoc (GSE180665): merge de las 5 carpetas raw SIN filtros de ningun tipo
#
# Lee cada raw_feature_bc_matrix entera (whitelist completa, Ensembl rownames),
# anade metadatos y hace merge. Layers counts.* separadas por sample.
# No se elimina nada (ni barcodes vacios, ni genes, ni QC).
# ============================================================================

suppressPackageStartupMessages(library(Seurat))

DATA_DIR     <- "./Datasets/Bondoc/GSE180665_RAW"
OUT_DIR      <- "./Datasets/Bondoc"
DATASET_NAME <- "Bondoc"

tissue_full <- c(background = "Non-Tumor Tissue", tumor = "Tumor Tissue")

sample_dirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = TRUE)
sample_dirs <- sort(sample_dirs[grepl("_raw_feature_bc_matrix$", basename(sample_dirs))])
stopifnot(length(sample_dirs) > 0)

obj_list <- list()
for (d in sample_dirs) {
  fname <- basename(d)
  m <- regmatches(fname, regexec("^(GSM[0-9]+)_(.+)_(tumor|background)_raw_feature_bc_matrix$",
                                 fname, ignore.case = TRUE))[[1]]
  gsm <- m[2]; patient <- m[3]; token <- tolower(m[4])
  sid <- paste0(tolower(patient), "-", token)
  
  tenx_dir <- dirname(list.files(d, pattern = "^matrix\\.mtx(\\.gz)?$",
                                 recursive = TRUE, full.names = TRUE)[1])
  mat <- Read10X(tenx_dir, gene.column = 2)    
  mat <- mat[, Matrix::colSums(mat) > 0, drop = FALSE]
  mat <- mat[Matrix::rowSums(mat) > 0, , drop = FALSE]# Ensembl en rownames
  if (is.list(mat)) mat <- mat[["Gene Expression"]]
  colnames(mat) <- paste0(sid, "_", colnames(mat))   # prefijo para no colisionar entre samples
  
  message(sprintf("%s (%s): %d genes x %d barcodes", gsm, sid, nrow(mat), ncol(mat)))
  
  so <- CreateSeuratObject(counts = mat, project = sid, min.cells = 0, min.features = 0)
  so$gsm <- gsm; so$patient <- toupper(patient)
  so$tissue <- tissue_full[[token]]; so$sample <- sid; so$dataset <- DATASET_NAME
  obj_list[[sid]] <- so
  rm(mat); gc()
}

n0 <- sapply(obj_list, ncol)

obj_list <- lapply(obj_list, function(o)
  subset(o, subset = nFeature_RNA >= 500 & nCount_RNA >= 800))

n1 <- sapply(obj_list, ncol)
cbind(antes = n0, despues = n1, keep_pct = round(100 * n1 / n0, 1))

merged <- if (length(obj_list) == 1) obj_list[[1]] else merge(obj_list[[1]], y = obj_list[-1])
merged$sample.id <- merged$sample
merged$patient.id <- merged$patient
merged$Dataset <- merged$dataset
merged$tissue.type <- merged$tissue 
merged$treatment <- rep("NA",ncol(merged))
#dir.create(OUT_DIR, recursive = Tmerged#dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
obj <- merged
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina
# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100
hist(obj$percent.mt)
a <- subset(obj, subset = percent.mt < 10)
a
obj
obj <- subset(obj, subset = percent.mt < 10)
summary(obj$nFeature_RNA)
         
rownames(bondoc)
colnames(obj)
colnames(bondoc)

library(anndataR)
ad  <- read_h5ad("./Datasets/Bondoc/GSE180665_hb_integrated_normalized_annotated_harmony.h5ad")
ann <- ad$to_Seurat()
GetAssayData(obj, layer = "counts")[1:3, 1:3]

a <- obj
b <- bondoc

# --- normaliza los nombres a barcode+sufijo desnudo (quita prefijo de muestra) ---
strip <- function(x) sub("^.*_([ACGTN]+-\\d+)$", "\\1", x)
cn_a <- strip(colnames(a))
cn_b <- strip(colnames(b))
rownames(obj)
# --- barcodes en común ---
common <- intersect(colnames(obj), colnames(bondoc))
length(common)                       # ¿cuántas células comparten?
length(cn_a); length(cn_b) 

# indexa nCount por barcode normalizado
ca <- setNames(a$nCount_RNA, cn_a)[common]
cb <- setNames(b$nCount_RNA, cn_b)[common]

same <- ca == cb
table(same)                          # TRUE = idéntico nº de counts; FALSE = difiere
sum(!same)                           # cuántas difieren

# míralas
head(data.frame(barcode = common, a = ca, b = cb, diff = ca - cb)[!same, ], 20)
summary((ca - cb)[!same]) 

table(bondoc$sample)
subset.Seurat()
obj <- subset(obj,common)
nuevo_objeto <- subset(obj, cells = common)
table(bondoc$sample)
table(nuevo_objeto$sample)
VlnPlot(nuevo_objeto,features = "nFeature_RNA",group.by = "sample")
nuevo_objeto <- NormalizeData(nuevo_objeto)
nuevo_objeto <- JoinLayers(nuevo_objeto)
nuevo_objeto <- FindVariableFeatures(nuevo_objeto,nfeatures = 2000)
nuevo_objeto <- ScaleData(nuevo_objeto)
nuevo_objeto <- RunPCA(nuevo_objeto,npcs = 30)
nuevo_objeto <- RunUMAP(nuevo_objeto,dims = 1:20)
DimPlot(nuevo_objeto, reduction = "umap",group.by = "sample")
nuevo_objeto[["RNA"]] <- split(nuevo_objeto[["RNA"]], f = nuevo_objeto$sample)
nuevo_objeto <- IntegrateLayers(nuevo_objeto, method = HarmonyIntegration,
                       orig.reduction = "pca",
                       new.reduction = "harmony",
                       verbose = FALSE)
nuevo_objeto <- RunUMAP(nuevo_objeto,dims = 1:20,reduction = "harmony",reduction.name = "umap.harmony")
DimPlot(nuevo_objeto, reduction = "umap.harmony",group.by = "sample")

saveRDS(obj, "./Datasets/Bondoc/Bondoc_counts_publishedids.rds")

rm(a,BondocBondoc_b_raw,merged,obj_list,so)

interse <- intersect(paste0("BondocBondoc_b_raw_", colnames(obj)), colnames(decontx_filt))
int <- gsub("BondocBondoc_b_raw_","",interse)
a <- subset(obj, cells = gsub("BondocBondoc_b_raw_","",interse))
table(decontx_filt$dataset)
summary(decontx_filt$nFeature_RNA)
Idents(decontx_filt) <- "dataset"
x <- subset(decontx_filt, idents = "BondocBondoc_b_raw")
summary(Bondoc_counts_publishedids$nFeature_RNA)
summary(a$nFeature_RNA)


############################RUI DONG METASTASIS
suppressPackageStartupMessages(library(Seurat))

T206 <- Read10X("./Datasets/RuiDong_Meta_AJMC/T206_raw_feature_bc_matrix/")
T245 <- Read10X("./Datasets/RuiDong_Meta_AJMC/T245-raw_feature_bc_matrix/")

T206 <- CreateSeuratObject(counts = T206)
T245 <- CreateSeuratObject(counts = T245)

T206$patient.id <- rep("T206_RD_Met",ncol(T206))
T206$sample.id <- T206$patient.id
T206$tissue.type <- rep("Lung Metastasis",ncol(T206))

T245$patient.id <- rep("T245_RD_Met",ncol(T245))
T245$sample.id <- T245$patient.id
T245$tissue.type <- rep("Lung Metastasis",ncol(T245))

RD_met <- merge(T206,T245)

saveRDS(RD_met,"./Datasets/RuiDong_Meta_AJMC/RD_Met.rds")
###############################Rui Dong front oncology

T206 <- Read10X("./Datasets/RuiDong_FrontOnc/count_matrix-20260818T075509Z-1-001/count_matrix/T154/raw_feature_bc_matrix/")
T245 <- Read10X("./Datasets/RuiDong_FrontOnc/count_matrix-20260818T075509Z-1-001/count_matrix/T227/raw_feature_bc_matrix/")

T206 <- CreateSeuratObject(counts = T206)
T245 <- CreateSeuratObject(counts = T245)

T206$patient.id <- rep("T154_RD_FO",ncol(T206))
T206$sample.id <- T206$patient.id
T206$tissue.type <- rep("SB_HB",ncol(T206))

T245$patient.id <- rep("T227_RD_Met",ncol(T245))
T245$sample.id <- T245$patient.id
T245$tissue.type <- rep("SB_HB",ncol(T245))

RD_met <- merge(T206,T245)

saveRDS(RD_met,"./Datasets/RuiDong_FrontOnc/RD_FO.rds")

library(Seurat)

Bondoc_counts_publishedids <- JoinLayers(Bondoc_counts_publishedids)
Bondoc_counts_publishedids@reductions <- list()

ct <- LayerData(Bondoc_counts_publishedids,assay = "RNA",layer  = c("counts"))
meta <- Bondoc_counts_publishedids@meta.data

obj <- CreateSeuratObject(counts = ct, meta = meta)
obj$patient.id <- obj$patient
saveRDS(obj, "./Datasets/Bondoc/Bondoc_counts_publishedids.rds")
hist(obj$nFeature_RNA)
mean(obj$nFeature_RNA)
sd(obj$nFeature_RNA)
for (x in names(table(obj$sample.id))) {
  Idents(obj) <- "sample.id"
  o <- subset(obj,idents = c(x))
  print(x)
  print(mean(o$nFeature_RNA))
  print(sd(o$nFeature_RNA))
  print(mad(o$nFeature_RNA))}

