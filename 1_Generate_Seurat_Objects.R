# =============================================================
#  Construir un objeto Seurat a partir de matrices 10x (pt9, pt13)
#  + metadata por célula, y guardarlo como .rds
#  (lectura robusta: comprueba dimensiones y orienta la matriz)
# =============================================================

library(Seurat)
library(Matrix)

# ---- Rutas ----
base    <- "/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Peng/tissue-counts/tissue_count_matrices"
samples <- c("pt9", "pt13")

# -------------------------------------------------------------
#  Adjunta la metadata (empareja por barcode; si no, por orden)
# -------------------------------------------------------------
attach_metadata <- function(obj, meta_path) {
  meta  <- read.csv(meta_path, check.names = FALSE, stringsAsFactors = FALSE)
  cells <- colnames(obj)
  
  bc_col <- NULL
  for (col in colnames(meta)) {
    if (mean(as.character(meta[[col]]) %in% cells) > 0.5) { bc_col <- col; break }
  }
  
  if (!is.null(bc_col)) {
    rownames(meta) <- meta[[bc_col]]
    meta[[bc_col]] <- NULL
    common <- intersect(cells, rownames(meta))
    obj <- AddMetaData(obj, meta[common, , drop = FALSE])
  } else if (nrow(meta) == length(cells)) {
    rownames(meta) <- cells
    obj <- AddMetaData(obj, meta)
  } else {
    warning(sprintf("No pude emparejar la metadata en %s — revisala a mano.", meta_path))
  }
  obj
}

# -------------------------------------------------------------
#  Carga una muestra: lee la matriz, comprueba orientacion,
#  crea el objeto Seurat y le pega la metadata
# -------------------------------------------------------------
load_sample <- function(sample_id) {
  dir <- file.path(base, sample_id)
  
  feats <- readLines(file.path(dir, "features.tsv"))
  bcs   <- readLines(file.path(dir, "barcodes.tsv"))
  m     <- readMM(file.path(dir, "matrix.mtx"))
  
  message(sprintf("[%s] features=%d  barcodes=%d  matrix=%d filas x %d cols",
                  sample_id, length(feats), length(bcs), nrow(m), ncol(m)))
  
  # Queremos: filas = genes (features), columnas = celulas (barcodes)
  if (nrow(m) == length(feats) && ncol(m) == length(bcs)) {
    # orientacion correcta, no hacer nada
  } else if (nrow(m) == length(bcs) && ncol(m) == length(feats)) {
    m <- t(m)   # estaba transpuesta (celulas x genes) -> la corregimos
    message(sprintf("[%s] matriz transpuesta -> corregida a %d x %d",
                    sample_id, nrow(m), ncol(m)))
  } else {
    stop(sprintf(paste0("[%s] Las dimensiones de matrix.mtx (%d x %d) no coinciden ",
                        "ni con features (%d) ni con barcodes (%d). Revisa los archivos."),
                 sample_id, nrow(m), ncol(m), length(feats), length(bcs)))
  }
  
  rownames(m) <- make.unique(feats)   # nombres unicos por si hay genes repetidos
  colnames(m) <- bcs
  m <- as(m, "CsparseMatrix")
  
  obj <- CreateSeuratObject(counts = m, project = sample_id)
  obj <- attach_metadata(obj, file.path(dir, "metadata.csv"))
  obj$patient <- sample_id
  
  message(sprintf("[%s] objeto Seurat: %d genes x %d celulas",
                  sample_id, nrow(obj), ncol(obj)))
  obj
}

# ---- Cargar ambas muestras ----
obj_list <- lapply(samples, load_sample)
names(obj_list) <- samples

# ---- Fusionar en un solo objeto ----
combined <- merge(
  x            = obj_list[[1]],
  y            = obj_list[-1],
  add.cell.ids = samples,
  project      = "Peng_HB"
)
# En Seurat v5, para unir las capas de counts en una sola:
# combined <- JoinLayers(combined)
combined <- JoinLayers(combined)
combined$patient.id <- combined$patient 
combined$tissue.type <- rep("Tumor Tissue",ncol(combined))
combined$patient <- NULL
obj <- combined
# ---- Porcentajes por conjunto de features ----
obj[["percent.mt"]]   <- PercentageFeatureSet(obj, pattern = "^MT-")    # mitocondrial
obj[["percent.ribo"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]") # ribosomal (RPS + RPL)
obj[["percent.hb"]]   <- PercentageFeatureSet(obj, pattern = "^HB[AB]") # hemoglobina

# "mito ratio" como fraccion (0-1) ademas del porcentaje
obj[["mitoRatio"]] <- obj[["percent.mt"]] / 100


# ---- Guardar ----
out <- file.path("/mnt/Elements/Hepatoblastoma/AtlasHB/Datasets/Peng/Peng_pt9_pt13_seurat.rds")
saveRDS(obj, file = out)
cat("Guardado en:", out, "\n")
print(combined)
