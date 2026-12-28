#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 10_assemble.R
# Reune los embeddings de todos los metodos + el baseline sin integrar en un
# unico objeto Seurat, y los exporta alineados para las metricas en Python.
#
# Los embeddings viven cada uno en su subcarpeta dentro de BENCH_DIR; se
# localizan por patron de nombre, sin asumir la estructura de directorios.
# Los metodos que falten se omiten con un aviso: el script se puede relanzar
# segun vayan terminando.
#
# La parte critica es la ALINEACION: todos los embeddings tienen que quedar en
# el mismo orden de barcodes que el objeto base. Un desorden silencioso aqui
# produce metricas que parecen razonables y son basura.
#
# Salidas:
#   <BENCH_DIR>/atlas_bench.rds            objeto con todas las reducciones
#   <BENCH_DIR>/export/emb_<metodo>.csv    embeddings alineados
#   <BENCH_DIR>/export/meta_bench.csv      metadatos definitivos
#   <BENCH_DIR>/export/methods_summary.csv catalogo de metodos evaluados
#   <BENCH_DIR>/umap_all_methods_*.png     figura comparativa
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})

set.seed(1234)
options(future.globals.maxSize = 200 * 1024^3)

# --- configuracion ----------------------------------------------------------
BENCH_DIR <- "results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH"
exp_dir   <- file.path(BENCH_DIR, "export")
dir.create(exp_dir, showWarnings = FALSE, recursive = TRUE)

DO_UMAP <- TRUE     # recalcula UMAP de cada metodo con parametros identicos
N_DIMS  <- 30       # tope de dims para UMAP; los metodos con menos usan las suyas

stopifnot(dir.exists(BENCH_DIR))

# --- 1. objeto base ---------------------------------------------------------
obj <- readRDS(file.path(BENCH_DIR, "base_ln.rds"))
cell_order <- colnames(obj)
message("Objeto base: ", length(cell_order), " celulas")

# --- 2. catalogo de metodos -------------------------------------------------
# name        nombre de la reduccion y de la fila en la tabla scIB
# pattern     regex del fichero de embedding (busqueda recursiva)
# key         prefijo de columnas en Seurat
# supervised  usa Annotation_L1 durante el entrenamiento
# input       que recibe el metodo (para la tabla de metodos del paper)
methods <- list(
  list(name = "unintegrated", pattern = "^emb_unintegrated\\.(rds|csv)$", key = "PCunint_", supervised = FALSE, input = "SCT / PCA"),
  list(name = "harmony",      pattern = "^emb_harmony\\.(rds|csv)$",      key = "harmony_",  supervised = FALSE, input = "SCT / PCA"),
  list(name = "rpca",         pattern = "^emb_rpca\\.(rds|csv)$",         key = "rpca_",     supervised = FALSE, input = "SCT"),
  list(name = "scvi",         pattern = "^emb_scvi\\.(rds|csv)$",         key = "scvi_",     supervised = FALSE, input = "counts (NB)"),
  list(name = "scanvi",       pattern = "^emb_scanvi\\.(rds|csv)$",       key = "scanvi_",   supervised = TRUE,  input = "counts (NB)"),
  list(name = "scpoli",       pattern = "^emb_scpoli\\.(rds|csv)$",       key = "scpoli_",   supervised = TRUE,  input = "counts (NB)"),
  list(name = "scgen",        pattern = "^emb_scgen\\.(rds|csv)$",        key = "scgen_",    supervised = TRUE,  input = "lognorm -> PCA"),
  list(name = "scanorama",    pattern = "^emb_scanorama\\.(rds|csv)$",    key = "scanorama_",supervised = FALSE, input = "lognorm"),
  list(name = "scalex",       pattern = "^emb_scalex\\.(rds|csv)$",       key = "scalex_",   supervised = FALSE, input = "nativo SCALEX"),
  list(name = "liger",        pattern = "^emb_liger\\.(rds|csv)$",        key = "liger_",    supervised = FALSE, input = "counts / iNMF")
)

find_emb <- function(pattern) {
  hits <- list.files(BENCH_DIR, pattern = pattern, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("umap|latent", basename(hits), ignore.case = TRUE)]
  if (length(hits) == 0) return(NA_character_)
  if (length(hits) > 1)
    stop("Varios ficheros coinciden con '", pattern, "':\n",
         paste(" -", hits, collapse = "\n"),
         "\nRenombra o mueve los sobrantes; no elijo yo por ti.")
  hits
}

read_emb <- function(path) {
  m <- if (grepl("\\.rds$", path)) readRDS(path)
  else as.matrix(read.csv(path, row.names = 1, check.names = FALSE))
  m <- as.matrix(m)
  storage.mode(m) <- "double"
  m
}

# --- 3. cargar, verificar, alinear ------------------------------------------
summary_tab <- data.frame()

for (m in methods) {
  path <- find_emb(m$pattern)
  if (is.na(path)) {
    message("  -- ", m$name, ": no encontrado, se omite")
    next
  }
  message("\n", m$name, "  <- ", path)
  
  emb <- read_emb(path)
  
  if (is.null(rownames(emb)))
    stop(m$name, ": el embedding no tiene rownames, imposible alinear")
  
  n_common <- length(intersect(rownames(emb), cell_order))
  miss     <- setdiff(cell_order, rownames(emb))
  extra    <- setdiff(rownames(emb), cell_order)
  
  message(sprintf("  %d x %d | comunes %d | faltan %d | sobran %d",
                  nrow(emb), ncol(emb), n_common, length(miss), length(extra)))
  
  if (length(miss) > 0)
    stop(m$name, ": faltan ", length(miss), " barcodes (p.ej. ",
         paste(head(miss, 3), collapse = ", "), ")")
  
  emb <- emb[cell_order, , drop = FALSE]
  stopifnot(identical(rownames(emb), cell_order))
  stopifnot(!any(is.na(emb)), all(is.finite(emb)))
  
  colnames(emb) <- paste0(m$key, seq_len(ncol(emb)))
  obj[[m$name]] <- CreateDimReducObject(embeddings = emb, key = m$key, assay = "RNA")
  
  write.csv(emb, file.path(exp_dir, paste0("emb_", m$name, ".csv")),
            row.names = TRUE, quote = FALSE)
  
  summary_tab <- rbind(summary_tab, data.frame(
    method = m$name, n_cells = nrow(emb), n_dims = ncol(emb),
    supervised = m$supervised, input = m$input, source = path
  ))
}

message("\n=== Metodos ensamblados ===")
print(summary_tab[, c("method", "n_cells", "n_dims", "supervised", "input")])
write.csv(summary_tab, file.path(exp_dir, "methods_summary.csv"), row.names = FALSE)

stopifnot(nrow(summary_tab) >= 2)
if (!"unintegrated" %in% summary_tab$method)
  warning("Falta el baseline sin integrar: PCR comparison no se podra calcular")

dims_tab <- table(summary_tab$n_dims)
if (length(dims_tab) > 1) {
  message("\nAVISO: no todos los metodos tienen la misma dimensionalidad:")
  print(summary_tab[, c("method", "n_dims")])
  message("ASW y cLISI dependen de la dimension del espacio. Documentar los ",
          "metodos cuya dimension latente no es configurable (p.ej. SCALEX, 10).")
}

# --- 4. metadatos definitivos -----------------------------------------------
obj$sample_raw <- obj$sample
obj$sample     <- sub("_L1$", "", as.character(obj$sample))
message("\nMuestras: ", length(unique(obj$sample)))
print(table(obj$sample))

obj$Annotation_L1   <- factor(as.character(obj$Annotation_L1))
obj$Annotation_conf <- factor(as.character(obj$Annotation_conf),
                              levels = c("alta", "media", "baja"))

stopifnot(!any(is.na(obj$Annotation_L1)))

message("\nEtiquetas L1:")
print(table(obj$Annotation_L1))
print(table(obj$Annotation_L1, obj$Annotation_conf))

n_batches <- tapply(obj$sample, obj$Annotation_L1, function(x) length(unique(x)))
message("\nNumero de muestras en que aparece cada etiqueta ",
        "(las de abajo dominan isolated label):")
print(sort(n_batches))

meta_cols <- intersect(
  c("sample", "sample_raw", "dataset",
    "Annotation_L1", "Annotation_L2", "Annotation_conf"),
  colnames(obj@meta.data)
)
write.csv(obj@meta.data[, meta_cols], file.path(exp_dir, "meta_bench.csv"),
          row.names = TRUE, quote = TRUE)

saveRDS(obj, file.path(BENCH_DIR, "atlas_bench.rds"))
message("\nGuardado atlas_bench.rds")

# --- 5. UMAPs con parametros identicos --------------------------------------
if (DO_UMAP) {
  for (i in seq_len(nrow(summary_tab))) {
    nm <- summary_tab$method[i]
    nd <- min(N_DIMS, summary_tab$n_dims[i])
    obj <- RunUMAP(obj, reduction = nm, dims = 1:nd,
                   reduction.name = paste0("umap.", nm), verbose = FALSE)
    message("UMAP: ", nm, " (", nd, " dims)")
  }
  saveRDS(obj, file.path(BENCH_DIR, "atlas_bench.rds"))
  
  ncol_grid <- ceiling(sqrt(nrow(summary_tab)))
  for (grp in c("sample", "Annotation_L1")) {
    pl <- lapply(summary_tab$method, function(nm) {
      DimPlot(obj, reduction = paste0("umap.", nm), group.by = grp,
              raster = TRUE, pt.size = 0.1) +
        ggtitle(nm) +
        theme(legend.position = "none", plot.title = element_text(size = 10))
    })
    leg <- DimPlot(obj, reduction = paste0("umap.", summary_tab$method[1]),
                   group.by = grp, raster = TRUE) +
      theme(legend.text = element_text(size = 6))
    p <- wrap_plots(pl, ncol = ncol_grid) / leg + plot_layout(heights = c(3, 1))
    
    png(file.path(BENCH_DIR, paste0("umap_all_methods_", grp, ".png")),
        width = 2800, height = 2200, res = 150)
    print(p)
    dev.off()
    message("Figura: umap_all_methods_", grp, ".png")
  }
}

message("\nListo.")
sessionInfo()
