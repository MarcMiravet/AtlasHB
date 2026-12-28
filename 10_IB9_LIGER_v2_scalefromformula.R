#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# 09_liger.R  -- integracion con LIGER (iNMF)
#
# LANZAR ASI (los hilos se fijan en el shell: OpenBLAS lee la variable al
# cargarse, o sea antes de que R ejecute nada del script):
#
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 Rscript 09_liger.R 2>&1 | tee liger.log
#
# ---------------------------------------------------------------------------
# NOTAS METODOLOGICAS
#
# 1. Seleccion de genes NATIVA de LIGER (selectGenes), no los HVGs de SCT que
#    comparten los otros cinco metodos. Su normalizacion (library size sin log)
#    y su escalado (sin centrar, por RMS) definen otro modelo de varianza.
#    Desviacion consciente del principio de "mismo espacio de features".
#
# 2. El universo genico se restringe ANTES de selectGenes a los genes con
#    expresion > 0 en las 11 muestras. selectGenes evalua la varianza dataset a
#    dataset y luego une las listas, asi que un gen elegido por una muestra se
#    aplica a todas, incluidas aquellas donde esta a cero -> RMS cero.
#
# 3. scaleNotCenter se calcula A MANO, con la formula documentada:
#
#        S_ij = N_ij / sqrt( sum_p( N_ip^2 ) / (n-1) )
#
#    https://welch-lab.github.io/liger/reference/scaleNotCenter.html
#
#    Es EQUIVALENTE al metodo del paquete: la documentacion especifica que el
#    escalado se aplica por dataset de forma independiente, asi que calcularlo
#    muestra a muestra da el mismo resultado. Se hace a mano porque la
#    implementacion del paquete se bloquea en esta maquina a partir del 5o
#    dataset (conflicto entre OpenBLAS-pthread y el OpenMP de RcppPlanc).
#    El script VERIFICA la equivalencia contra el metodo oficial sobre el
#    dataset mas pequeno antes de aplicar el atajo al resto.
#
# Salidas en <out_dir>/liger/:
#   emb_liger.rds / emb_liger.csv   celulas x k, alineado con el resto
#   liger_object.rds, liger_selected_genes.txt, umap_liger.png
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(rliger)
  library(ggplot2)
})

set.seed(1234)

# --- configuracion ----------------------------------------------------------
out_dir <- "results/With_bondoc/decontx_out/Annotation_L1_for_Int_BenchM/Manual_Annot/INTEGRATION_BENCH"
lig_dir <- file.path(out_dir, "liger_v2")
dir.create(lig_dir, showWarnings = FALSE, recursive = TRUE)

K          <- 30      # mismas dims que Harmony / RPCA / scVI / scANVI / scPoli
LAMBDA     <- 5       # default de LIGER
N_CORES    <- 1       # runIntegration: 1 hilo para esquivar el conflicto OpenMP
VAR_THRESH <- 0.55    # umbral de selectGenes
VERIFY     <- TRUE    # comparar escalado manual vs oficial en la muestra menor

message("BLAS: ", sessionInfo()$BLAS)
message("OMP_NUM_THREADS=", Sys.getenv("OMP_NUM_THREADS"),
        "  OPENBLAS_NUM_THREADS=", Sys.getenv("OPENBLAS_NUM_THREADS"))
if (Sys.getenv("OPENBLAS_NUM_THREADS") == "")
  warning("OPENBLAS_NUM_THREADS no esta fijado; relanza con las variables del encabezado")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  message("BLAS limitado a 1 hilo via RhpcBLASctl")
}

stopifnot(packageVersion("rliger") >= "2.0.0")
if (!requireNamespace("RcppPlanc", quietly = TRUE))
  stop("Falta RcppPlanc: install.packages('RcppPlanc', repos='https://welch-lab.r-universe.dev')")

tic <- function() assign(".t0", Sys.time(), envir = .GlobalEnv)
toc <- function(lab) message(sprintf("  [%s] %.1f s", lab,
                                     as.numeric(difftime(Sys.time(), get(".t0", envir = .GlobalEnv),
                                                         units = "secs"))))

# --- funcion de escalado ----------------------------------------------------
# S_ij = N_ij / sqrt( sum_p(N_ip^2) / (n-1) )
# Se usa Diagonal() en vez de `nd / rms` para que el resultado siga siendo
# sparse: la division directa densifica la matriz.
scale_not_center_manual <- function(nd) {
  n <- ncol(nd)
  stopifnot(n > 1)
  rms <- sqrt(Matrix::rowSums(nd^2) / (n - 1))
  if (any(rms == 0)) stop("Genes con RMS cero: ", sum(rms == 0))
  out <- Matrix::Diagonal(x = 1 / rms) %*% nd
  dimnames(out) <- dimnames(nd)
  methods::as(out, "CsparseMatrix")
}

# --- 1. counts crudos por muestra -------------------------------------------
message("\n== Cargando objeto base ==")
obj <- readRDS(file.path(out_dir, "base_sct.rds"))

DefaultAssay(obj) <- "RNA"
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
cts <- LayerData(obj, assay = "RNA", layer = "counts")

cell_order <- colnames(obj)
samples    <- as.character(obj$sample)
mat_list   <- split(seq_len(ncol(cts)), samples)
mat_list   <- lapply(mat_list, function(idx) cts[, idx, drop = FALSE])

message("Muestras: ", length(mat_list), " | celulas: ", length(cell_order),
        " | genes: ", nrow(cts))
print(sapply(mat_list, ncol))

# --- 2. objeto liger + normalizacion ----------------------------------------
message("\n== createLiger + normalize ==")
tic()
lig <- createLiger(rawData = mat_list, addPrefix = FALSE, removeMissing = FALSE)
lig <- rliger::normalize(lig)
toc("normalize")

n_genes_ini <- nrow(normData(datasets(lig)[[1]]))
rm(cts); gc(verbose = FALSE)

# --- 3. universo genico valido ----------------------------------------------
message("\n== Restringiendo el universo genico ==")
tic()
zero_per_ds <- sapply(datasets(lig), function(d) sum(Matrix::rowSums(normData(d)) == 0))
message("Genes a cero por muestra:"); print(zero_per_ds)

nonzero_all <- Reduce(intersect, lapply(datasets(lig), function(d) {
  nd <- normData(d); rownames(nd)[Matrix::rowSums(nd) > 0]
}))
message("Universo genico valido: ", length(nonzero_all), " de ", n_genes_ini,
        " (descartados ", n_genes_ini - length(nonzero_all), ")")
stopifnot(length(nonzero_all) > 3000)

lig <- subsetLiger(lig, featureIdx = nonzero_all, useSlot = "normData")
toc("subset universo")

# --- 4. seleccion de genes nativa -------------------------------------------
message("\n== selectGenes ==")
tic()
lig <- selectGenes(lig, thresh = VAR_THRESH)
toc("selectGenes")

vf <- varFeatures(lig)
message("Genes seleccionados por LIGER: ", length(vf))
if (length(vf) < 500)  warning("Muy pocos genes; baja VAR_THRESH")
if (length(vf) > 8000) warning("Muchos genes; considera subir VAR_THRESH")
writeLines(vf, file.path(lig_dir, "liger_selected_genes.txt"))

# --- 5. verificar la equivalencia del escalado manual -----------------------
if (VERIFY) {
  message("\n== Verificando escalado manual vs rliger::scaleNotCenter ==")
  smallest <- names(which.min(sapply(datasets(lig), function(d) ncol(normData(d)))))
  message("Dataset de prueba: ", smallest)
  
  nd_s <- normData(datasets(lig)[[smallest]])[vf, , drop = FALSE]
  ofi  <- rliger::scaleNotCenter(nd_s, features = rownames(nd_s))            # metodo S3 para dgCMatrix
  mine <- scale_not_center_manual(nd_s)
  
  if (!identical(dim(ofi), dim(mine))) ofi <- Matrix::t(ofi)
  ofi  <- ofi[rownames(mine), colnames(mine)]
  dmax <- max(abs(as.matrix(ofi) - as.matrix(mine)))
  message("Diferencia maxima absoluta: ", format(dmax, digits = 4))
  
  if (dmax > 1e-6)
    stop("El escalado manual NO coincide con el oficial (dmax = ", dmax,
         "). No sigas: revisa la formula antes de usar el atajo.")
  message("Equivalencia confirmada.")
  rm(nd_s, ofi, mine); gc(verbose = FALSE)
}

# --- 6. escalado por dataset ------------------------------------------------
message("\n== scaleNotCenter (calculo manual, por dataset) ==")
tic()
for (nm in names(datasets(lig))) {
  t0 <- Sys.time()
  nd <- normData(datasets(lig)[[nm]])[vf, , drop = FALSE]
  sc <- scale_not_center_manual(nd)
  stopifnot(all(is.finite(sc@x)))
  scaleData(lig, dataset = nm) <- sc
  message(sprintf("  %-22s %5d x %5d  %.1fs", nm, nrow(sc), ncol(sc),
                  as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
toc("scaleNotCenter total")

print(sapply(datasets(lig), function(d) dim(scaleData(d))))
n_bad <- sapply(datasets(lig), function(d) sum(!is.finite(scaleData(d))))
print(n_bad)
stopifnot(all(n_bad == 0))

saveRDS(lig, file.path(lig_dir, "liger_scaled.rds"))   # checkpoint pre-iNMF

# --- 7. factorizacion + alineamiento ----------------------------------------
message("\n== runIntegration (iNMF) ==")
tic()
lig <- runIntegration(lig, k = K, lambda = LAMBDA, method = "iNMF",
                      nCores = N_CORES, verbose = TRUE)
toc("runIntegration")

message("\n== quantileNorm ==")
tic()
lig <- quantileNorm(lig)
toc("quantileNorm")

saveRDS(lig, file.path(lig_dir, "liger_object.rds"))

# --- 8. extraer embedding y alinear -----------------------------------------
H <- getMatrix(lig, "H.norm")
if (is.list(H)) H <- do.call(rbind, H)
H <- as.matrix(H)

if (nrow(H) != length(cell_order) && ncol(H) == length(cell_order)) H <- t(H)
message("dim(H.norm): ", nrow(H), " x ", ncol(H))
stopifnot(nrow(H) == length(cell_order), ncol(H) == K)

miss <- setdiff(cell_order, rownames(H))
if (length(miss)) stop("Barcodes no encontrados en H.norm: ", length(miss),
                       " (p.ej. ", paste(head(miss, 3), collapse = ", "), ")")

H <- H[cell_order, , drop = FALSE]
colnames(H) <- paste0("LIGER_", seq_len(ncol(H)))
stopifnot(identical(rownames(H), cell_order), all(is.finite(H)))

saveRDS(H, file.path(lig_dir, "emb_liger.rds"))
write.csv(H, file.path(lig_dir, "emb_liger.csv"), row.names = TRUE, quote = FALSE)
message("Guardado emb_liger.rds y emb_liger.csv  ", nrow(H), " x ", ncol(H))

# --- 9. diagnostico ----------------------------------------------------------
obj[["liger"]] <- CreateDimReducObject(embeddings = H, key = "LIGER_", assay = "RNA")
obj <- RunUMAP(obj, reduction = "liger", dims = 1:K,
               reduction.name = "umap.liger", verbose = FALSE)

png(file.path(lig_dir, "umap_liger.png"), width = 2200, height = 1000, res = 150)
print(
  DimPlot(obj, reduction = "umap.liger", group.by = c("sample", "Annotation_L1"),
          raster = TRUE) & theme(legend.text = element_text(size = 7))
)
dev.off()

saveRDS(Embeddings(obj, "umap.liger"), file.path(lig_dir, "umap_liger.rds"))
message("\nListo.")
sessionInfo()