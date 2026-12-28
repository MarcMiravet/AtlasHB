#!/usr/bin/env Rscript
# =============================================================================
# decontx_reconstruct.R
# Inputs : counts.rds  (QC + scDblFinder filtered counts; matrix or layer list)
#          metadata.rds (must contain a 'sample.id' column)
# Action : DecontX in default mode with batch = sample.id -> each capture is
#          decontaminated independently -> reconstruct the corrected counts.
# Output : decontx_counts.rds  (corrected counts, aligned to original cells)
#          decontx_metadata.rds (metadata + contamination + DecontX clusters)
# =============================================================================
#for (xyx in c(1)) {
suppressPackageStartupMessages({
  library(celda)
  library(SingleCellExperiment)
  library(Matrix)
  library(ggplot2)
  library(dplyr)                 # last
})

# ----------------------------- Config ---------------------------------------
COUNTS_RDS   <- "./Datasets/Song/parts_build/counts.rds"
META_RDS     <- "./Datasets/Song/parts_build/metadata.rds"
BATCH_COL    <- "sample.id"
OUT_DIR      <- "./Datasets/Song/parts_build/decontx_out"
ROUND_COUNTS <- TRUE            # keep fractional; set TRUE (or round() later) for scVI
MIN_CELLS_PER_BATCH <- 10        # DecontX needs a few cells per capture to be stable
SEED         <- 12345

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --------------------------- Load inputs ------------------------------------
message(">>> Loading inputs")
counts_obj <- readRDS(COUNTS_RDS)
counts <- if (is.list(counts_obj)) do.call(cbind, counts_obj) else counts_obj
rm(counts_obj)
meta   <- readRDS(META_RDS)
#meta$sample.id <- meta$sample
# align counts columns sample# align counts columns to metadata rows
#colnames(counts_obj)
common <- intersect(colnames(counts), rownames(meta))
if (length(common) == 0)
  stop("No overlapping barcodes between counts and metadata — check names.")
counts <- counts[, common, drop = FALSE]
meta   <- meta[common, , drop = FALSE]

if (!BATCH_COL %in% colnames(meta))
  stop("Column '", BATCH_COL, "' not in metadata. Available: ",
       paste(colnames(meta), collapse = ", "))

batch_vec <- as.character(meta[[BATCH_COL]])
if (anyNA(batch_vec)) stop("NA values in '", BATCH_COL, "'")
if (any(counts@x < 0) || any(counts@x %% 1 != 0))
  stop("counts.rds should contain raw non-negative integer counts.")

message(sprintf(">>> %d cells | %d genes | %d captures (%s)",
                ncol(counts), nrow(counts), length(unique(batch_vec)), BATCH_COL))
small <- names(which(table(batch_vec) < MIN_CELLS_PER_BATCH))
if (length(small)) message("    small captures: ", paste(small, collapse = ", "))

# ----------------------------- DecontX --------------------------------------
message(">>> Running DecontX (batch = ", BATCH_COL, ", default mode)")
#rm(counts_obj)
sce <- SingleCellExperiment(assays = list(counts = counts))
sce <- decontX(sce, batch = batch_vec, seed = SEED)   # per-capture, no background
#rm(counts_obj)
table(batch_vec)
decont_counts <- decontXcounts(sce)

if (ROUND_COUNTS) decont_counts <- round(decont_counts)

# align to original order and sanity-check
decont_counts <- decont_counts[, colnames(counts), drop = FALSE]
stopifnot(identical(colnames(decont_counts), colnames(counts)),
          identical(rownames(decont_counts), rownames(counts)))

meta$decontX_contamination <- sce$decontX_contamination
meta$decontX_clusters      <- as.character(sce$decontX_clusters)
rm(sce,counts)
# ------------------- Staged save BEFORE plotting ----------------------------
message(">>> Saving")
saveRDS(decont_counts, file.path(OUT_DIR, "decontex_counts.rds"))
saveRDS(meta,          file.path(OUT_DIR, "decontx_metadata.rds"))
#rm(sce,counts)
# --------------------------- Summary + plot ---------------------------------
by_batch <- meta %>%
  dplyr::group_by(.data[[BATCH_COL]]) %>%
  dplyr::summarise(
    n_cells       = dplyr::n(),
    median_contam = median(decontX_contamination),
    frac_gt_0.2   = mean(decontX_contamination > 0.2),
    frac_gt_0.5   = mean(decontX_contamination > 0.5),
    .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(median_contam))
print(as.data.frame(by_batch))
write.csv(by_batch, file.path(OUT_DIR, "contamination_by_sample.csv"), row.names = FALSE)
message(sprintf(">>> Overall median contamination = %.3f",
                median(meta$decontX_contamination)))

p <- ggplot(meta, aes(decontX_contamination)) +
  geom_histogram(bins = 60, fill = "#3b6ea5", colour = "white") +
  geom_vline(xintercept = c(0.2, 0.5), linetype = "dashed", colour = "grey40") +
  labs(x = "DecontX contamination", y = "Cells",
       title = "Ambient contamination per cell") + theme_bw()
ggsave(file.path(OUT_DIR, "contamination_hist.png"), p, width = 7, height = 4.5, dpi = 150)

message(">>> Done -> ", normalizePath(OUT_DIR))
message("    decontx_counts.rds   -> corrected counts (fractional; round() for scVI)")
message("    decontx_metadata.rds -> metadata + contamination + clusters")
#}

