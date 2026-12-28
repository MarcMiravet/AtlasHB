# AtlasHB

An integrated single-cell and single-nucleus RNA-seq reference atlas of
hepatoblastoma (HB), built to characterize tumor and non-tumor cell
populations and to map them in tissue using spatial transcriptomics.

## Overview

- 10 datasets, 113 samples, 72 donors
- 543,129 cells and 20,965 genes after quality control and filtering

## Workflow

1. **Preprocessing:** quality control, ambient RNA correction (DecontX)
   and doublet removal (scDblFinder)
2. **Integration:** benchmark of Harmony, Seurat RPCA, LIGER, Scanorama,
   SCALEX, scVI, scANVI, scGen and scPoli using scIB metrics
3. **Annotation:** semi-supervised annotation with scVI and scANVI
4. **Validation:** assessment of atlas construction with an independent
   dataset
5. **Spatial application:** cell type mapping on Visium HD sections
   (StarDist segmentation and RCTD)

## Tools

R (Seurat v5) and Python (scanpy, scvi-tools).

## Status

Work in progress. Developed as a Master's thesis in Bioinformatics and
Biostatistics (UOC), in collaboration with IDIBAPS.

## Author

Marc Miravet Martí
