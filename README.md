# Single-cell-RNA

This repository provides a streamlined pipeline for:

1. scRNA-seq Preprocessing

  - Quality control, normalization, and feature selection with Seurat

2. scATAC-seq & Multiome Analysis

  - Chromatin accessibility analysis and peak calling with ArchR

3. Spatial Transcriptomics

  - Integration and visualization of spatial gene expression

All code is modular so you can adapt each step to your specific dataset and study design.

## Data Availability
The raw sequencing and spatial datasets are not included here (data use restrictions). Please acquire access through your institution or public repositories (e.g. GEO, Single Cell Portal), then place processed count matrices in a data/ folder before running the scripts.
