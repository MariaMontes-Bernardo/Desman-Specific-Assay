# Non-invasive detection of Iberian desman (Galemys pyrenaicus) using environmental DNA.

## Project Overview
This project contains the complete workflow for developing and validating a ddPCR/qPCR assay to detect the Pyrenean Desman (*Galemys pyrenaicus*) from environmental DNA samples.

## Repository Structure
The project is organized into the following directories:

* **data/**: Raw data files in `.xlsx` format (Standard curves, matrix comparisons, and field samples).
* **scripts/**: R scripts for data processing and statistical analysis.
* **figures/**: High-resolution plots (TIFF/PNG) for publication.
* **output/**: Statistical summaries and ANOVA/Tukey test results in `.txt` or `.csv`.
* **reports/**: Rendered HTML documents with the full analysis workflow.

## Analysis Workflow
1. **01_Standard_Curve.R**: Efficiency, R², and Limit of Detection (LOD) analysis.
2. **02_Matrix_Comparison.R**: Evaluation of PCR inhibition across different water and tissue matrices.
3. **03_eDNA_Field_Analysis.Rmd**: Analysis of field samples using GLMM (Generalized Linear Mixed Models) to account for site-specific effects.

## Requirements
To reproduce these analyses, you will need R and the following packages:
`tidyverse`, `glmmTMB`, `emmeans`, `readxl`, and `here`.