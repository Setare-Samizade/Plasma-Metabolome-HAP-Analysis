# Plasma Metabolome Analysis

R analysis of LC-MS plasma metabolomics data from brain-injured patients under mechanical ventilation, comparing patients with and without Hospital-Acquired Pneumonia (HAP).

## Workflow

1. Description of the clinical data
2. Comparison of raw, scaled and log transformed abundances (histograms, QQ-plots, Shapiro-Wilk, PCA)
3. PCA exploration and batch effect check between two cohorts (IBIS and PREV-HAP)
4. Differential analysis with limma, adjusted for clinical covariates
5. Boxplots, z-score comparison of cohorts and heatmaps (all samples, D0, D4)
6. PCA of patient clusters and proportion of HAP and ARDS per cluster

## Data

The patient data are not included in this repository.

## Requirements

R with ggplot2, car, mixOmics, limma, reshape2, ComplexHeatmap and colorRamp2.
