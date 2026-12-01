# Comparative Proteomics of Matched Liver Tissue and Urinary Extracellular Vesicle Preparations During Experimental NAFLD Progression

R-based computational analysis of matched liver tissue and urinary extracellular vesicle (EV) preparations during experimental non-alcoholic fatty liver disease (NAFLD) progression.

## Study Overview

The study includes four experimental groups: normal diet (ND) and high-fat diet at 6 weeks (HFDE), 12 weeks (HFDM), and 18 weeks (HFDL), with three rats per group. Urinary EV preparations correspond to the final Pass-3 microfluidic-enriched fractions.

## Analysis

The R workflow covers:

- Proteomic data processing and quality assessment
- Principal component analysis (PCA)
- Differential protein abundance analysis
- Ingenuity Pathway Analysis (IPA) visualization
- Cross-compartment proteomic comparisons
- Candidate protein analysis and statistical visualization

## Repository Contents

- `scripts/proteomics_analysis.R` — R workflow for comparative proteomic analysis

## Usage

The script is designed for execution in RStudio with the corresponding experimental input tables.

Install the required packages:

`install.packages(c("ggplot2", "randomForest"))`

From the repository root, with the study input files placed in the local `data/` directory:

`source("scripts/proteomics_analysis.R")`

## Data Availability

Mass spectrometry proteomics data are associated with the ProteomeXchange/PRIDE dataset **PXD088048**.

https://doi.org/10.6019/PXD088048
