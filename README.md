# Comparative Proteomics of Matched Liver Tissue and Urinary Extracellular Vesicle Preparations During Experimental NAFLD Progression

R-based analysis of matched liver tissue and urinary extracellular vesicle (EV) preparations during experimental non-alcoholic fatty liver disease (NAFLD) progression.

## Study Overview

The study includes four experimental groups: normal diet (ND) and high-fat diet at 6 weeks (HFDE), 12 weeks (HFDM), and 18 weeks (HFDL), with three rats per group. Urinary EV preparations refer to the final Pass-3 microfluidic-enriched fractions.

## Analysis

- Proteomic data processing and quality assessment
- Principal component analysis (PCA) and sample correlations
- Differential protein abundance analysis
- Ingenuity Pathway Analysis (IPA) visualization
- Cross-compartment proteomic comparisons
- Candidate protein analysis and statistical visualization

## Repository Contents

- `scripts/proteomics_analysis.R` — comparative proteomics analysis workflow
- `.gitignore` — excludes local experimental inputs and generated outputs from version control

## Usage

Run in RStudio from the repository root. Install `ggplot2` for the primary analyses; `randomForest` is optional for candidate protein feature ranking.

```r
install.packages("ggplot2")
# Optional:
install.packages("randomForest")
```

Create a local `data/` folder containing the two required, median-normalized log2 protein abundance matrices:

- `Fig3_13_Liver_Log2_MedianNormalized.csv`
- `Fig3_13_EVs_Log2_MedianNormalized.csv`

The script also accepts additional input tables for individual analyses when available: `Figure2_CtoF_Individual_Data.csv`, `ipa_2026_six_panel.csv`, `candidate_accessions.csv`, and `nas_animal_matched.csv`. These inputs are not included in this repository.

```r
source("scripts/proteomics_analysis.R")
```

Outputs are saved in timestamped folders under `results/`.

## Data Availability

Mass spectrometry proteomics data are associated with the ProteomeXchange/PRIDE dataset **PXD088048**.

https://doi.org/10.6019/PXD088048
