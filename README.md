# Mass effects and downstream species sorting drive contrasting diversity– and dominance–ecosystem functioning relationships in river phytoplankton

[![License: MIT](https://img.shields.io/badge/Code_License-MIT-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/Data_License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Data and reproducible R code supporting the manuscript:

> **Nguyễn Vũ Đức Thịnh**, Evangelia Smeti, Zoltán Botta-Dukát, Robert Ptacnik, Flórián Tóth\*, & Andras Abonyi\* (2026). *Mass effects and downstream species sorting drive contrasting diversity– and dominance–ecosystem functioning relationships in river phytoplankton*. Basic and Applied Ecology. DOI:  
> (\*shared last authors)

**Corresponding author:** Nguyễn Vũ Đức Thịnh (thinh.nguyenvuduc@ecolres.hu)  
**Repository:** https://github.com/thinhnvd/Loire_BEF

---

## Overview

This repository contains the complete analytical workflow used to examine how longitudinal environmental gradients and dispersal shape phytoplankton taxonomic richness ($S$), Berger–Parker community dominance ($d$), and nutrient-based resource use efficiency ($\text{RUE}_{\text{TP}}$ and $\text{RUE}_{\text{TN}}$) along the River Loire (France).

The monitoring dataset spans **19 sampling stations** across a **740-km river continuum** from Malvalette (145 km from source) to Montjean (885 km from source), sampled monthly during the **March–October growing season across three hydrological years (2009–2011)** ($N = 454$ biological/RUE samples; $N = 447$ complete physicochemical rows for PCA).

The master R script reproduces all statistical models, diagnostic and sensitivity analyses, main-text results (**Table 1**, **Figures 2–6**), and Supplementary Information outputs (**Tables S1–S11**, **Figures S1–S7**).

---

## Data Description

All CSV files use **semicolon delimiters (`;`) and comma decimal separators**, imported in R via `read.csv2()`.

| File | Format | Description & Key Columns |
| :--- | :--- | :--- |
| `data/Loire_com_zero.csv` | `;`-CSV | Sample $\times$ taxon phytoplankton abundance matrix (sample IDs as row names; taxon codes as columns). |
| `data/Loire_biom_zero.csv` | `;`-CSV | Sample $\times$ taxon phytoplankton biomass matrix aligned to sample IDs (used for biomass-based dominance and RUE proxy validation). |
| `data/Loire_env.csv` | `;`-CSV | Sample-level metadata and matched water quality: `code` (sample ID), `stat` (station ID, 1–19), `rkm` (distance from source, km), `year`, `month`, `chl_uncorr` (uncorrected chlorophyll-*a*, µg L⁻¹), `tp` (total phosphorus, mg L⁻¹), `tn` (total nitrogen, mg L⁻¹), `turb` (turbidity, NTU). |
| `data/loire_3_year_chemistry.csv` | `;`-CSV | River physicochemical dataset for PCA and stoichiometric analyses: `year`, `station`, `month`, `distancefs` (km), `discharge` (m³ s⁻¹), `water_temperature` (°C), `turbidity` (NTU), `cond_us` (µS cm⁻¹), `do_mg` (mg L⁻¹), `doc_mg` (mg L⁻¹), `no3_mg`, `no2_mg`, `nh4_mg` (summed to `din_mg`, mg L⁻¹), `srp_mg`, `tp_mg`, `tn_mg` (mg L⁻¹). |
| `data/Loire_BAE_taxa_classification_aa.xlsx` | `.xlsx` | Taxon-to-ecological-group classification table containing `code`, `taxa`, and `Ecological group` (planktic diatoms, benthic diatoms, meroplanktic greens, limnophilic cyanobacteria, and other taxa). |

### Key Derived Metrics

* **Taxonomic richness ($S$):** `vegan::specnumber()` computed on the phytoplankton abundance matrix.
* **Community dominance ($d$):** Abundance-based Berger–Parker index ($d = A_{\max} / A$), cross-checked against $1 - J$ (Pielou's evenness complement) and biomass-based Berger–Parker dominance.
* **Resource use efficiency (RUE):** Dimensionless mass ratios after converting TP and TN from mg L⁻¹ to µg L⁻¹:
  $$\ln(\text{RUE}_{\text{TP}}) = \ln\left(\frac{\text{Chl-}a\ [\mu\text{g L}^{-1}]}{\text{TP}\ [\mu\text{g L}^{-1}]}\right), \qquad \ln(\text{RUE}_{\text{TN}}) = \ln\left(\frac{\text{Chl-}a\ [\mu\text{g L}^{-1}]}{\text{TN}\ [\mu\text{g L}^{-1}]}\right)$$

---

## Software Requirements

Analyses were developed in **R (≥ 4.3.0)** using CRAN packages only. Install all dependencies before running:

```r
install.packages(c(
  "dplyr", "tidyr", "tibble", "readxl", "ggplot2", "patchwork",
  "vegan", "mgcv", "nlme", "lme4", "glmmTMB", "ape", "DHARMa"
))
```

The script verifies that all required packages and input files are present at startup and writes the exact package/R version snapshot to `outputs/session_info.txt`.

---

## Reproducing the Analysis

1. Clone or download this repository:
   ```bash
   git clone [https://github.com/thinhnvd/Loire_BEF.git](https://github.com/thinhnvd/Loire_BEF.git)
   cd Loire_BEF
   ```
2. Run the master script from the repository root (either from the terminal or inside RStudio with the repository as working directory):
   ```bash
   Rscript scripts/loire_phytoplankton_bef_analysis.R
   ```

The script sets `set.seed(123)` for deterministic posterior simulations (`mgcv::k.check()`, simultaneous derivative confidence bands, and DHARMa residual checks) and creates `outputs/tables/` and `outputs/figures/` automatically. Typical runtime is ~2–5 minutes depending on CPU speed (dominated by the `mgcv::bam()` spatiotemporal sensitivity fits, `glmmTMB` spatial exponential cross-checks, and 10,000-draw derivative simulations).

---

## Mapping Between Script Sections and Manuscript Outputs

> **Note:** **Figure 1** (study area map of the 19 River Loire monitoring stations) was prepared separately in GIS and is not generated by the R script.

### Main Manuscript

| Manuscript Item | Script Section | Output File(s) |
| :--- | :--- | :--- |
| **Figure 2** (Longitudinal Chl-*a*, $S$, and $d$) | Section 10 | `outputs/figures/Figure_2_Longitudinal_Chl_S_d.{png,pdf}` |
| **Figure 3** (Longitudinal $\text{RUE}_{\text{TP}}$, $\text{RUE}_{\text{TN}}$, and DIN:TP) | Section 10 | `outputs/figures/Figure_3_Longitudinal_RUE_DINTP.{png,pdf}` |
| **Figure 4** (Adjusted population-averaged BEF GAMs) | Section 5 | `outputs/figures/Figure_4_BEF_GAMs.{png,pdf,tiff}` |
| **Figure 5** (Environmental PCA biplot & PC1 vs. distance) | Section 3 | `outputs/figures/Figure_5_PCA_Distance.{png,pdf}` |
| **Figure 6** (`corCAR1` LMMs linking $\text{PC1}_z$ to $S$, $d$, and RUE) | Section 4 | `outputs/figures/Figure_6_LMM_PC1_Effects.{png,pdf}` |

### Supplementary Information

| Supplementary Item | Script Section | Output File(s) |
| :--- | :--- | :--- |
| **Table S1** (Full REML GAM terms, variance components & concurvity) | Section 5B | `Table_S1a_GAM_Full_Terms.csv`, `Table_S1b_GAM_VarComp.csv`, `Table_S1c_GAM_Concurvity.csv` |
| **Table S2** (Candidate GAM ML AIC comparison) | Section 5B | `Table_S2_GAM_AIC_Selection.csv` |
| **Table S3** (GAM basis-dimension $k$-sensitivity & `k.check()`) | Section 5B | `Table_S3_GAM_k_Sensitivity.csv` |
| **Table S4** (Residual goodness-of-fit & spatiotemporal autocorrelation) | Section 8 | `Table_S4_Autocorrelation_Diagnostics.csv` |
| **Table S5** (GAM sensitivity to AR(1) & spatial smooths) | Section 8 | `Table_S5_GAM_Autocorrelation_Sensitivity.csv` |
| **Table S6** (PCA eigenvalues & correlation loadings, PC1–PC4) | Section 3 | `Table_S6a_PCA_Eigenvalues.csv`, `Table_S6b_PCA_Loadings.csv` |
| **Table S7** (Variance partitioning & PC1/PC2 linear decomposition) | Section 3 | `Table_S7_PCA_Variance_Decomposition.csv` |
| **Table S8** (`corCAR1` LMM summary & 5-specification sensitivity) | Section 4 | `Table_S8a_LMM_corCAR1_Meta.csv`, `Table_S8b_LMM_Sensitivity_corCAR1.csv` |
| **Table S9** (Joint $S + d$ GAM comparison, effect sizes & deviance partitioning) | Section 6 | `Table_S9a_Joint_Model_Comparison.csv` – `Table_S9e_Deviance_Partitioning.csv` |
| **Table S10** (Dominance–RUE curve shape, first derivatives & consistency) | Section 7 | `Table_S10a_Dominance_Derivatives.csv` – `Table_S10d_Dominance_Group_Smooths.csv` |
| **Table S11** (Full LMM coefficients, non-linearity/interactions & residual diagnostics) | Section 4B | `Table_S11a_LMM_Full_Coefs.csv` – `Table_S11d_LMM_Hetero_Sensitivity.csv` |
| **Auxiliary tables** (DIN:TP stoichiometry, RUE ratio-free/biomass checks, ecological-group GAMs) | Sections 1C, 9, 11 | `Table_Aux_DIN_TP_Summary.csv`, `Table_Aux_RUE_Ratio_Sensitivity.csv`, `Table_Aux_Ecological_Groups_GAM.csv` |
| **Figure S1** (GAM sensitivity to basis dimension $k \in \{4, 6, 8, 10, 12\}$) | Section 5B | `outputs/figures/Figure_S1_GAM_k_Sensitivity.png` |
| **Figure S2** (Longitudinal physicochemical profiles) | Section 10 | `outputs/figures/Figure_S2_Longitudinal_Environment.{png,tiff}` |
| **Figure S3** (Spatial correlograms & within-station temporal ACF) | Section 8 | `outputs/figures/Figure_S3_Autocorrelation_Diagnostics.png` |
| **Figure S4** (Single-predictor vs. joint $S + s(d)$ GAM curves) | Section 6 | `outputs/figures/Figure_S4_Joint_GAM_Effects.png` |
| **Figure S5** (First derivatives, saturation thresholds & year/section consistency) | Section 7 | `outputs/figures/Figure_S5_Dominance_Shape_Consistency.png` |
| **Figure S6** (`corCAR1` LMM residual normality & homoscedasticity) | Section 4B | `outputs/figures/Figure_S6_LMM_Diagnostics.png` |
| **Figure S7** (Ecological group longitudinal turnover & RUE) | Section 11 | `outputs/figures/Figure_S7_Ecological_Groups.png` |

---

## Data Provenance & Acknowledgements

* **Physicochemical monitoring data:** Provided by the Loire–Bretagne Water Authority (*Agence de l'Eau Loire-Bretagne*, AELB).
* **Phytoplankton community data:** Originally published in Abonyi et al. (2012) and expanded across the 2009–2011 monitoring period, with counting assistance from Anne Marie Lançon and Maria Leitão (Bi-Eau Consultancy, Angers, France).
* **Funding:** Open access funding provided by the HUN-REN Centre for Ecological Research, Hungary. Writing of A.A. was supported by the National Research, Development and Innovation Office, Hungary (FK_142485 project). N.V.D.T. was also supported by the EKÖP-26 University Research Scholarship Program of the Ministry of Science and Technology from the source of the National Research, Development and Innovation Fund (EKÖP-26-3-II-ELTE-20260575).

---

## License

* **Code:** Released under the [MIT License](LICENSE).
* **Data:** Released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (please cite both the accompanying manuscript and Abonyi et al., 2012 when reusing the community dataset).
