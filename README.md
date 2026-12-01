[README.md](https://github.com/user-attachments/files/35649934/README.md)
# miRNA and gene expression in PCOS and oocyte maturation: ANCOVA-normalized analysis

Analysis code and data for the study of four miRNAs (miR-1-3p, miR-181a-5p, miR-133b, miR-128-3p) and four genes (*FN1*, *VCAM1*, *EGFR*, *PPARGC1A*) in the follicular microenvironment (cumulus cells, follicular fluid) and in the systemic circulation (serum) in relation to oocyte maturation in polycystic ovary syndrome (PCOS).

Manuscript: *Molecular Signatures of the Follicular Microenvironment and Systemic Circulation Associated with Oocyte Maturation in Polycystic Ovary Syndrome* (Journal of Ovarian Research, under revision).

> The study is observational and exploratory. See [Limitations](#limitations).

---

## Contents

1. [Study design](#study-design)
2. [Repository structure](#repository-structure)
3. [Data](#data)
4. [Methods in brief](#methods-in-brief)
5. [How to run](#how-to-run)
6. [Outputs](#outputs)
7. [Reading the results](#reading-the-results)
8. [Limitations](#limitations)
9. [Data provenance](#data-provenance)
10. [Citation, licence and contact](#citation-licence-and-contact)

---

## Study design

Prospective case-control study at the Yazd Reproductive Sciences Institute (Yazd, Iran), 71 women undergoing IVF.

| Group | Maturation group | n |
|---|---|---|
| PCOS | GV-predominant | 20 |
| PCOS | MII-predominant | 20 |
| Male-factor infertility (MF) | GV-predominant | 11 |
| Male-factor infertility (MF) | MII-predominant | 20 |

* Participants were classified as GV- or MII-predominant when at least 70% of the oocytes with an identifiable stage (GV or MII) were at that stage. This is an operational, study-specific rule (checked in `Tables/stage_classification_check.csv`).
* **Sample types:** cumulus cells, follicular fluid and serum, one pooled sample per woman and type (213 samples).
* **Genes** (*FN1*, *VCAM1*, *EGFR*, *PPARGC1A*) were measured in cumulus cells only; **miRNAs** in all three sample types.
* **Reference genes:** 18S rRNA (genes) and SNORD43 (miRNAs). No spike-in control was used.
* Every assay was run in duplicate wells.

---

## Repository structure

```
.
├── .here                                   # empty file: marks the project root for the `here` package
├── README.md
├── LICENSE
├── PCOS_ANCOVA_Analysis_GitHub.Rmd         # the complete analysis (code + explanations)
├── PCOS_ANCOVA_Analysis_GitHub.md          # knitted report (tables and figures of the primary model)
├── Data/
│   └── FINAL_Data_PCOS_MF.xlsx             # raw Ct values, clinical and hormone data
├── Tables/                                 # created by the analysis (CSV)
├── Plots/                                  # created by the analysis (PNG)
│   ├── QC/
│   ├── Box Plots/
│   ├── Linear Regression/
│   ├── PCA/
│   ├── Logistic Regression/
│   └── AddedVariablePlots/
└── figures/                                # figures embedded in the knitted report
```

---

## Data

### `Data/FINAL_Data_PCOS_MF.xlsx`

One sheet (`Pcos_data`), 213 data rows (71 women x 3 sample types). Rows 1-2 are headers (names and units); data start in row 3. The script checks the header names before reading.

| Columns | Content |
|---|---|
| A-D | `Patients` (sample ID, 1-71), `Age` (years), `Disease` (`Pcos`, `MF`), `Stage` (`GV`, `MII`) |
| E-G | `COC number`, `MII number`, `GV number`: retrieved cumulus-oocyte complexes and numbers of MII and GV oocytes |
| H | `Tissue` (`Cumulus`, `Follicular`, `Serum`) |
| I-AB | Ct values, two columns per assay (`ct1`, `ct2` = duplicate wells), in this order: *FN1*, *PPARGC1A*, *VCAM1*, *EGFR*, 18S, miR-1-3p, miR-128-3p, miR-181a-5p, miR-133b, SNORD43 |
| AC-AH | `BMI` (kg/m2), `Duration of infertility` (years), `E2` (pg/mL), `AMH` (ng/mL), `LH` (mIU/mL), `Progesterone` (ng/mL) |

Notes:

* Age, disease, stage and tissue are given on every row. BMI, duration of infertility and the hormone values are stored **once per woman, on the cumulus-cell row**; the follicular-fluid and serum rows are empty in these columns. The oocyte counts (columns E-G) are also read from the cumulus-cell row.
* The columns for the four genes and for 18S are empty for follicular fluid and serum (not measured).
* Ct values are raw instrument values; the two wells are averaged by the script. The sheet contains values only, no formulas.
* Timing of the hormone measurements: **[AUTHORS TO COMPLETE: state whether E2, LH and progesterone (and AMH) were measured at baseline before stimulation or on the day of hCG administration]**.
* Participants are identified by sample number only. Gonadotropin doses were not recorded per participant and are not part of the data.

---

## Methods in brief

All analyses start from the **raw Ct values**; the two wells are averaged for each assay.

### ANCOVA normalization

For each target and sample type, three models are fitted (`model_specs` in the script):

```
y = -Ct(target)
non-adjusted:   y ~ Disease + Stage + Disease:Stage + RefCt
adjusted:       y ~ Disease + Stage + Disease:Stage + RefCt + Age + BMI      (primary model)
hormone:        y ~ Disease + Stage + Disease:Stage + RefCt + Age + BMI + E2 + LH + Progesterone   (exploratory)
```

* `y` is on a log2 scale: +1 unit = two-fold higher expression (assuming doubling per cycle).
* `RefCt` is the reference-gene Ct (18S for genes, SNORD43 for miRNAs), mean-centred. Because it enters as a covariate, the data determine how strongly the reference corrects the target. The reference slope (change in target Ct per 1 Ct of reference; 1 would equal the usual dCt, 0 means the reference carries no information) is saved in `Tables/ancova_reference_slopes.csv`.
* Disease (PCOS vs MF) and Stage (GV vs MII) are coded +0.5 / -0.5, so the coefficients are *PCOS minus MF averaged over stage*, *GV minus MII averaged over disease*, and the *interaction* (GV-MII difference in PCOS minus that in MF). Age, BMI, E2, LH and progesterone enter as z-scores.
* The approach follows the multivariable linear model framework for qPCR data of Hampton et al. (2025), which does not require measured amplification efficiency.
* The gonadotropin dose is not modelled (not recorded per participant; doses were individualized and differed between groups).

### Inference

* **Robust standard errors** (HC3).
* **FDR** (Benjamini-Hochberg) across all targets x 3 model terms, within each sample type and separately for each model. Intercept, covariate and reference-gene terms are excluded.
* **Pairwise contrasts** (GV vs MII within each disease group; PCOS vs MF within each stage) from the same model with `emmeans`, Tukey-adjusted, with the robust covariance. These P values are not adjusted across targets and are descriptive.
* **Sensitivity analysis:** the same model fitted to the conventional dCt, `-(Ct target - Ct reference)`, with the same covariates. A finding is called **supported** only when FDR < 0.05 in **both** analyses with the same direction (`Tables/concordance_ANCOVA_vs_dCt.csv`; `Tables/model_comparison_adjusted_vs_nonadjusted.csv` compares the three models).

### ANCOVA-adjusted expression

For box plots, PCA and the logistic models, each value is adjusted for the fitted reference-gene correction (`y` minus slope x centred `RefCt`), with the slope taken from the **non-adjusted** model. Group comparisons are never tested on these adjusted values; they are tested in the ANCOVA models.

### Other analyses

* **Baseline characteristics** (`Table 1` in the script output): median (IQR), Mann-Whitney U tests.
* **Minimum detectable effect** (80% power, two-sided alpha 0.05, ignoring covariates) instead of a post hoc power calculation.
* **Quality control:** agreement of duplicate wells and reference-gene Ct by group.
* **Normality checks:** Shapiro-Wilk on the ANCOVA residuals and on adjusted expression within each group.
* **PCA** of the four ANCOVA-adjusted miRNAs (centred and scaled), 213 samples. Descriptive only: each woman appears in three rows.
* **Logistic regression and ROC**, participant level, one model per sample type (n = 71). Outcomes: PCOS (vs MF) and GV (vs MII). Predictors: the four adjusted miRNAs, without and with age, standardized (odds ratios per 1 SD). Firth penalized likelihood (package `logistf`); FDR across the predictors of each model. Discrimination: apparent AUC with DeLong 95% CI, bootstrap optimism-corrected AUC (500 resamples) and repeated stratified 5-fold cross-validated AUC (20 repeats).
* **Incremental value** (PCOS vs MF): cross-validated AUC of AMH + BMI, of the miRNAs alone, and of AMH + BMI + miRNAs.
* **Added-variable (partial regression) plots** for each model term of the primary model.

---

## How to run

**Requirements:** R (version used for the manuscript: **[AUTHORS TO COMPLETE: R version]**; the script was also run successfully with R 4.3.3).

```r
install.packages(c(
  "dplyr", "tidyr", "tibble", "ggplot2", "emmeans", "car", "lmtest", "sandwich",
  "readxl", "here", "RColorBrewer", "heatmaply", "factoextra", "pROC",
  "logistf",            # Firth logistic regression (needed to reproduce the manuscript's logistic results)
  "rmarkdown", "knitr"
))
install.packages("hrbrthemes")   # optional: only changes the theme of the PCA plot
```

* `logistf` is optional for the script to run, but **install it**: without it the script falls back to ordinary logistic regression (the `Method` column in the logistic tables then shows `glm` instead of `Firth`) and the logistic results differ slightly from the manuscript.
* `rmarkdown`, `knitr` and pandoc (included with RStudio) are needed to knit the report.

From the repository root (the folder containing the `.here` file) open `PCOS_ANCOVA_Analysis_GitHub.Rmd` in RStudio and click *Knit*, or run

```r
rmarkdown::render("PCOS_ANCOVA_Analysis_GitHub.Rmd")                                     # GitHub-flavoured Markdown (default)
rmarkdown::render("PCOS_ANCOVA_Analysis_GitHub.Rmd", output_format = "html_document")   # HTML report
```

* The project root is found automatically with the `here` package, so the same file runs on any computer. The data file must be at `Data/FINAL_Data_PCOS_MF.xlsx`; the script stops with a message if it is not found or if the column layout differs.
* `Tables/` and `Plots/` (with sub-folders) are created automatically. The report runs in a few minutes.
* The random seed is fixed (`set.seed(2026)`), so the bootstrap and cross-validation results are reproducible when the whole document is run from top to bottom. `sessionInfo()` is printed at the end of the report.
* The primary model shown in the report is set by `primary_model <- "adjusted"` in the setup chunk (alternative: `"nonadjusted"`).

---

## Outputs

### Tables (`Tables/`)

All model tables contain a `Model` column (`nonadjusted`, `adjusted`, `hormone`).

| File | Content |
|---|---|
| `Table1_baseline_characteristics.csv` | Median (IQR) by disease and by maturation group, Mann-Whitney P values |
| `Table1_medians_by_disease_and_stage.csv` | Medians in the four groups |
| `stage_classification_check.csv` | Per-woman check of the 70% rule (denominator GV + MII, and all COCs) |
| `minimum_detectable_effect.csv` | Minimum detectable effect (SD) for main effects and interaction |
| `QC_replicate_gaps.csv` | Number of duplicate pairs and gaps per assay |
| `reference_gene_Ct_by_group.csv` | Mean and SD of reference-gene Ct by sample type, disease and stage |
| `ancova_model_coefficients.csv` | All coefficients: estimate (log2), robust SE, 95% CI, robust P, OLS P, FDR, fold change |
| `ancova_reference_slopes.csv` | Reference-gene slope with 95% CI for every model |
| `ancova_pairwise_contrasts.csv` | Tukey-adjusted pairwise contrasts with CIs and fold changes |
| `tukey_posthoc_boxplot_comparisons.csv` | The four contrasts shown as brackets on the box plots |
| `concordance_ANCOVA_vs_dCt.csv` | ANCOVA and dCt results side by side with the *supported in both* flag |
| `model_comparison_adjusted_vs_nonadjusted.csv` | Non-adjusted, adjusted and hormone models side by side |
| `shapiro_ancova_residuals.csv`, `shapiro_group_adjusted_expression.csv` | Normality tests |
| `ancova_adjusted_expression_long.csv` | Per-sample Ct, reference Ct, dCt and ANCOVA-adjusted expression |
| `logistic_participant_level_odds_ratios.csv` | Odds ratios per 1 SD with CIs, P and FDR |
| `logistic_participant_level_AUC.csv` | Apparent (with DeLong CI), optimism-corrected and cross-validated AUC |
| `logistic_incremental_value_over_AMH_BMI.csv` | AMH + BMI vs miRNAs vs both |

### Figures (`Plots/`)

Figures of the ANCOVA models are saved for both the adjusted and the non-adjusted model (file-name suffix `_adjusted` / `_nonadjusted`); the knitted report shows the primary model only.

| Folder | Files |
|---|---|
| `QC/` | Replicate-gap histogram; reference-gene Ct by group |
| `Box Plots/` | ANCOVA-adjusted log2 expression of the genes and of the miRNAs in each sample type, with Tukey brackets |
| `Linear Regression/` | Radar charts of the coefficients (by term, by biomarker), -log10(FDR) and standard-error heatmaps, forest plot of all effects |
| `PCA/` | Score plots (sample type, disease, stage, combined) and scree plot |
| `Logistic Regression/` | ROC curves and odds-ratio forest plots (outcome PCOS = `Disease`, GV = `Stage`; with and without age); incremental-value bar plot |
| `AddedVariablePlots/` | Partial regression plots for the genes and for the miRNAs in each sample type (primary model) |

---

## Reading the results

* **Estimates are in log2 units.** +1 means two-fold higher, -1 two-fold lower; fold change = 2^estimate (approximate, since PCR efficiency was not measured).
* **Interaction:** a significant interaction means that the GV-versus-MII difference is not the same in PCOS and MF; use the pairwise contrasts to see where the difference lies.
* **FDR** is the multiplicity-adjusted P value to use for significance statements; raw robust P values are also given.
* **Supported / robust:** an effect counts as robust to the normalization method only when it is significant (FDR < 0.05) with ANCOVA and with dCt in the same direction; otherwise it is normalization-dependent.
* **Added-variable plots** show the slope of the model term, its FDR and the adjusted R-squared of the whole model.
* **ROC / AUC:** use the optimism-corrected or cross-validated AUC rather than the apparent AUC. These are exploratory results, not validated biomarkers.

---

## Limitations

* Small groups (MF-GV n = 11); many tests were run, hence FDR control and the two-method rule. Interaction results are exploratory.
* Samples are pooled per participant, and the maturation groups are defined by an operational, unvalidated rule; the design cannot resolve oocyte-level biology.
* PCR efficiency was not measured; fold changes assume doubling per cycle. No spike-in control was used.
* 18S Ct differs between disease groups in cumulus cells, serum SNORD43 differs between maturation groups, and follicular-fluid SNORD43 is highly variable; effects can depend on the normalization (compare ANCOVA and dCt).
* Serum was collected before ovarian stimulation, cumulus cells and follicular fluid at oocyte retrieval.
* The comparison group consists of women with male-factor infertility, not healthy controls. Androgens, insulin resistance and per-participant gonadotropin doses were not available.
* PCA rows from the same woman are not independent; PCA is descriptive.
* The discrimination models are internally validated only (single centre, no external validation, calibration not assessed) and are not diagnostic models.

---

## Data provenance

**[AUTHORS TO COMPLETE before making the repository public. State the facts below from the instrument export files; remove this note afterwards.]**

* Source of the Ct values (instrument, export files, run dates): **[...]**
* Handling of duplicate wells: all 1,420 duplicate pairs are present (no missing Ct values) and the largest gap between the two wells is 1.49 Ct (`Tables/QC_replicate_gaps.csv`). **[State whether a replicate rule was applied, e.g., repetition of pairs differing by more than 1.5 Ct, and how.]**
* Values that were completed or corrected during the preparation of the final file, with the reason for each (e.g., sample 44, cumulus-cell *EGFR*, well 1; origin of the values added to fill gaps): **[...]**

---

## Citation, licence and contact

* **Method reference:** Hampton TH, Taub L, Ferreira-Fukutani K, MacKenzie TA, Stanton BA. Multivariable linear models outperform 2^-ddCT for qPCR data analysis. Research Square [preprint]. 2025. doi:10.21203/rs.3.rs-6014969/v1 (check whether a peer-reviewed version is available).
* **Cite this repository:** **[DOI of the Zenodo release, after publication]**
* **Licence:** **[e.g., MIT for the code and CC BY 4.0 for the data; add a `LICENSE` file]**
* **Contact:** **[corresponding author name and e-mail]**
