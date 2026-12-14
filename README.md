# Paediatric Vascular Trauma in Gaza: Statistical Analysis Code

R code for the statistical analysis of a retrospective clinical study of children with vascular injuries in Gaza. The study manuscript is in preparation by the clinical research team.

> **Data are not included.** The patient data are confidential and are not shared in this repository. No study results are reported here.

## My role
Statistical analysis: data cleaning and validation, analysis plan, statistical modelling, and reproducible generation of manuscript tables and figures in R.

## Analysis workflow

### 1. Data cleaning and validation (`01_data_cleaning.R`)
- Recodes data-collection form responses into labelled factors (mechanism of injury, vessel, vascular territory, management, outcomes).
- Derives analysis variables: body regions, polytrauma, combined arterial and venous injury, extremity versus torso and neck injury, and the protocol definition of secondary amputation.
- Runs logical consistency checks across variables (for example, limb outcome vs amputation, graft type vs management, vessel vs body region) and flags records with missing key variables.

### 2. Analysis and reporting (`02_analysis_and_report.R`)
- Descriptive statistics: counts and percentages, and medians with interquartile ranges; percentages use the number of children with available data, and missing values are not imputed (a missing-data table is produced).
- 95% confidence intervals for proportions using the Wilson method.
- Comparison of children with and without limb loss with Fisher's exact test and the Mann–Whitney U test.
- Univariable and multivariable logistic regression for limb loss, with a small set of prespecified covariates because of the limited number of events; model discrimination (AUC).
- Cochran–Armitage test for trend across time-to-surgery categories.
- Sensitivity analyses (restricted study period and a stricter outcome definition).
- Automatic generation of a Word results document (APA or Elsevier style) with tables and publication-quality figures (flow diagram, forest plot, trend plots) using `officer`, `flextable` and `ggplot2`.

**Software:** R (dplyr, tidyr, stringr, readxl, ggplot2, officer, flextable, writexl).

## Author
Maryam Alburai, MSc Mathematics & Statistics ([github.com/mrymyosef](https://github.com/mrymyosef))
