# Oxygen saturation before ICU-to-ward transfer and 7-day in-hospital mortality

R code for a retrospective cohort study of adults discharged alive from the intensive care unit (ICU) to a ward, step-down or telemetry unit with a mean respiratory rate below 22 breaths/min in the final 6 h. The exposure is the proportion of observed hourly SpO2 medians below 92% in the final 6 h before ICU departure. The primary outcome is in-hospital death within 7 days. MIMIC-IV v3.1 and eICU-CRD v2.0 are analysed separately.

## Data access

The data are not included. Credentialed PhysioNet users can obtain them under the respective data use agreements:

- MIMIC-IV v3.1: https://doi.org/10.13026/kpb9-mt58
- eICU-CRD v2.0: https://doi.org/10.13026/C2WM1R

The MIMIC-IV root must contain the `hosp` and `icu` folders. The eICU-CRD root must contain `patient`, `diagnosis`, `pastHistory`, `vitalPeriodic`, `vitalAperiodic`, `respiratoryCharting`, `nurseCharting`, `carePlanGeneral`, `treatment`, `infusionDrug`, `lab` and `apachePatientResult` as `.csv.gz` files. The MIMIC-IV extraction also reads `hosp/poe`, `hosp/poe_detail`, `icu/inputevents` and `icu/procedureevents`. The compressed files are read directly; no database server is needed.

## Software

R 4.6.1 with duckdb 2.0.0, DBI, data.table 1.18.6.1, sandwich 3.1.3, survival, splines, ggplot2 4.0.4, patchwork, ragg, flextable 0.10.4 and officer 0.7.8.

```r
install.packages(c("duckdb", "DBI", "data.table", "sandwich", "survival", "ggplot2",
                   "patchwork", "ragg", "flextable", "officer"))
```

## Running

```sh
Rscript run_all.R /path/to/mimic-iv-3.1 /path/to/eicu-crd-2.0 /path/to/output
```

The run takes about 5 minutes on a laptop with 16 GB of memory. Row-level intermediate files are written to `output/private` and must not be shared. Aggregate results (csv), figures (TIFF at 600 dpi and PNG) and `tables.docx` are written to `output/results` and `output/figures`.

## Files

| File | Content |
|---|---|
| `R/01_extract.R` | Cohort extraction, hourly vital-sign summaries, code status, diagnoses and laboratory values |
| `R/02_cohort.R` | Derived variables, outcomes and the eligibility sequence |
| `R/03_models.R` | Logistic models, robust or hospital-clustered variance, marginal standardisation, spline, interaction and E-values |
| `R/04_analysis.R` | Primary, secondary and sensitivity analyses |
| `R/05_tables.R` | Baseline characteristics and description of 7-day decedents |
| `R/06_figures.R` | Flow diagram, standardised risk curve, cumulative mortality and forest plot |
| `R/07_word_tables.R` | Word tables |
| `R/08_covariates.R` | Charlson index (Quan coding), oxygen support, Glasgow Coma Scale, ICU type, simplified non-respiratory SOFA, code status, spline bases |
| `R/09_extended.R` | Exposure trajectory, competing-risk models for ICU readmission, subgroup analyses |
| `run_all.R` | Runs the whole pipeline |

## Main definitions

- Index stay: first ICU stay of each adult (MIMIC-IV); first unit stay of a hospital admission, one admission per patient (eICU-CRD).
- Destination: first care unit within 60 min of ICU departure (MIMIC-IV); recorded unit discharge location (eICU-CRD).
- Vital signs: values in the 12 h before departure, implausible values removed, hourly medians; the final six hourly bins are used.
- Model 2 (primary): age, sex, mean heart rate, mean arterial pressure and mean respiratory rate in the final 6 h, log ICU length of stay and destination.
- Model 3: Model 2 with restricted cubic splines for age, heart rate, mean arterial pressure and respiratory rate, plus ICU type, Charlson index, simplified non-respiratory SOFA, Glasgow Coma Scale category, invasive ventilation and oxygen support.
- Code status: charted entries and, in MIMIC-IV, provider orders before ICU departure.
- Variance: HC1 robust (MIMIC-IV) or clustered by hospital (eICU-CRD).

## License

MIT License. See `LICENSE`.
