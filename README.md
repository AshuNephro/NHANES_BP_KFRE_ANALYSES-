# Blood pressure control by predicted kidney failure risk in US adults with CKD

Replication code and analytic data for a research letter on blood pressure control among US adults with chronic kidney disease (CKD G3–G4) and treated hypertension, by predicted kidney failure risk (Kidney Failure Risk Equation, KFRE), NHANES 2011–2012 to August 2021–August 2023.

## Contents

| Path | What it is |
|---|---|
| `replicate_analysis.R` | The whole analysis: survey-weighted estimates, models, a check against the published numbers, and all figures |
| `data/nhanes_ckd_bp_analytic.csv` | Participant-level analytic file built from NHANES public-use files (adults aged 20+; CKD G3–G4 and no-CKD cohorts) |
| `data/data_dictionary.csv` | One line per variable |
| `output/` | What the script writes: tables, figure legends and 600-dpi TIFF figures |

## Reproduce

Install R (4.2 or later) and the packages once:

```r
install.packages(c("survey", "dplyr", "tidyr", "ggplot2", "patchwork", "ragg", "systemfonts"))
```

Then, from the repository folder:

```
Rscript replicate_analysis.R
```

It runs in about 15 seconds and writes everything to `output/`. `output/replication_check.csv` lists each number reported in the letter next to the value this run reproduces.

Settings at the top of the script: `FIG_FORMAT` (`"tiff"`, `"png"` or `"pdf"`) and `CI_METHOD` (`"logit"` or `"wald"` intervals for percentages).

## Methods in brief

- Five NHANES cycles pooled with cycle-length-scaled mobile examination centre weights (`wcomb`) and cycle-specific strata (`strata2`); variance by Taylor linearization (R `survey`).
- CKD G3–G4: eGFR 15–59 mL/min/1.73 m² by the race-free CKD-EPI 2021 creatinine equation, with measured urine albumin-to-creatinine ratio and blood pressure.
- Control analyses are restricted to adults reporting antihypertensive treatment (`bp_tx == 1`).
- Prevalences are age- and sex-adjusted predictive margins (Korn–Graubard), via `svypredmeans`.
- Antihypertensive classes come from the prescription drug files, which release drug names through March 2020 only, so treatment analyses cover four cycles.

## Data source

National Center for Health Statistics. National Health and Nutrition Examination Survey data, 2011–2023. Hyattsville, MD: U.S. Department of Health and Human Services, Centers for Disease Control and Prevention. https://www.cdc.gov/nchs/nhanes/

NHANES public-use data may be used only for statistical reporting and analysis; any attempt to identify individual participants is prohibited.

## Citation

[Authors]. Blood pressure control by predicted kidney failure risk among US adults with chronic kidney disease and treated hypertension. [Journal, year].

## License

[Choose a license for the code, for example MIT.]
