# Bayesian Regression: Study Habits and GPA

Almat Serikov | Group 04-P
Role: Person 3 - Posterior Computation & R Programming

## Included files

- RUN_ALL.R and INSTALL_PACKAGES.R: analysis runner and dependency installer.
- code/: the five R scripts used to reproduce the analysis.
- data/student_lifestyle_dataset.csv: original input dataset.
- data/LICENSE_APACHE_2_0.txt and data/NOTICE.txt: dataset licence and attribution.

Submit the individual final report separately.

## Reproduce the analysis

1. Extract the ZIP completely.
2. Open R or RStudio and set the working directory to the extracted bayesian-regression-study-gpa folder containing RUN_ALL.R.
3. Install dependencies once:

```r
source("INSTALL_PACKAGES.R")
```

4. Run the analysis:

```r
source("RUN_ALL.R")
```

Windows example:

```r
setwd("C:/Users/Almat/Desktop/bayesian-regression-study-gpa")
source("INSTALL_PACKAGES.R")
source("RUN_ALL.R")
```

Change the example path to your own extracted folder. The installer uses a writable personal package library. Internet access is required for installation only. With Rscript on PATH, the equivalent commands are `Rscript INSTALL_PACKAGES.R` and `Rscript RUN_ALL.R` from the extracted folder.

The recorded results used R 4.5.0, posterior 1.6.1 and loo 2.8.0. The installer uses available CRAN versions rather than a lockfile. Different versions can change final digits. Allow several minutes and approximately 1 GB RAM. Stan, brms and Python are not required. The runner creates outputs/ containing tables, graphs, posterior draws, predictions, model checks and session information. Running again overwrites generated outputs without changing the input CSV.

## Data and permission

Student Lifestyle Dataset, Kaggle account steve1215rogg (display name Sumit Kumar):
https://www.kaggle.com/datasets/steve1215rogg/student-lifestyle-dataset

Dataset ID 6063456, version 1, last updated 2024-11-11. Publisher API metadata listed Apache 2.0 when checked on 2026-11-28. The licence and attribution are included. The original CSV contains 2,000 rows and eight columns. No rows were removed. EDA derives weekly study hours by multiplying Study_Hours_Per_Day by seven. The model uses GPA, weekly study and Sleep_Hours_Per_Day, with both predictors standardised using sample means and SDs.

The uploader describes a Google Forms survey mainly in India during August 2023-May 2024. Collection history and representativeness have not been independently confirmed. The results describe associations, not causal effects.

## Model and computation

GPA_i | beta, sigma ~ Normal(mu_i, variance = sigma^2)
mu_i = beta0 + beta1 * Z_study_i + beta2 * Z_sleep_i
beta0 ~ Normal(mean = 3.116, SD = 0.30)
beta1, beta2 ~ Normal(mean = 0, SD = 0.15), independently
sigma ~ Half-Normal(scale = 0.30)

All priors are independent. The intercept centre uses the observed GPA mean. The custom base-R sampler updates beta jointly from its conditional Normal distribution and log(sigma) by slice sampling with the transformation Jacobian. posterior supplies diagnostics. Four chains use seeds 207, 1207, 2207 and 3207, each with 2,000 warm-up and 6,000 retained draws. Individual prediction intervals use posterior Normal-mixture CDF quantiles.

## Scripts and attribution

- 01_EDA.R: Serikov Nurbolat, data preparation and EDA.
- 02_Model_Priors.R: Myrzagali Akslu, model and prior specification.
- 03_Posterior_Computation.R: Serikov Almat, posterior computation and predictions.
- 04_Model_Checking.R: Oralbay Sherkhan, sensitivity, predictive checks, residuals and LOO.
- 05_Report_Extras.R: additional calculations and figures for report reproduction.

The group members' source headers and responsibilities are retained. The additional runner, dependency installer and report-support calculations were prepared with ChatGPT assistance. This archive does not imply that one student independently authored the other members' work.

The model-checking function historically named exact_posterior uses a finite grid over sigma followed by conditional Normal draws. Its LOO calculation uses r_eff = NA and a full-data-informed intercept prior centre. Interpret small model-ranking differences cautiously. Predictive coverage is in-sample. Normal predictions can exceed the 0-4 GPA scale.
