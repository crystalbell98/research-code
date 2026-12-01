# Antipsychotic use patterns and long-term cognitive trajectories in first-admission psychosis: analysis code

Manuscript in preparation. Citation will be added on publication.

## Contents

| File | What it is |
|---|---|
| `plmm_public.R` | Annotated R code for the piecewise linear mixed-effects model (PLMM) |
| `session_info.txt` | R and package versions used to run the code |
| `README.md` | This file |

This repository contains code only.
The Suffolk County Mental Health Project data are not included in this repository.

## Model

**Time axis.** Time is measured in years from each participant's own time zero.
Time zero is the date of the first antipsychotic prescription.
For participants never prescribed an antipsychotic, time zero is the admission date.

**Bend points.** The trajectory can bend at two person-specific known dates: time zero and, for discontinuers, the date of discontinuation.
The bend points are fixed at these dates and are not estimated.
The trajectory is continuous at each bend point: the slope can change there, but the level does not jump.

**Groups.** `continuous` (antipsychotic use continued), `discontinued` (antipsychotic use stopped), `never` (never prescribed an antipsychotic).

**Change coding.** After the first time term, each time coefficient is the change in yearly slope at a bend point:

| Coefficient | Meaning |
|---|---|
| `t` | Yearly slope before time zero, shared by all groups. Never-users keep this slope after admission. |
| `T2_cont` | Change in slope at time zero, continuous users |
| `T2_disc` | Change in slope at time zero, discontinuers |
| `T3` | Change in slope at discontinuation, discontinuers |

The slope in a period is the sum of the coefficients up to that period.
For example, the slope of discontinuers after stopping is `t + T2_disc + T3`.
The code computes each sum, its standard error and a Satterthwaite t test with `lmerTest::contest()`.
Coding each segment's slope directly gives the same fit; only the meaning of the coefficients differs.

**Covariates.** Baseline schizophrenia-spectrum diagnosis (`SZ`), earliest recorded Global Assessment of Functioning score (`GAF`) and duration of untreated psychosis longer than 90 days (`DUP`).
Each covariate is centered at its mean over all assessments.
Covariates enter as main effects and as interactions with `t`, `T2` and `T3`.

**Random effects.** Uncorrelated participant-level random intercept, random slope before time zero and random slope after time zero.
The model is fitted by maximum likelihood (`REML = FALSE`) with the `bobyqa` optimizer.

## Input data

A data frame named `dat`, one row per cognitive assessment, with these columns:

| Column | Content |
|---|---|
| `ID` | Participant identifier |
| `score` | Cognitive score (mean 100, SD 15) |
| `t` | Years from the participant's own time zero |
| `group` | `"continuous"`, `"never"` or `"discontinued"` |
| `stop` | Years from time zero to discontinuation (discontinuers; `NA` for the other groups) |
| `SZ` | Baseline schizophrenia-spectrum diagnosis (0/1) |
| `GAF` | Earliest recorded Global Assessment of Functioning score |
| `DUP` | Duration of untreated psychosis longer than 90 days (0/1) |

The script stops with an error if a column is missing, a group label is not one of the three above, a discontinuer has no `stop`, or `score`, `t`, `SZ`, `GAF` or `DUP` has a missing value.

## How to run

```r
dat <- read.csv("your_data.csv")  # one row per assessment, columns as above
source("plmm_public.R")
fit     # the fitted model
slopes  # yearly slopes by group and period, with SE, df, t value, 95% CI and p value
```

## Software

R 4.5.1 with dplyr, purrr, tibble, tidyr and lmerTest (lme4).
Exact versions are in `session_info.txt`.
