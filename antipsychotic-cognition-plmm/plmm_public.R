# plmm_public.R
# Piecewise linear mixed-effects model (PLMM) for cognitive trajectories by antipsychotic use pattern.
# Change coding: after the first time term, each time term is the CHANGE in slope at a bend point.
#
# Input: a data frame `dat` in the workspace, one row per cognitive assessment, with columns
#   ID     participant identifier
#   score  cognitive score (mean 100, SD 15)
#   t      years from the participant's own time zero
#          (date of first antipsychotic prescription; admission date for never-users)
#   group  "continuous", "never" or "discontinued"
#   stop   years from time zero to discontinuation (discontinuers; NA for the other groups)
#   SZ     baseline schizophrenia-spectrum diagnosis (0/1)
#   GAF    earliest recorded Global Assessment of Functioning score
#   DUP    duration of untreated psychosis longer than 90 days (0/1)
# Output: `fit`, the fitted model, and `slopes`, yearly slopes by group and period.
# Requires the R packages dplyr, purrr, tibble, tidyr and lmerTest.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(tibble)
  library(tidyr)
  library(lmerTest)  # lmer() with Satterthwaite t tests; contest() for linear combinations of coefficients
})

stopifnot(all(c("ID", "score", "t", "group", "stop", "SZ", "GAF", "DUP") %in% names(dat)),
          all(dat$group %in% c("continuous", "never", "discontinued")),
          !anyNA(dat$stop[dat$group == "discontinued"]),
          !anyNA(dat[c("score", "t", "SZ", "GAF", "DUP")]))  # no missing values: a missing covariate would make its mean NA, and lmer would silently drop rows

# 1. Time variables ------------------
dat <- dat |>
  mutate(
    T1 = pmin(t, 0),                                              # years before time zero, 0 afterwards (random part only)
    T2 = pmax(t, 0),                                              # years after time zero, 0 before; keeps counting after discontinuation
    T3 = if_else(group == "discontinued", pmax(t - stop, 0), 0),  # years after discontinuation; 0 before it and in the other groups
    T2_cont = T2 * (group == "continuous"),                       # T2 in continuous users only
    T2_disc = T2 * (group == "discontinued"),                     # T2 in discontinuers only
    # center each covariate at its mean over all assessments, so the intercept and slopes refer to average covariate values
    across(c(SZ, GAF, DUP), function(x) x - mean(x), .names = "c_{.col}")
  )

# 2. Model ------------------
fit <- lmer(
  score ~ t +          # slope before time zero, shared by all groups; never-users keep this slope after admission
    T2_cont +          # change in slope at time zero, continuous users
    T2_disc +          # change in slope at time zero, discontinuers
    T3 +               # change in slope at discontinuation, discontinuers
    c_SZ + c_GAF + c_DUP +                     # covariates: cognitive score at time zero
    (t + T2 + T3):(c_SZ + c_GAF + c_DUP) +     # covariates: slope before time zero and its change at each bend point
    (T1 + T2 || ID),   # uncorrelated participant-level random intercept and random slopes before and after time zero
  data = dat, REML = FALSE,
  control = lmerControl(optimizer = "bobyqa"))

# 3. Yearly slopes = sums of change coefficients ------------------
# Each row names the coefficients that add up to the slope; contest() gives the estimate, SE and Satterthwaite test.
slope_terms <- list(
  never_after_admission          = c("t"),
  all_groups_before_time_zero    = c("t"),
  continuous_after_time_zero     = c("t", "T2_cont"),
  discontinued_during_treatment  = c("t", "T2_disc"),
  discontinued_after_stopping    = c("t", "T2_disc", "T3"))
slopes <- tibble(slope = names(slope_terms)) |>
  mutate(res = map(slope, function(s) as_tibble(contest(fit, L = as.numeric(names(fixef(fit)) %in% slope_terms[[s]]), joint = FALSE)))) |>
  unnest(res)
print(slopes)
