# Estimate Pooled Additive + Proportional Noise for a Fit Group

Estimates the `sigma_add` and `cv` of the additive + proportional noise
model
([`curveRcore::noise_sd()`](https://immunoplex.github.io/curveRcore/reference/noise_sd.html))
from all plates of a fit group, by alternating weighted ensemble fits
and a pooled maximum-likelihood fit of the noise terms to the residuals
of each plate's AIC-best model. The first round is weighted by a mostly
proportional guess (`cv` = 0.10, `sigma_add` = 1% of the raw response
range). The ML variance is corrected for the fitted curve parameters
(factor `N / (N - P)` on both terms' variances).

## Usage

``` r
estimate_group_noise(
  standards_list,
  response_var,
  model_names = c("logistic4", "gompertz4"),
  is_log_response = TRUE,
  is_log_independent = TRUE,
  fixed_a = NULL,
  max_iter = 5L,
  tol = 0.05,
  sigma_add_floor = NULL,
  verbose = FALSE
)
```

## Arguments

- standards_list:

  List of data frames, one per plate (preprocessed standards, fitting
  scale), or one data frame with a `curve_id` column.

- response_var, model_names, is_log_response, is_log_independent,
  fixed_a:

  As in
  [`fit_calibration_freq()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq.md).

- max_iter:

  Integer. Maximum re-estimation rounds after the unweighted start.
  Default 5.

- tol:

  Numeric. Converged when the implied response SD
  ([`curveRcore::noise_sd()`](https://immunoplex.github.io/curveRcore/reference/noise_sd.html))
  changes by less than this fraction at every fitted mean. Default 0.05.
  (The SD, not the two terms, is what the fit uses; `sigma_add` alone is
  often weakly identified, because only the lowest standards carry
  information about it.)

- sigma_add_floor:

  Numeric or NULL. Lower bound for `sigma_add` (raw response units),
  e.g. from
  [`blank_noise_floor()`](https://immunoplex.github.io/curveRfreq/reference/blank_noise_floor.md).
  Applied in every round, so the weights use the bounded value; it only
  acts when the standards alone would put `sigma_add` below it. NULL
  (default): no floor.

- verbose:

  Logical.

## Value

List `sigma_add` (raw response units), `cv` (fraction), `iterations`,
`converged`, `n_resid`, `n_plates`, `sigma_add_floor` (NA when none),
`floor_applied` (TRUE when the floor replaced the estimate) and
`sigma_add_unfloored` (the estimate from the standards alone).
