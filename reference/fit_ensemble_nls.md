# Fit Ensemble of NLS Models for One Plate

Fits each model in the ensemble using multi-start Levenberg-Marquardt
NLS, returning the best fit per model (by AIC). Handles convergence
failures gracefully — a model that fails to converge gets
`converged = FALSE` in the output.

## Usage

``` r
fit_ensemble_nls(
  data,
  formulas,
  model_constraints,
  start_lists,
  noise = NULL,
  max_irls = 5L,
  verbose = FALSE
)
```

## Arguments

- data:

  Data frame of preprocessed standards (already transformed by
  [`curveRcore::preprocess_standards()`](https://immunoplex.github.io/curveRcore/reference/preprocess_standards.html)).

- formulas:

  Named list of formula objects from
  [`curveRcore::build_nls_formulas()`](https://immunoplex.github.io/curveRcore/reference/build_nls_formulas.html).

- model_constraints:

  Named list from
  [`compute_model_constraints()`](https://immunoplex.github.io/curveRfreq/reference/compute_model_constraints.md).

- start_lists:

  Named list from
  [`generate_start_lists()`](https://immunoplex.github.io/curveRfreq/reference/generate_start_lists.md).

- noise:

  List or NULL. `NULL` (default) fits unweighted (constant noise on the
  fitting scale). A list `noise_model = "add_prop"`, `sigma_add`, `cv`,
  `is_log_response` fits each model by iteratively reweighted least
  squares: weights `1 / noise_sd(mu)^2` from the model's own fitted
  means
  ([`curveRcore::noise_sd()`](https://immunoplex.github.io/curveRcore/reference/noise_sd.html)),
  refitted until the coefficients settle (at most `max_irls` refits).
  AIC/BIC then come from the Gaussian likelihood with those SDs (see
  [`ensemble_ic()`](https://immunoplex.github.io/curveRfreq/reference/ensemble_ic.md)).

- max_irls:

  Integer. Maximum reweighting refits per model. Default 5.

- verbose:

  Logical.

## Value

A named list (one element per model) of lists with:

- model_name:

  Character.

- converged:

  Logical.

- fit:

  The `nlsLM` object, or NULL.

- aic:

  Numeric (Inf if failed).

- bic, log_lik:

  Numeric (NA if failed).

- weights:

  Final weights (NULL when unweighted).

- data:

  The data used for fitting.
