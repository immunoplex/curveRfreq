# Information Criteria of an Ensemble Fit

Constant noise (`noise = NULL`): the usual
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html),
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::logLik()`](https://rdrr.io/r/stats/logLik.html) of the
unweighted fit (residual SD estimated, so it counts as a parameter).
Additive + proportional noise: the Gaussian log-likelihood of the
unweighted residuals with SD
[`curveRcore::noise_sd()`](https://immunoplex.github.io/curveRcore/reference/noise_sd.html)
at each fitted mean. The noise terms are shared by every model and plate
of the fit group, so they are not counted; the penalty counts the curve
parameters only. Either way all models of one curve are compared on the
same likelihood.

## Usage

``` r
ensemble_ic(fit, noise = NULL)
```

## Arguments

- fit:

  An `nls` fit.

- noise:

  NULL or the `add_prop` noise list (see
  [`fit_ensemble_nls()`](https://immunoplex.github.io/curveRfreq/reference/fit_ensemble_nls.md)).

## Value

List `aic`, `bic`, `log_lik`.
