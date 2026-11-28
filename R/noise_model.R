# =============================================================================
# noise_model.R — additive + proportional noise for the frequentist engine
#
# noise_model = "add_prop" (curveRcore::noise_sd()):
#   sigma_raw(mu) = sqrt(sigma_add^2 + (cv * mu)^2) on the raw mean, converted
#   to a log10 response by the delta method.
#
# sigma_add and cv are pooled across the plates of a fit group, like the
# Bayesian engine's pooled noise terms. estimate_group_noise() alternates:
#   1. fit every plate's ensemble weighted by the current noise terms (each
#      model reweighted from its own fitted means). The first round uses a
#      mostly proportional guess (cv = 10%, sigma_add = 1% of the raw response
#      range), not an unweighted fit: on a raw absorbance scale an unweighted
#      fit can settle with the lower asymptote far above the low standards,
#      and its residuals would inflate sigma_add;
#   2. pool the residuals and fitted means of each plate's AIC-best model and
#      re-estimate (sigma_add, cv) by maximum likelihood;
# until both terms change by less than `tol` (relative) or `max_iter` rounds.
# From the second round on the update is damped (geometric mean of the old and
# new estimate): the likelihood of (sigma_add, cv) is flat with few plates and
# a refit can move a plate to a nearby optimum, so an undamped update can
# oscillate between two solutions.
# The final terms are then passed to fit_calibration_freq() for every plate.
# =============================================================================


# Steps shared by fit_calibration_freq() and estimate_group_noise(): resolve
# the models, build formulas, constraints and starts, fit the ensemble.
.fit_curve_ensemble <- function(standards, response_var, model_names,
                                is_log_response, is_log_independent,
                                fixed_a = NULL, noise = NULL, verbose = FALSE) {
  indep_var <- "concentration"
  if (is_log_independent) model_names <- setdiff(model_names, "loglogistic4")
  if (length(model_names) == 0)
    stop("No models to fit after resolving redundant parameterisations")

  formulas <- curveRcore::build_nls_formulas(
    model_names          = model_names,
    response_variable    = response_var,
    independent_variable = indep_var,
    fixed_a              = NULL,
    is_log_response      = is_log_response
  )
  if (!is.null(fixed_a)) {
    formulas <- curveRcore::build_nls_formulas(
      model_names          = model_names,
      response_variable    = response_var,
      independent_variable = indep_var,
      fixed_a              = fixed_a,
      is_log_response      = FALSE
    )
  }

  constraints <- compute_model_constraints(
    data                 = standards,
    formulas             = formulas,
    response_variable    = response_var,
    independent_variable = indep_var,
    is_log_response      = is_log_response,
    fixed_a              = fixed_a,
    verbose              = verbose
  )
  starts <- generate_start_lists(constraints)

  ensemble_raw <- fit_ensemble_nls(
    data              = standards,
    formulas          = formulas,
    model_constraints = constraints,
    start_lists       = starts,
    noise             = noise,
    verbose           = verbose
  )
  list(model_names = model_names, formulas = formulas,
       constraints = constraints, ensemble = ensemble_raw)
}


# The noise list fit_ensemble_nls() and the predict functions take, or NULL
# for constant noise.
.make_noise <- function(noise_model, noise_params, is_log_response) {
  if (!identical(noise_model, "add_prop")) return(NULL)
  list(noise_model = "add_prop",
       sigma_add = as.numeric(noise_params$sigma_add),
       cv = as.numeric(noise_params$cv),
       is_log_response = isTRUE(is_log_response))
}


#' Estimate Pooled Additive + Proportional Noise for a Fit Group
#'
#' Estimates the `sigma_add` and `cv` of the additive + proportional noise
#' model ([curveRcore::noise_sd()]) from all plates of a fit group, by
#' alternating weighted ensemble fits and a pooled maximum-likelihood fit of
#' the noise terms to the residuals of each plate's AIC-best model. The first
#' round is weighted by a mostly proportional guess (`cv` = 0.10, `sigma_add` =
#' 1% of the raw response range). The ML variance is corrected for the fitted
#' curve parameters (factor `N / (N - P)` on both terms' variances).
#'
#' **Outliers.** The noise terms describe the scatter of a typical reading, so
#' outlying standards must not set them: a few wells far off the curve would
#' otherwise inflate `cv` (on ELISA project 118, 8 of ~700 residuals doubled
#' it). Residuals beyond `trim_z` noise SDs are left out of the noise fit,
#' repeated until the kept set no longer changes, and the estimate is rescaled
#' by the SD of a normal truncated at `trim_z`, so clean Gaussian data give the
#' same answer as without trimming. The curve fits themselves are unchanged.
#'
#' @param standards_list List of data frames, one per plate (preprocessed
#'   standards, fitting scale), or one data frame with a `curve_id` column.
#' @param response_var,model_names,is_log_response,is_log_independent,fixed_a
#'   As in [fit_calibration_freq()].
#' @param max_iter Integer. Maximum re-estimation rounds after the
#'   unweighted start. Default 5.
#' @param tol Numeric. Converged when the implied response SD
#'   ([curveRcore::noise_sd()]) changes by less than this fraction at every
#'   fitted mean. Default 0.05. (The SD, not the two terms, is what the fit
#'   uses; `sigma_add` alone is often weakly identified, because only the
#'   lowest standards carry information about it.)
#' @param sigma_add_floor Numeric or NULL. Lower bound for `sigma_add` (raw
#'   response units), e.g. from [blank_noise_floor()]. Applied in every round,
#'   so the weights use the bounded value; it only acts when the standards
#'   alone would put `sigma_add` below it. NULL (default): no floor.
#' @param trim_z Numeric. Residuals beyond this many noise SDs are left out of
#'   the noise fit (see Outliers). Default 3.5; `Inf` or NULL keeps all.
#' @param verbose Logical.
#'
#' @return List `sigma_add` (raw response units), `cv` (fraction),
#'   `iterations`, `converged`, `n_resid`, `n_plates`, `n_trimmed` (residuals
#'   left out of the last round's noise fit), `trim_z`, `sigma_add_floor` (NA
#'   when none), `floor_applied` (TRUE when the floor replaced the estimate)
#'   and `sigma_add_unfloored` (the estimate from the standards alone).
#' @export
estimate_group_noise <- function(standards_list, response_var,
                                 model_names = c("logistic4", "gompertz4"),
                                 is_log_response = TRUE,
                                 is_log_independent = TRUE,
                                 fixed_a = NULL,
                                 max_iter = 5L, tol = 0.05,
                                 sigma_add_floor = NULL,
                                 trim_z = 3.5,
                                 verbose = FALSE) {
  tz <- suppressWarnings(as.numeric(trim_z))
  tz <- if (length(tz) == 1L && is.finite(tz) && tz > 0) tz else Inf
  fl <- suppressWarnings(as.numeric(sigma_add_floor))
  fl <- if (length(fl) == 1L && is.finite(fl) && fl > 0) fl else NA_real_
  if (is.data.frame(standards_list)) {
    standards_list <- if ("curve_id" %in% names(standards_list))
      split(standards_list, standards_list$curve_id) else list(standards_list)
  }
  y_all <- unlist(lapply(standards_list, function(d) d[[response_var]]))
  y_all <- y_all[is.finite(y_all)]
  y_raw <- if (isTRUE(is_log_response)) 10^y_all else y_all
  noise <- .make_noise("add_prop",
                       list(sigma_add = max(0.01 * diff(range(y_raw)), 1e-8), cv = 0.10),
                       is_log_response)
  est   <- NULL
  unfloored <- NA_real_
  floored <- FALSE
  converged <- FALSE
  it <- 0L
  n_resid <- 0L
  n_plates <- 0L
  n_trim <- 0L
  repeat {
    pooled <- lapply(standards_list, function(std) {
      ce <- tryCatch(
        .fit_curve_ensemble(std, response_var, model_names, is_log_response,
                            is_log_independent, fixed_a, noise),
        error = function(e) NULL)
      if (is.null(ce)) return(NULL)
      conv <- Filter(function(e) isTRUE(e$converged), ce$ensemble)
      if (!length(conv)) return(NULL)
      best <- conv[[which.min(vapply(conv, function(e) e$aic, numeric(1)))]]
      r <- .fit_resid(best$fit)
      r$n_par <- length(stats::coef(best$fit))
      r
    })
    pooled <- Filter(Negate(is.null), pooled)
    resid <- unlist(lapply(pooled, `[[`, "resid"))
    mu    <- unlist(lapply(pooled, `[[`, "mu"))
    n_par <- sum(vapply(pooled, `[[`, numeric(1), "n_par"))
    if (length(resid) < 3L || length(resid) <= n_par)
      stop("estimate_group_noise(): too few residuals to estimate sigma_add and cv")
    start <- if (!is.null(est)) c(sigma_add = est$sigma_add, cv = est$cv) else NULL
    rf <- .robust_noise_fit(resid, mu, is_log_response, start, tz)
    new <- rf$est
    n_trim <- rf$n_trimmed
    n_kept <- length(resid) - n_trim
    if (n_kept <= n_par)
      stop("estimate_group_noise(): too few residuals to estimate sigma_add and cv")
    infl <- sqrt(n_kept / (n_kept - n_par))
    new$sigma_add <- new$sigma_add * infl
    new$cv        <- new$cv * infl
    if (!is.null(est)) {
      # damped update; sigma_add is damped on its own (unfloored) track so the
      # reported standards-only estimate is not mixed with the floor
      new$sigma_add <- sqrt(new$sigma_add * unfloored)
      new$cv        <- sqrt(new$cv * est$cv)
    }
    unfloored <- new$sigma_add
    floored   <- is.finite(fl) && new$sigma_add < fl
    if (floored) new$sigma_add <- fl
    if (!is.null(est)) {
      sd_old <- curveRcore::noise_sd(mu, "add_prop", sigma_add = est$sigma_add,
                                     cv = est$cv, is_log_response = is_log_response)
      sd_new <- curveRcore::noise_sd(mu, "add_prop", sigma_add = new$sigma_add,
                                     cv = new$cv, is_log_response = is_log_response)
      rel <- max(abs(sd_new - sd_old) / sd_old)
      converged <- is.finite(rel) && rel < tol
    }
    est <- new
    noise <- .make_noise("add_prop", est, is_log_response)
    n_resid <- length(resid)
    n_plates <- length(pooled)
    if (verbose)
      message(sprintf("  [noise] round %d: sigma_add = %.4g, cv = %.4g (%d residuals trimmed)",
                      it, est$sigma_add, est$cv, n_trim))
    if (converged || it >= max_iter) break
    it <- it + 1L
  }
  list(sigma_add = est$sigma_add, cv = est$cv, iterations = it,
       converged = converged, n_resid = n_resid, n_plates = n_plates,
       n_trimmed = as.integer(n_trim), trim_z = tz,
       sigma_add_floor = fl, floor_applied = floored,
       sigma_add_unfloored = unfloored)
}


# Gaussian ML fit of (sigma_add, cv) to residuals, leaving out those beyond
# `tz` noise SDs (repeated until the kept set is stable, at most 10 passes).
# Both terms are rescaled by 1 / SD of a standard normal truncated at +-tz, so
# the estimate is consistent for Gaussian data (factor 1.003 at tz = 3.5).
.robust_noise_fit <- function(resid, mu, is_log_response, start = NULL, tz = 3.5) {
  est <- curveRcore::fit_add_prop_noise(resid, mu, is_log_response, start = start)
  if (!is.finite(tz)) return(list(est = est, n_trimmed = 0L))
  keep <- rep(TRUE, length(resid))
  for (pass in 1:10) {
    s <- curveRcore::noise_sd(mu, "add_prop", sigma_add = est$sigma_add, cv = est$cv,
                              is_log_response = is_log_response)
    k_new <- abs(resid / s) <= tz
    if (identical(k_new, keep) || sum(k_new) < 3L) break
    keep <- k_new
    est <- curveRcore::fit_add_prop_noise(resid[keep], mu[keep], is_log_response,
                                          start = c(sigma_add = est$sigma_add, cv = est$cv))
  }
  n_trim <- sum(!keep)
  if (n_trim > 0L) {
    trunc_sd <- sqrt(1 - 2 * tz * stats::dnorm(tz) / (2 * stats::pnorm(tz) - 1))
    est$sigma_add <- est$sigma_add / trunc_sd
    est$cv        <- est$cv / trunc_sd
  }
  list(est = est, n_trimmed = as.integer(n_trim))
}


#' Floor for the Additive Noise Term from the Blank Wells
#'
#' `sigma_add` is learned mainly from the lowest standards and can collapse
#' towards 0 when they say little about it; the lowest standards then get very
#' large weights and the LLOQ looks better than the data support. The blank
#' wells measure the zero-analyte noise directly, so a fraction of their spread
#' is a safe lower bound. The blanks are not part of the fit: the floor only
#' acts when the standards alone would put `sigma_add` below it.
#'
#' **Which blanks count.** A blank well that reads at or above the lowest
#' included standard of its plate cannot be background (on ELISA project 118
#' most "blank" wells of two studies carried signal up to 2 OD); with
#' `standards` given, such wells are left out.
#'
#' **Spread.** The median of the absolute differences between blanks of the same
#' plate, scaled to an SD (`median |x_i - x_j| / (sqrt(2) * qnorm(0.75))`). It is
#' within-plate (plate-to-plate shifts of the blank level do not count) and
#' robust: with two blanks per plate, one bad well spoils only its own plate's
#' difference, not the pooled value. Blank subtraction and the response offset
#' shift the blanks but do not change this spread.
#'
#' @param blanks Data frame of blank wells on the RAW response scale, or NULL.
#' @param response_var Character. Raw response column.
#' @param k Numeric. Fraction of the blank SD used as the floor. Default 0.5
#'   (blank buffer and low-standard diluent are close but not identical).
#' @param curve_col Character. Plate/curve column. Default `"curve_id"`.
#' @param include_col Character. Logical include column; absent = all rows.
#' @param well_col Character or NULL. Rows repeated for the same
#'   (curve, well) are counted once. Default `"well"` (ignored if absent).
#' @param standards Data frame or NULL. The standards on the same RAW scale,
#'   with `curve_col` (and `include_col` if present). When given, blanks at or
#'   above their plate's lowest included standard are left out.
#' @param std_response_var Character. Response column of `standards`.
#'   Default `response_var`.
#' @param min_pairs Integer. Fewest within-plate blank pairs for a floor.
#'   Default 5; fewer gives `floor = NA`.
#'
#' @return List `floor` (raw units; NA when not estimable), `blank_sd`,
#'   `n_pairs`, `n_blanks` (used), `n_excluded` (blanks at or above the lowest
#'   standard), `n_curves`, `k`.
#' @export
blank_noise_floor <- function(blanks, response_var, k = 0.5, curve_col = "curve_id",
                              include_col = "included", well_col = "well",
                              standards = NULL, std_response_var = response_var,
                              min_pairs = 5L) {
  out <- list(floor = NA_real_, blank_sd = NA_real_, n_pairs = 0L, n_blanks = 0L,
              n_excluded = 0L, n_curves = 0L, k = k)
  if (is.null(blanks) || !is.data.frame(blanks) || !nrow(blanks) ||
      !all(c(response_var, curve_col) %in% names(blanks))) return(out)
  b <- blanks
  if (include_col %in% names(b)) b <- b[b[[include_col]] %in% TRUE, , drop = FALSE]
  if (!is.null(well_col) && well_col %in% names(b))
    b <- b[!duplicated(b[c(curve_col, well_col)]), , drop = FALSE]
  y <- suppressWarnings(as.numeric(b[[response_var]]))
  ok <- is.finite(y)
  y <- y[ok]; g <- as.character(b[[curve_col]])[ok]
  if (!length(y)) return(out)
  if (is.data.frame(standards) && nrow(standards) &&
      all(c(std_response_var, curve_col) %in% names(standards))) {
    s <- standards
    if (include_col %in% names(s)) s <- s[s[[include_col]] %in% TRUE, , drop = FALSE]
    sy <- suppressWarnings(as.numeric(s[[std_response_var]]))
    sg <- as.character(s[[curve_col]])[is.finite(sy)]
    sy <- sy[is.finite(sy)]
    lowest <- if (length(sy)) tapply(sy, sg, min) else numeric(0)
    lo <- unname(lowest[g])
    drop <- !is.na(lo) & y >= lo
    out$n_excluded <- as.integer(sum(drop))
    y <- y[!drop]; g <- g[!drop]
  }
  d <- unlist(lapply(split(y, g), function(v)
    if (length(v) >= 2L) abs(utils::combn(v, 2L, diff)) else NULL), use.names = FALSE)
  out$n_blanks <- length(y)
  out$n_curves <- sum(lengths(split(y, g)) >= 2L)
  out$n_pairs  <- length(d)
  if (length(d) < min_pairs) return(out)
  out$blank_sd <- stats::median(d) / (sqrt(2) * stats::qnorm(0.75))
  if (out$blank_sd > 0) out$floor <- k * out$blank_sd
  out
}
