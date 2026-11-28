# ---- fit_one_plate.R — Fit an ensemble of NLS models for one plate
#
# The heart of curveRfreq. For each model in the ensemble, tries multiple
# starting values via minpack.lm::nlsLM, keeps the best by AIC, and
# falls back to relaxed bounds or port algorithm for low-signal data.
# -----

#' Fit Ensemble of NLS Models for One Plate
#'
#' Fits each model in the ensemble using multi-start Levenberg-Marquardt
#' NLS, returning the best fit per model (by AIC). Handles convergence
#' failures gracefully — a model that fails to converge gets
#' `converged = FALSE` in the output.
#'
#' @param data Data frame of preprocessed standards (already transformed
#'   by [curveRcore::preprocess_standards()]).
#' @param formulas Named list of formula objects from [build_nls_formulas()].
#' @param model_constraints Named list from [compute_model_constraints()].
#' @param start_lists Named list from [generate_start_lists()].
#' @param noise List or NULL. `NULL` (default) fits unweighted (constant noise
#'   on the fitting scale). A list `noise_model = "add_prop"`, `sigma_add`,
#'   `cv`, `is_log_response` fits each model by iteratively reweighted least
#'   squares: weights `1 / noise_sd(mu)^2` from the model's own fitted means
#'   ([curveRcore::noise_sd()]), refitted until the coefficients settle (at most
#'   `max_irls` refits). AIC/BIC then come from the Gaussian likelihood with
#'   those SDs (see [ensemble_ic()]).
#' @param max_irls Integer. Maximum reweighting refits per model. Default 5.
#' @param verbose Logical.
#'
#' @return A named list (one element per model) of lists with:
#'   \describe{
#'     \item{model_name}{Character.}
#'     \item{converged}{Logical.}
#'     \item{fit}{The `nlsLM` object, or NULL.}
#'     \item{aic}{Numeric (Inf if failed).}
#'     \item{bic, log_lik}{Numeric (NA if failed).}
#'     \item{weights}{Final weights (NULL when unweighted).}
#'     \item{data}{The data used for fitting.}
#'   }
#'
#' @export
fit_ensemble_nls <- function(data, formulas, model_constraints,
                             start_lists, noise = NULL, max_irls = 5L,
                             verbose = FALSE) {

  profile <- attr(model_constraints, "constraint_profile")
  is_low  <- !is.null(profile) && profile$scale_class == "low"

  results <- list()

  for (nm in names(formulas)) {
    lo     <- model_constraints[[nm]]$lower
    hi     <- model_constraints[[nm]]$upper
    starts <- start_lists[[nm]]

    if (verbose) message("\n Trying model: ", nm)

    best_fit <- NULL
    best_aic <- Inf

    # Additive + proportional noise: the multi-start is weighted from the start,
    # with first-pass weights from the OBSERVED responses (an unweighted fit can
    # settle in a poor local optimum at the low end, which would then set the
    # weights). .irls_refit() below reweights from the fitted means. nlsLM
    # evaluates `weights` in `data`, so they go in as a column.
    fit_data <- data
    if (!is.null(noise)) {
      fit_data$.irls_w <- .noise_weights(eval(formulas[[nm]][[2]], data), noise)
    }

    # Primary: multi-start nlsLM
    for (sl in starts) {
      fit <- tryCatch(
        if (is.null(noise)) minpack.lm::nlsLM(
          formula = formulas[[nm]],
          data    = data,
          start   = sl,
          lower   = lo,
          upper   = hi,
          control = minpack.lm::nls.lm.control(
            maxiter = if (is_low) 200 else 100,
            ftol    = if (is_low) 1e-8 else 1e-6,
            ptol    = if (is_low) 1e-8 else 1e-6
          )
        ) else minpack.lm::nlsLM(
          formula = formulas[[nm]],
          data    = fit_data,
          start   = sl,
          lower   = lo,
          upper   = hi,
          weights = .irls_w,
          control = minpack.lm::nls.lm.control(
            maxiter = if (is_low) 200 else 100,
            ftol    = if (is_low) 1e-8 else 1e-6,
            ptol    = if (is_low) 1e-8 else 1e-6
          )
        ),
        error = function(e) NULL
      )
      if (!is.null(fit)) {
        a <- tryCatch(stats::AIC(fit), error = function(e) Inf)
        if (is.finite(a) && a < best_aic) {
          best_aic <- a
          best_fit <- fit
        }
      }
    }

    # Fallback 1: relaxed bounds (50% wider)
    if (is.null(best_fit) && is_low) {
      if (verbose) message("  [fallback-1] Relaxing bounds for ", nm)
      r_lo <- lo - 0.5 * abs(lo)
      r_hi <- hi + 0.5 * abs(hi)
      if ("b" %in% names(r_lo)) r_lo["b"] <- max(r_lo["b"], 1e-6)
      mid <- as.list((r_lo + r_hi) / 2)
      best_fit <- tryCatch(
        minpack.lm::nlsLM(
          formula = formulas[[nm]], data = data,
          start = mid, lower = r_lo, upper = r_hi,
          control = minpack.lm::nls.lm.control(
            maxiter = 300, ftol = 1e-10, ptol = 1e-10)
        ),
        error = function(e) NULL
      )
    }

    # Fallback 2: base R nls port algorithm
    if (is.null(best_fit) && is_low) {
      if (verbose) message("  [fallback-2] Trying port algorithm for ", nm)
      mid <- as.list((lo + hi) / 2)
      best_fit <- tryCatch(
        stats::nls(
          formula = formulas[[nm]], data = data,
          start = mid, algorithm = "port",
          lower = lo, upper = hi,
          control = stats::nls.control(maxiter = 200, tol = 1e-6)
        ),
        error = function(e) NULL
      )
    }

    # Additive + proportional noise: reweight from the model's fitted means.
    w_final <- NULL
    if (!is.null(best_fit) && !is.null(noise)) {
      ir <- .irls_refit(best_fit, formulas[[nm]], data, lo, hi, noise, max_irls)
      best_fit <- ir$fit
      w_final  <- ir$weights
    }

    converged <- !is.null(best_fit)
    ic <- if (converged) ensemble_ic(best_fit, noise) else
      list(aic = Inf, bic = NA_real_, log_lik = NA_real_)
    if (converged) {
      best_aic <- ic$aic
      if (verbose) message("  \u2713 ", nm, " converged (AIC=", round(best_aic, 2), ")")
    } else {
      if (verbose) message("  \u2717 ", nm, " failed to converge")
    }

    results[[nm]] <- list(
      model_name = nm,
      converged  = converged,
      fit        = best_fit,
      aic        = best_aic,
      bic        = ic$bic,
      log_lik    = ic$log_lik,
      weights    = w_final,
      data       = data
    )
  }

  results
}


# Unweighted residuals and fitted means of an nls fit (fitting scale).
.fit_resid <- function(fit) {
  mu <- as.numeric(stats::fitted(fit))
  list(resid = as.numeric(fit$m$lhs()) - mu, mu = mu)
}

# Weights 1 / sigma(mu)^2 of the additive + proportional model.
.noise_weights <- function(mu, noise) {
  s <- curveRcore::noise_sd(mu, "add_prop", sigma_add = noise$sigma_add,
                            cv = noise$cv, is_log_response = noise$is_log_response)
  w <- 1 / s^2
  w[!is.finite(w) | w <= 0] <- min(w[is.finite(w) & w > 0], 1)
  w
}

# Iteratively reweighted refit of one model from its unweighted fit. Keeps the
# last fit that succeeded; stops when the coefficients change by < 1e-6
# (relative) or after max_irls refits.
.irls_refit <- function(fit, formula, data, lo, hi, noise, max_irls = 5L) {
  w <- NULL
  for (k in seq_len(max_irls)) {
    w_new <- .noise_weights(.fit_resid(fit)$mu, noise)
    th0   <- stats::coef(fit)
    # nlsLM evaluates `weights` in `data` / the formula's environment (built in
    # curveRcore), not here: pass them as a column.
    dw <- data
    dw$.irls_w <- w_new
    f2 <- tryCatch(
      minpack.lm::nlsLM(formula = formula, data = dw, start = as.list(th0),
                        lower = lo, upper = hi, weights = .irls_w,
                        control = minpack.lm::nls.lm.control(maxiter = 200,
                                                             ftol = 1e-8, ptol = 1e-8)),
      error = function(e) NULL)
    if (is.null(f2)) break
    fit <- f2; w <- w_new
    if (max(abs(stats::coef(fit) - th0) / pmax(abs(th0), 1e-8)) < 1e-6) break
  }
  list(fit = fit, weights = w)
}


#' Information Criteria of an Ensemble Fit
#'
#' Constant noise (`noise = NULL`): the usual `stats::AIC()`, `stats::BIC()`
#' and `stats::logLik()` of the unweighted fit (residual SD estimated, so it
#' counts as a parameter). Additive + proportional noise: the Gaussian
#' log-likelihood of the unweighted residuals with SD
#' [curveRcore::noise_sd()] at each fitted mean. The noise terms are shared by
#' every model and plate of the fit group, so they are not counted; the
#' penalty counts the curve parameters only. Either way all models of one
#' curve are compared on the same likelihood.
#'
#' @param fit An `nls` fit.
#' @param noise NULL or the `add_prop` noise list (see [fit_ensemble_nls()]).
#' @return List `aic`, `bic`, `log_lik`.
#' @export
ensemble_ic <- function(fit, noise = NULL) {
  if (is.null(noise)) {
    return(list(aic     = tryCatch(stats::AIC(fit), error = function(e) Inf),
                bic     = tryCatch(stats::BIC(fit), error = function(e) NA_real_),
                log_lik = tryCatch(as.numeric(stats::logLik(fit)), error = function(e) NA_real_)))
  }
  r  <- .fit_resid(fit)
  sd <- curveRcore::noise_sd(r$mu, "add_prop", sigma_add = noise$sigma_add,
                             cv = noise$cv, is_log_response = noise$is_log_response)
  ll <- sum(stats::dnorm(r$resid, 0, sd, log = TRUE))
  k  <- length(stats::coef(fit))
  n  <- length(r$resid)
  list(aic = -2 * ll + 2 * k, bic = -2 * ll + log(n) * k, log_lik = ll)
}


#' Summarise Ensemble Fit Statistics
#'
#' Extracts AIC, BIC, RSS, df, and convergence status for each model.
#'
#' @param ensemble Output of [fit_ensemble_nls()].
#'
#' @return Data frame with one row per model.
#' @export
summarise_ensemble <- function(ensemble) {
  rows <- lapply(ensemble, function(e) {
    if (!e$converged) {
      return(data.frame(model = e$model_name, converged = FALSE,
                        rss = NA_real_, df_resid = NA_integer_,
                        n_params = NA_integer_, aic = NA_real_,
                        bic = NA_real_, stringsAsFactors = FALSE))
    }
    fit <- e$fit
    rss <- sum(stats::residuals(fit)^2)
    data.frame(
      model    = e$model_name,
      converged = TRUE,
      rss       = rss,
      df_resid  = stats::df.residual(fit),
      n_params  = length(stats::coef(fit)),
      aic       = e$aic %||% stats::AIC(fit),
      bic       = e$bic %||% stats::BIC(fit),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
