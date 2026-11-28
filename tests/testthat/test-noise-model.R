# Additive + proportional noise model (curveRfreq 0.6.0) and the shared
# response adjustment. Origin: ELISA project 118 (absorbance; log vs linear
# LLOQ/ULOQ trade-off from constant noise on either scale).

sim_absorbance <- function(n_plates = 6, sigma_add = 0.008, cv = 0.06, seed = 118) {
  set.seed(seed)
  conc <- 1000 / 3^(0:9)
  do.call(rbind, lapply(seq_len(n_plates), function(p) {
    mu <- 0.05 + (2.8 - 0.05) / (1 + (conc / (8 * 1.1^p))^-1.1)
    od <- mu + rnorm(length(mu), 0, sqrt(sigma_add^2 + (cv * mu)^2))
    data.frame(curve_id = p, plate = p, dilution = 1000 / conc, od = od, included = TRUE)
  }))
}
prep <- function(sim, adj = NULL, is_log_response = TRUE) {
  curveRcore::preprocess_standards(sim, antigen_settings = list(standard_curve_concentration = 1000),
                                   response_variable = "od", independent_variable = "concentration",
                                   is_log_response = is_log_response, is_log_independent = TRUE,
                                   apply_prozone = FALSE, response_adjustment = adj)
}
smp <- data.frame(curve_id = 1:6, sampleid = paste0("s", 1:6), dilution = 1,
                  od = c(-0.003, 0.02, 0.2, 0.8, 1.6, 2.4), included = TRUE)

test_that("constant noise keeps the stats::AIC / logLik of the unweighted fit", {
  d <- data.frame(x = 1:20)
  set.seed(1); d$y <- 2 * exp(-0.2 * d$x) + rnorm(20, 0, 0.01)
  f <- minpack.lm::nlsLM(y ~ A * exp(-k * x), data = d, start = list(A = 1, k = 0.1))
  ic <- ensemble_ic(f)
  expect_equal(ic$aic, stats::AIC(f))
  expect_equal(ic$log_lik, as.numeric(stats::logLik(f)))
  # add_prop: Gaussian likelihood with noise_sd() at the fitted means.
  nz <- list(noise_model = "add_prop", sigma_add = 0.01, cv = 0.05, is_log_response = FALSE)
  ic2 <- ensemble_ic(f, nz)
  sd <- curveRcore::noise_sd(fitted(f), "add_prop", sigma_add = 0.01, cv = 0.05,
                             is_log_response = FALSE)
  expect_equal(ic2$log_lik, sum(dnorm(d$y - fitted(f), 0, sd, log = TRUE)))
  expect_equal(ic2$aic, -2 * ic2$log_lik + 2 * 2)
})

test_that("per-sample noise draws reproduce the scalar draws when all SDs are equal", {
  P <- matrix(c(-1.3, 0.5, 1, 0.45), nrow = 3, ncol = 4, byrow = TRUE,
              dimnames = list(NULL, c("a", "b", "c", "d")))
  fns <- curveRcore::make_inv_and_grad_fixed("logistic4")
  y <- c(-1, -0.5, 0)
  x1 <- .mc_conc_draws(y, P, fns, NULL, 0.02, 5, TRUE)
  x2 <- .mc_conc_draws(y, P, fns, NULL, rep(0.02, 3), 5, TRUE)
  expect_identical(x1, x2)
})

test_that("pooled noise terms are recovered from simulated absorbance (log response)", {
  # cv is well determined; sigma_add only by the lowest standards (wide bounds).
  for (lg in c(TRUE, FALSE)) {
    sim <- sim_absorbance(n_plates = 12, seed = 8)
    pp  <- prep(sim, is_log_response = lg)
    nz  <- estimate_group_noise(pp$data, "od", model_names = c("logistic4", "gompertz4"),
                                is_log_response = lg)
    expect_true(nz$converged)
    expect_equal(nz$n_plates, 12L)
    expect_gt(nz$cv, 0.045); expect_lt(nz$cv, 0.085)
    expect_lt(nz$sigma_add, 0.03)
  }
})

test_that("add_prop multiplate fit: pooled terms, weighted fits, adjusted samples", {
  sim <- sim_absorbance()
  adj <- curveRcore::compute_response_adjustment(sim, "od", TRUE, samples = smp)
  expect_equal(adj$offset, 0.004)
  pp  <- prep(sim, adj)
  res <- fit_calibration_freq_multiplate(pp$data, samples = smp, response_var = "od",
                                         model_names = c("logistic4", "gompertz4"),
                                         std_curve_conc = 1000, noise_model = "add_prop",
                                         response_adjustment = pp$response_adjustment,
                                         interval_seed = 3)
  expect_identical(res$meta$noise_model, "add_prop")
  expect_equal(res$meta$response_offset, 0.004)
  np <- res$meta$noise_params
  cr <- res$plates[["1"]]
  best <- cr$selection$best_model_name
  ens  <- cr$ensemble[[best]]
  expect_true(ens$converged)
  terms <- ens$parameters$term
  expect_true(all(c("sigma_add", "cv") %in% terms))
  expect_false("sigma_resid" %in% terms)
  expect_equal(ens$parameters$estimate[terms == "cv"], np$cv)
  expect_identical(cr$meta$noise_model, "add_prop")
  # Every plate uses the same pooled terms.
  cvs <- vapply(res$plates, function(p) {
    e <- p$ensemble[[p$selection$best_model_name]]
    e$parameters$estimate[e$parameters$term == "cv"]
  }, numeric(1))
  expect_true(all(cvs == np$cv))
  # The fit was weighted: its residual SE is a scale factor near 1, not a
  # log10-response SD (~0.02 here).
  expect_gt(summary(ens$raw_fit)$sigma, 0.3)
  expect_lt(summary(ens$raw_fit)$sigma, 3)
  # Samples on the standards' axis: the negative well sits delta above zero.
  expect_equal(cr$samples$observed_response_fit, log10(-0.003 + 0.004))
  expect_true(all(is.finite(cr$grid$pcov)))
})

test_that("add_prop gives a wider usable range than constant noise on absorbance", {
  sim <- sim_absorbance(sigma_add = 0.01, cv = 0.05, seed = 7)
  fit_rng <- function(is_log, nm) {
    pp <- prep(sim, is_log_response = is_log)
    r  <- fit_calibration_freq_multiplate(pp$data, response_var = "od",
                                          model_names = "logistic4",
                                          is_log_response = is_log,
                                          std_curve_conc = 1000, noise_model = nm)
    lo <- vapply(r$plates, function(p) p$selection$assessments$logistic4$lloq %||% NA_real_, 0)
    hi <- vapply(r$plates, function(p) p$selection$assessments$logistic4$uloq %||% NA_real_, 0)
    c(lloq = stats::median(lo, na.rm = TRUE), uloq = stats::median(hi, na.rm = TRUE))
  }
  lin_c <- fit_rng(FALSE, "constant")
  lin_a <- fit_rng(FALSE, "add_prop")
  # On the raw scale constant noise over-weights the top: add_prop lowers the LLOQ.
  expect_lt(lin_a[["lloq"]], lin_c[["lloq"]])
})

test_that("constant noise is unchanged by the new arguments", {
  sim <- sim_absorbance(n_plates = 2)
  pp  <- prep(sim)
  a <- fit_calibration_freq_multiplate(pp$data, response_var = "od", model_names = "logistic4",
                                       std_curve_conc = 1000, interval_seed = 1)
  b <- fit_calibration_freq_multiplate(pp$data, response_var = "od", model_names = "logistic4",
                                       std_curve_conc = 1000, interval_seed = 1,
                                       noise_model = "constant")
  expect_equal(a$plates[["1"]]$ensemble$logistic4$parameters,
               b$plates[["1"]]$ensemble$logistic4$parameters)
  expect_true("sigma_resid" %in% a$plates[["1"]]$ensemble$logistic4$parameters$term)
  expect_equal(a$plates[["1"]]$grid$pcov, b$plates[["1"]]$grid$pcov)
  expect_error(fit_calibration_freq_multiplate(pp$data, response_var = "od",
                                               std_curve_conc = 1000, noise_model = "power"),
               "noise_model")
})

test_that("blank floor: robust within-plate spread; plate shifts and duplicates ignored", {
  b <- data.frame(curve_id = rep(1:3, each = 4), well = rep(c("A", "B", "C", "D"), 3),
                  od = c(0.01, 0.02, 0.03, 0.04) + rep(c(0, 0.5, 1), each = 4),
                  included = TRUE)
  f <- blank_noise_floor(b, "od")
  # pairwise |differences| within a plate: 0.01 x3, 0.02 x2, 0.03 x1 -> median 0.015
  expect_equal(f$blank_sd, 0.015 / (sqrt(2) * qnorm(0.75)))   # shifts of 0.5 do not count
  expect_equal(f$floor, 0.5 * f$blank_sd)
  expect_equal(f$n_pairs, 18L)
  # a repeated (curve, well) row (one blank listed under two sources) counts once
  expect_equal(blank_noise_floor(rbind(b, b[1, ]), "od")$n_pairs, 18L)
  # masked rows are left out; too few pairs -> no floor
  b$included[b$curve_id > 1] <- FALSE
  expect_equal(blank_noise_floor(b, "od")$n_pairs, 6L)
  expect_true(is.na(blank_noise_floor(b[1:3, ], "od")$floor))   # 3 pairs < 5
  expect_true(is.na(blank_noise_floor(NULL, "od")$floor))
})

test_that("blank floor: one bad blank per plate does not set it; blanks with signal are left out", {
  set.seed(4)
  n <- 30   # plates, two blanks each, true blank SD 0.005
  b <- data.frame(curve_id = rep(1:n, each = 2), well = rep(c("A", "B"), n),
                  od = 0.05 + rnorm(2 * n, 0, 0.005), included = TRUE)
  clean <- blank_noise_floor(b, "od")$blank_sd
  expect_gt(clean, 0.003); expect_lt(clean, 0.008)
  # one well of a third of the plates carries signal (0.3-2 OD), as on project 118
  bad <- b; hit <- seq(1, 2 * n, by = 6)
  bad$od[hit] <- runif(length(hit), 0.3, 2)
  plain_sd <- sqrt(mean(tapply(bad$od, bad$curve_id, var)))
  expect_gt(plain_sd, 0.1)                                    # the old estimate: 20x too big
  expect_lt(blank_noise_floor(bad, "od")$blank_sd, 2 * clean)  # robust: barely moves
  # with the standards, wells at or above the plate's lowest standard are left out
  std <- data.frame(curve_id = rep(1:n, each = 3), od = rep(c(0.09, 0.5, 2.5), n), included = TRUE)
  f <- blank_noise_floor(bad, "od", standards = std)
  expect_equal(f$n_excluded, length(hit))
  expect_equal(f$n_pairs, n - length(hit))
  expect_lt(abs(f$blank_sd - clean) / clean, 0.35)
  # all blanks above the lowest standard: no floor at all
  all_bad <- transform(b, od = od + 0.5)
  g <- blank_noise_floor(all_bad, "od", standards = std)
  expect_true(is.na(g$floor)); expect_equal(g$n_excluded, 2L * n)
})

test_that("noise fit leaves out outlying residuals; clean data unchanged", {
  set.seed(11)
  mu <- rep(seq(-1.2, 0.4, length.out = 10), 40)          # log10 OD, 400 residuals
  sd_true <- curveRcore::noise_sd(mu, "add_prop", sigma_add = 0.01, cv = 0.06, is_log_response = TRUE)
  r <- rnorm(length(mu), 0, sd_true)
  a <- curveRfreq:::.robust_noise_fit(r, mu, TRUE, tz = Inf)$est
  b <- curveRfreq:::.robust_noise_fit(r, mu, TRUE, tz = 3.5)
  expect_lt(abs(b$est$cv - a$cv) / a$cv, 0.02)            # Gaussian: trimming changes <2%
  expect_lte(b$n_trimmed, 2L)
  # 2% gross outliers (8 wells 10 SDs off)
  ro <- r; out <- seq(5, 400, by = 50); ro[out] <- ro[out] + 10 * sd_true[out]
  raw <- curveRfreq:::.robust_noise_fit(ro, mu, TRUE, tz = Inf)$est
  rob <- curveRfreq:::.robust_noise_fit(ro, mu, TRUE, tz = 3.5)
  expect_gt(raw$cv, 1.5 * a$cv)                            # plain ML: inflated
  expect_lt(abs(rob$est$cv - a$cv) / a$cv, 0.1)            # robust: back near the clean value
  expect_equal(rob$n_trimmed, length(out))
})

test_that("the floor only acts when the standards put sigma_add below it", {
  sim <- sim_absorbance(n_plates = 6, seed = 8)
  pp  <- prep(sim)
  base <- estimate_group_noise(pp$data, "od", model_names = "logistic4")
  expect_false(base$floor_applied); expect_true(is.na(base$sigma_add_floor))
  low <- estimate_group_noise(pp$data, "od", model_names = "logistic4",
                              sigma_add_floor = base$sigma_add / 100)
  expect_false(low$floor_applied)
  expect_equal(low$sigma_add, base$sigma_add)
  high <- estimate_group_noise(pp$data, "od", model_names = "logistic4", sigma_add_floor = 0.05)
  expect_true(high$floor_applied)
  expect_equal(high$sigma_add, 0.05)
  expect_lt(high$sigma_add_unfloored, 0.05)
  # recorded with a multiplate fit
  res <- fit_calibration_freq_multiplate(pp$data, response_var = "od", model_names = "logistic4",
                                         std_curve_conc = 1000, noise_model = "add_prop",
                                         sigma_add_floor = 0.05, interval_seed = 1)
  expect_true(res$meta$noise_params$floor_applied)
  expect_equal(res$meta$noise_params$sigma_add_floor, 0.05)
  cr <- res$plates[[1]]
  e  <- cr$ensemble[[cr$selection$best_model_name]]
  expect_equal(e$parameters$estimate[e$parameters$term == "sigma_add"], 0.05)
})
