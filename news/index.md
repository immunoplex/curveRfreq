# Changelog

## curveRfreq 0.6.2

- Requires curveRcore \>= 0.9.0, which adds hook (prozone) detection and
  masking (`preprocess_standards(hook_handling = "mask")`). Masking
  happens upstream of the fit, so the engine receives the masked
  standards and needs no logic change. Existing calls (`hook_handling`
  unset) behave as before.

## curveRfreq 0.6.1

Found by the ELISA project 118 refit with 0.6.0: on real absorbance data
the pooled noise terms could be far too large.

- **Robust blank floor.**
  [`blank_noise_floor()`](https://immunoplex.github.io/curveRfreq/reference/blank_noise_floor.md)
  estimated the blank spread with a plain pooled SD, so one bad blank
  per plate set it (project 118: `sigma_add` raised from 0.06 to 0.26
  OD, no usable range left). It now
  - uses the median of the within-plate pairwise differences, scaled to
    an SD;
  - leaves out blank wells at or above their plate’s lowest included
    standard, when `standards` is given (they carry signal and cannot be
    background);
  - needs at least `min_pairs` (5) blank pairs, otherwise gives no
    floor. `min_df` is replaced by `min_pairs`; the result reports
    `n_pairs` and `n_excluded`.
- **Outlying standards no longer set the noise terms.**
  [`estimate_group_noise()`](https://immunoplex.github.io/curveRfreq/reference/estimate_group_noise.md)
  leaves residuals beyond `trim_z` (3.5) noise SDs out of the noise fit
  and rescales for the truncation, so clean Gaussian data are unchanged.
  On project 118 (`ELISAdup_*`) 8-13 of ~700 residuals had doubled `cv`
  (0.18-0.25); it is now 0.085-0.088, in line with the Bayesian fit, and
  the usable plates rise from 0-7 to 37 of 38. `noise_params` records
  `n_trimmed`.

## curveRfreq 0.6.0

Origin: ELISA project 118 (absorbance). With constant noise the usable
range depends on the response scale: on log10 the low end is
over-trusted (LLOQ too optimistic, ULOQ too low); on the raw scale the
low end is under-weighted (LLOQ rises; “losing the low responses”).

- **Additive + proportional noise model.**
  [`fit_calibration_freq()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq.md)
  and
  [`fit_calibration_freq_multiplate()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq_multiplate.md)
  gain `noise_model`: `"constant"` (default; unweighted, unchanged) or
  `"add_prop"`, `sigma_raw^2 = sigma_add^2 + (cv * mu)^2` on the raw
  mean
  ([`curveRcore::noise_sd()`](https://immunoplex.github.io/curveRcore/reference/noise_sd.html),
  delta method on a log10 response).
  - `sigma_add` and `cv` are pooled across the curves of the multiplate
    fit by the new
    [`estimate_group_noise()`](https://immunoplex.github.io/curveRfreq/reference/estimate_group_noise.md):
    weighted ensemble fits and a pooled maximum-likelihood fit of the
    noise terms alternate (damped; converged when the implied SD changes
    by \< 5%; at most 5 rounds). The first round uses a mostly
    proportional guess rather than an unweighted fit.
  - `sigma_add` is learned mainly from the lowest standards and can
    collapse towards 0 (about a quarter of simulated groups), which
    over-weights the lowest standards. New
    [`blank_noise_floor()`](https://immunoplex.github.io/curveRfreq/reference/blank_noise_floor.md)
    gives k (default 0.5) times the pooled within-plate SD of the raw
    blank wells; pass it as `sigma_add_floor` (multiplate and
    single-curve fits, and
    [`estimate_group_noise()`](https://immunoplex.github.io/curveRfreq/reference/estimate_group_noise.md)).
    It acts only when the standards alone would put `sigma_add` below
    it; the blanks stay out of the fit. `meta$noise_params` records
    `sigma_add_floor`, `floor_applied` and `sigma_add_unfloored`.
  - Each model is fitted by iteratively reweighted least squares
    (`fit_ensemble_nls(noise = )`); the multi-start is weighted from the
    start.
  - AIC/BIC come from the Gaussian likelihood with those SDs (new
    [`ensemble_ic()`](https://immunoplex.github.io/curveRfreq/reference/ensemble_ic.md)),
    so models of one curve stay comparable.
  - The precision profile and the samples use the SD at each response.
  - The parameters carry `sigma_add` and `cv` instead of `sigma_resid`;
    `meta$noise_model` and `meta$noise_params` record them.
  - On simulated absorbance (12 plates, sigma_add 0.01, cv 5%), log and
    linear fits now agree: median LLOQ/ULOQ 0.54/40 (log) and 0.43/50
    (linear), against 0.22/21 and 2.8/79 with constant noise.
- **Samples share the standards’ response axis.**
  [`fit_calibration_freq()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq.md),
  the multiplate wrapper and
  [`predict_samples_freq()`](https://immunoplex.github.io/curveRfreq/reference/predict_samples_freq.md)
  gain `response_adjustment`
  ([`curveRcore::compute_response_adjustment()`](https://immunoplex.github.io/curveRcore/reference/compute_response_adjustment.html)),
  so samples get the standards’ blank value and offset for values \<= 0
  instead of a floor at 1e-6. `meta$response_offset` records the offset.
- [`predict_grid_freq()`](https://immunoplex.github.io/curveRfreq/reference/predict_grid_freq.md)
  and
  [`predict_samples_freq()`](https://immunoplex.github.io/curveRfreq/reference/predict_samples_freq.md)
  gain `noise`.
- Constant noise reproduces 0.5.2 (reference test unchanged).
- Requires curveRcore 0.8.0.

## curveRfreq 0.5.2

- Tests only, no change to fitting or results.
  `test-reference-regression.R` compares the best model’s parameters
  with a snapshot made by curveRfreq 0.2.0 (2026-06-03), before the
  residual standard error was reported as an extra parameter row,
  `sigma_resid`. The test now compares the curve parameters with the
  snapshot exactly as before (they are unchanged to every digit) and
  checks `sigma_resid` against the fit’s own residual standard error.

## curveRfreq 0.5.1

- Maintenance release: no functional changes. Rebuilt and documented
  against curveRcore 0.5.2 (whose `getting-started` vignette now covers
  censoring and precision weights).

## curveRfreq 0.5.0

- **Predictive intervals and threshold probabilities for test samples.**
  [`predict_samples_freq()`](https://immunoplex.github.io/curveRfreq/reference/predict_samples_freq.md)
  adds `conc_q_lo` / `conc_q_med` / `conc_q_hi`, `p_below_lloq`,
  `p_above_uloq`, `p_below_cutoff`, `frac_draws_below_a` and
  `frac_draws_above_d` from a Monte Carlo predictive distribution (MVN
  parameter draws plus residual noise, out-of-range draws kept as
  censored, summarised by
  [`curveRcore::summarize_conc_draws()`](https://immunoplex.github.io/curveRcore/reference/summarize_conc_draws.html)).
  New arguments `decision_cutoff`, `n_interval_draws` (default 1000; 0
  disables) and `interval_seed` on
  [`fit_calibration_freq()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq.md)
  and
  [`fit_calibration_freq_multiplate()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq_multiplate.md)
  (curve `i` uses `interval_seed + i`). The global RNG stream is never
  changed. `se_concentration` / `pcov` are unchanged (delta method).
- **Parameter draws: one shared, named, persisted set.** The selected
  model’s MVN parameter draws are now drawn once per fit (named like
  `calib_param` terms, seeded via `interval_seed`, global RNG
  untouched), used for the samples’ predictive intervals, and stored in
  `$ensemble[[best]]$draws` **by default** – no longer only under
  `persist_draws` (which now only matters when `n_interval_draws = 0`).
  A fixed lower asymptote is recorded in
  `$ensemble[[best]]$draws_fixed`. With `sigma_resid` and the per-curve
  `$meta$interval_seed`, the stored draws reproduce the intervals
  exactly.
- **Bug fix:** `.mvn_draws()` dropped the parameter names
  ([`as.numeric()`](https://rdrr.io/r/base/numeric.html) ran before
  [`names()`](https://rdrr.io/r/base/names.html) was read), so persisted
  frequentist draws were labelled `p1, p2, ...` and could not be joined
  to `calib_param`.
- Requires `curveRcore (>= 0.5.0)`; new dependency `withr`.
- Vignette: corrected the `pcov_pass` and `final_concentration`
  descriptions.
- Known, pre-existing: `test-reference-regression.R` fails on the stored
  fixture, which predates the `sigma_resid` parameter row; regenerate
  the fixture.

## curveRfreq 0.4.3 (2026-09-26)

- **`summary_table()$converged` now means the selected model actually
  fitted.** It was `!is.na(selection$best_model_name)`, and the
  eligibility fallback in
  [`curveRcore::select_best_eligible()`](https://immunoplex.github.io/curveRcore/reference/select_best_eligible.html)
  always returns a name – so a plate on which no
  [`nls()`](https://rdrr.io/r/stats/nls.html) succeeded was still
  reported as converged. This was masked until now by a crash (below)
  that made the whole per-plate call fail and record the curve as failed
  for the wrong reason.
- **New additive `fallback` column** in
  [`summary_table()`](https://immunoplex.github.io/curveRfreq/reference/summary_table.md),
  recording whether the selection came from the eligibility fallback.
  “Fitted cleanly” and “fitted but passed no gate” were previously
  conflated; on real plates the latter is common.
- **Fixed three NULL-fit dereferences.**
  [`extract_best_parameters()`](https://immunoplex.github.io/curveRfreq/reference/extract_best_parameters.md)
  guarded the model *name* but not the fit and hit
  `summary(NULL)$coefficients`
  (`$ operator is invalid for atomic vectors`); the grid fallback and
  the sample path in `fit_calibration()` had the same shape and reached
  `vcov(NULL)`. All three now guard the fit, matching the check step 6a
  already performed.
- Validated across 1,706 plates / 119 antigen units in four studies: no
  convergence count changed, and the 3-level case that per-plate NLS
  genuinely cannot fit is now reported as clean non-convergence rather
  than a caught crash.

## curveRfreq 0.4.2

- Created a new pcov_gate_class and changed the basis for pcov_pass
  classifcations.

## curveRfreq 0.4.1

- Fix: predict_samples_freq() now gates pcov_pass on pcov_threshold (not
  cv_x_max), matching predict_grid_freq(). Previously frequentist test
  samples with pcov between pcov_threshold and cv_x_max were incorrectly
  marked pcov_pass = TRUE.

## curveRfreq 0.4.0 (2026-07-29)

- Lockstep version bump — **no functional changes**. Released so the
  curveR stack shares a version and the worker image can pin
  `curveRfreq@v0.4.0` for reproducible builds. Rebuilt/verified against
  curveRcore 0.4.0.

## curveRfreq 0.1.0

- Initial release.
- [`fit_calibration_freq()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq.md)
  — single-curve NLS calibration with multi-start Levenberg-Marquardt
  and AIC + eligibility-gate selection.
- [`fit_calibration_freq_multiplate()`](https://immunoplex.github.io/curveRfreq/reference/fit_calibration_freq_multiplate.md)
  — multi-curve wrapper that splits by `curve_id` and handles per-curve
  errors gracefully.
- Per-model precision grids: every converged model gets a full `pcov`
  profile, not just the selected best.
- Four eligibility gates: `at_bound`, `vcov_condition`, `rel_se`,
  `dynamic_range` — intercept unidentified models before AIC ranking.
- [`summary_table()`](https://immunoplex.github.io/curveRfreq/reference/summary_table.md)
  and
  [`collect_samples()`](https://immunoplex.github.io/curveRfreq/reference/collect_samples.md)
  for tidy extraction from multi-curve results.
- `bead_assay_example` synthetic dataset for two antigens × three
  plates.
