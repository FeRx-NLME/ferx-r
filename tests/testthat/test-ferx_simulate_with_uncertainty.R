
# ---- header from test-simulate-uncertainty.R ----
# Tests for ferx_simulate_with_uncertainty. The cached `warfarin_fit_cov()`
# helper provides a fit with `covariance = TRUE`; in CI's no-autodiff build
# the covariance step occasionally fails to converge with maxiter = 30 (same
# limitation as the existing tests in test-fit.R, which already use
# `skip_if(is.null(fit$cov_matrix), ...)`). The asymptotic happy-path tests
# below follow that pattern. SIR-path tests are gated on `sir_resamples`,
# which the fixture never populates, so the negative SIR test runs
# unconditionally.

cov_skip <- "covariance step did not converge — skipping"















test_that("ferx_simulate_with_uncertainty asymptotic returns a data frame", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex   <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 3L, n_sim_per_draw = 2L,
    method = "asymptotic", seed = 7L
  )
  expect_s3_class(sims, "data.frame")
})
test_that("asymptotic output has the expected columns and DRAW leads", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex   <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 3L, n_sim_per_draw = 2L,
    method = "asymptotic", seed = 7L
  )
  expect_true(all(c("DRAW", "SIM", "ID", "TIME", "IPRED", "DV_SIM") %in%
                    names(sims)))
  expect_identical(names(sims)[1], "DRAW")
})
test_that("DRAW spans 1..n_uncertainty_draws", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex   <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 4L, n_sim_per_draw = 1L,
    method = "asymptotic", seed = 11L
  )
  expect_equal(sort(unique(sims$DRAW)), 1L:4L)
})
test_that("SIM spans 1..n_sim_per_draw inside each draw", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex   <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 2L, n_sim_per_draw = 3L,
    method = "asymptotic", seed = 21L
  )
  for (d in unique(sims$DRAW)) {
    expect_equal(sort(unique(sims$SIM[sims$DRAW == d])), 1L:3L)
  }
})
test_that("row count is n_uncertainty_draws * n_sim_per_draw * n_obs", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex    <- ferx_example("warfarin")
  dat   <- read.csv(ex$data)
  n_obs <- sum(dat$EVID == 0, na.rm = TRUE)
  sims  <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 3L, n_sim_per_draw = 2L,
    method = "asymptotic", seed = 33L
  )
  expect_equal(nrow(sims), 3L * 2L * n_obs)
})
test_that("DV_SIM and IPRED are finite numerics with no NAs", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex   <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 2L, n_sim_per_draw = 1L,
    method = "asymptotic", seed = 41L
  )
  expect_true(is.numeric(sims$DV_SIM))
  expect_true(is.numeric(sims$IPRED))
  expect_true(all(is.finite(sims$DV_SIM)))
  expect_true(all(is.finite(sims$IPRED)))
})
test_that("same seed produces identical output (asymptotic)", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex    <- ferx_example("warfarin")
  sims1 <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 3L, n_sim_per_draw = 2L, seed = 42L
  )
  sims2 <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 3L, n_sim_per_draw = 2L, seed = 42L
  )
  expect_equal(sims1, sims2)
})
test_that("uncertainty-aware sims label each parameter draw and vary across them", {
  # Structural check on the uncertainty pipeline: the API contract says one
  # DRAW index per parameter set, and the engine must actually perturb state
  # between draws (theta and/or eta). A statistical IQR-widening claim was
  # tried here previously but is underpowered - parameter SEs contribute a
  # sub-percent share of total DV_SIM variance versus BSV + residual error,
  # so the directional comparison flips with Monte-Carlo noise.
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), cov_skip)
  ex <- ferx_example("warfarin")
  sims <- ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit,
    n_uncertainty_draws = 8L, n_sim_per_draw = 1L, seed = 1L
  )
  expect_true("DRAW" %in% names(sims))
  expect_equal(length(unique(sims$DRAW)), 8L)
  # At a single (ID, TIME), IPRED across DRAWs would be identical if the
  # uncertainty layer were a no-op (same theta, same eta seeds per draw).
  # A non-zero spread proves it perturbs at least one of them.
  first <- sims[sims$ID == sims$ID[1] & sims$TIME == sims$TIME[1], ]
  expect_gt(stats::sd(first$IPRED), 0)
})
test_that("asymptotic errors when covariance step was not run", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate_with_uncertainty(
      ex$model, ex$data, warfarin_fit(),
      n_uncertainty_draws = 2L, n_sim_per_draw = 1L,
      method = "asymptotic"
    ),
    "cov_matrix"
  )
})
test_that("SIR errors when no resamples are stored on the fit", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate_with_uncertainty(
      ex$model, ex$data, warfarin_fit_cov(),
      n_uncertainty_draws = 2L, n_sim_per_draw = 1L,
      method = "sir"
    ),
    "sir_resamples"
  )
})
test_that("ferx_simulate_with_uncertainty errors on missing model / data files", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate_with_uncertainty("no_such_model.ferx", ex$data, warfarin_fit_cov()),
    "file.exists"
  )
  expect_error(
    ferx_simulate_with_uncertainty(ex$model, "no_such_data.csv", warfarin_fit_cov()),
    "file.exists"
  )
})
test_that("n_uncertainty_draws < 1 raises an informative error", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate_with_uncertainty(
      ex$model, ex$data, warfarin_fit_cov(),
      n_uncertainty_draws = 0L, n_sim_per_draw = 1L
    ),
    "n_uncertainty_draws"
  )
})
test_that("n_sim_per_draw < 1 raises an informative error", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate_with_uncertainty(
      ex$model, ex$data, warfarin_fit_cov(),
      n_uncertainty_draws = 2L, n_sim_per_draw = 0L
    ),
    "n_sim_per_draw"
  )
})

# ---- header from test-simulate-validate.R ----
# Tests for the internal FFI-payload validators in simulate.R. These guard the
# shapes pulled out of a ferx_fit before handing them to the Rust simulator.

.validate_params      <- getFromNamespace("validate_fit_for_params",      "ferx")
.validate_uncertainty <- getFromNamespace("validate_fit_for_uncertainty", "ferx")










test_that("validate_fit_for_uncertainty (asymptotic) needs a non-empty cov matrix", {
  expect_error(.validate_uncertainty(list(cov_matrix = NULL), "asymptotic"),
               "cov_matrix` is empty")
})
test_that("validate_fit_for_uncertainty (asymptotic) requires a square cov matrix", {
  expect_error(
    .validate_uncertainty(list(cov_matrix = matrix(1:6, 2, 3)), "asymptotic"),
    "square matrix"
  )
})
test_that("validate_fit_for_uncertainty (asymptotic) flattens a valid cov matrix", {
  cov <- matrix(c(1, 0.2, 0.2, 1), 2, 2)
  out <- .validate_uncertainty(list(cov_matrix = cov), "asymptotic")
  expect_identical(out$cov_matrix_dim, 2L)
  expect_identical(out$cov_matrix_flat, as.numeric(t(cov)))
})
test_that("validate_fit_for_uncertainty (SIR) errors when resamples are empty", {
  expect_error(.validate_uncertainty(list(), "sir"), "sir_resamples` is empty")
})
test_that("validate_fit_for_uncertainty (SIR) names both calls that keep draws (#549)", {
  msg <- tryCatch(.validate_uncertainty(list(), "sir"),
                  error = conditionMessage)
  # ferx_sir() on the fit in hand: no re-fit needed.
  expect_match(msg, "ferx_sir(fit, sir_keep_samples = TRUE)", fixed = TRUE)
  # `sir` as ferx_fit()'s own argument - inside `settings` it is refused.
  expect_match(msg, "ferx_fit(..., sir = TRUE, settings = list(sir_keep_samples = TRUE))",
               fixed = TRUE)
  expect_no_match(msg, "re-fit", fixed = TRUE)
})
test_that("validate_fit_for_uncertainty (SIR) says whether SIR ran (#834)", {
  # No SIR on the fit: no `sir_settings` record.
  msg <- tryCatch(.validate_uncertainty(list(), "sir"),
                  error = conditionMessage)
  expect_match(msg, "SIR has not run on this fit", fixed = TRUE)
  expect_no_match(msg, "did not keep", fixed = TRUE)
  # SIR ran without `sir_keep_samples = TRUE`.
  msg <- tryCatch(.validate_uncertainty(
    list(sir_settings = list(keep_samples = FALSE)), "sir"),
    error = conditionMessage)
  expect_match(msg, "SIR did not keep its draws", fixed = TRUE)
  expect_no_match(msg, "has not run", fixed = TRUE)
  expect_match(msg, "ferx_sir(fit, sir_keep_samples = TRUE)", fixed = TRUE)
})
test_that("validate_fit_for_uncertainty (SIR) passes through resamples", {
  fit <- list(sir_resamples = c(1, 2, 3, 4), sir_resamples_n = 2L,
              sir_resamples_dim = 2L)
  out <- .validate_uncertainty(fit, "sir")
  expect_identical(out$sir_resamples_n, 2L)
  expect_identical(out$sir_resamples_flat, c(1, 2, 3, 4))
})

# ---- logit_probability draws (#373, ferx-core #1548) ----
# A `logit_probability` theta - used as inv_logit(logit(THETA_F) + ETA_F) -
# is drawn on the logit scale: centre logit(theta_hat), SD by the delta method
# (packed SD / (1 - theta_hat) for a log-packed theta). Before ferx-core #1548
# the draw was log-normal: 23% of it sat above 1, and was either rejected
# (upper bound 0.999: truncated, median pulled to ~0.72) or clamped to F = 1
# (upper bound above 1).
#
# The fixture fit pins every other parameter (packed SD 1e-6) and shrinks both
# omegas to the smallest variance the packed box allows, so within a draw every
# subject carries F almost exactly, and IPRED in the oral period is
# proportional to it (the IV dose carries F = 1). Dividing each draw's
# oral-period IPRED by a reference run at theta_hat recovers the drawn F.

# THETA_F and its packed (log-scale) SD, i.e. the relative SE, from a fit of the
# bundled bioavailability model to the bundled data before #878, which were
# oral-only: wide on purpose, so a log-normal draw would put a quarter of its
# mass above 1.
lp_est <- 0.7923592
lp_sd  <- 0.3136337

lp_oral_start <- 168 # the oral dose's TIME in the bundled crossover data

lp_fit <- function(sd_f = lp_sd) {
  theta <- c(TVCL = 5.7131442, TVV = 56.6724035, TVKA = 1.5000921,
             THETA_F = lp_est)
  # Packed layout: 4 thetas, 2 omega diagonals (log Cholesky), 1 sigma.
  pn  <- c(names(theta), "ETA_CL", "ETA_F", "PROP_ERR")
  cov <- diag(c(rep(1e-6, 3), sd_f, rep(1e-6, 3))^2)
  dimnames(cov) <- list(pn, pn)
  list(
    theta      = theta,
    omega      = diag(c(1e-5, 1e-5), 2, 2,
                      names = list(c("ETA_CL", "ETA_F"), c("ETA_CL", "ETA_F"))),
    sigma      = c(PROP_ERR = 0.15),
    cov_matrix = cov
  )
}

# The bundled model with THETA_F's upper bound replaced by `upper`.
lp_model <- function(upper) {
  ex  <- ferx_example("bioavailability")
  src <- readLines(ex$model, warn = FALSE)
  i   <- grep("theta THETA_F(", src, fixed = TRUE)
  src[i] <- sprintf("  theta THETA_F(0.70, 0.001, %s)", format(upper))
  path <- tempfile(fileext = ".ferx")
  writeLines(src, path)
  normalizePath(path)
}

# One drawn F per uncertainty draw.
lp_drawn_f <- function(model, n_draws = 400L) {
  ex  <- ferx_example("bioavailability")
  ref <- ferx_simulate_with_uncertainty(
    model, ex$data, lp_fit(sd_f = 1e-6),
    n_uncertainty_draws = 1L, n_sim_per_draw = 1L, seed = 3L
  )
  sims <- ferx_simulate_with_uncertainty(
    model, ex$data, lp_fit(),
    n_uncertainty_draws = n_draws, n_sim_per_draw = 1L, seed = 11L
  )
  keep <- ref$IPRED > 0 & ref$TIME >= lp_oral_start
  vapply(split(sims$IPRED, sims$DRAW), function(ipred) {
    lp_est * stats::median(ipred[keep] / ref$IPRED[keep])
  }, numeric(1))
}

expect_logit_normal_draws <- function(f) {
  expect_true(all(f > 0 & f < 1))
  # No point mass at F = 1: P(F > 0.99) is ~1.5% under the logit-normal draw,
  # >= 23% under the old log-normal one when the upper bound is above 1.
  expect_lt(mean(f > 0.99), 0.06)
  # Logit-normal: the median is theta_hat (the truncated draw's was ~0.72) ...
  expect_lt(abs(stats::median(f) - lp_est), 0.04)
  # ... and the logit-scale IQR is 2 * qnorm(0.75) * the delta-method SD.
  y   <- stats::qlogis(f)
  iqr <- unname(diff(stats::quantile(y, c(0.25, 0.75))))
  expect_equal(iqr, 2 * stats::qnorm(0.75) * lp_sd / (1 - lp_est),
               tolerance = 0.15)
}

test_that("asymptotic logit_probability draws are logit-normal (upper 0.999)", {
  ex <- ferx_example("bioavailability")
  expect_logit_normal_draws(lp_drawn_f(ex$model))
})

test_that("asymptotic logit_probability draws are logit-normal (upper above 1)", {
  expect_logit_normal_draws(lp_drawn_f(lp_model(5)))
})

# -- ferx-core #1485: skipped draws are one coded warning, flip-flop refusals --
#
# Twin-less closed forms (the inert `[scaling]` block declines the ODE twin):
# the engine's own fixtures (src/api/tests/simulate_with_uncertainty_tests.rs).
#
# Inverse Gaussian with CV2 = 1 / (2 * (NTR + 1)), which puts its abscissa
# 1 / (2 * MTT * CV2) at what was transit's KTR = (NTR + 1) / MTT = 0.2 (a
# transit model has no flip-flop regime since ferx-core #3258): ke = CL/V =
# 0.125 at TVCL = 0.5, so in-domain; a wide log-TVCL variance sends some draws
# past it. TVCL = 1 puts the point estimate itself in the flip-flop regime.
ff_model <- function(tvcl = 0.5, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".ferx", .local_envir = env)
  writeLines(c(
    "[parameters]",
    sprintf("  theta TVCL(%s, 0.001, 50.0)", format(tvcl)),
    "  theta TVV(4.0, 0.1, 500.0)",
    "  theta TVNTR(3.0, 0.0, 20.0)",
    "  theta TVMTT(20.0, 0.05, 200.0)",
    "  omega ETA_CL ~ 0.09",
    "  sigma PROP ~ 0.01 (sd)",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V = TVV",
    "  CV2 = 1 / (2 * (TVNTR + 1))",
    "  MTT = TVMTT",
    "[structural_model]",
    "  pk one_cpt_ig(cl=CL, v=V, mat=MTT, cv2=CV2)",
    "[scaling]",
    "  obs_scale = 1",
    "[error_model]",
    "  DV ~ proportional(PROP)"
  ), path)
  normalizePath(path)
}

# Inverse Gaussian: at TVCL = 50, ke = 1 is past 1 / (2 * MAT * CV2) = 0.833.
ig_model <- function(tvcl = 50, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".ferx", .local_envir = env)
  writeLines(c(
    "[parameters]",
    sprintf("  theta TVCL(%s, 0.1, 100.0)", format(tvcl)),
    "  theta TVV(50.0, 5.0, 500.0)",
    "  theta TVMAT(2.0, 0.05, 24.0)",
    "  theta TVCV2(0.3, 0.001, 10.0)",
    "  omega ETA_CL ~ 0.09",
    "  sigma PROP ~ 0.15 (sd)",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V = TVV",
    "  MAT = TVMAT",
    "  CV2 = TVCV2",
    "[structural_model]",
    "  pk one_cpt_ig(cl=CL, v=V, mat=MAT, cv2=CV2)",
    "[scaling]",
    "  obs_scale = 1",
    "[error_model]",
    "  DV ~ proportional(PROP)"
  ), path)
  normalizePath(path)
}

ff_data <- function(env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".csv", .local_envir = env)
  write.csv(data.frame(
    ID   = rep(1:2, each = 4),
    TIME = rep(c(0, 1, 2, 3), 2),
    DV   = rep(c(0, 30, 22, 16), 2),
    EVID = rep(c(1, 0, 0, 0), 2),
    AMT  = rep(c(100, 0, 0, 0), 2),
    CMT  = 1,
    MDV  = rep(c(1, 0, 0, 0), 2)
  ), path, row.names = FALSE, quote = FALSE)
  normalizePath(path)
}

# Packed layout: 4 thetas, 1 omega diagonal, 1 sigma; the first coordinate is
# log TVCL.
ff_fit <- function(theta = c(TVCL = 0.5, TVV = 4, TVNTR = 3, TVMTT = 20),
                   var_log_cl = 4) {
  pn  <- c(names(theta), "ETA_CL", "PROP")
  cov <- diag(c(var_log_cl, rep(0.01, 5)))
  dimnames(cov) <- list(pn, pn)
  list(
    theta      = theta,
    omega      = matrix(0.09, 1, 1, dimnames = list("ETA_CL", "ETA_CL")),
    sigma      = c(PROP = 0.01),
    cov_matrix = cov
  )
}

test_that("skipped flip-flop draws reach R as one coded warning", {
  sims <- NULL
  w <- testthat::capture_warnings(
    sims <- ferx_simulate_with_uncertainty(
      ff_model(), ff_data(), ff_fit(),
      n_uncertainty_draws = 30L, n_sim_per_draw = 1L, seed = 7L
    )
  )
  expect_s3_class(sims, "data.frame")
  kept    <- sort(unique(sims$DRAW))
  skipped <- setdiff(seq_len(30L), kept)
  expect_gt(length(skipped), 0L)
  expect_gt(length(kept), 0L)

  # One engine line covers every skip. It carries the code, the count and
  # exactly the draw indices missing from the rows. No per-draw lines.
  diag  <- attr(sims, "simulation_warnings", exact = TRUE)
  skips <- grep("W_UNCERTAINTY_DRAWS_SKIPPED", diag, value = TRUE, fixed = TRUE)
  expect_length(skips, 1L)
  expect_match(skips, sprintf("%d of 30 uncertainty draws", length(skipped)),
               fixed = TRUE)
  expect_match(skips, sprintf("(draws %s)", paste(skipped, collapse = ", ")),
               fixed = TRUE)
  expect_false(any(startsWith(diag, "uncertainty draw ")))
  # Exactly one R warning carries it.
  expect_length(grep("W_UNCERTAINTY_DRAWS_SKIPPED", w, fixed = TRUE), 1L)
})

test_that("a flip-flop point estimate is refused, not thinned silently", {
  probe <- engine_error_probe(ferx_simulate_with_uncertainty(
    ff_model(tvcl = 1), ff_data(),
    ff_fit(c(TVCL = 1, TVV = 4, TVNTR = 3, TVMTT = 20), var_log_cl = 0.01),
    n_uncertainty_draws = 5L, n_sim_per_draw = 1L, seed = 7L
  ))
  expect_coded_refusal(probe, "flip-flop", "E_IG_FLIP_FLOP")

  probe <- engine_error_probe(ferx_simulate_with_uncertainty(
    ig_model(), ff_data(),
    ff_fit(c(TVCL = 50, TVV = 50, TVMAT = 2, TVCV2 = 0.3), var_log_cl = 0.01),
    n_uncertainty_draws = 5L, n_sim_per_draw = 1L, seed = 7L
  ))
  expect_coded_refusal(probe, "flip-flop", "E_IG_FLIP_FLOP")
})

test_that("a run whose every draw is skipped is refused, not returned empty", {
  # The engine's fixture: TVCL = 0.75 is in-domain (ke = 0.1875 < 0.2), and at
  # this seed all five draws cross. The engine codes this E_IG_FLIP_FLOP,
  # and its message is over 1000 bytes: R truncates the raised error at
  # `warning.length`, and the code used to be dropped with the tail (ferx-r
  # #542). The condition carries the code and the full text again.
  probe <- engine_error_probe(ferx_simulate_with_uncertainty(
    ff_model(tvcl = 0.75), ff_data(),
    ff_fit(c(TVCL = 0.75, TVV = 4, TVNTR = 3, TVMTT = 20), var_log_cl = 0.01),
    n_uncertainty_draws = 5L, n_sim_per_draw = 1L, seed = 9L
  ))
  expect_coded_refusal(probe, "all 5 uncertainty draws landed in the flip-flop regime",
                       "E_IG_FLIP_FLOP")
  msg <- conditionMessage(probe$cond)
  expect_gt(nchar(msg, "bytes"), getOption("warning.length"))
  expect_true(endsWith(msg, "[E_IG_FLIP_FLOP]"), info = msg)
  expect_null(probe$value)
})

test_that("a [mixture] fit with per-class overrides simulates each class under its own Omega (ferx-core #2163, ferx-r #656)", {
  mod <- test_path("fixtures", "mixture_override.ferx")
  dat <- test_path("fixtures", "mixture_iv.csv")
  # The engine calls MIXL "not referenced" (ferx-core #2483); see
  # helper-mixture-lint.R.
  fit <- muffle_mixl_lint(ferx_fit(mod, dat, method = "focei", covariance = TRUE,
                                   verbose = FALSE))
  skip_if(is.null(fit$cov_matrix), "mixture covariance step did not converge")
  expect_length(fit$mixture_overrides, 1L)

  # The data are one IV bolus per subject and V carries no eta, so
  # log(log(C(0.25) / C(12)) / 11.75) = log(CL) - log(V): within one DRAW and
  # class its mean is log(TVCL_k / TVV) and its variance that class's ETA_CL
  # variance, the base omega for class 1 and the omega(2) override for class 2.
  log_k_by <- function(sim) {
    early <- sim[sim$TIME == 0.25, ]
    late <- sim[sim$TIME == 12, ]
    expect_identical(paste(early$DRAW, early$SIM, early$ID),
                     paste(late$DRAW, late$SIM, late$ID))
    data.frame(DRAW = early$DRAW, MIXNUM = early$MIXNUM,
               log_k = log(log(early$IPRED / late$IPRED) / (12 - 0.25)))
  }
  class_stat <- function(lk, f) tapply(lk$log_k, list(lk$DRAW, lk$MIXNUM), f)

  # The fit as it stands: the call runs, both classes are drawn, and the class
  # is redrawn per replicate rather than fixed per subject.
  sim <- muffle_mixl_lint(ferx_simulate_with_uncertainty(
    mod, dat, fit, n_uncertainty_draws = 8L, n_sim_per_draw = 100L, seed = 3L
  ))
  expect_true(is.data.frame(sim))
  expect_setequal(unique(sim$MIXNUM), 1:2)
  per_id <- tapply(sim$MIXNUM, sim$ID, function(k) length(unique(k)))
  expect_true(all(per_id == 2L))
  # The override is an estimate like any other, so it is drawn from the
  # covariance matrix, not held at its fitted value: class 2's spread moves
  # from draw to draw by far more than its sampling error (about 4% per draw).
  v <- class_stat(log_k_by(sim), stats::var)
  expect_gt(diff(range(log(v[, "2"]))), 0.3,
            label = paste(signif(v[, "2"], 3), collapse = " "))

  # The override reaches the draws at its fitted value. Shrinking the
  # covariance matrix puts every draw on the estimate, so each class's mean and
  # spread can be read off exactly. Without the override class 2 would run at
  # the base omega, about a sixth of its fitted value.
  tight <- fit
  tight <- unsealed_fit(tight)
  tight$cov_matrix <- fit$cov_matrix * 1e-10
  sim <- muffle_mixl_lint(ferx_simulate_with_uncertainty(
    mod, dat, tight, n_uncertainty_draws = 3L, n_sim_per_draw = 100L, seed = 11L
  ))
  lk <- log_k_by(sim)
  v <- class_stat(lk, stats::var)
  m <- class_stat(lk, mean)
  omega1 <- fit$omega[1L, 1L]
  omega2 <- fit$mixture_overrides[[1L]]
  expect_true(all(abs(log(v[, "1"] / omega1)) < 0.15),
              label = paste(c(signif(v[, "1"], 3), "vs", signif(omega1, 3)), collapse = " "))
  expect_true(all(abs(log(v[, "2"] / omega2)) < 0.15),
              label = paste(c(signif(v[, "2"], 3), "vs", signif(omega2, 3)), collapse = " "))
  # Each class runs at its own typical CL (TVCL1 vs TVCL2, about 3x apart).
  th <- fit$theta
  expect_true(all(abs(m[, "1"] - log(th[["TVCL1"]] / th[["TVV"]])) < 0.05),
              label = paste(signif(m[, "1"], 4), collapse = " "))
  expect_true(all(abs(m[, "2"] - log(th[["TVCL2"]] / th[["TVV"]])) < 0.05),
              label = paste(signif(m[, "2"], 4), collapse = " "))
  # Each subject draws class 1 with the fitted mixing probability.
  expect_equal(mean(lk$MIXNUM == 1L), stats::plogis(th[["MIXL"]]),
               tolerance = 0.03)
})

# Per DRAW and class, the variance of the simulated ETA_CL
# (`ferx_sim_parameters()`, one row per DRAW, SIM and ID): a DRAW x MIXNUM
# matrix.
eta_var_by_class <- function(sim) {
  p <- ferx_sim_parameters(sim)
  tapply(p$ETA_CL, list(p$DRAW, p$MIXNUM), stats::var)
}

test_that("method = \"sir\" draws each DRAW's class override from that DRAW's resample (#673)", {
  mod <- test_path("fixtures", "mixture_override.ferx")
  dat <- test_path("fixtures", "mixture_iv.csv")
  fit <- muffle_mixl_lint(ferx_fit(mod, dat, method = "focei", covariance = TRUE,
                                   verbose = FALSE))
  skip_if(is.null(fit$cov_matrix), "mixture covariance step did not converge")
  sir <- muffle_mixl_lint(ferx_sir(fit, sir_samples = 500L, sir_resamples = 100L,
                                   sir_seed = 1, sir_keep_samples = TRUE))
  # One packed vector per column, in cov_matrix order. Premise: theta is packed
  # on the log scale and a variance as its log SD, as the estimate shows.
  pool <- matrix(sir$sir_resamples, ncol = sir$sir_resamples_n,
                 dimnames = list(rownames(fit$cov_matrix), NULL))
  expect_identical(nrow(pool), length(fit$packed_estimate))
  est <- stats::setNames(fit$packed_estimate, rownames(pool))
  expect_equal(exp(est[["TVV"]]), fit$theta[["TVV"]], tolerance = 1e-12)
  expect_equal(exp(2 * est[["ETA_CL (class 2)"]]), fit$mixture_overrides[[1L]],
               tolerance = 1e-12)

  sim <- muffle_mixl_lint(ferx_simulate_with_uncertainty(
    mod, dat, sir, method = "sir", n_uncertainty_draws = 8L, n_sim_per_draw = 100L,
    seed = 3L
  ))
  # V carries no eta, so each DRAW's V is its resample's TVV, which names the
  # resample it was drawn from.
  p <- ferx_sim_parameters(sim)
  v <- tapply(p$V, p$DRAW, unique)
  col <- vapply(v, function(x) which.min(abs(log(x) - pool["TVV", ])), integer(1))
  expect_true(all(abs(log(v) - pool["TVV", col]) < 1e-9))
  override <- exp(2 * pool["ETA_CL (class 2)", col])
  # Premise: the drawn resamples' overrides differ, by far more than the
  # 0.15 tolerance below, so a DRAW held at the fitted value would fail.
  expect_gt(diff(range(log(override))), 0.3)
  # About 2000 class-2 subjects per DRAW: a variance SE of about 3%, so 0.15
  # on the log scale is five SEs.
  var2 <- eta_var_by_class(sim)[, "2"]
  expect_true(all(abs(log(var2 / override)) < 0.15),
              label = paste(signif(var2, 3), "vs", signif(override, 3), collapse = "; "))
})

test_that("an omega(k) and a sigma(k) override reach their own class, omega first (#674)", {
  mod <- test_path("fixtures", "mixture_override_sigma.ferx")
  dat <- test_path("fixtures", "mixture_iv.csv")
  fit <- muffle_mixl_lint(ferx_fit(mod, dat, method = "focei", covariance = TRUE,
                                   verbose = FALSE))
  skip_if(is.null(fit$cov_matrix), "mixture covariance step did not converge")
  ov <- fit$mixture_overrides
  expect_named(ov, c("ETA_CL (class 2)", "EPS (class 2)"))
  # Premise: the two values are far enough apart that reading them in the
  # other order would move both class-2 checks well past their tolerance.
  expect_gt(abs(log(ov[[1L]] / ov[[2L]])), 0.5)

  # A shrunk covariance matrix puts every DRAW on the estimate.
  tight <- unsealed_fit(fit)
  tight$cov_matrix <- fit$cov_matrix * 1e-10
  sim <- muffle_mixl_lint(ferx_simulate_with_uncertainty(
    mod, dat, tight, n_uncertainty_draws = 3L, n_sim_per_draw = 100L, seed = 11L
  ))
  near <- function(x, target) all(abs(log(x / target)) < 0.15)
  # ETA spread: the base omega in class 1, the omega(2) override in class 2.
  v <- eta_var_by_class(sim)
  expect_true(near(v[, "1"], fit$omega[1L, 1L]), label = paste(signif(v[, "1"], 3)))
  expect_true(near(v[, "2"], ov[["ETA_CL (class 2)"]]), label = paste(signif(v[, "2"], 3)))
  # Residual spread: proportional error, so DV_SIM / IPRED - 1 is eps, whose
  # SD is the base sigma in class 1 and the sigma(2) override in class 2.
  obs <- sim[sim$TIME > 0, ]
  s <- tapply(obs$DV_SIM / obs$IPRED - 1, list(obs$DRAW, obs$MIXNUM), stats::sd)
  expect_true(near(s[, "1"], fit$sigma[[1L]]), label = paste(signif(s[, "1"], 3)))
  expect_true(near(s[, "2"], ov[["EPS (class 2)"]]), label = paste(signif(s[, "2"], 3)))
})

test_that("horizon reaches every draw of a drug-driven TTE model (ferx-core #2003)", {
  ex  <- ferx_example("pktte_joint")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, method = "focei",
                                   covariance = TRUE, verbose = FALSE,
                                   settings = list(maxiter = 10L)))
  skip_if(is.null(fit$cov_matrix), "covariance step failed on the short fit")
  # Draws on the estimate: this test is about the horizon, not the spread.
  fit <- unsealed_fit(fit)
  fit$cov_matrix <- fit$cov_matrix * 1e-8

  # Without a horizon the model is refused, and the refusal names this
  # function's argument, not the engine's option.
  e <- tryCatch(
    ferx_simulate_with_uncertainty(ex$model, ex$data, fit,
                                   n_uncertainty_draws = 2L, n_sim_per_draw = 1L),
    error = function(e) e
  )
  expect_s3_class(e, "ferx_engine_error")
  expect_identical(e$code, "E_SIMULATE_HORIZON")
  expect_match(conditionMessage(e), "`horizon`", fixed = TRUE)
  expect_false(grepl("SimulateUncertaintyOptions", conditionMessage(e), fixed = TRUE))

  s <- suppressWarnings(ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit, n_uncertainty_draws = 2L, n_sim_per_draw = 2L,
    horizon = 24, seed = 3L
  ))
  tte <- s[!is.na(s$OBSERVED), ]
  # One TTE row per subject, SIM and DRAW, each an event or a censoring at H.
  n_id <- length(unique(utils::read.csv(ex$data)$ID))
  expect_identical(nrow(tte), 2L * 2L * n_id)
  expect_true(all(tte$OBSERVED %in% c(0, 1)))
  expect_true(all(tte$TIME <= 24))
  expect_true(all(tte$TIME[tte$OBSERVED == 0] == 24))
  # A shorter horizon censors more.
  s8 <- suppressWarnings(ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit, n_uncertainty_draws = 2L, n_sim_per_draw = 2L,
    horizon = 8, seed = 3L
  ))
  expect_true(all(s8$TIME[!is.na(s8$OBSERVED)] <= 8))
  expect_gte(sum(s8$OBSERVED == 0, na.rm = TRUE), sum(tte$OBSERVED == 0))

  expect_error(
    ferx_simulate_with_uncertainty(ex$model, ex$data, fit, horizon = -1),
    "`horizon` must be a single finite positive number"
  )
})

test_that("a horizon below an entry time names `horizon`, not the engine option (#753 review, 2)", {
  # core's entry-time check names the option unbackticked; the R swap covers it.
  # Left truncation needs an analytic TTE endpoint (joint PK-TTE refuses it first),
  # and the entry time must not pass the record's own TIME (core skips that row).
  ex  <- ferx_example("tte_exponential")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, covariance = TRUE,
                                   verbose = FALSE))
  skip_if(is.null(fit$cov_matrix), "covariance step failed")
  d <- utils::read.csv(ex$data)
  d$TENTRY <- 0
  row <- which(d$CMT == 2)[1L]
  d$TENTRY[row] <- d$TIME[row]
  h <- d$TIME[row] / 2
  e <- tryCatch(
    ferx_simulate_with_uncertainty(ex$model, d, fit, n_uncertainty_draws = 2L,
                                   n_sim_per_draw = 1L, horizon = h),
    error = function(e) e
  )
  expect_s3_class(e, "ferx_engine_error")
  expect_identical(e$code, "E_SIMULATE_HORIZON")
  expect_match(conditionMessage(e), sprintf("horizon (%s) is below subject", h),
               fixed = TRUE)
  expect_false(grepl("SimulateUncertaintyOptions", conditionMessage(e), fixed = TRUE))
})
