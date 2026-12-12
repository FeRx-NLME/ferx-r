
# ---- header from test-simulate-tte.R ----
# Joint PK-TTE event-time simulation through ferx_simulate() (ferx-core #564,
# Slice 2.2). The bundled `pktte_joint` model has a drug-driven hazard
# (`[event_model] hazard = H0 * exp(BETA * (central / V))`, event on CMT 3), so
# simulate() samples event times by integrating the augmented hazard ODE until
# the cumulative hazard reaches -log(U). A finite `horizon` is required.






test_that("ferx_simulate samples drug-driven TTE event times given a horizon", {
  ex <- ferx_example("pktte_joint")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, horizon = 24)

  expect_s3_class(sim, "data.frame")
  expect_true(all(c("CMT", "TIME", "IPRED", "DV_SIM", "OBSERVED") %in% names(sim)))

  # Event rows: OBSERVED is non-NA (1 = event, 0 = right-censored), on the event
  # CMT (3), with TIME inside the horizon.
  ev <- sim[!is.na(sim$OBSERVED), ]
  expect_gt(nrow(ev), 0)
  expect_true(all(ev$OBSERVED %in% c(0, 1)))
  expect_true(all(ev$CMT == 3))
  expect_true(all(ev$TIME <= 24 + 1e-6))
  # An observed event strictly precedes the horizon; a censor sits at it.
  expect_true(all(ev$TIME[ev$OBSERVED == 1] < 24))
  expect_true(all(abs(ev$TIME[ev$OBSERVED == 0] - 24) < 1e-6))
  # Event rows carry no Gaussian prediction.
  expect_true(all(is.na(ev$DV_SIM)))

  # Continuous PK rows are still present, with OBSERVED = NA and finite DV_SIM.
  cont <- sim[is.na(sim$OBSERVED), ]
  expect_gt(nrow(cont), 0)
  expect_true(all(is.finite(cont$DV_SIM)))
})
test_that("an ODE-accumulated TTE model without a horizon does not simulate", {
  # ferx-core rejects drug-driven event-time sampling without a finite horizon
  # (the hazard can vanish, so there is no implicit observation window); the
  # simulate glue raises that as an R error rather than fabricating rows - or,
  # before #385, printing the message and returning NULL.
  ex <- ferx_example("pktte_joint")
  expect_error(
    suppressWarnings(ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)),
    "requires a finite, positive administrative horizon"
  )
})
test_that("ferx_simulate from a fitted joint PK-TTE model honours `horizon`", {
  # The `fit` path threads `horizon` the same way as the default-parameter path;
  # exercise it end-to-end with a cheap, iteration-capped fit (a converged fit is
  # not needed - any valid theta/omega/sigma drives the event-time sampler).
  ex <- ferx_example("pktte_joint")
  fit <- ferx_fit(ex$model, ex$data, method = "focei", covariance = FALSE,
                  settings = list(maxiter = 3L))
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 2L,
                       fit = fit, horizon = 24)

  expect_s3_class(sim, "data.frame")
  ev <- sim[!is.na(sim$OBSERVED), ]
  expect_gt(nrow(ev), 0)
  expect_true(all(ev$CMT == 3))
  expect_true(all(ev$OBSERVED %in% c(0, 1)))
  expect_true(all(ev$TIME <= 24 + 1e-6))
})
test_that("ferx_simulate validates the horizon argument", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate(ex$model, ex$data, horizon = -1),
    "finite positive"
  )
  expect_error(
    ferx_simulate(ex$model, ex$data, horizon = c(1, 2)),
    "single finite positive"
  )
  expect_error(
    ferx_simulate(ex$model, ex$data, horizon = "24"),
    "finite positive"
  )
})

test_that("ferx_simulate returns a data frame", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  expect_s3_class(sim, "data.frame")
})
test_that("ferx_simulate has required columns: SIM, ID, TIME, IPRED, DV_SIM", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  expect_true(all(c("SIM", "ID", "TIME", "IPRED", "DV_SIM") %in% names(sim)))
})
test_that("n_sim = 3 produces exactly 3 unique SIM values", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 3L, seed = 1L)
  expect_equal(length(unique(sim$SIM)), 3L)
})
test_that("n_sim = 1 nrow matches observation rows in source data", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  dat <- read.csv(ex$data)
  n_obs <- sum(dat$EVID == 0, na.rm = TRUE)
  expect_equal(nrow(sim), n_obs)
})
test_that("same seed produces identical output", {
  ex   <- ferx_example("warfarin")
  sim1 <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 42L)
  sim2 <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 42L)
  expect_equal(sim1, sim2)
})
test_that("different seeds produce different DV_SIM", {
  ex   <- ferx_example("warfarin")
  sim1 <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  sim2 <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 99L)
  expect_false(identical(sim1$DV_SIM, sim2$DV_SIM))
})
test_that("DV_SIM is finite numeric with no NAs", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  expect_true(is.numeric(sim$DV_SIM))
  expect_true(all(is.finite(sim$DV_SIM)))
})
test_that("simulate-from-fit returns data frame with required columns", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = warfarin_fit())
  expect_s3_class(sim, "data.frame")
  expect_true(all(c("SIM", "ID", "TIME", "IPRED", "DV_SIM") %in% names(sim)))
})
test_that("simulate-from-fit IPRED values are finite", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = warfarin_fit())
  expect_true(all(is.finite(sim$IPRED)))
})
test_that("simulate-from-fit produces different IPRED than population simulation", {
  ex      <- ferx_example("warfarin")
  sim_pop <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  sim_ind <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = warfarin_fit())
  expect_false(identical(sim_pop$IPRED, sim_ind$IPRED))
})
test_that("each match method returns the same shape as the unmatched simulation", {
  ex  <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 1L)
  for (m in list(TRUE, "optimal", "nearest", "rank")) {
    simm <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 1L, match = m)
    expect_s3_class(simm, "data.frame")
    expect_true(all(c("SIM", "ID", "TIME", "IPRED", "DV_SIM") %in% names(simm)),
                info = paste("method", m))
    expect_equal(nrow(simm), nrow(sim), info = paste("method", m))
    expect_true(all(is.finite(simm$DV_SIM)), info = paste("method", m))
  }
})
test_that("each match method is reproducible and differs from the unmatched path", {
  ex        <- ferx_example("warfarin")
  unmatched <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 7L, match = FALSE)
  for (m in c("optimal", "nearest", "rank")) {
    a <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 7L, match = m)
    b <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 7L, match = m)
    expect_equal(a, b, info = paste("method", m))
    expect_false(identical(a$DV_SIM, unmatched$DV_SIM), info = paste("method", m))
  }
})
test_that("match = TRUE is equivalent to match = \"optimal\"", {
  ex <- ferx_example("warfarin")
  a  <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 3L, match = TRUE)
  b  <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 3L, match = "optimal")
  expect_equal(a, b)
})
test_that("match methods work with a fit", {
  ex <- ferx_example("warfarin")
  for (m in c("optimal", "nearest", "rank")) {
    simm <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L,
                          fit = warfarin_fit(), match = m)
    expect_s3_class(simm, "data.frame")
    expect_true(all(is.finite(simm$DV_SIM)), info = paste("method", m))
  }
})
test_that("ferx_simulate rejects an unknown match method", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, match = "bogus"),
    "match"
  )
})
test_that("ferx_simulate errors on missing model file", {
  ex <- ferx_example("warfarin")
  expect_error(ferx_simulate("no_such_model.ferx", ex$data))
})
test_that("ferx_simulate errors on missing data file", {
  ex <- ferx_example("warfarin")
  expect_error(ferx_simulate(ex$model, "no_such_data.csv"))
})

# ---- Simulation diagnostics channel (ferx-core #762/#763) ------------------
# ferx-core surfaces per-subject simulation diagnostics (a degenerate or
# pathological hazard that would otherwise censor a subject with no signal)
# via simulate_with_options_diag; the Rust glue attaches them as a
# `simulation_warnings` attribute and ferx_simulate emits them as an R warning.

test_that("ferx_simulate attaches a (clean-run empty) simulation_warnings attribute", {
  ex <- ferx_example("pktte_joint")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, horizon = 24)
  # The channel is always present so downstream code can rely on it; a clean run
  # yields a zero-length character vector, not NULL.
  w <- attr(sim, "simulation_warnings", exact = TRUE)
  expect_false(is.null(w))
  expect_type(w, "character")
  expect_length(w, 0)
})

test_that(".ferx_surface_sim_warnings emits attached diagnostics as one warning, returns object", {
  fake <- structure(
    data.frame(ID = 1L, TIME = 0),
    simulation_warnings = c(
      "W_TTE_DEGENERATE_HAZARD: subject 3 (CMT 2)",
      "W_RTTE_DEGENERATE: subject 7"
    )
  )
  # "diagnostics", not "simulation diagnostics": `ferx_predict()` shares this
  # helper now, where the latter read oddly (ferx-r #283).
  expect_warning(out <- .ferx_surface_sim_warnings(fake), "2 diagnostics")
  # Returned unchanged, attribute preserved for programmatic access.
  expect_identical(out, fake)
  expect_length(attr(out, "simulation_warnings"), 2L)
})

test_that(".ferx_surface_sim_warnings is silent with no diagnostics (empty or NULL)", {
  clean <- structure(data.frame(ID = 1L), simulation_warnings = character(0))
  expect_no_warning(.ferx_surface_sim_warnings(clean))
  expect_no_warning(.ferx_surface_sim_warnings(NULL))
})


# ---- Binary / categorical outcomes (ferx-r #271, ferx-core #900) ----
# A `[binary_model]` endpoint makes simulate() emit `SimOutcome::Category` rows.
# The glue used to map every row through `continuous_value()` (NaN for a
# categorical draw), so binary outcomes came back as `DV_SIM = NA`. They must now
# arrive as numeric 0/1 in DV_SIM on the binary CMT.

test_that("ferx_simulate returns 0/1 DV_SIM (not NA) for a [binary_model] endpoint", {
  ex <- ferx_example("binary_logistic")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 20L, seed = 1L)

  expect_s3_class(sim, "data.frame")
  expect_true(all(c("CMT", "TIME", "DV_SIM") %in% names(sim)))

  # Every row is a binary draw on CMT 3 (this model has no Gaussian endpoint).
  bin <- sim[sim$CMT == 3L, ]
  expect_gt(nrow(bin), 0)
  expect_false(anyNA(bin$DV_SIM))          # the #271 regression: was all-NA
  expect_true(all(bin$DV_SIM %in% c(0, 1))) # Bernoulli outcomes, not continuous

  # Different seeds give different draws (the outcomes are actually sampled).
  sim2 <- ferx_simulate(ex$model, ex$data, n_sim = 20L, seed = 2L)
  expect_false(identical(sim$DV_SIM, sim2$DV_SIM[seq_len(nrow(sim))]))
})

test_that("binary and count rows carry the probability / the mean in IPRED, as ?ferx_simulate says (#865)", {
  # Pins the documented values: binary IPRED = plogis(logit) at the fit's
  # thetas (no eta), count IPRED = exp(log_lambda) with one eta per subject.
  ex <- ferx_example("binary_logistic")
  d <- utils::read.csv(ex$data)
  fit <- ferx_fit(ex$model, ex$data, verbose = FALSE, covariance = FALSE)
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = fit)
  # At the estimates, P(DV = 1) per record; 1 - p would differ by up to 0.84
  # (#868 review, finding 6).
  th <- fit$theta
  p <- stats::plogis(th[["TH0"]] + th[["THX"]] * d$X + th[["THT"]] * d$TIME)
  expect_equal(sim$IPRED, p, tolerance = 1e-12)
  expect_gt(max(abs(p - 0.5)), 0.3)
  expect_true(all(is.na(sim$OBSERVED)))

  ex <- ferx_example("count_poisson")
  d <- utils::read.csv(ex$data)
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  expect_true(all(sim$DV_SIM == round(sim$DV_SIM)))
  expect_true(all(is.na(sim$OBSERVED)))
  # Initial thetas: BASE 3, BETA 0, GAM 0, so log(lambda) = log(3) + ETA_C.
  eta <- log(sim$IPRED) - log(3)
  expect_equal(as.numeric(tapply(eta, sim$ID, stats::sd)), rep(0, length(unique(d$ID))),
               tolerance = 1e-12)
  expect_gt(stats::sd(tapply(eta, sim$ID, mean)), 0)
})

# ---- Simulating from a fitted IOV model (ferx-core #1019) ----
# `params_from_fit()` used to hardcode `omega_iov = None`, so the engine's
# occasion-aware kappa draw unwrapped a missing IOV covariance and panicked
# across the FFI boundary. Every VPC / trial simulation from a fitted `kappa`
# model was blocked. The fitted Omega_IOV is now threaded through.

test_that("ferx_simulate works from a fitted IOV (kappa) model", {
  ex <- ferx_example("warfarin_iov")
  # A converged fit is not needed — any valid theta/omega/sigma/omega_iov drives
  # the per-occasion kappa draw; cap the iterations to keep the test cheap.
  fit <- ferx_fit(ex$model, ex$data, covariance = FALSE,
                  settings = list(maxiter = 3L))
  expect_true(is.matrix(fit$omega_iov))

  sim <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 1L, fit = fit)

  expect_s3_class(sim, "data.frame")          # the #1019 regression: was a panic
  expect_gt(nrow(sim), 0)
  expect_true(all(is.finite(sim$DV_SIM)))
  expect_setequal(unique(sim$SIM), c(1, 2))
})

test_that("the simulated spread follows the fit's omega_iov, not the model's init", {
  # Threading the value through is only half the fix — the engine must actually
  # draw from it. Inflating the fitted IOV variance must widen the simulated
  # concentrations; if the engine were reading the model file's initial Omega_IOV
  # (or a zeroed one), both runs would be identical.
  ex <- ferx_example("warfarin_iov")
  fit <- ferx_fit(ex$model, ex$data, covariance = FALSE,
                  settings = list(maxiter = 3L))

  narrow <- unsealed_fit(fit); narrow$omega_iov[] <- 1e-8
  wide   <- unsealed_fit(fit); wide$omega_iov[]   <- 0.5

  sim_narrow <- ferx_simulate(ex$model, ex$data, n_sim = 5L, seed = 3L, fit = narrow)
  sim_wide   <- ferx_simulate(ex$model, ex$data, n_sim = 5L, seed = 3L, fit = wide)

  expect_false(identical(sim_narrow$IPRED, sim_wide$IPRED))
  expect_gt(sd(sim_wide$IPRED), sd(sim_narrow$IPRED))
})

test_that("simulating a kappa model from a fit stripped of omega_iov is an error", {
  # A hand-built / truncated fit object cannot drive the occasion draw. The glue
  # must say so rather than silently substituting the model file's initial
  # Omega_IOV (which would simulate the wrong inter-occasion spread).
  ex <- ferx_example("warfarin_iov")
  fit <- ferx_fit(ex$model, ex$data, covariance = FALSE,
                  settings = list(maxiter = 3L))
  fit <- unsealed_fit(fit)
  fit$omega_iov <- NULL

  expect_error(
    suppressWarnings(
      ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = fit)
    ),
    "the fit carries no omega_iov"
  )
})

# -- MIXNUM column (ferx-core #2372 / #2442) --

# A two-class [mixture] model with P(class 1) = 0.3 and class clearances ten-fold
# apart, so the drawn class shows in the predictions as well as in the column.
.write_mixture_model <- function() {
  path <- tempfile(fileext = ".ferx")
  writeLines(c(
    "[parameters]",
    "  theta TVCL1(1.0, 0.01, 100.0)",
    "  theta TVCL2(10.0, 0.01, 100.0)",
    "  theta TVV(10.0, 0.1, 1000.0)",
    "  theta MIXL(-0.8472979, -10.0, 10.0)",
    "  omega ETA_CL ~ 0.01",
    "  sigma EPS ~ 0.01",
    "[mixture]",
    "  nsub = 2",
    "  logit(1) = MIXL",
    "[individual_parameters]",
    "  CL = if (MIXNUM == 1) TVCL1 * exp(ETA_CL) else TVCL2 * exp(ETA_CL)",
    "  V  = TVV",
    "[structural_model]",
    "  pk one_cpt_iv(cl=CL, v=V)",
    "[error_model]",
    "  DV ~ proportional(EPS)"
  ), path)
  path
}

test_that("ferx_simulate on a [mixture] model returns the drawn class as MIXNUM", {
  # The engine calls MIXL "not referenced" (ferx-core #2483); see
  # helper-mixture-lint.R.
  sim <- muffle_mixl_lint(ferx_simulate(.write_mixture_model(),
                                        test_path("fixtures", "mixture_iv.csv"),
                                        n_sim = 100L, seed = 7L))

  expect_identical(names(sim), c("DRAW", "SIM", "ID", "TIME", "CMT", "IPRED",
                                 "DV_SIM", "OBSERVED", "MIXNUM", "ROW"))
  expect_type(sim$MIXNUM, "integer")
  expect_true(all(sim$MIXNUM %in% 1:2))

  # One class per subject and replicate.
  per_run <- unique(sim[c("SIM", "ID", "MIXNUM")])
  expect_equal(nrow(per_run), nrow(unique(sim[c("SIM", "ID")])))

  # Shares follow the mixing probabilities: 30 subjects x 100 replicates, so
  # the class-1 share has an SD of about 0.008 around 0.3; 0.04 is five SDs.
  expect_lt(abs(mean(per_run$MIXNUM == 1L) - 0.3), 0.04)

  # The class is redrawn per replicate, not fixed per subject.
  n_classes <- tapply(per_run$MIXNUM, per_run$ID, function(k) length(unique(k)))
  expect_true(all(n_classes == 2L))

  # MIXNUM labels the class the rows were simulated under: class 2 clears
  # ten times faster, so its last-sample IPRED is far below class 1's.
  last <- sim[sim$TIME == max(sim$TIME), ]
  expect_gt(median(last$IPRED[last$MIXNUM == 1L]),
            10 * median(last$IPRED[last$MIXNUM == 2L]))
})

test_that("ferx_simulate on a non-mixture model has no MIXNUM column", {
  ex <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 1L, seed = 1L)
  expect_identical(names(sim), c("DRAW", "SIM", "ID", "TIME", "CMT", "IPRED",
                                 "DV_SIM", "OBSERVED", "ROW"))
})

test_that("ferx_simulate(fit = ) on a [mixture] fit draws each class at its fitted Omega (#672)", {
  mod <- test_path("fixtures", "mixture_override.ferx")
  dat <- test_path("fixtures", "mixture_iv.csv")
  fit <- mixture_override_fit()
  expect_length(fit$mixture_overrides, 1L)
  omega1 <- fit$omega[1L, 1L]
  omega2 <- fit$mixture_overrides[[1L]]
  # The oracle needs the fitted values to sit well away from the model file's
  # (0.09 base, 0.30 override), or simulating at the file's would pass too.
  expect_gt(abs(log(omega1 / 0.09)), 0.5)
  expect_gt(abs(log(omega2 / 0.30)), 0.5)

  # One IV bolus per subject and no eta on V, so
  # log(log(C(0.25) / C(12)) / 11.75) = log(CL) - log(V): within one class its
  # variance is that class's ETA_CL variance - the base omega for class 1, the
  # omega(2) override for class 2. 30 subjects x 200 replicates put about 3000
  # draws in each class, a variance SE of about 3%; 0.15 on the log scale is
  # five SEs, and the model file's values miss by 1.07 and 1.6.
  sim <- muffle_mixl_lint(ferx_simulate(mod, dat, n_sim = 200L, seed = 5L, fit = fit))
  early <- sim[sim$TIME == 0.25, ]
  late <- sim[sim$TIME == 12, ]
  expect_identical(paste(early$SIM, early$ID), paste(late$SIM, late$ID))
  log_k <- log(log(early$IPRED / late$IPRED) / (12 - 0.25))
  v <- tapply(log_k, early$MIXNUM, stats::var)
  expect_lt(abs(log(v[["1"]] / omega1)), 0.15,
            label = paste(signif(v[["1"]], 3), "vs", signif(omega1, 3)))
  expect_lt(abs(log(v[["2"]] / omega2)), 0.15,
            label = paste(signif(v[["2"]], 3), "vs", signif(omega2, 3)))

  # The override is read from the fit, not from the model file: doubling it
  # doubles class 2's spread and leaves class 1's.
  wide <- fit
  wide <- unsealed_fit(wide)
  wide$mixture_overrides <- 2 * omega2
  sim <- muffle_mixl_lint(ferx_simulate(mod, dat, n_sim = 200L, seed = 5L, fit = wide))
  early <- sim[sim$TIME == 0.25, ]
  late <- sim[sim$TIME == 12, ]
  v <- tapply(log(log(early$IPRED / late$IPRED) / (12 - 0.25)), early$MIXNUM, stats::var)
  expect_lt(abs(log(v[["1"]] / omega1)), 0.15)
  expect_lt(abs(log(v[["2"]] / (2 * omega2))), 0.15)

  # Each class's residual error is the fitted sigma too. Proportional error,
  # so DV_SIM / IPRED - 1 is eps, with variance sigma^2 in every class. The
  # fitted sigma (about 0.21) is too close to the model file's (0.2) to tell
  # apart, so the check doubles it: the file's classes would stay at 0.04.
  loud <- fit
  loud <- unsealed_fit(loud)
  loud$sigma <- 2 * fit$sigma
  sim <- muffle_mixl_lint(ferx_simulate(mod, dat, n_sim = 200L, seed = 5L, fit = loud))
  obs <- sim[sim$TIME > 0, ]
  v <- tapply(obs$DV_SIM / obs$IPRED - 1, obs$MIXNUM, stats::var)
  s2 <- (2 * fit$sigma[[1L]])^2
  expect_lt(abs(log(v[["1"]] / s2)), 0.15,
            label = paste(signif(v[["1"]], 3), "vs", signif(s2, 3)))
  expect_lt(abs(log(v[["2"]] / s2)), 0.15,
            label = paste(signif(v[["2"]], 3), "vs", signif(s2, 3)))
})

test_that("ferx_predict(fit = ) on a [mixture] fit without override values still predicts (#672)", {
  mod <- test_path("fixtures", "mixture_override.ferx")
  dat <- test_path("fixtures", "mixture_iv.csv")
  fit <- mixture_override_fit()
  # PRED reads no class Omega/Sigma, so a fit that lost its override values
  # (a .fitrx saved before #655) predicts as the full fit does, not refused.
  legacy <- fit
  legacy <- unsealed_fit(legacy)
  legacy$mixture_overrides <- NULL
  full <- muffle_mixl_lint(ferx_predict(mod, dat, fit = fit))
  expect_true(is.data.frame(full))
  expect_identical(muffle_mixl_lint(ferx_predict(mod, dat, fit = legacy)), full)
})

# --- #793: selection = "fit", the data as the fit read them -------------------
#
# The oracle is the fit's own sdtab (its rows, in order) and a simulation of a
# hand-filtered CSV (the records the fit read). Every fit here runs on FD.

sel_sim <- function(...) suppressWarnings(ferx_simulate(...))

test_that("T1: selection = \"fit\" simulates the rows of a model-file selection (#793)", {
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  # Premise: the model file's `ignore = DV < 1.0` drops two observations.
  expect_identical(nrow(fit$sdtab), 108L)
  sim <- sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit, selection = "fit")
  expect_identical(as.vector(table(sim$SIM)), c(108L, 108L))
  expect_sdtab_rows(sim, fit)
})

test_that("T2: selection = \"fit\" simulates the rows of a call-only selection (#793)", {
  # warfarin's model file states no selection: only the fit's record has it.
  ex <- ferx_example("warfarin")
  fit <- rs_fit(ignore = rs_ignore)
  expect_identical(nrow(fit$sdtab), 108L)
  sim <- sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit, selection = "fit")
  expect_identical(as.vector(table(sim$SIM)), c(108L, 108L))
  expect_sdtab_rows(sim, fit)
})

test_that("T3: selection = \"fit\" leaves out a dose the fit dropped (#793)", {
  # The fit dropped the TIME 120 doses and no observation: "all" and "fit"
  # read as many rows, so only the simulated values can tell them apart.
  ex <- ferx_example("warfarin_iov")
  fit <- rs_mid_dose_fit()
  rows <- utils::read.csv(ex$data, na.strings = ".")
  expect_identical(sum(rows$EVID == 1 & rows$TIME > 0), 10L)
  no_dose <- rs_csv_without(ex$data, rows$EVID == 1 & rows$TIME > 0)
  fit_rows <- sel_sim(ex$model, n_sim = 3L, seed = 1L, fit = fit, selection = "fit")
  # The fit's reading is the data without those doses, value for value; ROW
  # numbers the rows of each file, the shorter one's after a dropped dose.
  no_dose_rows <- sel_sim(ex$model, no_dose, n_sim = 3L, seed = 1L, fit = fit,
                          selection = "all")
  expect_identical(fit_rows[names(fit_rows) != "ROW"],
                   no_dose_rows[names(no_dose_rows) != "ROW"])
  # Each record's ROW in the full file: its row in the shorter one, plus the
  # dropped doses before it. Mutation: ROW counted after the fit's selection
  # (the two would then be equal, #874 review 1, finding 4).
  dropped <- which(rows$EVID == 1 & rows$TIME > 0)
  kept <- setdiff(seq_len(nrow(rows)), dropped)
  expect_identical(fit_rows$ROW, kept[no_dose_rows$ROW])
  expect_true(any(fit_rows$ROW > no_dose_rows$ROW))
  # Every record, the dose included: as many rows, other concentrations after it.
  all_rows <- sel_sim(ex$model, n_sim = 3L, seed = 1L, fit = fit)
  expect_identical(nrow(all_rows), nrow(fit_rows))
  after <- fit_rows$TIME > 120
  expect_gt(max(abs(all_rows$IPRED[after] - fit_rows$IPRED[after])), 1)
})

test_that("T4: the default selection is \"all\", unchanged (#793)", {
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  default <- sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit)
  expect_identical(default,
                   sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit, selection = "all"))
  # Every record, the two the fit ignored included.
  expect_identical(as.vector(table(default$SIM)), c(110L, 110L))
})

test_that("T5: on a fit with no selection \"fit\" is \"all\" (#793)", {
  ex <- ferx_example("warfarin")
  fit <- warfarin_fit()
  expect_identical(
    sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit, selection = "fit"),
    sel_sim(ex$model, n_sim = 2L, seed = 1L, fit = fit, selection = "all")
  )
})

test_that("T6: selection = \"fit\" refuses a legacy fit whose selection is not stated (#793)", {
  ex <- ferx_example("warfarin")
  fit <- rs_legacy(rs_fit(ignore = rs_ignore))
  e <- tryCatch(sel_sim(ex$model, n_sim = 1L, seed = 1L, fit = fit, selection = "fit"),
                error = function(e) e)
  expect_s3_class(e, "error")
  msg <- conditionMessage(e)
  expect_match(msg, "ferx_simulate: this fit predates", fixed = TRUE)
  expect_match(msg, "`ignore: EVID == 0 && DV < 1.0`", fixed = TRUE)
  expect_match(msg, "selection = \"all\"", fixed = TRUE)
  expect_no_match(msg, "model file states", fixed = TRUE)
  # "all" reads every record and needs no record: it runs.
  expect_identical(nrow(sel_sim(ex$model, n_sim = 1L, seed = 1L, fit = fit)), 110L)

  # A legacy fit whose selection the model file states runs under "fit".
  sel <- ferx_example("warfarin_data_selection")
  legacy_file <- rs_legacy(warfarin_sel_fit())
  sim <- sel_sim(sel$model, n_sim = 1L, seed = 1L, fit = legacy_file, selection = "fit")
  expect_sdtab_rows(sim, legacy_file)
})

test_that("T7: selection = \"fit\" refuses the fit's data edited since the fit (#793)", {
  ex <- ferx_example("warfarin")
  data <- withr::local_tempfile(fileext = ".csv")
  file.copy(ex$data, data)
  fit <- suppressWarnings(ferx_fit(ex$model, data, method = "gn",
                                   covariance = FALSE, verbose = FALSE))
  expect_false(is.null(fit$population_fingerprint))
  # Premise: on the fit's own data it runs.
  expect_sdtab_rows(sel_sim(ex$model, n_sim = 1L, seed = 1L, fit = fit,
                            selection = "fit"), fit)
  rows <- utils::read.csv(data, na.strings = ".")
  obs <- which(rows$EVID == 0)[1L]
  rows$DV[obs] <- rows$DV[obs] * 2
  utils::write.csv(rows, data, row.names = FALSE, quote = FALSE, na = ".")
  e <- tryCatch(sel_sim(ex$model, n_sim = 1L, seed = 1L, fit = fit, selection = "fit"),
                error = function(e) e)
  expect_s3_class(e, "ferx_engine_error")
  expect_identical(e$code, "E_POPULATION_MISMATCH")
  expect_match(conditionMessage(e), "ferx_simulate: ", fixed = TRUE)
  # "all" does not check: the simulation never reads DV.
  expect_true(is.data.frame(sel_sim(ex$model, n_sim = 1L, seed = 1L, fit = fit)))
})

test_that("T8: selection = \"fit\" needs a fit (#793)", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_simulate(ex$model, ex$data, n_sim = 1L, selection = "fit"),
    "ferx_simulate: selection = \"fit\" needs `fit`", fixed = TRUE
  )
  expect_error(ferx_simulate(ex$model, ex$data, n_sim = 1L, selection = "every"),
               "should be one of")
})

test_that("T17: selection = \"fit\" skips an empty-DV design record, as the fit did (#793 review 1)", {
  # A design grid (`DV = .` at every sampling time): "all" simulates every
  # record, "fit" reads the data as the fit read them, and the fit skips a
  # record whose DV is empty, so it simulates none of them and says why.
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  rows <- utils::read.csv(ex$data, na.strings = ".")
  rows$DV[rows$EVID == 0] <- NA
  grid <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(rows, grid, row.names = FALSE, quote = FALSE, na = ".")
  expect_identical(nrow(sel_sim(ex$model, grid, n_sim = 1L, seed = 1L, fit = fit)), 110L)
  w <- tryCatch(
    ferx_simulate(ex$model, grid, n_sim = 1L, seed = 1L, fit = fit, selection = "fit"),
    warning = function(w) conditionMessage(w)
  )
  expect_match(w, "W_MISSING_DV: 110 observation row(s)", fixed = TRUE)
  # Core's advice is a fit's; the warning also says how to simulate them.
  expect_match(w, "pass selection = \"all\" to simulate or predict at them", fixed = TRUE)
  expect_identical(nrow(suppressWarnings(
    ferx_simulate(ex$model, grid, n_sim = 1L, seed = 1L, fit = fit, selection = "fit")
  )), 0L)
  expect_warning(
    pred <- ferx_predict(ex$model, grid, fit = fit, selection = "fit"),
    "pass selection = \"all\"", fixed = TRUE
  )
  expect_identical(nrow(pred), 0L)
  # Under "all" the records are simulated, and there is nothing to point to.
  expect_no_match(
    tryCatch(ferx_simulate(ex$model, grid, n_sim = 1L, seed = 1L, fit = fit),
             warning = function(w) conditionMessage(w)),
    "pass selection", fixed = TRUE
  )
})

test_that("T18: a loaded fit's original model and data are still the fit's own (#797 review 1)", {
  # ferx_load_fit() stages the model to a new file; the original still hashes
  # to the fit's model_hash, so "fit" replays the whole record on it. The data
  # path is kept (the file is still there), so the fingerprint is checked.
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  path <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(fit, path))
  loaded <- suppressWarnings(ferx_load_fit(path))
  expect_false(identical(normalizePath(loaded$model_path), normalizePath(ex$model)))
  expect_identical(normalizePath(loaded$data_path), normalizePath(ex$data))
  expect_null(loaded$data_source)
  reading <- function(model, data) {
    seen <- NULL
    local_mocked_bindings(
      ferx_rust_simulate_from_fit = function(...) {
        seen <<- list(...)$fit_reading
        stop("captured")
      },
      .package = "ferx"
    )
    expect_error(ferx_simulate(model, data, n_sim = 1L, fit = loaded,
                               selection = "fit"), "captured")
    seen
  }
  own <- reading(ex$model, ex$data)
  expect_true(own$model_is_fits)
  expect_true(nzchar(own$population_fingerprint))
  expect_sdtab_rows(sel_sim(ex$model, ex$data, n_sim = 1L, seed = 1L, fit = loaded,
                            selection = "fit"), loaded)
  # A model file with other bytes is an override: the selection alone, and no
  # fingerprint check.
  other <- withr::local_tempfile(fileext = ".ferx")
  writeLines(c(readLines(ex$model), "# edited"), other)
  over <- reading(other, ex$data)
  expect_false(over$model_is_fits)
  expect_identical(over$population_fingerprint, "")
  # A byte copy of the data at another path is another file (#530): no
  # fingerprint check, as for ferx_calc_npde(data =).
  data_copy <- withr::local_tempfile(fileext = ".csv")
  file.copy(ex$data, data_copy)
  copy <- reading(ex$model, data_copy)
  expect_true(copy$model_is_fits)
  expect_identical(copy$population_fingerprint, "")
})

test_that("T9: ferx_simulate_with_uncertainty(selection = \"fit\") simulates the fit's rows (#793)", {
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  run <- function(...) suppressWarnings(ferx_simulate_with_uncertainty(
    ex$model, ex$data, fit, n_uncertainty_draws = 2L, n_sim_per_draw = 1L,
    seed = 3L, ...
  ))
  sim <- run(selection = "fit")
  expect_identical(as.vector(table(sim$DRAW, sim$SIM)), c(108L, 108L))
  expect_sdtab_rows(sim, fit)
  # T16: the default is "all", every record.
  default <- run()
  expect_identical(default, run(selection = "all"))
  expect_identical(nrow(default), 220L)
})

test_that("ROW is each simulated record's data-file row, NA on a sampled TTE row (ferx-core #3591)", {
  # Mutations: the ROW column not emitted; the rows shifted (header counted);
  # a TTE row given its record's row.
  ex <- ferx_example("warfarin")
  sim <- ferx_simulate(ex$model, ex$data, n_sim = 2L, seed = 1L)
  expect_identical(names(sim)[ncol(sim)], "ROW")
  expect_type(sim$ROW, "integer")
  d <- utils::read.csv(ex$data, colClasses = c(ID = "character"))
  expect_identical(d$ID[sim$ROW], sim$ID)
  expect_identical(as.numeric(d$TIME[sim$ROW]), sim$TIME)
  expect_true(all(d$EVID[sim$ROW] == 0))
  expect_identical(sim$ROW[sim$SIM == 2L], sim$ROW[sim$SIM == 1L])

  ex <- ferx_example("pktte_joint")
  sim <- suppressWarnings(ferx_simulate(ex$model, ex$data, n_sim = 1L,
                                        seed = 1L, horizon = 200))
  tte <- !is.na(sim$OBSERVED)
  expect_true(any(tte))
  expect_true(all(is.na(sim$ROW[tte])))
  d <- utils::read.csv(ex$data, colClasses = c(ID = "character"))
  expect_identical(as.numeric(d$TIME[sim$ROW[!tte]]), sim$TIME[!tte])
})
