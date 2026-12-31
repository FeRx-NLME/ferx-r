# A step that starts from a fit integrates at the ODE settings the fit ran at,
# `fit$scoring_settings`, not at the model file's (#853). On ferx-core #2960's
# x1e-4 oral Michaelis-Menten data the fit's `ode_abstol` is scaled to the data
# (ferx-core #3557), which the model file does not state, so a step that
# re-parses the file and does not sync integrates at 1e-6.

ode_e4 <- function() {
  list(model = normalizePath(test_path("fixtures", "ode_abstol_e4.ferx")),
       data = normalizePath(test_path("fixtures", "ode_abstol_e4.csv")))
}

fit_e4 <- function(..., model = ode_e4()$model) {
  suppressWarnings(ferx_fit(model, ode_e4()$data, ...))
}

# A copy of the fixture's model with `lines` appended.
e4_model_with <- function(lines) {
  path <- withr::local_tempfile(fileext = ".ferx", .local_envir = parent.frame())
  writeLines(c(readLines(ode_e4()$model), lines), path)
  path
}

# The largest relative difference of two prediction columns.
max_rel <- function(a, b) max(abs(a / b - 1))

# `fit` as an older bundle that records no scoring settings.
without_record <- function(fit) {
  fitrx_edit_fit(fit, function(w) {
    w$scoring_settings <- NULL
    w
  })
}

test_that("the fit records a data-scaled ode_abstol on the x1e-4 fixture (#853)", {
  skip_on_cran()
  fit <- fit_e4()
  # The fixture is only a test of the sync while the record differs from the
  # file's 1e-6; measured 1.05e-10 (ferx-core 2819226, macOS arm64).
  expect_lt(fit$scoring_settings$ode_abstol, 1e-9)
})

test_that("ferx_predict(fit =) PRED is the fit's own PRED (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4()
  pred <- ferx_predict(x$model, x$data, fit = fit)
  expect_identical(pred$TIME, fit$sdtab$TIME)
  expect_lt(max_rel(pred$PRED, fit$sdtab$PRED), 1e-12)
  # Straddle: without the record the file's 1e-6 is used; measured 0.25.
  unsynced <- ferx_predict(x$model, x$data, fit = without_record(fit))
  expect_gt(max_rel(unsynced$PRED, fit$sdtab$PRED), 1e-4)
})

test_that("ferx_simulate(fit =, etas =) IPRED is the fit's own IPRED (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4()
  # Both readers of the from-fit glue: every record, and the fit's own.
  for (selection in c("all", "fit")) {
    sim <- ferx_simulate(x$model, x$data, fit = fit, etas = fit, seed = 1L,
                         selection = selection)
    expect_identical(sim$TIME, fit$sdtab$TIME)
    expect_lt(max_rel(sim$IPRED, fit$sdtab$IPRED), 1e-12)
  }
  # Straddle: etas as a table on a fit that records none integrate at the
  # file's 1e-6; measured 0.48. `etas = old` is no straddle since ferx-core
  # #3579: the engine scales a record-less fit's ode_abstol to the population
  # it simulates; measured 0 (ferx-core c9730d7e, macOS arm64).
  old <- without_record(fit)
  synced_table <- ferx_simulate(x$model, x$data, fit = fit,
                                etas = fit$ebe_etas, seed = 1L)
  expect_lt(max_rel(synced_table$IPRED, fit$sdtab$IPRED), 1e-12)
  unsynced <- ferx_simulate(x$model, x$data, fit = old, etas = old$ebe_etas,
                            seed = 1L)
  expect_gt(max_rel(unsynced$IPRED, fit$sdtab$IPRED), 1e-4)
  scaled <- ferx_simulate(x$model, x$data, fit = old, etas = old, seed = 1L)
  expect_lt(max_rel(scaled$IPRED, fit$sdtab$IPRED), 1e-12)
})

test_that("a ferx_fit(settings =) ode_reltol reaches the from-fit step (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4(settings = list(ode_reltol = 1e-10))
  expect_identical(fit$scoring_settings$ode_reltol, 1e-10)
  pred <- ferx_predict(x$model, x$data, fit = fit)
  expect_lt(max_rel(pred$PRED, fit$sdtab$PRED), 1e-12)
  # Straddle: the same record at the file's (default) reltol; measured 4.4e-5.
  file_reltol <- fitrx_edit_fit(fit, function(w) {
    w$scoring_settings$ode_reltol <- 1e-4
    w
  })
  pred_file <- ferx_predict(x$model, x$data, fit = file_reltol)
  expect_gt(max_rel(pred_file$PRED, fit$sdtab$PRED), 1e-6)
})

test_that("a ferx_fit(settings =) ode_method reaches the from-fit step (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4(settings = list(ode_method = "rodas4"))
  expect_identical(fit$scoring_settings$ode_method, "rodas4")
  pred <- ferx_predict(x$model, x$data, fit = fit)
  expect_lt(max_rel(pred$PRED, fit$sdtab$PRED), 1e-12)
  # Straddle: the same record with the file's (default) stepper; measured 2.5e-5.
  file_method <- fitrx_edit_fit(fit, function(w) {
    w$scoring_settings$ode_method <- "auto"
    w
  })
  pred_file <- ferx_predict(x$model, x$data, fit = file_method)
  expect_gt(max_rel(pred_file$PRED, fit$sdtab$PRED), 1e-6)
})

test_that("ferx_simulate_adaptive(fit =) integrates at the fit's record (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4()
  # The fit's model plus a controller whose one decision, at 48, comes after
  # the last observation (24): at the observations only the data's own dose
  # has been given, so the trajectory is the fit's at its EBEs. The override
  # file states no ODE setting; the fit's record is used all the same.
  adaptive <- e4_model_with(c(
    "", "[adaptive_dosing]",
    "  observe = central / V",
    "  at = [48]",
    "  start_dose = 2e-3",
    "  route = bolus(cmt=1)",
    "  dose_bounds = [1e-4, 1e-2]",
    "  when signal < 1 : increase 25%"
  ))
  trajectory_ipred <- function(f) {
    tr <- ferx_simulate_adaptive(adaptive, x$data, n_sim = 1L, seed = 1L,
                                 fit = f, etas = f$ebe_etas)$trajectories
    tr$IPRED[match(paste(fit$sdtab$ID, fit$sdtab$TIME), paste(tr$ID, tr$TIME))]
  }
  expect_lt(max_rel(trajectory_ipred(fit), fit$sdtab$IPRED), 1e-12)
  # Straddle; measured 0.48.
  expect_gt(max_rel(trajectory_ipred(without_record(fit)), fit$sdtab$IPRED), 1e-4)
})

test_that("uncertainty draws from a fit without a record integrate at the data's tolerance", {
  skip_on_cran()
  # The engine scales `ode_abstol` to the data for such a fit (ferx-core #3579), unless a
  # setting counts as stated: a run's defaults do not (ferx-core #948).
  fit <- fit_e4(covariance = TRUE)
  adaptive <- e4_model_with(c(
    "", "[adaptive_dosing]", "  observe = central / V", "  at = [48]", "  start_dose = 2e-3",
    "  route = bolus(cmt=1)", "  dose_bounds = [1e-4, 1e-2]", "  when signal < 1 : increase 25%"
  ))
  ipred <- function(f) {
    tr <- suppressWarnings(ferx_simulate_adaptive(
      adaptive, ode_e4()$data, n_sim = 1L, seed = 1L, fit = f, uncertainty = list(n_draws = 2L)
    ))$trajectories
    tr$IPRED[tr$TIME <= 24]
  }
  recorded <- ipred(fit)
  expect_lt(max_rel(ipred(without_record(fit)), recorded), 1e-12)
  # Straddle: at the unscaled default; measured 11.2.
  unscaled <- fitrx_edit_fit(fit, function(w) {
    w$scoring_settings$ode_abstol <- 1e-6
    w
  })
  expect_gt(max_rel(ipred(unscaled), recorded), 1)
})

test_that("a fit that records no scoring settings predicts at the model file's (#853)", {
  skip_on_cran()
  # A model file that states its own reltol, so "the file's" and "the
  # defaults" (reltol 1e-4) are two different predictions.
  model <- e4_model_with("  ode_reltol = 1e-8")
  data <- ode_e4()$data
  fit <- fit_e4(model = model)
  expect_identical(fit$scoring_settings$ode_reltol, 1e-8)
  old <- without_record(fit)
  expect_null(old$scoring_settings)
  # A record holding the file's settings (its reltol, the default abstol)
  # predicts the same, bit for bit; one holding the defaults does not.
  record_of <- function(reltol) {
    fitrx_edit_fit(fit, function(w) {
      w$scoring_settings$ode_reltol <- reltol
      w$scoring_settings$ode_abstol <- 1e-6
      w
    })
  }
  pred_old <- ferx_predict(model, data, fit = old)$PRED
  expect_identical(pred_old, ferx_predict(model, data, fit = record_of(1e-8))$PRED)
  expect_false(identical(pred_old, ferx_predict(model, data, fit = record_of(1e-4))$PRED))
  # A saved and reloaded record-less bundle too.
  path <- withr::local_tempfile(fileext = ".fitrx")
  ferx_save_fit(old, path)
  expect_identical(ferx_predict(model, data, fit = ferx_load_fit(path))$PRED, pred_old)
})

test_that("the glue refuses a fit_reading list without its scoring_settings key (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4()
  reading <- ferx:::.ferx_fit_reading(fit, "all", "ferx_predict", "",
                                      model_path = x$model, data_path = x$data)
  expect_true("scoring_settings" %in% names(reading))
  pieces <- ferx:::validate_fit_for_params(fit)
  call <- function(reading) {
    ferx:::ferx_rust_predict_from_fit(
      x$model, x$data, pieces$theta, pieces$omega_flat, pieces$omega_dim,
      pieces$sigma, pieces$omega_iov_flat, pieces$omega_iov_dim,
      pieces$residual_rho, pieces$residual_rho_pairs, pieces$mixture_overrides,
      pieces$packed_estimate, pieces$fit_bindings, reading, pieces$iov_occasion
    )
  }
  expect_s3_class(call(reading), "data.frame")
  reading$scoring_settings <- NULL
  expect_error(call(reading), "fit_reading\\$scoring_settings` is missing")
})
