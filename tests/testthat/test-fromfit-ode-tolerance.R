# A step that starts from a fit integrates at the ODE settings the fit ran at,
# `fit$scoring_settings`, not at the model file's (#853). On ferx-core #2960's
# x1e-4 oral Michaelis-Menten data the fit's `ode_abstol` is scaled to the data
# (ferx-core #3557), which the model file does not state, so a step that
# re-parses the file and does not sync integrates at 1e-6.

ode_e4 <- function() {
  list(model = normalizePath(test_path("fixtures", "ode_abstol_e4.ferx")),
       data = normalizePath(test_path("fixtures", "ode_abstol_e4.csv")))
}

fit_e4 <- function(...) {
  x <- ode_e4()
  suppressWarnings(ferx_fit(x$model, x$data, ...))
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
  # Straddle; measured 0.48.
  old <- without_record(fit)
  unsynced <- ferx_simulate(x$model, x$data, fit = old, etas = old, seed = 1L)
  expect_gt(max_rel(unsynced$IPRED, fit$sdtab$IPRED), 1e-4)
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

test_that("a fit that records no scoring settings predicts at the model file's (#853)", {
  skip_on_cran()
  x <- ode_e4()
  fit <- fit_e4()
  old <- without_record(fit)
  expect_null(old$scoring_settings)
  # The model file states no ODE tolerance, so its are the defaults: the same
  # prediction as a record holding them, bit for bit.
  defaults <- fitrx_edit_fit(fit, function(w) {
    w$scoring_settings$ode_reltol <- 1e-4
    w$scoring_settings$ode_abstol <- 1e-6
    w
  })
  expect_identical(ferx_predict(x$model, x$data, fit = old)$PRED,
                   ferx_predict(x$model, x$data, fit = defaults)$PRED)
  # A saved and reloaded record-less bundle too.
  path <- withr::local_tempfile(fileext = ".fitrx")
  ferx_save_fit(old, path)
  expect_identical(ferx_predict(x$model, x$data, fit = ferx_load_fit(path))$PRED,
                   ferx_predict(x$model, x$data, fit = old)$PRED)
})
