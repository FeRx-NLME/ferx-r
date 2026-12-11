# An explicit argument to ferx_covariance() / ferx_sir() on a fit that records
# no settings goes to the engine as an option, not into a synthesised default
# record (ferx-core #3579). The engine takes a recorded `ode_abstol` as set, so
# a default record's 1e-6 overrode the model file's own, and the same fit
# scored differently with and without the argument.

# ferx-core #2960's x1e-4 oral Michaelis-Menten fixture, with a covariance step
# and an `ode_abstol` its file states.
rl_fit <- function() {
  model <- withr::local_tempfile(fileext = ".ferx", .local_envir = parent.frame())
  text <- readLines(test_path("fixtures", "ode_abstol_e4.ferx"))
  text <- sub("covariance = false", "covariance = true\n  ode_abstol = 1e-12", text,
              fixed = TRUE)
  writeLines(text, model)
  suppressWarnings(ferx_fit(model, normalizePath(test_path("fixtures", "ode_abstol_e4.csv")),
                            verbose = FALSE))
}

# `fit` as a bundle that records neither a scoring nor a SIR record.
rl_without_records <- function(fit) {
  fitrx_edit_fit(fit, function(w) {
    w$scoring_settings <- NULL
    if (!is.null(w$sir)) w$sir$settings <- NULL
    w
  })
}

rl_sir_fields <- function(fit) {
  fit[c("sir_ess", "sir_ci_theta", "sir_ci_omega", "sir_ci_sigma")]
}

test_that("an explicit argument on a record-less fit is an engine option; on a fit with a record it edits the record (#3579)", {
  skip_on_cran()
  fit <- rl_fit()
  expect_false(is.null(fit$scoring_settings))
  args <- ferx:::.ferx_fit_record_args(fit, scoring = list(mu_referencing = FALSE),
                                       sir = list(samples = 300L))
  expect_false(args$scoring_settings$mu_referencing)
  expect_identical(args$sir_settings$samples, 300L)
  expect_identical(args$sir_settings$scoring, fit$scoring_settings)
  expect_identical(args$engine_options, list(keys = character(0), values = character(0)))

  bare <- rl_without_records(fit)
  args <- ferx:::.ferx_fit_record_args(bare, scoring = list(mu_referencing = FALSE),
                                       sir = list(samples = 300L, scale = "natural"))
  expect_null(args$scoring_settings)
  expect_null(args$sir_settings)
  expect_identical(args$engine_options,
                   list(keys = c("mu_referencing", "sir_samples", "sir_scale"),
                        values = c("false", "300", "natural")))
})

test_that("ferx_covariance(mu_referencing =) on a record-less fit keeps the file's ode_abstol (#3579)", {
  skip_on_cran()
  fit <- rl_fit()
  expect_false(is.null(fit$cov_matrix))
  recorded <- fit$scoring_settings$mu_referencing
  bare <- rl_without_records(fit)
  expect_null(bare$scoring_settings)
  plain <- ferx_covariance(bare)
  expect_false(is.null(plain$cov_matrix))
  # Mutation: restore the synthesised default record in .ferx_fit_record_args()
  # and the SEs differ, its 1e-6 ode_abstol overriding the file's 1e-12:
  # measured max |dSE/SE| 0.37 (ferx-core 2a84fc45, macOS arm64).
  expect_identical(ferx_covariance(bare, mu_referencing = recorded)$cov_matrix,
                   plain$cov_matrix)
})

test_that("ferx_sir(sir_* =) on a record-less fit keeps the file's ode_abstol (#3579)", {
  skip_on_cran()
  fit <- rl_fit()
  bare <- rl_without_records(fit)
  default_samples <- ferx:::.ferx_default_settings("sir_settings")$samples
  plain <- ferx_sir(bare)
  # Mutation: restore the synthesised default record and the draws differ:
  # measured ESS 1.141 -> 1.218 (ferx-core 2a84fc45, macOS arm64).
  expect_identical(rl_sir_fields(ferx_sir(bare, sir_samples = default_samples)),
                   rl_sir_fields(plain))
  # The argument reaches the engine, and the run records the file's tolerance.
  ran <- ferx_sir(bare, sir_samples = 300L, sir_resamples = 100L)
  expect_identical(ran$sir_settings$samples, 300L)
  expect_identical(ran$sir_settings$resamples, 100L)
  expect_identical(ran$sir_settings$scoring$ode_abstol, 1e-12)
})

test_that("the glue refuses an option key the step does not take as an argument (#3579)", {
  skip_on_cran()
  fit <- rl_fit()
  expect_error(
    ferx:::ferx_rust_covariance(fit$bundle, fit$model_path, fit$data_path, NULL,
                                "inner_maxiter", "5", "", character(), character(),
                                0L, FALSE),
    "`inner_maxiter` is not an option ferx_covariance takes here", fixed = TRUE
  )
})
