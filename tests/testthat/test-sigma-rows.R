# print.ferx_fit()'s SIGMA rows are ferx-core's own format_sigma_row
# (ferx-core #3236), through ferx_rust_sigma_row(): R displays the engine's CV%
# rather than computing its own. The layout is the one R's former
# .ferx_sigma_row() printed, byte for byte (core pins it in
# sigma_row_reproduces_ferx_r_layout); the one number that changed is the CV%
# of an SD on the log scale under log-transform-both-sides.

sigma_row <- getFromNamespace(".ferx_sigma_row", "ferx")

test_that("the glue keeps R's SIGMA row layout", {
  expect_identical(
    sigma_row("EPS_PROP", 0.15, "proportional", fixed = FALSE, se = 0.01),
    "  EPS_PROP         [proportional] = 0.150000  (var = 0.022500, CV% = 15.0)  SE = 0.010000\n"
  )
  expect_identical(
    sigma_row("EPS_ADD", 0.8, "additive", fixed = TRUE, se = NA_real_),
    "  EPS_ADD [FIX]    [additive]     = 0.800000  (SD = 0.8000, var = 0.640000)  SE = ---\n"
  )
  expect_identical(
    sigma_row("EPS_X", 1.2, NA_character_, fixed = FALSE, se = NA_real_),
    "  EPS_X            = 1.200000  (var = 1.440000)  SE = N/A\n"
  )
  expect_identical(
    sigma_row("PROP_SD", 0.1, "proportional", fixed = FALSE, se = 0.02, init_as_sd = TRUE),
    paste0("  PROP_SD          [proportional] = 0.100000  (var = 0.010000, CV% = 10.0)",
           "  SE = 0.020000  [initial specified as SD]\n")
  )
  expect_identical(
    sigma_row("add (class 2)", 0.7, "additive", fixed = FALSE, se = 0.035, width = 20L),
    "  add (class 2)        [additive]     = 0.700000  (SD = 0.7000, var = 0.490000)  SE = 0.035000\n"
  )
})

test_that("a log-scale sigma prints the exact log-normal CV% (ferx-core #3236)", {
  # sqrt(exp(0.5^2) - 1) * 100 = 53.29, not 0.5 * 100 nor no CV% at all.
  expect_identical(
    sigma_row("S", 0.5, "additive", fixed = FALSE, se = NA_real_, log_scale = TRUE),
    "  S                [additive]     = 0.500000  (SD = 0.5000, var = 0.250000, CV% = 53.3)  SE = N/A\n"
  )
})

test_that("an LTBS fit carries sigma_log_scale and prints the exact CV%", {
  skip_on_cran()
  ex <- ferx_example("warfarin_ltbs")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE))
  expect_identical(fit$sigma_log_scale, TRUE)
  expect_identical(fit$theta_lower, c(0.001, 0.1, 0.01))
  s <- fit$sigma[[1L]]
  want <- sprintf("CV%% = %.1f)", sqrt(exp(s^2) - 1) * 100)
  row <- grep("^  SIGMA_LOG ", utils::capture.output(print(fit)), value = TRUE)
  expect_length(row, 1L)
  expect_true(grepl(want, row, fixed = TRUE), info = row)
  # Both fields survive a save / load round trip.
  f <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(fit, f))
  loaded <- ferx_load_fit(f)
  expect_identical(loaded$sigma_log_scale, TRUE)
  expect_identical(loaded$theta_lower, fit$theta_lower)
})
