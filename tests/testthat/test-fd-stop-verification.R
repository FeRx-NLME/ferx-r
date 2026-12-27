# ?ferx_fit's `gradient` and `reconverge_gradient_interval` docs (#899) cite
# ferx-core #3718 / #3721: a FOCE / FOCEI stop of a gradient optimizer under
# gradient = "fd" is verified by a re-run on the exact gradient where the model
# has one, and the fit warns; reconverge_gradient_interval = 1 or BOBYQA keep
# it on finite differences only. This pins the engine to what the docs say.

fd_fit <- function(...) {
  ex <- ferx_example("warfarin")
  suppressWarnings(ferx_fit(
    ex$model, ex$data, method = "focei", verbose = FALSE,
    covariance = FALSE, gradient = "fd", settings = list(...)
  ))
}

exact_rerun <- function(fit) {
  any(grepl("verified by a re-run on the exact analytic gradient",
            fit$warnings, fixed = TRUE))
}

test_that("an fd stop of a gradient optimizer is re-run on the exact gradient", {
  skip_on_cran()
  fit <- fd_fit(optimizer = "nlopt_lbfgs")
  expect_true(exact_rerun(fit))
  # The note names the two ways out that the docs give.
  note <- grep("verified by a re-run", fit$warnings, value = TRUE, fixed = TRUE)
  expect_match(note, "reconverge_gradient_interval = 1", fixed = TRUE)
  expect_match(note, "optimizer = bobyqa", fixed = TRUE)
})

test_that("reconverge_gradient_interval = 1 and BOBYQA stay on finite differences", {
  skip_on_cran()
  expect_false(exact_rerun(fd_fit(optimizer = "nlopt_lbfgs",
                                  reconverge_gradient_interval = 1L)))
  expect_false(exact_rerun(fd_fit(optimizer = "bobyqa")))
})
