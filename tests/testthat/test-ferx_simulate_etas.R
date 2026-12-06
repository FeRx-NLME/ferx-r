# Simulating a fit's subjects at their EBEs (ferx-r #836, ferx-core #3424), and
# the occasion labels of `fit$ebe_kappas` that make it possible. The oracle is
# the fit's own sdtab IPRED, bit for bit: a subject simulated at its eta-hat and
# kappa-hat on its fitted records has the individual prediction the fit scored.
#
# Fixtures: warfarin_iov (one-cpt oral, analytic), and iov_dose_only, the same
# data where subject 1 has a dose-only occasion 7 at t = 60 inside occasion 1
# and subject 2's first dose is a dose-only occasion 1 before its observation
# occasions 2 and 3. Core orders a subject's kappa-hat groups observation
# occasions first, then dose-only ones, so the labels are 1 2 7 and 2 3 1.

etas_fixture <- local({
  cache <- list()
  function(name, settings = list()) {
    key <- paste(name, deparse(settings), collapse = "")
    if (is.null(cache[[key]])) {
      model <- ferx_example("warfarin_iov")$model
      data <- switch(name,
        warfarin_iov = ferx_example("warfarin_iov")$data,
        iov_dose_only = test_path("fixtures", "iov_dose_only", "iov_dose_only.csv")
      )
      fit <- suppressWarnings(ferx_fit(model, data, method = "foce", covariance = FALSE,
                                       verbose = FALSE, settings = settings))
      cache[[key]] <<- list(model = model, data = data, fit = fit)
    }
    cache[[key]]
  }
})

occ_by_id <- function(fit) split(fit$ebe_kappas$OCC, fit$ebe_kappas$ID)[c("1", "2")]

test_that("ebe_kappas$OCC is core's label for each kappa-hat (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  # The rebuild from the observation occasions gave 1 2 3 and 2 3 3 (a
  # duplicated key) here.
  expect_identical(occ_by_id(f), list(`1` = c(1L, 2L, 7L), `2` = c(2L, 3L, 1L)))
  expect_identical(nrow(f$ebe_kappas), 22L)  # 10 subjects x 2, plus 2 dose-only
})

test_that("the labels survive a save / load round trip (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  path <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(f, path))
  loaded <- ferx_load_fit(path)
  expect_identical(loaded$ebe_kappas, f$ebe_kappas)
  expect_identical(occ_by_id(loaded), list(`1` = c(1L, 2L, 7L), `2` = c(2L, 3L, 1L)))
})

test_that("a fit saved before core recorded labels: observation labels, then NA (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  old <- fitrx_edit_fit(f, function(w) {
    w$iov$ebe_kappa_occasions <- NULL
    w
  })
  # The observation occasions come first in core's order, so their labels are
  # exact; the dose-only occasion's label is unknown, never invented.
  expect_identical(occ_by_id(old), list(`1` = c(1L, 2L, NA), `2` = c(2L, 3L, NA)))
  # The kappas themselves are untouched.
  expect_identical(old$ebe_kappas$KAPPA_CL, f$ebe_kappas$KAPPA_CL)
})
