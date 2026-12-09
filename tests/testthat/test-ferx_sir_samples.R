# ferx_sir_samples() and fit$sir_resamples_columns (#848): the kept SIR draws,
# labelled and on the scale the sir_ci_* intervals are on.

sir_smp_skip <- "covariance step did not converge - skipping"

# In-fit SIR with draws kept, on `example`; `edit` rewrites the model text.
sir_smp_fit <- function(example, edit = identity) {
  ex <- ferx_example(example)
  mod <- tempfile(fileext = ".ferx")
  writeLines(edit(readLines(ex$model)), mod)
  suppressWarnings(ferx_fit(
    mod, ex$data, method = "foce", verbose = FALSE, covariance = TRUE, sir = TRUE,
    settings = list(maxiter = 30L, sir_samples = 300L, sir_resamples = 150L,
                    sir_seed = 3L, sir_keep_samples = TRUE)
  ))
}

sir_smp_cached <- function(example, edit = identity) {
  fit <- NULL
  function() {
    if (is.null(fit)) fit <<- sir_smp_fit(example, edit)
    fit
  }
}

sir_smp_block <- sir_smp_cached("warfarin_block_omega")
# warfarin_iov has a diagonal Omega; a block on ETA_CL / ETA_V gives one fit
# with every Omega and kappa kind.
sir_smp_iov <- sir_smp_cached("warfarin_iov", function(txt) {
  out <- sub("omega ETA_CL ~ 0.07", "block_omega (ETA_CL, ETA_V) = [0.07, 0.02, 0.02]",
             txt, fixed = TRUE)
  out <- out[!grepl("omega ETA_V  ~ 0.02", out, fixed = TRUE)]
  stopifnot(length(out) == length(txt) - 1L)
  out
})

# Type-7 quantiles of `draws[cols]` as the (n, 2) lower/upper matrix sir_ci_* is.
sir_smp_ci <- function(draws, cols) {
  m <- t(vapply(draws[cols], function(x) unname(quantile(x, c(0.025, 0.975))),
                numeric(2)))
  dimnames(m) <- list(cols, c("lower", "upper"))
  m
}

sir_smp_roundtrip <- function(fit) {
  path <- withr::local_tempfile(fileext = ".fitrx", .local_envir = parent.frame())
  ferx_save_fit(fit, path)
  ferx_load_fit(path)
}

expect_sir_samples_contract <- function(fit) {
  rep <- ferx_sir_samples(fit)
  packed <- ferx_sir_samples(fit, "packed")
  expect_s3_class(rep, "data.frame")
  expect_identical(dim(rep), c(fit$sir_resamples_n, fit$sir_resamples_dim))
  expect_identical(names(packed), names(rep))
  expect_identical(names(rep), rownames(fit$cov_matrix))

  # The packed draws are fit$sir_resamples, reshaped.
  expect_identical(
    unname(as.matrix(packed)),
    matrix(fit$sir_resamples, nrow = fit$sir_resamples_n, byrow = TRUE)
  )

  # The reported draws reproduce every interval (ferx-core #1864's type 7).
  expect_equal(sir_smp_ci(rep, rownames(fit$sir_ci_theta)), fit$sir_ci_theta,
               tolerance = 1e-12)
  expect_equal(sir_smp_ci(rep, rownames(fit$sir_ci_omega)), fit$sir_ci_omega,
               tolerance = 1e-12)
  expect_equal(sir_smp_ci(rep, rownames(fit$sir_ci_sigma)), fit$sir_ci_sigma,
               tolerance = 1e-12)
  if (!is.null(fit$sir_ci_kappa)) {
    expect_equal(sir_smp_ci(rep, rownames(fit$sir_ci_kappa)), fit$sir_ci_kappa,
                 tolerance = 1e-12)
  }

  # The engine's column description: one row per column, in the same order.
  cols <- fit$sir_resamples_columns
  expect_s3_class(cols, "data.frame")
  expect_identical(names(cols), c("name", "block", "packing"))
  expect_identical(nrow(cols), fit$sir_resamples_dim)
  expect_identical(cols$name[cols$block == "theta"], names(fit$theta))

  # Save -> load keeps the description and both scales.
  loaded <- sir_smp_roundtrip(fit)
  expect_identical(loaded$sir_resamples_columns, cols)
  expect_identical(ferx_sir_samples(loaded), rep)
  expect_identical(ferx_sir_samples(loaded, "packed"), packed)
  invisible(rep)
}

test_that("ferx_sir_samples() on a block-Omega fit labels and back-transforms (#848)", {
  fit <- sir_smp_block()
  skip_if(is.null(fit$cov_matrix), sir_smp_skip)
  rep <- expect_sir_samples_contract(fit)
  expect_true("ETA_V ~ ETA_CL" %in% names(rep))
  expect_identical(
    fit$sir_resamples_columns$packing[fit$sir_resamples_columns$block == "omega"],
    # A block Omega packs its whole lower triangle, column-major.
    c("log_chol_diag", "chol_offdiag", "chol_offdiag",
      "log_chol_diag", "chol_offdiag", "log_chol_diag")
  )
  # A variance is positive; the covariance is the Cholesky product, not the
  # packed off-diagonal.
  expect_true(all(rep$ETA_CL > 0) && all(rep$ETA_V > 0))
  packed <- ferx_sir_samples(fit, "packed")
  l11 <- exp(packed$ETA_CL)
  expect_equal(rep[["ETA_V ~ ETA_CL"]], l11 * packed[["ETA_V ~ ETA_CL"]],
               tolerance = 1e-12)
})

test_that("ferx_sir_samples() on an IOV fit reproduces sir_ci_kappa (#848)", {
  fit <- sir_smp_iov()
  skip_if(is.null(fit$cov_matrix), sir_smp_skip)
  expect_false(is.null(fit$sir_ci_kappa))
  rep <- expect_sir_samples_contract(fit)
  expect_true("KAPPA_CL" %in% names(rep))
  expect_identical(fit$sir_resamples_columns$block[
    fit$sir_resamples_columns$name == "KAPPA_CL"], "kappa")
})

test_that("ferx_sir() ships the column description too (#848)", {
  base <- suppressWarnings(warfarin_fit_cov())
  skip_if(is.null(base$cov_matrix), sir_smp_skip)
  fit <- suppressWarnings(ferx_sir(base, sir_samples = 200L, sir_resamples = 100L,
                                   sir_seed = 1L, sir_keep_samples = TRUE))
  expect_sir_samples_contract(fit)
  expect_identical(fit$sir_resamples_columns$packing[
    fit$sir_resamples_columns$block == "sigma"], rep("log", length(fit$sigma)))
})

test_that("ferx_sir_samples() refuses a fit that kept no draws (#848)", {
  base <- suppressWarnings(warfarin_fit_cov())
  skip_if(is.null(base$cov_matrix), sir_smp_skip)
  expect_error(ferx_sir_samples(base), class = "ferx_no_sir_samples_error")
  fit <- suppressWarnings(ferx_sir(base, sir_samples = 50L, sir_resamples = 20L,
                                   sir_seed = 1L, sir_keep_samples = FALSE))
  expect_null(fit$sir_resamples_columns)
  expect_error(ferx_sir_samples(fit), "sir_keep_samples = TRUE", fixed = TRUE,
               class = "ferx_no_sir_samples_error")
  expect_error(ferx_sir_samples(list()), "ferx_fit object")
  expect_error(ferx_sir_samples(fit, "natural"), "should be one of")
})

test_that("a bundle without resamples_columns still gives labelled samples (#848)", {
  fit <- sir_smp_block()
  skip_if(is.null(fit$cov_matrix), sir_smp_skip)
  old <- fitrx_edit_fit(fit, function(w) {
    w$sir$resamples_columns <- NULL
    w
  })
  expect_null(old$sir_resamples_columns)
  expect_identical(ferx_sir_samples(old), ferx_sir_samples(fit))
})
