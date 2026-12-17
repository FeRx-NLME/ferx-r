# ferx_bic() returns ferx-core's model_selection::bic() on the fit's bytes
# (#889). The penalty arithmetic and its NaN cases are core's and tested there;
# these tests pin what R hands back: the data OFV plus the documented penalty,
# on fits with and without priors, before and after a .fitrx round trip.

bic_types <- c("mixed", "fixed", "iiv", "random")

# The documented penalty, computed here from the fit's tally as an oracle.
bic_penalty <- function(fit, type) {
  inp <- fit$bic_inputs
  n_par <- fit$n_parameters
  ln_subj <- log(fit$n_subjects)
  ln_obs <- log(inp$n_obs)
  sigma_random <- isTRUE(inp$sigma_random)
  n_random <- inp$theta_random + inp$omega + inp$kappa +
    if (sigma_random) inp$sigma else 0L
  n_fixed <- inp$theta_fixed + if (sigma_random) 0L else inp$sigma
  term <- function(count, ln) if (count == 0L) 0 else count * ln
  switch(type,
    fixed  = term(n_par, ln_obs),
    random = term(n_par, ln_subj),
    iiv    = term(inp$omega, ln_subj),
    mixed  = term(n_random, ln_subj) + term(n_fixed, ln_obs)
  )
}

# The four variants on `fit` match the data OFV plus the penalty, and "fixed"
# is fit$bic.
expect_bic_on_data_ofv <- function(fit) {
  expect_equal(ferx_bic(fit, "fixed"), fit$bic)
  for (ty in bic_types) {
    expect_equal(ferx_bic(fit, ty), fit$ofv_data + bic_penalty(fit, ty),
                 info = ty)
  }
}

save_and_load <- function(fit) {
  f <- tempfile(fileext = ".fitrx")
  on.exit(unlink(f), add = TRUE)
  ferx_save_fit(fit, f)
  ferx_load_fit(f)
}

test_that("a priored fit's BIC is built on ofv_data, not the penalized ofv (#889)", {
  skip_on_cran()
  fit <- priored_warfarin_fit()
  # Premise: the prior's share is large enough to tell the two apart.
  expect_gt(fit$ofv_prior, 1e-6)
  expect_bic_on_data_ofv(fit)
  expect_false(isTRUE(all.equal(ferx_bic(fit, "fixed"),
                                fit$ofv + bic_penalty(fit, "fixed"))))
})

test_that("a priored fit's BIC survives ferx_save_fit() / ferx_load_fit() (#889)", {
  skip_on_cran()
  fit <- priored_warfarin_fit()
  back <- save_and_load(fit)
  expect_bic_on_data_ofv(back)
  for (ty in bic_types) {
    expect_identical(ferx_bic(back, ty), ferx_bic(fit, ty), info = ty)
  }
})

test_that("an unpriored fit's BIC is unchanged, bit for bit (#889)", {
  skip_on_cran()
  fit <- warfarin_fit()
  expect_identical(fit$ofv_data, fit$ofv)
  expect_bic_on_data_ofv(fit)
  # The R arithmetic ferx_bic() ran before #889, on fit$ofv: the same doubles.
  for (ty in bic_types) {
    expect_identical(ferx_bic(fit, ty), fit$ofv + bic_penalty(fit, ty),
                     info = ty)
  }
  back <- save_and_load(fit)
  for (ty in bic_types) {
    expect_identical(ferx_bic(back, ty), ferx_bic(fit, ty), info = ty)
  }
})

test_that("mixed is the default", {
  skip_on_cran()
  fit <- warfarin_fit()
  expect_identical(ferx_bic(fit), ferx_bic(fit, "mixed"))
})

test_that("a tally that disagrees with n_parameters yields NA with a warning", {
  skip_on_cran()
  fit <- fitrx_edit_fit(warfarin_fit(), function(w) {
    w$bic_inputs$omega <- w$bic_inputs$omega + 1L
    w
  })
  for (ty in bic_types) {
    expect_warning(b <- ferx_bic(fit, ty), "reports no", fixed = TRUE)
    expect_identical(b, NA_real_)
  }
})

test_that("an all-zero tally (an edited bundle) yields NA with a warning", {
  skip_on_cran()
  fit <- fitrx_edit_fit(warfarin_fit(), function(w) {
    for (k in c("n_obs", "theta_random", "theta_fixed", "omega", "kappa",
                "sigma")) {
      w$bic_inputs[[k]] <- 0L
    }
    w
  })
  for (ty in bic_types) {
    expect_warning(b <- ferx_bic(fit, ty), "reports no", fixed = TRUE)
    expect_identical(b, NA_real_)
  }
})

test_that("a fit with no bundle yields NA with a warning", {
  skip_on_cran()
  # A fit the engine could not serialize carries no bundle; it is still a fit.
  fit <- unsealed_fit(warfarin_fit())
  fit$bundle <- NULL
  for (ty in bic_types) {
    expect_warning(b <- ferx_bic(fit, ty), "no .fitrx bundle", fixed = TRUE)
    expect_identical(b, NA_real_)
  }
})

test_that("input validation", {
  expect_error(ferx_bic(list(ofv = 1)), "ferx_fit")
  expect_error(ferx_bic(structure(list(), class = "ferx_fit"), "aic"), "'arg'")
})
