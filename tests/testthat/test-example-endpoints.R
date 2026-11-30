# The bundled count, Markov and repeated-TTE examples fit from R. Each model
# and dataset is a copy of ferx-core's at the pinned revision (examples/,
# data/, nonmem_anchor/); the references are the ones ferx-core records:
# NONMEM 7.5.1 for the CTMM, lme4 glmer / glmer.nb for the counts
# (nonmem_anchor/count_r_reference.out), and the data-generating values for
# the RTTE models.

fit_example <- function(name) {
  ex <- ferx_example(name)
  ferx_fit(ex$model, ex$data, verbose = FALSE)
}

test_that("ctmm_2state fits to NONMEM's optimum", {
  fit <- fit_example("ctmm_2state")
  expect_true(isTRUE(fit$converged))
  expect_lt(abs(fit$ofv - 606.98181), 0.01)
  expect_lt(max(abs(unname(fit$theta[c("LQ01", "LQ10")]) -
                      c(-0.540113, -1.215660))), 0.01)
})

test_that("dtmm_2state fits with finite estimates and both random effects", {
  # NONMEM LAPLACE stopped at 1049.403 on this likelihood; from the model's
  # own inits ferx reaches a lower OFV (1046.894, macOS arm64, pin c92fa891).
  fit <- fit_example("dtmm_2state")
  expect_true(isTRUE(fit$converged))
  expect_lt(fit$ofv, 1049.403)
  expect_named(fit$theta, c("A_AS", "B_DOSE", "A_SA"))
  expect_true(all(is.finite(fit$se_theta)))
  expect_identical(rownames(fit$omega), c("ETA_AS", "ETA_SA"))
  # The DOSE effect has the data-generating sign.
  expect_gt(fit$theta[["B_DOSE"]], 0)
})

test_that("count_poisson matches lme4::glmer", {
  fit <- fit_example("count_poisson")
  expect_true(isTRUE(fit$converged))
  # glmer: intercept 1.376415130873234, W 0.678942099471635,
  # TRT -0.418354051110100, omega 0.269389262185741.
  expect_equal(unname(log(fit$theta[["BASE"]])), 1.376415, tolerance = 1e-3)
  expect_equal(unname(fit$theta[["BETA"]]), 0.678942, tolerance = 1e-3)
  expect_equal(unname(fit$theta[["GAM"]]), -0.418354, tolerance = 1e-3)
  expect_equal(fit$omega[1, 1], 0.269389, tolerance = 1e-2)
})

test_that("count_negbin matches lme4::glmer.nb and beats Poisson on its data", {
  fit <- fit_example("count_negbin")
  expect_true(isTRUE(fit$converged))
  # glmer.nb: TRT -0.624572, omega 0.212407, r 2.538941. Its intercept
  # (1.449174) differs from ferx's log(BASE) by ~0.024; lme4's NB fit stops at
  # its own tolerance (glmer.nb warns "iteration limit reached"), so only the
  # better-determined parameters are compared tightly.
  expect_equal(unname(fit$theta[["GAM"]]), -0.624572, tolerance = 2e-2)
  expect_equal(unname(fit$theta[["R"]]), 2.538941, tolerance = 2e-2)
  expect_equal(fit$omega[1, 1], 0.212407, tolerance = 2e-2)
  pois <- ferx_fit(ferx_example("count_poisson")$model,
                   ferx_example("count_negbin")$data, verbose = FALSE)
  expect_gt(pois$ofv - fit$ofv, 3.84)
})

test_that("rtte_exponential and rtte_weibull_reset recover their simulation values", {
  skip_on_cran()
  fe <- fit_example("rtte_exponential")
  expect_true(isTRUE(fe$converged))
  expect_lt(abs(fe$theta[["TVLAMBDA"]] - 0.15), 2 * fe$se_theta[["TVLAMBDA"]])

  fw <- fit_example("rtte_weibull_reset")
  expect_true(isTRUE(fw$converged))
  for (p in c("TVSCALE", "TVSHAPE")) {
    truth <- c(TVSCALE = 5, TVSHAPE = 1.5)[[p]]
    expect_lt(abs(fw$theta[[p]] - truth), 2 * fw$se_theta[[p]], label = p)
  }
})
