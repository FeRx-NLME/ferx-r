# `saem_kernel = "hmc"` (ferx-core #3784) reaches the engine from R.

test_that("saem_kernel = \"hmc\" samples every subject by HMC", {
  skip_on_cran()
  ex <- ferx_example("warfarin_saem")
  kernel_fit <- function(kernel) {
    ferx_fit(
      ex$model, ex$data,
      method = "saem", verbose = FALSE, covariance = FALSE,
      settings = list(n_exploration = 15L, n_convergence = 15L, seed = 42L,
                      saem_kernel = kernel)
    )
  }
  hmc <- kernel_fit("hmc")
  expect_true(is.finite(hmc$ofv))
  expect_identical(hmc$saem_n_subjects_hmc, hmc$n_subjects)
  expect_false(isTRUE(all.equal(hmc$theta, kernel_fit("rw")$theta, tolerance = 1e-12)))
})
