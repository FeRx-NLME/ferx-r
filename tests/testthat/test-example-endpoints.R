# The bundled count, Markov and repeated-TTE examples fit from R. Each model
# and dataset is a copy of ferx-core's at the pinned revision (examples/,
# data/, nonmem_anchor/), and the references are the NONMEM 7.5.1 runs
# ferx-core records for them: nonmem_anchor/results/count_*_laplace.ext,
# tests/reference/rtte_*/nonmem.ext and tests/nonmem/ctmm_2state.ext.
#
# Tolerances, measured on macOS arm64 at pin c92fa891 (largest gap to NONMEM):
# counts 4.8e-5 relative on a parameter and 1.3e-7 on the OFV; RTTE 4.5e-4
# relative (omega; the rtte .ext files print 6 significant digits) and 1.5e-5
# on the OFV. The bounds below leave roughly 4-10x headroom.

fit_example <- function(name, ...) {
  ex <- ferx_example(name)
  ferx_fit(ex$model, ex$data, verbose = FALSE, ...)
}

# Every estimate of `fit` (theta in file order, then the omega diagonal)
# against a named reference vector, plus the OFV.
expect_matches_nonmem <- function(fit, ref, ofv, tol, ofv_tol = 1e-3) {
  est <- c(fit$theta, diag(fit$omega))
  expect_named(est, names(ref))
  for (p in names(ref)) {
    expect_equal(unname(est[[p]]), ref[[p]], tolerance = tol, label = p)
  }
  expect_lt(abs(fit$ofv - ofv), ofv_tol)
}

test_that("ctmm_2state fits to NONMEM's optimum", {
  fit <- fit_example("ctmm_2state")
  expect_true(isTRUE(fit$converged))
  expect_lt(abs(fit$ofv - 606.98181), 0.01)
  expect_lt(max(abs(unname(fit$theta[c("LQ01", "LQ10")]) -
                      c(-0.540113, -1.215660))), 0.01)
})

test_that("dtmm_2state reaches its optimum below NONMEM's stopping point", {
  # NONMEM LAPLACE stopped at 1049.403 (omega 0.063 / 0.311); from the model's
  # own inits ferx reaches 1046.8937896 (omega 0.186 / 0.093). The objective
  # itself is anchored at NONMEM's estimates in test-markov.R. Two-sided, so a
  # likelihood change in either direction fails: dropping the DOSE term gives
  # 1075.674, reversing the record order 1054.51.
  fit <- fit_example("dtmm_2state")
  expect_true(isTRUE(fit$converged))
  expect_lt(abs(fit$ofv - 1046.8937896), 1e-3)
  expect_named(fit$theta, c("A_AS", "B_DOSE", "A_SA"))
  expect_identical(rownames(fit$omega), c("ETA_AS", "ETA_SA"))
})

test_that("count_poisson matches NONMEM LAPLACE", {
  fit <- fit_example("count_poisson")
  expect_true(isTRUE(fit$converged))
  expect_matches_nonmem(
    fit,
    c(BASE = 3.9602458095588542, BETA = 0.67907503400520985,
      GAM = -0.41834633424933099, ETA_C = 0.26942729404340099),
    ofv = 1514.5136399860762, tol = 5e-4
  )
})

test_that("count_negbin matches NONMEM LAPLACE and beats Poisson on its data", {
  # lme4::glmer.nb is not the reference: its logLik is not this Laplace
  # objective (ferx-core tests/count_nonmem_anchor.rs).
  fit <- fit_example("count_negbin")
  expect_true(isTRUE(fit$converged))
  expect_matches_nonmem(
    fit,
    c(BASE = 4.3630035858497145, BETA = 0.30348112701011676,
      GAM = -0.63003057848459387, R = 2.5340085110766495,
      ETA_C = 0.21235863035183269),
    ofv = 1697.3555547198887, tol = 5e-4
  )
  pois <- ferx_fit(ferx_example("count_poisson")$model,
                   ferx_example("count_negbin")$data, verbose = FALSE)
  expect_gt(pois$ofv - fit$ofv, 3.84)
})

test_that("count/simulate_dataset.R writes the bundled count CSVs", {
  skip_on_cran()
  gen <- system.file("examples", "count", "simulate_dataset.R", package = "ferx")
  env <- new.env()
  env$count_out_dir <- tempfile("count")
  dir.create(env$count_out_dir)
  on.exit(unlink(env$count_out_dir, recursive = TRUE), add = TRUE)
  sys.source(gen, envir = env)
  for (nm in c("count_poisson", "count_negbin")) {
    expect_identical(
      readLines(file.path(env$count_out_dir, paste0(nm, ".csv"))),
      readLines(ferx_example(nm)$data),
      label = nm
    )
  }
})

test_that("rtte_weibull_reset matches NONMEM LAPLACE", {
  skip_on_cran()
  fit <- fit_example("rtte_weibull_reset")
  expect_true(isTRUE(fit$converged))
  expect_matches_nonmem(
    fit,
    c(TVSCALE = 5.15939, TVSHAPE = 1.52987, ETA_SCALE = 0.132247),
    ofv = 3175.8629396251690, tol = 2e-3
  )
})

test_that("rtte_exponential under FOCEI matches NONMEM LAPLACE; SAEM converges", {
  skip_on_cran()
  # The model file asks for SAEM, whose omega moves with the seed (0.108 to
  # 0.180 over seeds 1-5 and 31); FOCEI is the deterministic route to the MLE.
  fit <- suppressWarnings(fit_example("rtte_exponential", method = "focei"))
  expect_true(isTRUE(fit$converged))
  expect_matches_nonmem(
    fit, c(TVLAMBDA = 0.140618, ETA_LAMBDA = 0.164496),
    ofv = 1748.4926750651050, tol = 2e-3
  )
  saem <- fit_example("rtte_exponential")
  expect_true(isTRUE(saem$converged))
  expect_identical(saem$method, "SAEM")
})
