# Shared cached FOCEI fit on the bundled warfarin example.
#
# testthat sources `helper-*.R` once at the start of `test_dir()`, so the
# closure below is materialised on first call and reused by every test in
# every file that calls `warfarin_fit()`. This avoids re-running a real
# estimation for each test file that needs a live `ferx_fit` object.
#
# `maxiter = 30L` is enough for the warfarin example to settle to a sensible
# point — tests using this helper check output shape, not convergence
# quality, so a low cap keeps CI fast.
warfarin_fit_cov <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex  <- ferx_example("warfarin")
      fit <<- ferx_fit(ex$model, ex$data,
                       method = "focei", verbose = FALSE,
                       covariance = TRUE, settings = list(maxiter = 30L))
    }
    fit
  }
})

warfarin_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex <- ferx_example("warfarin")
      fit <<- ferx_fit(
        ex$model, ex$data,
        method = "focei",
        verbose = FALSE,
        covariance = FALSE,
        settings = list(maxiter = 30L)
      )
    }
    fit
  }
})

# Cached Bayes (MCMC) fit on the bundled warfarin example. Short chains — tests
# check output shape + that the posterior settles near the known estimate, not
# fine-grained convergence.
warfarin_bayes_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex <- ferx_example("warfarin")
      fit <<- ferx_fit(
        ex$model, ex$data,
        method = "bayes", verbose = FALSE,
        settings = list(
          bayes_warmup = 300L, bayes_iters = 600L,
          bayes_chains = 2L, bayes_seed = 1L, n_mh_steps = 8L
        )
      )
    }
    fit
  }
})

# Cached SAEM fit with the conditional-distribution pass enabled (settings =
# list(conddist = TRUE)), on the bundled warfarin_saem example. Small
# nsamp/burnin and exploration/convergence sweeps -- tests check output shape
# (fit$cond_dist / ferx_conddist()), not fine-grained convergence quality.
warfarin_saem_conddist_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex <- ferx_example("warfarin_saem")
      fit <<- ferx_fit(
        ex$model, ex$data,
        method = "saem", verbose = FALSE,
        settings = list(
          n_exploration = 20L, n_convergence = 20L,
          conddist = TRUE, conddist_nsamp = 20L, conddist_burnin = 5L,
          seed = 42L
        )
      )
    }
    fit
  }
})

# Cached FOCEI fit on the warfarin_derived example (tests [derived] / [output]).
warfarin_derived_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex  <- ferx_example("warfarin_derived")
      fit <<- ferx_fit(
        ex$model, ex$data,
        method = "focei",
        verbose = FALSE,
        covariance = FALSE,
        settings = list(maxiter = 30L)
      )
    }
    fit
  }
})

# A copy of the bundled warfarin model with a prior on TVCL, plus the matching
# data path. Written once per test run.
priored_warfarin_paths <- local({
  paths <- NULL
  function() {
    if (is.null(paths)) {
      ex <- ferx_example("warfarin")
      txt <- readLines(ex$model, warn = FALSE)
      i <- grep("theta TVCL(0.134, 0.001, 10.0)", txt, fixed = TRUE)
      stopifnot(length(i) == 1L)
      txt[i] <- "  theta TVCL(0.134, 0.001, 10.0) prior(0.15, rse = 10%)"
      model <- file.path(tempdir(), "warfarin_prior.ferx")
      writeLines(txt, model)
      paths <<- list(model = model, data = ex$data)
    }
    paths
  }
})

# Cached FOCEI fit of that priored model, with the covariance step on (both the
# SIR and the covariance test need the matrix).
priored_warfarin_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      p <- priored_warfarin_paths()
      fit <<- ferx_fit(p$model, p$data,
                       method = "focei", verbose = FALSE,
                       covariance = TRUE, settings = list(maxiter = 30L))
    }
    fit
  }
})
