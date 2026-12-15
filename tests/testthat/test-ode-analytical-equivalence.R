# Each standard analytical PK model ships with an ODE-form sibling that is its
# hand transcription (amount-based states, concentration read out via
# `[scaling] obs_scale = V`/`V1`). We predict and fit both forms on the
# *analytical* model's dataset so the dosing/observation grid is identical.
#
# Every sibling's [odes] system is linear in the states, so the default
# `ode_method = auto` never reaches the integrator: it solves the system exactly
# by the matrix exponential (ferx-core #852). A default-settings comparison
# therefore checks the exact linear path against the closed form -- two exact
# engines, agreeing to rounding (PRED ~1e-14 relative, OFV ~1e-8 measured). To
# exercise the integrator as well, each pair is checked a second time with
# `ode_method = rk45` written into a copy of the ODE model, which integrates
# at the tight `ode_reltol`/`ode_abstol` in the model's [fit_options] (PRED
# ~6e-11 relative, OFV ~1e-7 measured). `fit$ode_linear_exact` pins which route
# each fit took, so a change in the engine's route choice fails here instead of
# silently turning one leg into a copy of the other.
#
# The OFV is the FOCE(I) objective at the shared initial parameters, so it also
# solves the per-subject inner EBE modes. Both forms use analytic
# sensitivities (closed-form, matrix-exponential or RK45-integrated). The
# three_cpt_iv / two_cpt_oral_cov / three_cpt_oral pairs once diverged by up to
# ~18 OFV units when the two inner solves landed on different modes of a
# multimodal subject objective; ferx-core #378 fixed that, and these bands
# guard against it returning. Set FERX_OFV_MEASURE=1 to print each residual.
#
# The exhaustive PRED equivalence check across every dosing mode (bolus,
# infusion, multi-dose, steady state, lag, bioavailability) lives in ferx-core's
# tests/analytical_ode_equivalence.rs; this guards the *shipped* example files.

# analytical name -> ODE sibling and fit method.
ode_pairs <- list(
  list(an = "one_cpt_iv",       ode = "one_cpt_iv_ode",       method = "foce"),
  list(an = "warfarin",         ode = "warfarin_ode",         method = "foce"),
  list(an = "two_cpt_iv",       ode = "two_cpt_iv_ode",       method = "foce"),
  list(an = "two_cpt_oral_cov", ode = "two_cpt_oral_cov_ode", method = "focei"),
  list(an = "three_cpt_iv",     ode = "three_cpt_iv_ode",     method = "foce"),
  list(an = "three_cpt_oral",   ode = "three_cpt_oral_ode",   method = "foce"),
  list(an = "bioavailability",  ode = "bioavailability_ode",  method = "focei")
)

# The two routes for an ODE model: `auto` (the model file as shipped; exact on a
# linear system) and `rk45` (integrated). Tolerances sit well above the
# residuals measured above but below what the default 1e-4 RK45 tolerance
# gives (~1e-6 relative PRED), so the integrated leg also guards the
# ode_reltol plumbing.
ode_routes <- list(
  list(route = "auto", linear_exact = TRUE,  pred_tol = 1e-12, ofv_band = 1e-3),
  list(route = "rk45", linear_exact = FALSE, pred_tol = 1e-8,  ofv_band = 1e-3)
)

# The ODE model file for a route: as shipped for `auto`, else a temp copy with
# `ode_method = <route>` added to its [fit_options].
ode_model_for_route <- function(path, route) {
  if (route == "auto") return(path)
  txt <- readLines(path)
  at  <- grep("^\\[fit_options\\]", txt)
  stopifnot(length(at) == 1L)
  out <- tempfile(fileext = ".ferx")
  writeLines(append(txt, sprintf("  ode_method = %s", route), after = at), out)
  out
}

for (pair in ode_pairs) for (r in ode_routes) {
  analytical <- pair$an
  ode        <- pair$ode

  test_that(sprintf("ODE form '%s' (%s) matches analytical '%s' (PRED)",
                    ode, r$route, analytical), {
    an_ex  <- ferx_example(analytical)
    ode_ex <- ferx_example(ode)

    # Use the analytical model's dataset for both so the comparison is
    # apples-to-apples (same doses, same observation times).
    data <- an_ex$data

    an_pred  <- ferx_predict(an_ex$model, data)
    ode_pred <- ferx_predict(ode_model_for_route(ode_ex$model, r$route), data)

    expect_equal(nrow(ode_pred), nrow(an_pred))
    expect_equal(ode_pred$TIME, an_pred$TIME)
    expect_true(all(is.finite(ode_pred$PRED)))
    expect_equal(ode_pred$PRED, an_pred$PRED, tolerance = r$pred_tol)
  })
}

# OFV equivalence (tolerance band). Evaluated at the shared initial parameters
# (settings = list(maxiter = 0)): no outer optimisation runs, so it is a
# deterministic check of the likelihood surface at theta0 -- though the FOCE OFV
# still solves the inner EBE modes per subject, which is why it is slower than
# the PRED check.
fit_at_init <- function(model_path, data_path, method) {
  # covariance = FALSE and maxiter = 0 intentionally override the model file's
  # [fit_options]; suppress the resulting (expected) override warnings.
  suppressWarnings(ferx_fit(
    model_path, data_path,
    method = method, covariance = FALSE, verbose = FALSE,
    settings = list(maxiter = 0)
  ))
}

for (pair in ode_pairs) for (r in ode_routes) {
  analytical <- pair$an
  ode        <- pair$ode
  method     <- pair$method

  test_that(sprintf("ODE form '%s' (%s) OFV is within %.2g of analytical '%s'",
                    ode, r$route, r$ofv_band, analytical), {
    skip_on_cran()
    an_ex  <- ferx_example(analytical)
    ode_ex <- ferx_example(ode)
    data   <- an_ex$data

    an_ofv  <- fit_at_init(an_ex$model, data, method)$ofv
    ode_fit <- fit_at_init(ode_model_for_route(ode_ex$model, r$route), data,
                           method)
    ode_ofv <- ode_fit$ofv

    # Measurement scaffold: set FERX_OFV_MEASURE=1 to print the actual residual
    # per pair and route without failing. Use this after a ferx-core pin bump
    # to see how far each band can be tightened. Lines are tagged
    # "[OFV-MEASURE]" so they are easy to grep out of test logs.
    if (nzchar(Sys.getenv("FERX_OFV_MEASURE"))) {
      message(sprintf(
        "[OFV-MEASURE] %-20s %-4s an=%.6f ode=%.6f |diff|=%.3g band=%.2g",
        ode, r$route, an_ofv, ode_ofv, abs(ode_ofv - an_ofv), r$ofv_band
      ))
    }

    # Which engine ran: the matrix exponential under `auto`, RK45 otherwise.
    expect_identical(ode_fit$ode_linear_exact, r$linear_exact)
    expect_true(is.finite(an_ofv) && is.finite(ode_ofv))
    expect_lt(abs(ode_ofv - an_ofv), r$ofv_band)
  })
}

# `ode_template NAME(...)` generates the standard disposition ODE from the named
# model (ferx-core #363). The generated form must predict identically to BOTH
# the analytical `pk two_cpt_oral` and the hand-written ODE sibling
# `two_cpt_oral_cov_ode` -- it desugars to exactly the latter. This guards the
# shipped `*_ode_template` example; the exhaustive per-dosing-mode check lives
# in ferx-core's tests/ode_template_equivalence.rs.
test_that("ode_template form matches analytical and hand-ODE (PRED)", {
  an_ex   <- ferx_example("two_cpt_oral_cov")
  ode_ex  <- ferx_example("two_cpt_oral_cov_ode")
  tmpl_ex <- ferx_example("two_cpt_oral_cov_ode_template")
  data    <- an_ex$data

  an_pred   <- ferx_predict(an_ex$model,  data)
  ode_pred  <- ferx_predict(ode_ex$model, data)
  tmpl_pred <- ferx_predict(tmpl_ex$model, data)

  # `ode_template` is ferx-core parser syntax (FeRx-NLME/ferx-core#363). On an
  # engine that predates it the model fails to parse ("No PK model found in
  # [structural_model] block"); ferx_predict() does NOT error in that case -- it
  # prints the parse error and returns a 0-row result -- so detect the empty
  # result and skip. The test activates automatically once src/rust/Cargo.lock
  # is bumped to a ferx-core that supports ode_template (after #363 merges).
  skip_if(is.null(tmpl_pred) || nrow(tmpl_pred) == 0L,
          "ode_template not supported by pinned ferx-core (model did not parse)")

  expect_equal(nrow(tmpl_pred), nrow(an_pred))
  expect_true(all(is.finite(tmpl_pred$PRED)))
  expect_equal(tmpl_pred$PRED, an_pred$PRED,  tolerance = 1e-3)
  expect_equal(tmpl_pred$PRED, ode_pred$PRED, tolerance = 1e-3)
})
