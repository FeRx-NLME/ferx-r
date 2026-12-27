test_that("ferx_get_warnings(as_df = TRUE) returns the underlying data frame", {
  fit <- warfarin_fit_cov()
  df <- ferx_get_warnings(fit, as_df = TRUE)
  # The table, plus each row's `details` payload (ferx-core #2268).
  expect_identical(df[names(df) != "details"], fit$warnings_structured)
  expect_true(is.list(df$details))
  expect_length(df$details, nrow(df))
})
test_that("ferx_get_warnings() prints a grouped summary", {
  fit <- warfarin_fit_cov()
  out <- capture.output(ferx_get_warnings(fit))
  expect_true(any(grepl("ferx fit warnings", out)))
  # Footer tallies are always present
  expect_true(any(grepl("CRITICAL", out)))
  expect_true(any(grepl("WARNING", out)))
  expect_true(any(grepl("INFO", out)))
})
test_that("ferx_get_warnings() rejects non-fit input", {
  expect_error(ferx_get_warnings(list()), "ferx_fit")
})
test_that(".ferx_warning_guidance dispatches the covariance family by message content", {
  # Each message is paired with the category ferx-core's `classify_warning`
  # actually assigns it, not with a hand-picked one. Every message below carries
  # "covariance step failed" or "covariance step" + "not positive definite", so
  # core codes it `covariance_failed`; the regularisation messages carry
  # "covariance step regularized", so core codes those `covariance_regularized`.
  # Neither reaches the code `covariance_step`, which core reserves for its
  # Info-level cost note -- so pinning these to "covariance_step" (as this test
  # did until the routing fix) asserted a pairing production never emits, and
  # every branch under test was dead in the real call path.
  g <- function(msg, category = "covariance_failed") {
    ferx:::.ferx_warning_guidance(category, message = msg)
  }

  # NonPdHessian path: eigenvalue list in message.
  msg_npd <- paste0(
    "Covariance step: Hessian is not positive definite. ",
    "Eigenvalues: [8.4000, 2.1000, -0.0100]. SE estimates not available."
  )
  expect_match(g(msg_npd), "eigenvalue", ignore.case = TRUE)
  expect_match(g(msg_npd), "near-zero|negative", ignore.case = TRUE, perl = TRUE)

  # Ill-conditioned Hessian entries: names a parameter.
  # Every parameter in this message carries one of ferx-core's two cause
  # labels; "non-finite diagonal" was never one of them.
  msg_ic <- paste0(
    "Covariance step failed: Hessian has ill-conditioned entries for the ",
    "following parameter(s) \u2014 theta[CL] (FD stencil non-finite; model may ",
    "overflow at perturbation \u2014 try tuning fd_hessian_step). ",
    "SE estimates not available."
  )
  expect_match(g(msg_ic), "fd_hessian_step", ignore.case = TRUE)

  # Omega non-PD.
  # A tiny POSITIVE minimum eigenvalue: ferx-core writes "near-singular" for
  # this case, not "not positive definite" (covariance.rs picks the descriptor
  # from the sign), so the fixture must too.
  msg_omega <- paste0(
    "Covariance step failed: Omega matrix is not positive definite at ",
    "convergence (min eigenvalue = 1.2e-10; eigenvalues: [0.5000, 1.2e-10]). ",
    "SE estimates not available."
  )
  expect_match(g(msg_omega), "near-singular", ignore.case = TRUE)
  expect_false(grepl("eigenvalue list", g(msg_omega), ignore.case = TRUE))

  # Non-finite OFV.
  msg_ofv <- paste0(
    "Covariance step failed: base OFV is non-finite at convergence ",
    "(likely numerical overflow or underflow in model evaluation). ",
    "SE estimates not available."
  )
  expect_match(g(msg_ofv), "overflow|underflow", ignore.case = TRUE, perl = TRUE)

  # Regularisation: minor, moderate, severe.
  base_reg <- function(sev) paste0(
    "Covariance step regularized: eigenvalue floor applied to FD Hessian ",
    "(1 of 3 free-block eigenvalues clipped; min eig = 1.2e-6, floor = 8.4e-14; ",
    "severity: ", sev, "). Standard errors are likely reliable."
  )
  reg <- function(sev) g(base_reg(sev), category = "covariance_regularized")
  # Anchored on the tier word itself. The previous alternations did not
  # discriminate: "unreliable" contains "reliable", so the severe text matched
  # the minor pattern, and the moderate text matched the severe pattern --
  # swapping the moderate and severe return values kept the suite green.
  expect_match(reg("minor"),    "Minor Hessian regularisation",    fixed = TRUE)
  expect_match(reg("moderate"), "Moderate Hessian regularisation", fixed = TRUE)
  expect_match(reg("severe"),   "Severe Hessian regularisation",   fixed = TRUE)
  # Each tier's own word, and nobody else's.
  expect_false(grepl("Moderate|Severe", reg("minor")))
  expect_false(grepl("Minor|Severe",    reg("moderate")))
  expect_false(grepl("Minor|Moderate",  reg("severe")))
  # Only minor is benign enough to omit the SIR cross-check.
  expect_false(grepl("ferx_sir", reg("minor"), ignore.case = TRUE))
  expect_match(reg("moderate"), "ferx_sir", fixed = TRUE)
  expect_match(reg("severe"),   "ferx_sir", fixed = TRUE)
  # These are count-graded messages (pre ferx-core #1508): the tier said what
  # FRACTION of the eigenvalues were clipped, not how far the SEs moved, so the
  # guidance must not volunteer how common or how benign "minor" is.
  expect_false(grepl("benign|no action", reg("minor"), ignore.case = TRUE))
  expect_match(reg("minor"), "%RSE", fixed = TRUE)

  # Generic fallback for unrecognised message.
  expect_match(g("Covariance step failed"), "identifiability", ignore.case = TRUE)

})

test_that("magnitude-graded regularisation guidance gives the action, not the mechanism (#395)", {
  # Message shape from ferx-core #1508 (cov_diagnostics.rs
  # format_regularized_warning): the tier is an OR over the worst variance
  # inflation and |min eig| / max eig, and core's own sentence already says
  # which leg fired. `interp` is that sentence.
  reg_msg <- function(sev, interp, tail = "", source = "the FD Hessian") {
    paste0(
      "Covariance step regularized: eigenvalue floor applied to ", source,
      " (1 of 13 free-block eigenvalues clipped; min eig = -3.100e-2, ",
      "max eig = 4.200e+3, |min eig|/max eig = 7.38e-6, floor = 4.200e-11; ",
      "worst inflation of a reported variance = 4.400e3x; severity: ", sev,
      "). ", interp, tail
    )
  }
  g <- function(msg) ferx:::.ferx_warning_guidance("covariance_regularized",
                                                   message = msg)
  sev_infl <- paste0("Standard errors for the affected parameters come mostly ",
                     "from the floor rather than from the data and are not ",
                     "reliable; SIR-based confidence intervals are recommended.")
  sev_indef <- paste0("The Hessian was materially altered by the floor and ",
                      "these standard errors are not reliable; SIR-based ",
                      "confidence intervals are recommended.")
  mod <- paste0("Part of the reported standard errors for the affected ",
                "parameters comes from the floor rather than from the data.")

  # Severe: same action on both legs, and no claim that the SEs "come from the
  # floor" -- false on the indefiniteness-only cell.
  for (interp in c(sev_infl, sev_indef)) {
    s <- g(reg_msg("severe", interp))
    expect_match(s, "Severe Hessian regularisation", fixed = TRUE)
    expect_match(s, "ferx_sir()", fixed = TRUE)
    expect_false(grepl("from the floor|mostly", s, ignore.case = TRUE))
  }
  expect_identical(g(reg_msg("severe", sev_infl)), g(reg_msg("severe", sev_indef)))

  # Moderate now fires on fits that used to print minor: "worth a look", not a
  # failure, and still pointing at SIR.
  m <- g(reg_msg("moderate", mod))
  expect_match(m, "Moderate Hessian regularisation", fixed = TRUE)
  expect_match(m, "worth a look", fixed = TRUE)
  expect_match(m, "ferx_sir()", fixed = TRUE)

  # Minor under magnitude grading states the measured bound and asks for
  # nothing; the old hedge is gone.
  n <- g(reg_msg("minor", "Standard errors are likely reliable.",
                 source = "the analytic R-matrix"))
  expect_match(n, "Minor Hessian regularisation", fixed = TRUE)
  expect_match(n, "no action", fixed = TRUE)
  expect_match(n, "less than 1%", fixed = TRUE)
  expect_false(grepl("benign|ferx_sir|%RSE", n))

  # [scaling] obs_scale named as the declining clause: the one-line rewrite,
  # and whether it alone moves the route follows what core says.
  decl <- paste0(" The exact analytic covariance R-matrix was declined because ",
                 "[scaling] obs_scale = ... is in use.")
  alone <- g(reg_msg("severe", sev_infl, paste0(
    decl, " Writing the readout as an explicit expression ([scaling] y = ",
    "central / V) instead of obs_scale moves the fit onto the analytic route.")))
  expect_match(alone, "[scaling] y = central / V", fixed = TRUE)
  expect_match(alone, "moves the fit onto the analytic route", fixed = TRUE)
  expect_match(alone, "Severe Hessian regularisation", fixed = TRUE)

  blocked <- g(reg_msg("severe", sev_infl, paste0(
    " The exact analytic covariance R-matrix was declined because [scaling] ",
    "obs_scale = ... is in use and the model is a mixture model. Writing the ",
    "readout as an explicit expression ([scaling] y = central / V) instead of ",
    "obs_scale clears that clause, but the remaining clause has no one-line ",
    "remedy, so the fit stays on the finite-difference route until all of them ",
    "are cleared.")))
  expect_match(blocked, "[scaling] y = central / V", fixed = TRUE)
  expect_match(blocked, "keep the fit on the finite-difference route", fixed = TRUE)
  expect_false(grepl("moves the fit onto", blocked, fixed = TRUE))

  together <- g(reg_msg("moderate", mod, paste0(
    " The exact analytic covariance R-matrix was declined because gradient = ",
    "fd and [scaling] obs_scale = ... is in use. Dropping gradient = fd and ",
    "writing the readout as an explicit expression ([scaling] y = central / V) ",
    "instead of obs_scale together move the fit onto the analytic route.")))
  expect_match(together, "together with the other changes", fixed = TRUE)

  # ODE tolerances looser than the FD stencil's plateau.
  ode <- g(reg_msg("moderate", mod, paste0(
    " Note that this model integrates ODEs at ode_reltol = 1e-4 / ode_abstol ",
    "= 1e-6, and the FD covariance stencil amplifies integration noise by ",
    "1/h\u00b2; ode_reltol = 1e-6 / ode_abstol = 1e-8 is on the measured ",
    "accuracy plateau for this stencil (#520).")))
  expect_match(ode, "settings = list(ode_reltol = 1e-6, ode_abstol = 1e-8)",
               fixed = TRUE)
  # Neither extra appears unless core named it.
  expect_false(grepl("obs_scale|ode_reltol", g(reg_msg("severe", sev_infl))))
  # A closed-form twin gets the same pointer.
  twin <- g(reg_msg("minor", "Standard errors are likely reliable.", paste0(
    " Note that this model's closed-form absorption ODE twin integrates at ",
    "ode_reltol = 1e-4 / ode_abstol = 1e-6, and the FD covariance stencil ",
    "amplifies integration noise by 1/h2; ode_reltol = 1e-6 / ode_abstol = ",
    "1e-8 is on the measured accuracy plateau for this stencil (#520).")))
  expect_match(twin, "ode_reltol = 1e-6", fixed = TRUE)
  expect_match(twin, "Minor Hessian regularisation", fixed = TRUE)
  # Pure FD route: the rewrite is the whole fit's route change.
  expect_false(grepl("finite-differenced subjects", alone, fixed = TRUE))
})

test_that("hybrid analytic/FD regularisation keeps the route change on those subjects", {
  # ferx-core #1514 / #1516: on the hybrid route the declining clauses belong
  # to the finite-differenced subjects only; everyone else is already
  # analytic, so "moves the fit" / "keeps the fit on FD" would be false.
  # Exact shapes from cov_diagnostics.rs decline_sentences().
  hyb <- function(tail) paste0(
    "Covariance step regularized: eigenvalue floor applied to the hybrid ",
    "analytic/FD R-matrix (1 of 13 free-block eigenvalues clipped; min eig = ",
    "-3.100e-2, max eig = 4.200e+3, |min eig|/max eig = 7.38e-6, floor = ",
    "4.200e-11; worst inflation of a reported variance = 4.400e3x; severity: ",
    "severe). Standard errors for the affected parameters come mostly from the ",
    "floor rather than from the data and are not reliable; SIR-based confidence ",
    "intervals are recommended.", tail)
  g <- function(msg) ferx:::.ferx_warning_guidance("covariance_regularized",
                                                   message = msg)
  alone <- g(hyb(paste0(
    " The finite-differenced subjects declined the exact analytic covariance ",
    "R-matrix because [scaling] obs_scale = ... is in use. Writing the readout ",
    "as an explicit expression ([scaling] y = central / V) instead of obs_scale ",
    "moves those subjects onto the analytic route.")))
  expect_match(alone, "moves the finite-differenced subjects onto the analytic route",
               fixed = TRUE)
  expect_false(grepl("the fit", alone, fixed = TRUE))

  together <- g(hyb(paste0(
    " The finite-differenced subjects declined the exact analytic covariance ",
    "R-matrix because gradient = fd and [scaling] obs_scale = ... is in use. ",
    "Dropping gradient = fd and writing the readout as an explicit expression ",
    "([scaling] y = central / V) instead of obs_scale together move those ",
    "subjects onto the analytic route.")))
  expect_match(together, "moves the finite-differenced subjects onto the analytic route",
               fixed = TRUE)
  expect_false(grepl("the fit", together, fixed = TRUE))

  blocked <- g(hyb(paste0(
    " The finite-differenced subjects declined the exact analytic covariance ",
    "R-matrix because [scaling] obs_scale = ... is in use and the model is a ",
    "mixture model. Writing the readout as an explicit expression ([scaling] ",
    "y = central / V) instead of obs_scale clears that clause, but the ",
    "remaining clause has no one-line remedy, so those subjects stay on the ",
    "finite-difference route until all of them are cleared.")))
  expect_match(blocked,
               "keep the finite-differenced subjects on the finite-difference route",
               fixed = TRUE)
  expect_false(grepl("the fit", blocked, fixed = TRUE))
})

test_that("off-diagonal FD stencil guidance distinguishes pure-FD from hybrid", {
  g <- function(msg) ferx:::.ferx_warning_guidance("covariance_regularized",
                                                   message = msg)
  fd <- g(paste0(
    "Covariance step: off-diagonal FD stencil(s) non-finite for theta[CL]. ",
    "Cross-partial correlation set to 0; SE for these parameter(s) may be ",
    "over-optimistic. Try tuning fd_hessian_step."))
  expect_match(fd, "were set to zero", fixed = TRUE)
  expect_false(grepl("finite-differenced subjects", fd, fixed = TRUE))

  hy <- g(paste0(
    "Covariance step: off-diagonal FD stencil(s) non-finite for theta[CL]. ",
    "Those cross-partials keep only the analytically assembled subjects' ",
    "contribution \u2014 the finite-differenced subjects' share of them is ",
    "missing \u2014 so SE for these parameter(s) may be over-optimistic. Try ",
    "tuning fd_hessian_step."))
  expect_match(hy, "finite-differenced subjects' share", fixed = TRUE)
  expect_match(hy, "analytically assembled subjects' share is kept", fixed = TRUE)
  expect_false(grepl("set to zero", hy, fixed = TRUE))
  for (x in c(fd, hy)) {
    expect_match(x, "Standard errors were produced", fixed = TRUE)
    expect_match(x, "fd_hessian_step", fixed = TRUE)
  }
})

test_that("W_COV_ANALYTIC_SALVAGE is informational, not a failure (ferx-core #1514)", {
  # ferx-core classifies it (Info, CovarianceStep) on its token.
  msg <- paste0(
    "W_COV_ANALYTIC_SALVAGE: 2 of 30 subjects (IDs 7 and 12) are outside the ",
    "exact analytic covariance R-matrix scope; their information terms were ",
    "finite-differenced from their own marginals, and the remaining 28 subjects ",
    "were assembled analytically. Each subject contributes its own term to the ",
    "information matrix, so only the named subjects' terms use a different ",
    "estimator.")
  g <- ferx:::.ferx_warning_guidance("covariance_step", message = msg)
  expect_match(g, "Informational", fixed = TRUE)
  expect_match(g, "complete", fixed = TRUE)
  expect_match(g, "only their terms were finite-differenced", fixed = TRUE)
  expect_false(grepl("unavailable|identifiability", g, ignore.case = TRUE))
  expect_identical(ferx:::.ferx_warning_guidance("covariance", message = msg), g)
})

test_that("the informational covariance_step note does not read as a failure", {
  # Core codes only its Info-level cost note `covariance_step`. It matches none
  # of the targeted branches, so before this arm existed it fell through to the
  # "standard errors unavailable" fallback and told the user the step had failed
  # when it had not yet run.
  # ferx-core's primary cost note, verbatim (api/fit.rs).
  msg <- paste0("Covariance step: 35 parameters \u2192 1225 OFV evaluations ",
                "(finite-difference Hessian). This may take several minutes on ",
                "complex models.")
  g <- ferx:::.ferx_warning_guidance("covariance_step", message = msg)
  expect_match(g, "Informational", ignore.case = TRUE)
  expect_false(grepl("unavailable|identifiability", g, ignore.case = TRUE))
})

test_that("an unrecognised covariance_step message is not called benign", {
  # The informational arm is matched on the message, not on the code alone.
  # Core's `CovarianceStep` classification ends in a catch-all -- any otherwise
  # unmatched message carrying "covariance step:" and "parameters" lands there
  # -- so the code is not proof the message is the cost note. Answering an
  # unknown one "no action needed" fails in the dangerous direction, so it must
  # fall through to the failure fallback instead.
  g <- ferx:::.ferx_warning_guidance(
    "covariance_step",
    message = "Covariance step: something new about 12 parameters."
  )
  # Not the benign cost note (the message is not the cost note) and not the
  # failure fallback either: `covariance_step` is Info by construction, so
  # "standard errors unavailable" would contradict the row it prints under.
  # Not the benign cost note ...
  # Not the benign cost note: that arm matches on the message, never on the
  # code alone, because `covariance_step`'s classification ends in a catch-all.
  # An unrecognised message under it falls through to the generic fallback.
  expect_false(grepl("No action needed", g, fixed = TRUE))
  expect_match(g, "identifiability", ignore.case = TRUE)
})

test_that("a covariance step that succeeded is not reported as unavailable", {
  # ferx-core emits this on the CovarianceStepResult::Success path: the matrix
  # was produced and the SEs exist, they are merely missing their cross-partial
  # terms. `classify_warning` codes it `covariance_regularized` (the
  # "off-diagonal fd stencil" arm), so the routing fix admits it to the
  # covariance block for the first time -- where, before this arm, it matched
  # nothing and inherited "Standard errors unavailable", contradicting the
  # message it prints under.
  msg <- paste0(
    "Covariance step: off-diagonal FD stencil(s) non-finite for theta[CL], ",
    "sigma[1]. Cross-partial correlation set to 0; SE for these parameter(s) ",
    "may be over-optimistic. Try tuning fd_hessian_step."
  )
  g <- ferx:::.ferx_warning_guidance("covariance_regularized", message = msg)
  expect_match(g, "over-optimistic", ignore.case = TRUE)
  expect_match(g, "fd_hessian_step", fixed = TRUE)
  expect_false(grepl("unavailable", g, ignore.case = TRUE))
})

test_that("the legacy `covariance` category still reaches the guidance", {
  # Until #611, `ferx_covariance()` folded the engine's flat covariance
  # warnings into the structured table under `category = "covariance"` -- a
  # fourth token, not one of core's three. It now classifies them with the
  # engine, but a fit object made before that and kept in an `.rds` still
  # carries the token, so it must keep its guidance.
  msg <- paste0(
    "Covariance step failed: Hessian has ill-conditioned entries for the ",
    "following parameter(s) \u2014 theta[CL] (zero diagonal \u2014 flat objective)."
  )
  g <- ferx:::.ferx_warning_guidance("covariance", message = msg)
  expect_match(g, "Hessian diagonal", fixed = TRUE)
})

test_that("a `general` covariance message still gets guidance", {
  # The engine files some "Covariance step ..." messages under `general` (the
  # cancelled step). Every branch is keyed on the message, so such a message is
  # answered exactly as well as one arriving under its own code.
  msg <- paste0(
    "Covariance step failed: Omega matrix is not positive definite at ",
    "convergence."
  )
  g <- ferx:::.ferx_warning_guidance("general", message = msg)
  expect_match(g, "Omega is near-singular", fixed = TRUE)
  # A `general` message that is not about the covariance step stays unhandled.
  expect_null(ferx:::.ferx_warning_guidance("general", message = "Something else"))
})
test_that("ode_rhs_route guidance tells the two RHS-route notes apart (ferx-core #2681)", {
  # The engine's own texts (rhs_route_note(), ferx-core src/parser/rhs_regcode.rs).
  interpreted <- paste0(
    "W_ODE_RHS_INTERPRETED: the [odes] right-hand side runs on the bytecode ",
    "interpreter, not compiled code, because of a statement-level `if` block ",
    "in [odes] line 30. The constructs that keep the interpreter are listed in ",
    "the ODE models page of the documentation, under \"Native right-hand side\"."
  )
  not_native <- paste0(
    "W_ODE_RHS_NOT_NATIVE: the [odes] right-hand side runs as register code ",
    "rather than native code, because the environment variable ",
    "`FERX_NO_RHS_JIT=1` switches native code off. The results are identical; ",
    "only the speed differs."
  )
  g_int <- ferx:::.ferx_warning_guidance("ode_rhs_route", message = interpreted)
  g_nn <- ferx:::.ferx_warning_guidance("ode_rhs_route", message = not_native)
  # An interpreted RHS names a construct, so the advice is to rewrite it.
  expect_match(g_int, "Rewrite the construct the message names", fixed = TRUE)
  # A register-code RHS names none: no rewrite advice, and the one remedy the
  # user controls, the environment switch, is named.
  expect_false(grepl("Rewrite", g_nn, fixed = TRUE))
  expect_match(g_nn, "Nothing in the model needs rewriting", fixed = TRUE)
  expect_match(g_nn, "FERX_NO_RHS_JIT=1", fixed = TRUE)
  expect_match(g_nn, "results are identical", fixed = TRUE)
  # The other two causes carry no environment variable; they still get the
  # register-code advice, keyed on the phrase every cause shares.
  host <- sub("the environment variable `FERX_NO_RHS_JIT=1` switches native code off",
              "Cranelift cannot generate code for this host", not_native, fixed = TRUE)
  host <- sub("W_ODE_RHS_NOT_NATIVE: ", "", host, fixed = TRUE)
  expect_identical(ferx:::.ferx_warning_guidance("ode_rhs_route", message = host), g_nn)
})
test_that("ferx_get_warnings() shows guidance for an unused declaration", {
  # End to end through the printer, with the category ferx-core actually
  # assigns: its unused-declaration messages classify to `general`, not to
  # `unused_parameter`. Pinning this to the hand-made pairing (as it did until
  # the routing fix) asserted a row production never produces.
  msg <- paste0(
    "theta 'TVCL' is declared in [parameters] but not referenced in any model ",
    "expression -- it will not affect predictions or be meaningfully estimated"
  )
  fake <- structure(
    list(
      model_name = "m",
      warnings_structured = data.frame(
        severity      = "warning",
        category      = "general",
        message       = msg,
        source_method = "",
        stringsAsFactors = FALSE
      ),
      warnings = msg,
      condition_number = NULL,
      eta_normality = NULL,
      uses_sde = FALSE
    ),
    class = "ferx_fit"
  )
  # Collapsed and whitespace-normalised before matching: the printer wraps at
  # 70 columns, so asserting on a phrase in a single output line passes or fails
  # on where the wrap happens to fall rather than on the behaviour under test.
  out <- capture.output(ferx_get_warnings(fake))
  flat <- gsub("[[:space:]]+", " ", paste(out, collapse = " "))
  expect_true(
    grepl("Remove it from", flat, fixed = TRUE),
    info = paste("Expected guidance text not found in output:\n",
                 paste(out, collapse = "\n"))
  )
})

# ---- header from test-diagnostics-helpers.R ----
# Unit tests for the pure-R diagnostic/formatting helpers in diagnostics.R:
# the warning-guidance lookup and the cli styling shims. No model fit required.

# ---------------------------------------------------------------------------
# .ferx_warning_guidance
# ---------------------------------------------------------------------------




# ---------------------------------------------------------------------------
# .ferx_use_cli / .ferx_style
# ---------------------------------------------------------------------------




test_that(".ferx_warning_guidance never recommends SDE process noise for positive autocorrelation", {
  pos <- ferx:::.ferx_warning_guidance("dw_autocorrelation", "positive")
  # The remedies the guidance does still name, so this is not a pure negative.
  expect_match(pos, "Positive IWRES autocorrelation")
  expect_match(pos, "transit absorption", fixed = TRUE)
  expect_match(pos, "an extra compartment", fixed = TRUE)
  expect_match(pos, "IOV on ka/F", fixed = TRUE)
  # ferx-core #1426 dropped the equivalent sentence from the engine's own
  # Durbin-Watson warning; R must not contradict it.
  expect_false(grepl("SDE", pos, fixed = TRUE))
  expect_false(grepl("diffusion", pos, fixed = TRUE))
  # The hint used to be toggled by a `uses_sde` argument, so it reached every
  # ODE model without a [diffusion] block - exactly the population it should no
  # longer reach. There is no longer a side of that toggle that shows it.
  expect_false("uses_sde" %in% names(formals(ferx:::.ferx_warning_guidance)))
})
test_that(".ferx_warning_guidance defers to the engine's ar1 advice on a compartment-free model (ferx-core #2815)", {
  # The engine's Algebraic wording, both shapes (with and without a grouping).
  grouped <- paste(
    "Positive IWRES autocorrelation detected (Durbin-Watson = 1.21). Rows of one",
    "`STUDY` group may share what the structural model leaves out. A",
    "`correlation ar1(RHO) by STUDY` line in [error_model] lets them correlate."
  )
  ungrouped <- paste(
    "Positive IWRES autocorrelation detected (Durbin-Watson = 1.21). Rows of one",
    "subject may share what the structural model leaves out. A `correlation",
    "ar1(RHO) by COL` line in [error_model] lets them correlate."
  )
  expect_null(ferx:::.ferx_warning_guidance("dw_autocorrelation", grouped))
  expect_null(ferx:::.ferx_warning_guidance("dw_autocorrelation", ungrouped))
  # The compartmental wording keeps the R hint.
  pk <- paste(
    "Positive IWRES autocorrelation detected (Durbin-Watson = 1.21). Structural",
    "model may be missing dynamics. Consider a transit absorption model,",
    "additional compartment, or IOV on ka/F."
  )
  expect_match(ferx:::.ferx_warning_guidance("dw_autocorrelation", pk),
               "transit absorption", fixed = TRUE)
})
test_that(".ferx_warning_guidance returns negative-autocorrelation guidance", {
  neg <- ferx:::.ferx_warning_guidance("dw_autocorrelation", "Negative autocorrelation")
  expect_match(neg, "Negative IWRES autocorrelation")
})
# Every token ferx-core's `WarningCode::as_str()` can emit, minus `general`.
# Hand-transcribed, and deliberately so: `.core_warning_cats()` below
# checks it against the real thing whenever a sibling ferx-core checkout is
# present, which is the only mechanism here that can notice core growing a code.
.core_warning_cats <- function() {
  c(
    "absorption_twin_declined", "bloq_method", "boundary_estimate", "cancelled",
    "condition_number", "convergence", "covariance_failed",
    "covariance_regularized", "covariance_step", "data_quality",
    "degenerate_clearance_or_volume",
    "dw_autocorrelation", "ebe_not_stationary", "ebe_start_dependent", "eps_shrinkage",
    "eta_normality", "eta_shrinkage",
    "experimental", "flat_parameter", "flip_flop", "gradient_fallback",
    "high_correlation", "importance_sampling", "inflated_rse",
    "init_not_representable", "init_outside_bounds", "lower_optimum_probe",
    "mu_referencing",
    "multi_start", "ode_rhs_route", "ode_solver", "omega_structure", "optimizer_config",
    "optimizer_health", "parameter_at_runaway_guard", "practically_unidentifiable",
    "simulation", "sir",
    "stalled_at_init", "threads", "uncertainty_draws_skipped", "vi_bad_basin"
  )
}

# Categories that reach `.ferx_warning_guidance()` without being ferx-core
# `WarningCode` tokens.
#
#   covariance        - assigned by ferx_covariance() to the engine's flat
#                       covariance warnings until #611; still carried by fit
#                       objects made before it and kept in an `.rds`.
#   unused_parameter  - no core `WarningCode`; both of core's unused-declaration
#                       messages classify to `general` and are rerouted here by
#                       message, so the arm is reachable (see the test below
#                       that drives it with core's real message texts).
#
# `ebe_convergence` used to sit here too and has been removed: nothing emits it.
# Core has no such `WarningCode`, and ferx-r reports EBE convergence as the
# integer field `ebe_convergence_warnings`, never as a warning row. Keeping a
# guidance arm for it in a change whose premise is that unreachable branches are
# a defect would have been the same mistake in miniature.
.extra_warning_cats <- function() {
  c("covariance", "unused_parameter")
}

# ferx-core tokens this package deliberately answers with nothing. Empty since
# #308 answered the last ten. Kept, rather than deleted, so a code that has to
# go unanswered for a while has one explicit place to be listed: a code
# ferx-core adds later lands in neither list and fails the drift test rather
# than silently printing nothing.
.unanswered_warning_cats <- function() {
  character(0)
}

test_that("every category in the guidance table returns guidance", {
  # A completeness walk, and nothing more. Two things it deliberately does NOT
  # establish, both covered elsewhere:
  #   - it is not a drift guard. The loop visits only the tokens listed above,
  #     so a code core added and nobody transcribed is invisible to it; that is
  #     what `matches ferx-core's WarningCode vocabulary` is for.
  #   - it says nothing about the covariance family. Called with an empty
  #     message, all four covariance tokens land on the generic fallback, so
  #     this would still pass if `.ferx_covariance_guidance()` were reduced to
  #     its last line. The message inventory below is what pins those branches.
  answered <- setdiff(c(.core_warning_cats(), .extra_warning_cats()),
                      .unanswered_warning_cats())
  for (cat in answered) {
    g <- ferx:::.ferx_warning_guidance(cat)
    expect_true(is.character(g) && length(g) == 1L && nzchar(g), info = cat)
  }
  # ... and the deliberately unanswered ones really are unanswered, so the list
  # cannot rot into a place where handled codes hide.
  for (cat in .unanswered_warning_cats()) {
    expect_null(ferx:::.ferx_warning_guidance(cat), info = cat)
  }
})

# Locate a sibling ferx-core checkout. Walks upward rather than using a fixed
# relative depth: testthat's wd is tests/testthat, so `../../../ferx-core` only
# resolves for a plain checkout. ferx-r's AGENTS.md mandates working in a git
# worktree under <repo>/.claude/worktrees/<name>, where that path points at
# <repo>/.claude/worktrees/ferx-core and never exists -- so the guards that
# depend on it silently skipped in exactly the workflow they were written for.
.find_core_src <- function() {
  d <- normalizePath(".", mustWork = FALSE)
  for (i in seq_len(10)) {
    cand <- file.path(d, "ferx-core", "src")
    if (dir.exists(cand)) return(cand)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  NULL
}

# Materialise ferx-core's sources at the revision this package is PINNED to, and
# return their directories (or NULL): the engine's `src/` and, since ferx-core
# #3089 moved the model types, parser, readers and survival code there,
# `crates/ferx-model/src/`. Every guard reads both, so a file moving between
# the two crates cannot turn a guard into a skip.
#
# The sibling checkout's working tree is NOT the right source to check against:
# `Cargo.toml` tracks `branch = "main"`, but CI builds the revision recorded in
# `src/rust/Cargo.lock`, and a local checkout can sit either side of it. Reading
# the pin means these guards assert against the vocabulary and the message texts
# that actually ship. Falls back to NULL (skip) rather than silently reading a
# different revision.
.core_src_at_pin <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(if (identical(cached, NA_character_)) NULL else cached)
    fail <- function() { cached <<- NA_character_; NULL }
    core_src <- .find_core_src(); if (is.null(core_src)) return(fail())
    repo <- dirname(core_src)
    lock <- file.path("..", "..", "src", "rust", "Cargo.lock")
    if (!file.exists(lock)) return(fail())
    ln <- readLines(lock, warn = FALSE)
    i <- grep('^name = "ferx-core"$', ln)
    if (!length(i)) return(fail())
    src_line <- grep("ferx-core.*#", ln[i[1]:min(length(ln), i[1] + 5L)], value = TRUE)
    if (!length(src_line)) return(fail())
    rev <- sub('".*$', "", sub("^.*#", "", src_line[1]))
    if (!grepl("^[0-9a-f]{7,40}$", rev)) return(fail())
    have <- suppressWarnings(system2("git", c("-C", repo, "cat-file", "-e",
                                              paste0(rev, "^{commit}")),
                                     stdout = FALSE, stderr = FALSE))
    if (!identical(have, 0L)) return(fail())
    dest <- file.path(tempdir(), paste0("ferx-core-", substr(rev, 1, 12)))
    if (!dir.exists(dest)) {
      dir.create(dest, recursive = TRUE)
      tar <- file.path(tempdir(), paste0(substr(rev, 1, 12), ".tar"))
      ok <- suppressWarnings(system2("git", c("-C", repo, "archive", "--format=tar",
                                              "-o", tar, rev, "src",
                                              "crates/ferx-model/src"),
                                     stdout = FALSE, stderr = FALSE))
      if (!identical(ok, 0L)) return(fail())
      untar(tar, exdir = dest)
    }
    out <- file.path(dest, c("src", "crates/ferx-model/src"))
    if (!all(dir.exists(out))) return(fail())
    cached <<- out
    out
  }
})

# The file the path parts in `...` name under either source root of
# `.core_src_at_pin()`. Neither having it fails the test rather than skipping
# it: core is materialised, so the file moved, and a guard that then skipped is
# how #3089's split of `types.rs` went unnoticed (#847 review, 4).
.core_file <- function(roots, ...) {
  p <- file.path(roots, ...)
  hit <- p[file.exists(p)]
  if (!length(hit)) {
    stop("ferx-core at the pin has no ", file.path(...), " under ",
         paste(roots, collapse = " or "), ": it moved, update the guard")
  }
  hit[[1L]]
}

test_that(".ferx_warning_guidance matches ferx-core's WarningCode vocabulary", {
  # The real drift guard. Reads `WarningCode::as_str()` out of a sibling
  # ferx-core checkout instead of trusting a second hand-maintained copy, so a
  # code added in core fails here even though nobody edited this file.
  #
  # Skipped when the sibling is absent: ferx-r CI builds the pinned crate, not a
  # checkout. That is the right trade -- drift is introduced on a developer
  # machine, which per AGENTS.md always has ../ferx-core, and this fails there.
  core_src <- .core_src_at_pin()
  skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")
  types_rs <- .core_file(core_src, "types.rs")

  src <- readLines(types_rs, warn = FALSE)
  hits <- regmatches(src, regexpr('WarningCode::[A-Za-z]+ => "[a-z_]+"', src))
  tokens <- gsub('.*=> "|"$', "", hits)
  expect_gt(length(tokens), 20L)          # the file was found and understood

  # `general` is core's unrecognised-message bucket and is deliberately absent
  # from the table -- the message text is the only guidance there is.
  expect_setequal(setdiff(tokens, "general"), .core_warning_cats())
  for (cat in setdiff(tokens, c("general", .unanswered_warning_cats()))) {
    g <- ferx:::.ferx_warning_guidance(cat)
    expect_true(is.character(g) && length(g) == 1L && nzchar(g), info = cat)
  }
})

test_that("init_outside_bounds guidance is start-side and distinct from boundary_estimate", {
  # ferx-core #1251 gave a clamped START its own WarningCode rather than reusing
  # BoundaryEstimate, because that category drives three default-on rejection
  # filters (bootstrap's skip_estimate_near_boundary, reject_on_boundary, and
  # .ferx_boundary_detail() in check_strictness.R) and a start wearing it would
  # silently drop bootstrap replicates. The guidance must keep the two apart:
  # this one is about where the fit BEGAN.
  # Only the phrase anchor lives here. That the arm returns a non-empty string
  # at all is already covered by the completeness walk above (the token is in
  # .core_warning_cats()), and that `boundary_estimate` stays unanswered is
  # already covered by the .unanswered_warning_cats() loop - asserting either
  # again would just add another place to edit when the vocabulary moves.
  expect_match(ferx:::.ferx_warning_guidance("init_outside_bounds"),
               "before the first objective evaluation", fixed = TRUE)
})

test_that("a real fit produces an init_outside_bounds row that carries guidance", {
  # The end-to-end path, which the table test above cannot reach: it hands the
  # category in by hand, so it asserts the entry exists, never that any fit
  # produces it. This drives the whole chain - engine emits
  # W_INIT_OUTSIDE_BOUNDS, the glue maps the code to `init_outside_bounds`, the
  # row survives into fit$warnings_structured, and ferx_get_warnings() prints
  # the guidance under it.
  #
  # An omega over the variance rail is the cheapest trigger, and one of only two
  # things that can reach this arm at all (the other is a sigma over the SD
  # rail). A theta past the hidden cap cannot: that is the *error*
  # E_THETA_INIT_OUTSIDE_BOUNDS, which stops the fit before any warning exists.
  ex   <- ferx_example("warfarin")
  path <- tempfile(fileext = ".ferx")
  writeLines(c(
    "[parameters]",
    "  theta TVCL(0.134, 0.001, 10.0)",
    "  omega ETA_CL ~ 1e6",          # far above the optimizer's variance rail
    "  sigma PROP_ERR ~ 0.01",
    "",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "",
    "[structural_model]",
    "  pk one_cpt_oral(cl=CL, v=10.0, ka=1.0)",
    "",
    "[error_model]",
    "  DV ~ proportional(PROP_ERR)"
  ), path)
  on.exit(unlink(path))

  fit <- ferx_fit(path, ex$data, settings = list(maxiter = 2L),
                  covariance = FALSE, verbose = FALSE)
  ws <- ferx_get_warnings(fit, as_df = TRUE)
  expect_true("init_outside_bounds" %in% ws$category)

  # The guidance must actually print, not merely exist in the table.
  out <- capture.output(ferx_get_warnings(fit))
  expect_true(any(grepl("clamped onto one of the optimizer's internal rails",
                        out, fixed = TRUE)))
})

test_that(".ferx_warning_guidance gives `general` no category-level guidance", {
  # `general` is core's bucket for a message its classifier did not recognise,
  # so there is no category-level remediation to give -- the message text is the
  # guidance. Asserted so it reads as a decision rather than an omission. The
  # one exception is a covariance-step message arriving under `general`, which
  # the message-keyed covariance family still answers (tested above).
  expect_null(ferx:::.ferx_warning_guidance("general"))
  expect_null(ferx:::.ferx_warning_guidance("general", message = "Anything at all."))
})
test_that("core's unused-declaration messages reach the unused_parameter guidance", {
  # ferx-core has no `unused_parameter` WarningCode -- both messages fall
  # through `classify_warning` to `general`, so the arm was unreachable in
  # production for exactly the reason the covariance block was. The pre-existing
  # test passed only because it fed the category in by hand.
  theta_msg <- paste0(
    "theta 'TVCL' is declared in [parameters] but not referenced in any model ",
    "expression -- it will not affect predictions or be meaningfully estimated"
  )
  ip_msg <- paste0(
    "[individual_parameters] `KA` is computed but never used \u2014 not mapped ",
    "into the `pk(...)` model and not referenced in any other block, so it has ",
    "no effect. Map `KA` in [structural_model] (e.g. `f=F`) or remove `KA`."
  )
  for (msg in c(theta_msg, ip_msg)) {
    g <- ferx:::.ferx_warning_guidance("general", message = msg)
    expect_true(is.character(g) && length(g) == 1L && nzchar(g), info = msg)
    expect_match(g, "never referenced", fixed = TRUE, info = msg)
  }
  # An unrelated `general` message is still left to its own text.
  expect_null(ferx:::.ferx_warning_guidance("general", message = "Something else."))
})

test_that("every covariance message ferx-core emits gets non-contradictory guidance", {
  # The inventory test. Every message below is copied verbatim from a ferx-core
  # emit site and paired with the category `classify_warning` assigns it -- not
  # with a category chosen by hand. The previous tests enumerated only messages
  # the block was already known to handle, which is why a whole dead code path
  # had green tests, and why the routing fix could newly admit messages the
  # block answers wrongly without anything failing.
  #
  # `ok` is what the guidance must say; `never` is what it must not. The
  # standing invariant is the `never` column on the two success-path messages:
  # guidance must not tell a user their standard errors are unavailable when the
  # engine produced them.
  # Each `msg` is ferx-core's own text with its `{}` placeholders filled in --
  # em dashes, arrows and the superscript are the real characters, not ASCII
  # stand-ins. `ok` is what the guidance must say; `never` is what it must not.
  # The standing invariant is the `never` column on the success-path messages:
  # guidance must not report standard errors unavailable when the engine
  # produced them.
  # Each `msg` is ferx-core's own text with its `{}` placeholders filled in.
  # `ok` is what the guidance must say; `never` what it must not. The standing
  # invariant is the `never` column on the success-path messages: guidance must
  # not report standard errors unavailable when the engine produced them.
  cases <- list(
    list(cat = "covariance_failed",
         msg = paste0("Covariance step: Hessian is not positive definite. ",
                      "Eigenvalues: [-0.0012, 0.4500]. SE estimates not available."),
         ok = "eigenvalue list", never = NULL),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: Hessian has ill-conditioned entries ",
                      "for the following parameter(s) \u2014 theta[CL] (FD stencil ",
                      "non-finite; model may overflow at perturbation \u2014 try ",
                      "tuning fd_hessian_step). SE estimates not available."),
         ok = "Hessian diagonal", never = NULL),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: Omega matrix is not positive definite ",
                      "at convergence (min eigenvalue = -1.000e-9; eigenvalues: ",
                      "[-1.000e-9, 0.0900]). SE estimates not available."),
         ok = "Omega is near-singular", never = NULL),
    list(cat = "covariance_failed",
         # Same emit site, the other descriptor. ferx-core picks it from the
         # sign of the smallest eigenvalue, so both must reach the omega arm
         # rather than one of them falling to the generic fallback.
         msg = paste0("Covariance step failed: Omega matrix is near-singular at ",
                      "convergence (min eigenvalue = 1.000e-12; eigenvalues: ",
                      "[1.000e-12, 0.0900]). SE estimates not available."),
         ok = "Omega is near-singular", never = "identifiability"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: base OFV is non-finite at convergence ",
                      "(likely numerical overflow or underflow in model evaluation). ",
                      "SE estimates not available."),
         ok = "overflow", never = NULL),
    list(cat = "covariance_failed",
         # ferx-core #3738: the step is not run on a fit without an objective.
         msg = paste0("Covariance step failed: the objective at the estimates is not ",
                      "usable (2e20), so it has no curvature to take standard errors ",
                      "from. SE estimates not available."),
         ok = "no usable objective", never = "identifiability"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: could not compute eigenvalues of the ",
                      "FD Hessian (Hessian may contain NaN or Inf). SE estimates ",
                      "not available."),
         ok = "identifiability", never = NULL),
    list(cat = "covariance_regularized",
         msg = paste0("Covariance step regularized: eigenvalue floor applied to FD ",
                      "Hessian (1 of 3 free-block eigenvalues clipped; min eig = ",
                      "1.200e-6, floor = 8.400e-14; severity: minor). Standard ",
                      "errors are likely reliable."),
         ok = "Minor Hessian regularisation", never = "ferx_sir"),
    list(cat = "covariance_regularized",
         msg = paste0("Covariance step regularized: eigenvalue floor applied to FD ",
                      "Hessian (2 of 3 free-block eigenvalues clipped; min eig = ",
                      "1.200e-8, floor = 8.400e-14; severity: moderate). Standard ",
                      "errors should be interpreted with caution."),
         ok = "Moderate Hessian regularisation", never = "Severe"),
    list(cat = "covariance_regularized",
         msg = paste0("Covariance step regularized: eigenvalue floor applied to FD ",
                      "Hessian (3 of 3 free-block eigenvalues clipped; min eig = ",
                      "-1.200e-8, floor = 8.400e-14; severity: severe). SIR-based ",
                      "confidence intervals are recommended."),
         ok = "Severe Hessian regularisation", never = "Moderate"),
    list(cat = "covariance_regularized",
         # SUCCESS path -- the covariance matrix exists.
         msg = paste0("Covariance step: off-diagonal FD stencil(s) non-finite for ",
                      "theta[CL], sigma[1]. Cross-partial correlation set to 0; SE ",
                      "for these parameter(s) may be over-optimistic. Try tuning ",
                      "fd_hessian_step."),
         ok = "over-optimistic", never = "unavailable"),
    list(cat = "covariance_regularized",
         # Hybrid analytic/FD route (ferx-core #1514): only the
         # finite-differenced subjects' share is missing.
         msg = paste0("Covariance step: off-diagonal FD stencil(s) non-finite for ",
                      "theta[CL]. Those cross-partials keep only the analytically ",
                      "assembled subjects' contribution \u2014 the finite-differenced ",
                      "subjects' share of them is missing \u2014 so SE for these ",
                      "parameter(s) may be over-optimistic. Try tuning ",
                      "fd_hessian_step."),
         ok = "over-optimistic", never = "set to zero"),
    list(cat = "covariance_step",
         # A successful rsr step whose level SEs a single subject informs
         # (ferx-core #2415), as ferx-core words it on mbma_placebo.
         msg = paste0("W_COV_RSR_ONE_SUBJECT_LEVELS: under covariance_method = ",
                      "rsr, 24 of the 24 levels of theta PLACEBO[...] (e.g. ",
                      "STUDY=1,TIME=0) are each read by a single subject. At the ",
                      "estimate such a level's own score is zero or nearly so, so ",
                      "the sandwich carries almost none of its variability and its ",
                      "standard error is not usable. Read those levels' standard ",
                      "errors from covariance_method = r."),
         ok = "covariance_method = \"r\"", never = "unavailable"),
    list(cat = "covariance_step",
         # Informational salvage note after a successful hybrid covariance.
         msg = paste0("W_COV_ANALYTIC_SALVAGE: 1 of 30 subjects (ID 7) is outside ",
                      "the exact analytic covariance R-matrix scope; its information ",
                      "term was finite-differenced from its own marginal, and the ",
                      "remaining 29 subjects were assembled analytically. Each ",
                      "subject contributes its own term to the information matrix, ",
                      "so only the named subjects' terms use a different estimator."),
         ok = "Informational", never = "unavailable"),
    list(cat = "covariance_step",
         # Info-level cost note, primary form -- the step has not even run.
         msg = paste0("Covariance step: 35 parameters \u2192 1225 OFV evaluations ",
                      "(finite-difference Hessian). This may take several minutes ",
                      "on complex models."),
         ok = "Informational", never = "unavailable"),
    list(cat = "covariance_step",
         # Second cost-note form: the evaluation count overflows usize.
         msg = paste0("Covariance step: 4294967296 parameters \u2192 n\u00b2 OFV ",
                      "evaluations (finite-difference Hessian). Estimate exceeds ",
                      "usize range; expect this to be very slow."),
         ok = "Informational", never = "unavailable"),
    list(cat = "general",
         # COV_CANCELLED_MSG, which classifies to `general` and so reaches the
         # block only because `general` is admitted on the message.
         msg = paste0("Covariance step cancelled before completion; standard ",
                      "errors not available."),
         ok = "nothing was diagnosed", never = "identifiability"),
    list(cat = "covariance_failed",
         # S-matrix path: one subject's quadrature score could not be
         # evaluated, and the message names that subject. The guidance has to
         # point at the subject rather than at the model, because the engine
         # diagnosed a record, not an identifiability problem.
         msg = paste0("Covariance step failed: could not obtain a converged, ",
                      "finite quadrature score for subject 42. SE estimates ",
                      "not available."),
         ok = "named subject", never = NULL),
    list(cat = "covariance_failed",
         # The same path, one level up: the summed cross-product is non-finite,
         # so no subject is named and the advice is about the estimates.
         msg = paste0("Covariance step failed: non-finite score cross-product. ",
                      "SE estimates not available."),
         ok = "score cross-product", never = NULL),
    list(cat = "covariance_failed",
         # An invalid step: the Hessian was never attempted, so nothing about
         # the model was diagnosed (#308).
         msg = paste0("Covariance step failed: fd_hessian_step must be positive ",
                      "and finite, got -1. SE estimates not available."),
         ok = "positive finite", never = "identifiability"),
    list(cat = "covariance_failed",
         # covariance_method = "s": S itself is singular, and the remedy is an
         # estimator that does not invert it (#308).
         # The design case of ferx-core #1780's s_singular_msg() at 13e6c8bf.
         msg = paste0("Covariance step failed: the score cross-product matrix S ",
                      "is singular (covariance_method = s). With 6 subjects and ",
                      "7 free parameters S has rank at most 6, so it is singular ",
                      "on this design at any estimate. Use covariance_method = r ",
                      "or rsr, which never invert S; both need R positive ",
                      "definite at the estimate, which after saem, imp, impmap or ",
                      "vi it may not be. SE estimates not available."),
         ok = "covariance_method = \"rsr\"", never = "identifiability"),
    list(cat = "covariance_failed",
         # A collinear pair (#1780): R is singular along the same direction,
         # so the R-matrix estimators are not the remedy.
         msg = paste0("Covariance step failed: the score cross-product matrix S ",
                      "is singular (covariance_method = s). The per-subject ",
                      "scores of TVCL, TVV are collinear, so the data inform only ",
                      "a combination of them; fix or remove one of them. SE ",
                      "estimates not available."),
         ok = "Fix or remove those", never = "ferx_covariance\\(fit"),
    # The profiled theta level block's covariance step (ferx-core profile.rs,
    # #1065). Before these arms every one fell to the generic fallback.
    list(cat = "covariance_failed",
         # Classed `convergence` until ferx-core #2158, which tested "did not
         # converge" first and so sent it to the optimizer's re-fit-from-new-
         # initial-values advice.
         msg = paste0("Covariance step failed: the profile solve did not converge ",
                      "at the estimates (NotConverged { criterion: 0.0021 }). SE ",
                      "estimates not available."),
         ok = "no setting reaches this solve", never = "initial values"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile solve did not converge ",
                      "at the estimates (LineSearch). SE estimates not available."),
         ok = "no setting reaches this solve", never = "initial values"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile solve did not converge ",
                      "at the estimates (Singular). SE estimates not available."),
         ok = "do not identify", never = "initial values"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile solve did not converge ",
                      "at the estimates (NonFinite). SE estimates not available."),
         ok = "not finite", never = "initial values"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile objective is not finite ",
                      "at the estimate. SE estimates not available."),
         ok = "overflowed", never = "identifiability"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile objective is not finite ",
                      "at some finite-difference point. SE estimates not available."),
         ok = "fd_hessian_step", never = "identifiability"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the objective is not finite at some ",
                      "finite-difference point of the profiled levels. SE ",
                      "estimates not available."),
         # Its own arm: the level steps are a fixed 0.1 SE, so the structural
         # form's "smaller fd_hessian_step" does not reach D.
         ok = "level steps are fixed", never = "smaller fd_hessian_step"),
    list(cat = "covariance_failed",
         # A over the structural parameters (the Schur complement): this one IS
         # an identifiability finding.
         # The eigenvalue list is in the message since ferx-core #2353, which
         # the generic non-PD arm must not take.
         msg = paste0("Covariance step failed: the Hessian of the profile objective ",
                      "is not positive definite (eigenvalues [5265.2133, 410.5155, ",
                      "-0.0014]). SE estimates not available."),
         # Asserted on a phrase only this arm has: the generic fallback also
         # says "identifiability" and never "theta_levels".
         ok = "confounded with the level effects", never = "omega/sigma structure"),
    list(cat = "covariance_failed",
         # D, the levels' own Hessian: a level, not a structural parameter.
         msg = paste0("Covariance step failed: the Hessian of the objective in the ",
                      "profiled levels is not positive definite. SE estimates not ",
                      "available."),
         ok = "theta_levels", never = "covariance = FALSE"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: a profiled level has no curvature ",
                      "at the estimate. SE estimates not available."),
         ok = "no observation informs it", never = "identifiability"),
    list(cat = "covariance_failed",
         # A_p holds a NaN or Inf (ferx-core #2353): an overflow, which the
         # generic fallback would blame on identifiability.
         msg = paste0("Covariance step failed: could not compute eigenvalues of the ",
                      "Hessian of the profile objective (it may contain NaN or Inf). ",
                      "SE estimates not available."),
         ok = "profiled levels re-solved, is not finite", never = "omega/sigma structure"),
    list(cat = "covariance_failed",
         # The re-solve at the estimates rejected by the EBE guard (ferx-core
         # #2214, profile_resolve_guarded_msg): about the inner solves, so not
         # the generic fallback's identifiability advice.
         msg = paste0("Covariance step failed: the profile solve at the estimates ",
                      "left 3 of 6 subjects' EBEs unconverged and rejected 0 at ",
                      "their inner start. The EBE guard rejects an unconverged ",
                      "fraction above max_unconverged_frac = 0.1. SE estimates ",
                      "not available."),
         ok = "larger inner_maxiter", never = "identifiability"),
    list(cat = "covariance_failed",
         # The same site's start-rejected form: a hard reject no setting
         # moves, so the fraction form's "raise inner_maxiter" would be false.
         msg = paste0("Covariance step failed: the profile solve at the estimates ",
                      "left 0 of 6 subjects' EBEs unconverged and rejected 1 at ",
                      "their inner start. The EBE guard rejects any subject ",
                      "rejected at its inner start, whatever max_unconverged_frac ",
                      "is. SE estimates not available."),
         ok = "inner_maxiter does not reach it", never = "larger inner_maxiter"),
    list(cat = "covariance_failed",
         # The held-layout re-solve a level on its bound takes, through the
         # same guard since ferx-core #2420; the text names which solve fired.
         msg = paste0("Covariance step failed: the profile re-solve with the levels ",
                      "on their bound held there left 2 of 6 subjects' EBEs ",
                      "unconverged and rejected 0 at their inner start. The EBE ",
                      "guard rejects an unconverged fraction above ",
                      "max_unconverged_frac = 0.1. SE estimates not available."),
         ok = "on their bound held there left more", never = "identifiability"),
    list(cat = "covariance_failed",
         msg = paste0("Covariance step failed: the profile re-solve with the levels ",
                      "on their bound held there left 0 of 6 subjects' EBEs ",
                      "unconverged and rejected 1 at their inner start. The EBE ",
                      "guard rejects any subject rejected at its inner start, ",
                      "whatever max_unconverged_frac is. SE estimates not available."),
         ok = "inner_maxiter does not reach it", never = "larger inner_maxiter")
  )
  for (case in cases) {
    # `cat` is the category the engine assigns, not one chosen by hand.
    expect_identical(ferx:::ferx_rust_classify_warnings(case$msg)$category,
                     case$cat, info = case$msg)
    g <- ferx:::.ferx_warning_guidance(case$cat, message = case$msg)
    expect_true(is.character(g) && length(g) == 1L && nzchar(g), info = case$msg)
    expect_match(g, case$ok, ignore.case = TRUE, info = case$msg)
    if (!is.null(case$never)) {
      expect_false(grepl(case$never, g, ignore.case = TRUE), info = case$msg)
    }
    # Same message under the legacy `covariance` token (assigned by
    # ferx_covariance() until #611) must give the same answer --
    # true for every case here because all of them hit a targeted branch. It is
    # deliberately NOT true in the fallback, where the code carries information
    # the message does not; see "the fallback does not report failure under a
    # code that means success".
    expect_identical(ferx:::.ferx_warning_guidance("covariance", message = case$msg),
                     ferx:::.ferx_warning_guidance(case$cat, message = case$msg),
                     info = case$msg)
  }
})

test_that("a pre-#2158 profile-solve row filed under convergence still gets the covariance guidance", {
  # Before ferx-core #2158 the engine classed "Covariance step failed: the
  # profile solve did not converge ..." as `convergence`, and a
  # warnings_structured table from then (an object kept with saveRDS()) still
  # says so. The classifier no longer produces that pair, so this row calls the
  # guidance with the old category directly.
  msg <- paste0("Covariance step failed: the profile solve did not converge ",
                "at the estimates (Singular). SE estimates not available.")
  expect_true(ferx:::.ferx_is_covariance_warning("convergence", message = msg))
  g <- ferx:::.ferx_warning_guidance("convergence", message = msg)
  expect_identical(g, ferx:::.ferx_warning_guidance("covariance_failed", message = msg))
  expect_match(g, "do not identify", fixed = TRUE)
  expect_false(grepl("initial values", g, ignore.case = TRUE))
  # The admission is anchored: an optimizer convergence message is not one.
  expect_false(ferx:::.ferx_is_covariance_warning(
    "convergence", message = "Outer optimization did not converge"))
})


test_that("a flat THETA is not answered as an unused parameter", {
  # ferx-core's flat-theta message contains the literal phrase "computed but
  # never used"; the engine files it under `flat_parameter`, which the
  # unused-parameter reroute (gated on `general`) never sees.
  msg <- paste0("[parameters] `TVCL` has no effect on the objective (gradient ",
                "\u2248 0 at the initial estimate) \u2014 it is likely computed but ",
                "never used (unmapped, or dropped from the structural / scaling ",
                "model). Freezing it at its initial value (1.5) so the remaining ",
                "parameters can be estimated; map or remove `TVCL` to silence this.")
  expect_identical(ferx:::ferx_rust_classify_warnings(msg)$category, "flat_parameter")
  g <- ferx:::.ferx_warning_guidance("flat_parameter", message = msg)
  expect_match(g, "not estimated", fixed = TRUE)
  expect_false(identical(g, ferx:::.ferx_warning_guidance("unused_parameter")))

  # The genuine unused-declaration messages still resolve, and a live fit's own
  # typed code still wins over anything the text might suggest.
  unused <- paste0("theta 'TVX' is declared in [parameters] but not referenced in ",
                   "any model expression \u2014 it will not affect predictions")
  expect_match(ferx:::.ferx_warning_guidance("general", message = unused),
               "never referenced", fixed = TRUE)
  expect_false(grepl("never referenced",
                     ferx:::.ferx_warning_guidance("flat_parameter", message = unused),
                     fixed = TRUE))
})

test_that("`general` does not claim messages that only mention the covariance step", {
  # The `general` admission is anchored at the start of the message: admitting
  # any `general` message that merely contains "covariance step" would hand
  # SIR's diagnostics the covariance fallback -- which tells the user to pass
  # covariance = FALSE, the one setting that removes the matrix SIR needs.
  # Verbatim from sir.rs and postfit.rs -- both clauses these previously dropped
  # ("so draws mostly stay inside the parameter bounds", "see the covariance
  # warning above for the cause") are the parts that mention the covariance
  # step, so trimming them weakened the very thing under test.
  shrunk <- paste0("SIR: proposal was shrunk in 1 direction(s) so draws mostly stay ",
                   "inside the parameter bounds [KA +1.00]. Those directions come ",
                   "from eigenvalue-floored (non-identified) curvature in the ",
                   "covariance step; the SIR CIs along them understate the true ",
                   "uncertainty.")
  requested <- paste0("SIR requested but the covariance step did not succeed and no ",
                      "usable SIR proposal could be built from it, so SIR could not ",
                      "run \u2014 see the covariance warning above for the cause.")
  for (msg in c(shrunk, requested)) {
    expect_false(ferx:::.ferx_is_covariance_warning("general", message = msg), info = msg)
  }
  # ... while a real covariance message under `general` is still answered, with
  # or without a [METHOD] chain prefix.
  cancelled <- "Covariance step cancelled before completion; standard errors not available."
  expect_match(ferx:::.ferx_warning_guidance("general", message = cancelled),
               "cancelled", ignore.case = TRUE)
  expect_match(ferx:::.ferx_warning_guidance("general", message = paste0("[FOCEI] ", cancelled)),
               "cancelled", ignore.case = TRUE)
})

test_that("no covariance message ferx-core emits is missing from the inventory", {
  # The completeness guard for the inventory test above.
  #
  # That test is only as good as the list of messages someone hand-collected for
  # it, and a hand-collected list cannot notice a message added later. This one
  # derives the list from ferx-core's source instead: every string literal that
  # *begins* with "Covariance step" -- which is the shape of every covariance
  # warning the engine emits -- must be accounted for, either by a case in the
  # inventory or by an explicit exemption naming why it is not a warning.
  #
  # Skipped without a sibling ferx-core checkout, for the same reason as the
  # WarningCode vocabulary test: ferx-r CI builds the pinned crate rather than a
  # checkout, and drift is introduced on a developer machine.
  core_src <- .core_src_at_pin()
  skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")

  files <- list.files(core_src, pattern = "[.]rs$",
                      recursive = TRUE, full.names = TRUE)
  # Test-only sources: sibling `*_tests.rs` files and the `src/api/tests/` dir.
  files <- files[!grepl("_tests[.]rs$|/tests/", files)]
  lits <- character(0)
  for (f in files) {
    ln <- readLines(f, warn = FALSE)
    # Drop whole-line `//` comments before joining: ferx-core quotes its own
    # message text inside comments, and those quotes are not emit sites.
    ln <- ln[!grepl("^[[:space:]]*//", ln)]
    # Rust continues a string literal with a trailing backslash; rejoin so a
    # wrapped message is recovered as one literal.
    joined <- gsub("\\\\\n[[:space:]]*", "", paste(ln, collapse = "\n"))
    m <- gregexpr('"(?:[^"\\\\]|\\\\.)*"', joined, perl = TRUE)
    for (s in regmatches(joined, m)[[1]]) {
      body <- substr(s, 2, nchar(s) - 1)
      if (grepl("^Covariance step", body)) lits <- c(lits, body)
    }
  }
  lits <- sort(unique(lits))
  expect_gt(length(lits), 8L)          # the source was found and understood

  # Not warnings, so no guidance is owed. Keyed on a distinctive fragment.
  exempt <- c(
    # Inline `#[cfg(test)]` fixture in run_sir.rs (the file itself is not a
    # test-only source, so the path filter above cannot drop it).
    "matrix was not positive definite",
    # ferx-core's REGULARIZED_PREFIX constant (cov_diagnostics.rs): the shared
    # opening of the regularized message, not a message of its own. The message
    # it starts is covered below by "regularized: eigenvalue floor".
    "Covariance step regularized:"
  )
  # Fragments the inventory test covers. Not one per case: the two Omega
  # descriptors share "Omega matrix is" and the two cost-note forms share
  # "OFV evaluations", and one emit site can need several cases (the profile
  # solve's three failure reasons), so fragments and cases do not pair up.
  covered <- c(
    "cancelled before completion",
    "ill-conditioned entries",
    "Omega matrix is",
    "base OFV is non-finite",
    "objective at the estimates is not usable",
    "could not compute eigenvalues",
    "regularized: eigenvalue floor",
    "Hessian is not positive definite",
    "off-diagonal FD stencil",
    "OFV evaluations",
    # The two S-matrix failures (ferx-core covariance.rs): one names the
    # subject whose quadrature score could not be evaluated, the other reports
    # the summed cross-product coming out non-finite.
    "quadrature score for subject",
    "non-finite score cross-product",
    # Given targeted arms in #308; answered by the generic fallback before.
    "fd_hessian_step must be",
    "score cross-product matrix",
    # The profiled theta level block's covariance step (profile.rs). The two
    # stencil-point forms share "not finite at some finite-difference point".
    "the profile solve did not converge",
    "the profile objective is not finite at the estimate",
    "not finite at some finite-difference point",
    "the Hessian of the profile objective is not positive",
    "in the profiled levels is not positive definite",
    "a profiled level has no curvature",
    # Also matched by the unprofiled "could not compute eigenvalues" fragment
    # above; listed so the profiled form is accounted for in its own right.
    "of the Hessian of the profile objective (it may",
    # A profile re-solve rejected by the EBE guard (#2214), at the estimates
    # or, since ferx-core #2420, with the levels on their bound held: one
    # templated emit site (`{which} left ...`).
    "subjects' EBEs unconverged and rejected"
  )
  accounted <- function(lit) any(vapply(c(exempt, covered),
                                        function(k) grepl(k, lit, fixed = TRUE),
                                        logical(1)))
  unaccounted <- lits[!vapply(lits, accounted, logical(1))]
  expect_identical(
    unaccounted, character(0),
    info = paste0(
      "ferx-core emits covariance message(s) with no case in the inventory test ",
      "and no exemption. Add a case to \"every covariance message ferx-core ",
      "emits gets non-contradictory guidance\", or exempt it here with the ",
      "reason it is not a warning:\n  ",
      paste(unaccounted, collapse = "\n  ")
    )
  )
})

# ---------------------------------------------------------------------------
# End-to-end anchor: the engine's own warnings, through the real classifier
# ---------------------------------------------------------------------------
# Every other test here feeds `.ferx_warning_guidance()` a message typed by
# hand. That exercises the dispatch but not the seam that actually matters --
# ferx-core emitting a message, `classify_warning` assigning it a category, and
# this package answering the pair. Nothing pinned that seam, and it is exactly
# where the routing defect this file exists to fix lived: the categories were
# hand-paired in the tests, so a pairing production never emits looked correct.
#
# The model is deliberately pathological: one theta declared and never
# referenced makes ferx-core emit both a real unused-declaration warning and a
# real covariance-step failure, on a fit that settles in a couple of seconds.
warning_anchor_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      mf <- tempfile(fileext = ".ferx")
      writeLines(c(
        "[parameters]",
        "  theta TVCL(0.134, 0.001, 10.0)",
        "  theta TVV(8.1, 0.1, 500.0)",
        "  theta TVKA(1.0, 0.01, 50.0)",
        "  theta TVUNUSED(1.0, 0.1, 10.0)",
        "  omega ETA_CL ~ 0.07",
        "  omega ETA_V  ~ 0.02",
        "  omega ETA_KA ~ 0.40",
        "  sigma PROP_ERR ~ 0.01 (sd)",
        "",
        "[individual_parameters]",
        "  CL = TVCL * exp(ETA_CL)",
        "  V  = TVV  * exp(ETA_V)",
        "  KA = TVKA * exp(ETA_KA)",
        "",
        "[structural_model]",
        "  pk one_cpt_oral(cl=CL, v=V, ka=KA)",
        "",
        "[error_model]",
        "  DV ~ proportional(PROP_ERR)"
      ), mf)
      ex <- ferx_example("warfarin")
      fit <<- ferx_fit(mf, ex$data, method = "gn", verbose = FALSE,
                       covariance = TRUE, settings = list(maxiter = 30L))
    }
    fit
  }
})

test_that("the engine's own warnings reach the guidance they were routed for", {
  ws <- warning_anchor_fit()$warnings_structured
  expect_true(is.data.frame(ws) && nrow(ws) > 0L)
  guide <- function(i) ferx:::.ferx_warning_guidance(ws$category[i], message = ws$message[i])

  # 1. The unused theta. ferx-core has no `unused_parameter` code, so this
  #    arrives under `general` and is recovered from the message. If core gains
  #    a code for it, or rewords it, this fails instead of silently printing
  #    nothing.
  i_unused <- which(grepl("TVUNUSED", ws$message, fixed = TRUE) &
                    !grepl("^Covariance step", ws$message))
  expect_length(i_unused, 1L)
  expect_identical(ws$category[i_unused], "general")
  expect_match(guide(i_unused), "never referenced", fixed = TRUE)

  # 2. The covariance failure: a CRITICAL row that printed no guidance at all
  #    before the routing fix, because the block was gated on `covariance_step`
  #    while `classify_warning` codes this `covariance_failed`.
  i_cov <- which(ws$category == "covariance_failed")
  expect_length(i_cov, 1L)
  expect_match(ws$message[i_cov], "ill-conditioned entries", fixed = TRUE)
  # The engine labels TVUNUSED "(zero diagonal -- flat objective)", so the
  # guidance must answer THAT cause -- not the finite-difference one, which
  # would be wrong here twice over: the label says the stencil succeeded, and
  # this fit ran on the analytic R-matrix path where nothing is differenced.
  g_cov <- guide(i_cov)
  expect_match(ws$message[i_cov], "zero diagonal", fixed = TRUE)
  expect_match(g_cov, "Hessian diagonal", fixed = TRUE)
  # ... and specifically not the generic fallback, which is where a message the
  # targeted branches failed to recognise would land.
  expect_false(grepl("Check identifiability", g_cov, fixed = TRUE))

  # 3. No row in a real table may produce an empty guidance block.
  for (i in seq_len(nrow(ws))) {
    g <- guide(i)
    expect_true(is.null(g) || (is.character(g) && nzchar(g)), info = ws$message[i])
  }
})

test_that(".ferx_warning_guidance returns NULL for an unknown category", {
  expect_null(ferx:::.ferx_warning_guidance("not_a_real_category"))
})

# ---- header from test-diagnostics-more.R ----
# Tests for diagnostic functions that operate on a fit's fields and can be
# driven with crafted inputs (no live model fit needed):
#   ferx_estimates(), .ferx_est_row(), ferx_eta_cov(), ferx_cor_matrix(),
#   ferx_get_warnings(), and .ferx_compute_eta_normality().
# make_fake_fit() comes from helper-trace.R.

.est_row       <- getFromNamespace(".ferx_est_row",            "ferx")
.compute_norm  <- getFromNamespace(".ferx_compute_eta_normality", "ferx")

# ---------------------------------------------------------------------------
# ferx_estimates — theta (unnamed), scalar omega, sigma, and IOV kappa rows
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# ferx_eta_cov — message branches plus the correlation path
# ---------------------------------------------------------------------------






# ---------------------------------------------------------------------------
# ferx_cor_matrix — non-positive diagonal warning
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# ferx_get_warnings — no-warnings branch and per-severity labels
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# .ferx_compute_eta_normality — NULL / empty / large-N branches
# ---------------------------------------------------------------------------




test_that("ferx_get_warnings prints 'No warnings.' for an empty structured table", {
  empty <- data.frame(severity = character(0), category = character(0),
                      message = character(0), source_method = character(0),
                      stringsAsFactors = FALSE)
  fit <- make_fake_fit(warnings_structured = empty)
  out <- capture.output(ferx_get_warnings(fit))
  expect_true(any(grepl("No warnings", out)))
})
test_that("ferx_get_warnings labels each severity level", {
  df <- data.frame(
    severity      = c("critical", "warning", "info"),
    category      = c("convergence", "condition_number", "mu_referencing"),
    message       = c("did not converge", "ill-conditioned", "mu detected"),
    source_method = c("focei", "focei", "focei"),
    stringsAsFactors = FALSE
  )
  fit <- make_fake_fit(warnings_structured = df)
  out <- capture.output(ferx_get_warnings(fit))
  expect_true(any(grepl("CRITICAL", out)))
  expect_true(any(grepl("WARNING", out)))
  expect_true(any(grepl("INFO", out)))
})

# ferx-core#1021: the `sir` category now dispatches on message content. The
# proposal-conditioning diagnostics are a statement about the model (parameters
# the data do not identify), not about SIR tuning, so they must not be answered
# with "raise sir_samples".
test_that(".ferx_warning_guidance dispatches sir by message content", {
  g <- function(msg) ferx:::.ferx_warning_guidance("sir", message = msg)

  rank_def <- g(paste0(
    "SIR: proposal covariance is rank-deficient beyond the FIX-ed parameters: ",
    "1 direction(s) carry no uncertainty [TVCL +0.71, TVV -0.70]."
  ))
  expect_match(rank_def, "not identified", fixed = TRUE)
  expect_false(grepl("sir_samples", rank_def, fixed = TRUE))

  shrunk <- g(paste0(
    "SIR: proposal was shrunk in 3 direction(s) so draws stay inside the ",
    "parameter bounds [TVKA -0.74 (sd 6.15e3 -> 2.89e0)]."
  ))
  expect_match(shrunk, "understate", fixed = TRUE)
  expect_false(grepl("sir_samples", shrunk, fixed = TRUE))

  # Availability / tuning messages keep the original advice.
  tuning <- g("SIR requested but covariance matrix is not available")
  expect_match(tuning, "sir_samples", fixed = TRUE)
})

# ---------------------------------------------------------------------------
# ode_solver: which clauses the statistics warning carries
# ---------------------------------------------------------------------------
# ferx-core's post-fit `ode_solver` warning, built the way
# ode_solver_diagnostics_warning() in src/api/postfit.rs builds it: one clause
# per non-zero counter, joined by "; ", then a lead-in and trailing advice
# picked by which counters are non-zero. Only the four counters these tests need
# are modelled. Clause texts are verbatim as of ferx-core 944cbf1e; the drift
# guard at the end of this block checks the phrases the guidance keys on against
# the engine source at whatever revision is pinned.
.ode_solver_warning <- function(abandoned = 0L, clamped = 0L, jets = 0L,
                                aborted = 0L) {
  parts <- character(0)
  if (abandoned > 0L) parts <- c(parts, paste0(
    abandoned, " solver walk(s) were abandoned before integrating because the ",
    "subject's timeline could not be ordered — a NaN or infinite dose time, ",
    "lagtime, route lag, or infusion duration at the final estimates — so ",
    "those subjects' predictions are NaN by construction, and they contributed ",
    "nothing to any other counter in this payload because nothing was integrated ",
    "for them. This counts walks, not subjects: one subject reaches more than one ",
    "engine in this pass (its predictions and its [odes] state readout are ",
    "separate walks), so it contributes more than one. Check the dose records and ",
    "any exponential covariate model on ALAG / F / D / R for a value that ",
    "overflows at typical covariates"
  ))
  if (clamped > 0L) parts <- c(parts, paste0(
    clamped, " step(s) clamped at the minimum step size — the local-error ",
    "test failed and the step was accepted anyway because dt could not shrink ",
    "further, so those segments are stability-limited rather than ",
    "accuracy-limited, and any output times left in a segment the solver could ",
    "not finish are freeze-padded with the last state (finite, but not ",
    "integrated)"
  ))
  if (jets > 0L) parts <- c(parts, paste0(
    jets, " segment(s) of the analytic-sensitivity solve were discarded and ",
    "re-solved with rk45: their predicted values were all finite while their ",
    "analytic derivatives — the gradients FOCE/FOCEI differentiate — ",
    "had overflowed to inf/NaN. The stiff method integrated those segments; the ",
    "trajectory simply reached a magnitude the sensitivities cannot represent, so ",
    "naming a different ode_method will not help. Check the model's units and ",
    "scaling (a state in ng rather than mg, an unbounded growth term, a rate ",
    "constant on the wrong clock) before trusting the estimates. This count comes ",
    "from the sensitivity sweep and is separate from the escalation counts ",
    "reported above"
  ))
  if (aborted > 0L) parts <- c(parts, paste0(
    aborted, " segment(s) were abandoned early by ode_stiff_abort_after = 2, ",
    "which bounds their cost and freeze-pads their tails"
  ))
  ran <- clamped > 0L || jets > 0L || aborted > 0L
  paste0(
    "W_ODE_SOLVER_DIAGNOSTICS: the ODE solver ",
    if (ran) "did not integrate cleanly" else "did not produce a usable integration",
    " at the final estimates (ode_method = auto): ",
    paste(parts, collapse = "; "),
    ". Counters are from the post-fit prediction pass over all subjects.",
    if (ran) paste0(
      " For the segments that did integrate, consider a different ode_method, a ",
      "looser ode_reltol / ode_abstol, or checking the parameter estimates that ",
      "produce these dynamics."
    ),
    if (abandoned > 0L) paste0(
      " The abandoned walk(s) are not an ode_method or tolerance problem — ",
      "nothing was integrated for them, so no solver setting changes the outcome; ",
      "fix the record or the parameter that produces the non-finite time."
    )
  )
}

# Every piece of solver-setting advice the guidance gives names ode_abstol, and
# nothing else it says does.
.recommends_solver_settings <- function(g) grepl("ode_abstol", g, fixed = TRUE)

test_that("an abandoned ODE timeline is not answered with solver settings", {
  # ferx-core #1234. The walk never integrated - the subject's timeline could
  # not be ordered - so the engine's own clause says no solver setting changes
  # the outcome. The guidance used to tell the user to change them anyway,
  # directly beneath that clause.
  g <- ferx:::.ferx_warning_guidance("ode_solver",
                                     message = .ode_solver_warning(abandoned = 3L))
  expect_match(g, "Nothing was integrated for some subjects", fixed = TRUE)
  expect_match(g, "dose records", fixed = TRUE)
  expect_false(.recommends_solver_settings(g))
})

test_that("an analytic-sensitivity overflow is not answered with solver settings", {
  # ferx-core #1204. The stiff method integrated the segment; the derivatives
  # overflowed. The clause says a different ode_method will not help. The
  # engine's lead-in still counts this counter as an integration that ran
  # badly, so its message ends with its general solver-setting sentence
  # anyway. The guidance follows the clause, not that sentence.
  g <- ferx:::.ferx_warning_guidance("ode_solver",
                                     message = .ode_solver_warning(jets = 2L))
  expect_match(g, "will not help", fixed = TRUE)
  expect_match(g, "units and scaling", fixed = TRUE)
  expect_false(.recommends_solver_settings(g))
})

test_that("solver-setting advice stays with the ode_solver clauses it fits", {
  g <- function(...) {
    ferx:::.ferx_warning_guidance("ode_solver", message = .ode_solver_warning(...))
  }
  # A plain integration problem keeps the advice it always had.
  clamps <- g(clamped = 2L)
  expect_match(clamps, "Integration under the final estimates was not clean",
               fixed = TRUE)
  expect_true(.recommends_solver_settings(clamps))

  # ode_stiff_abort_after's clause says "abandoned" too, but that segment did
  # integrate, and the budget is a solver setting.
  aborts <- g(aborted = 3L)
  expect_true(.recommends_solver_settings(aborts))
  expect_false(grepl("Nothing was integrated", aborts, fixed = TRUE))

  # Several clauses in one warning: each gets its own advice, and the
  # solver-setting advice is scoped to the segments it can help.
  walks_and_clamps <- g(abandoned = 3L, clamped = 2L)
  expect_match(walks_and_clamps, "Nothing was integrated", fixed = TRUE)
  expect_match(walks_and_clamps, "For the clamped, discarded", fixed = TRUE)

  jets_and_clamps <- g(jets = 2L, clamped = 2L)
  expect_match(jets_and_clamps, "units and scaling", fixed = TRUE)
  expect_match(jets_and_clamps, "For the clamped, discarded", fixed = TRUE)
})

test_that("the ode_solver escalation note keeps its informational guidance", {
  # Matched on its token before any clause phrase: this note contains "clamped
  # at the minimum step size" as well ("no step clamped ...").
  note <- paste0(
    "W_ODE_SOLVER_ESCALATION_NOTE: ode_method = auto escalated 240 integration ",
    "segment(s) to a stiff stepper at the final estimates; every other segment ",
    "used rk45, no escalation was rejected, and no step clamped at the minimum ",
    "step size. Informational. The escalated segments are the ones the ",
    "stiffness probe judged stiff, a verdict that can be wrong on a model that ",
    "is not stiff. To skip the probe, name the stiff method (ode_method = ",
    "rodas4, the one auto escalated to), which then runs every segment. Pin ",
    "rk45 only if those segments are not stiff (ferx-core #3154, #3206)."
  )
  g <- ferx:::.ferx_warning_guidance("ode_solver", message = note)
  expect_match(g, "(informational)", fixed = TRUE)
  expect_false(.recommends_solver_settings(g))
  # ferx-core #3154 / ferx-r #775: a stiff method is the way to skip the probe;
  # rk45 is no longer offered as an equal choice. ferx-core #3206: the note
  # names the one method auto escalated to, so the guidance points at it.
  expect_match(g, "name the stiff method the note names", fixed = TRUE)
  expect_match(g, "Do not pin ode_method = \"rk45\"", fixed = TRUE)
})

test_that("the ODE tolerance-settlement warnings get their own guidance", {
  # ferx-core #2994. Both share the `ode_solver` category with the solver
  # statistics warning, but neither is an unclean integration: the guidance must
  # name the tolerance re-check, not the generic solver-setting advice. Texts are
  # ferx-core's not_settled_warning() / not_checked_warning() at a8f5f056 with
  # their placeholders filled in.
  not_settled <- paste0(
    "W_ODE_OFV_NOT_SETTLED: re-solving the EBEs and the objective at the final ",
    "estimates with ode_reltol = 1e-7 / ode_abstol = 1e-9 instead of the fit's ",
    "1e-6 / 1e-8 moves the OFV by +3.9120 (1203.4410 -> 1207.3530), more than ",
    "0.1 units: the objective is not settled at the fit's ODE tolerance, so OFV ",
    "differences of that size between models may be integration error rather ",
    "than a difference in fit. Refit with ode_reltol / ode_abstol at most 1e-7 / ",
    "1e-9 and compare again, tightening until the OFV stops moving (#2994)."
  )
  # The reason names clamped segments: the token must win over the clause
  # phrase "clamped at the minimum step size" below it.
  unchecked <- paste0(
    "W_ODE_OFV_SETTLEMENT_UNCHECKED: whether the OFV is settled at the fit's ODE ",
    "tolerance could not be checked: re-solving at a tighter ode_reltol / ",
    "ode_abstol could not be completed, because the tighter re-solve had 3 ",
    "step(s) clamped at the minimum step size. The fit and its OFV are ",
    "unaffected; refit once with tighter ode_reltol / ode_abstol and compare the ",
    "OFV before comparing models by it (#2994)."
  )
  # The non-finite arm of the same token: no shift was measured, so the
  # guidance must not claim one.
  not_settled_nonfinite <- paste0(
    "W_ODE_OFV_NOT_SETTLED: re-solving the EBEs and the objective at the final ",
    "estimates with ode_reltol = 1e-7 / ode_abstol = 1e-9 instead of the fit's ",
    "1e-6 / 1e-8 gives a non-finite objective (1203.4410 -> inf), so whether the ",
    "OFV is settled at the fit's ODE tolerance could not be measured. Refit with ",
    "ode_reltol / ode_abstol at most 1e-7 / 1e-9 and compare again, tightening ",
    "until the OFV stops moving (#2994)."
  )
  # The same token for a check the user switched off (ferx-core #3157):
  # ode_tolerance_check.rs unchecked_warning() at 13e6c8bf.
  switched_off <- paste0(
    "W_ODE_OFV_SETTLEMENT_UNCHECKED: whether the OFV is settled at the fit's ODE ",
    "tolerance was not checked, because `ode_ofv_check = false`. The fit and its ",
    "OFV are unaffected; refit once with tighter ode_reltol / ode_abstol and ",
    "compare the OFV before comparing models by it (#2994)."
  )
  g_off <- ferx:::.ferx_warning_guidance("ode_solver", message = switched_off)
  expect_match(g_off, "ode_ofv_check = FALSE) asked for it", fixed = TRUE)
  expect_match(g_off, "Leave ode_ofv_check at its default (TRUE)", fixed = TRUE)
  expect_false(grepl("could not be completed", g_off, fixed = TRUE))
  # Every sentence of each guidance is asserted, so deleting one reddens a test.
  g1 <- ferx:::.ferx_warning_guidance("ode_solver", message = not_settled)
  expect_match(g1, "tenfold tighter ODE tolerance", fixed = TRUE)
  expect_match(g1, "moved by more than 0.1", fixed = TRUE)
  expect_match(g1, "carries integration error of that size", fixed = TRUE)
  expect_match(g1, "Estimates are unchanged by this check", fixed = TRUE)
  expect_match(g1, "Refit with tighter ode_reltol / ode_abstol", fixed = TRUE)
  expect_match(g1, "(the message names the values)", fixed = TRUE)
  expect_match(g1, "before comparing models by OFV", fixed = TRUE)
  expect_false(grepl("could not be measured", g1, fixed = TRUE))
  expect_false(grepl("could not be completed", g1, fixed = TRUE))
  expect_false(grepl("not clean", g1, fixed = TRUE))
  g1n <- ferx:::.ferx_warning_guidance("ode_solver", message = not_settled_nonfinite)
  expect_match(g1n, "gave a non-finite objective", fixed = TRUE)
  expect_match(g1n, "could not be measured", fixed = TRUE)
  expect_match(g1n, "Estimates are unchanged by this check", fixed = TRUE)
  expect_match(g1n, "Refit with tighter ode_reltol / ode_abstol", fixed = TRUE)
  expect_false(grepl("moved by more than 0.1", g1n, fixed = TRUE))
  expect_false(grepl("of that size", g1n, fixed = TRUE))
  g2 <- ferx:::.ferx_warning_guidance("ode_solver", message = unchecked)
  expect_match(g2, "could not be completed", fixed = TRUE)
  expect_match(g2, "so that is unknown", fixed = TRUE)
  expect_match(g2, "the fit itself is unaffected", fixed = TRUE)
  expect_match(g2, "Refit once with ode_reltol / ode_abstol a decade tighter",
               fixed = TRUE)
  expect_match(g2, "compare the OFV before comparing models by it", fixed = TRUE)
  expect_false(grepl("tenfold", g2, fixed = TRUE))
  expect_false(grepl("For the clamped, discarded", g2, fixed = TRUE))
  expect_false(grepl("not clean", g2, fixed = TRUE))
})

test_that("unfinished ODE solves get their own guidance", {
  # ferx-core #3738, unfinished_solves_warning() in src/api/postfit.rs with its
  # placeholders filled in. A fit on a budget too small for its starting values
  # gives the second arm end to end.
  during <- paste0(
    "W_ODE_SOLVE_UNFINISHED: 7 ODE solve(s) during the fit and 0 at the final ",
    "estimates stopped before their last requested time, most often because they ",
    "used up ode_max_steps (500). The times a solve did not reach are NaN, so the ",
    "point it was made at is rejected, not scored. Every solve at the final ",
    "estimates finished, but the fit was kept away from the parameter values where ",
    "one did not. Raise ode_max_steps, or name a stiff ode_method (rodas5p, ",
    "rodas4, rosenbrock23)."
  )
  g <- ferx:::.ferx_warning_guidance("ode_solver", message = during)
  expect_match(g, "were rejected", fixed = TRUE)
  expect_match(g, "predictions at the final estimates are complete", fixed = TRUE)
  expect_match(g, "raise ode_max_steps", fixed = TRUE)
  expect_match(g, "falls smoothly to 0", fixed = TRUE)
  expect_false(grepl("some predictions are NaN", g, fixed = TRUE))
  expect_false(grepl("was not clean", g, fixed = TRUE))

  skip_on_cran()
  model <- tempfile(fileext = ".ferx")
  data <- tempfile(fileext = ".csv")
  on.exit(unlink(c(model, data)))
  writeLines(c(
    "[parameters]",
    "  theta TVVM(20.0, 0.1, 500.0)",
    "  theta TVV(50.0, 1.0, 500.0)",
    "  omega ETA_VM ~ 0.09",
    "  sigma S ~ 0.04",
    "[individual_parameters]",
    "  VM = TVVM * exp(ETA_VM)",
    "  V  = TVV",
    "[structural_model]",
    "  ode(obs_cmt=central, states=[central])",
    "[odes]",
    "  d/dt(central) = -VM * central / (5 * V + central)",
    "[scaling]",
    "  y = central / V",
    "[error_model]",
    "  DV ~ proportional(S)"
  ), model)
  utils::write.csv(do.call(rbind, lapply(1:3, function(id) {
    data.frame(ID = id, TIME = c(0, 1, 24, 47), DV = c(0, 19, 12, 6) * (1 + id / 20),
               EVID = c(1, 0, 0, 0), AMT = c(1000, 0, 0, 0), CMT = 1,
               MDV = c(1, 0, 0, 0))
  })), data, row.names = FALSE)
  fit <- ferx_fit(model, data, method = "focei", covariance = FALSE, verbose = FALSE,
                  settings = list(maxiter = 1L, ode_method = "rk45", ode_max_steps = 3L))
  expect_false(isTRUE(fit$converged))
  ws <- ferx_get_warnings(fit, as_df = TRUE)
  i <- which(startsWith(ws$message, "W_ODE_SOLVE_UNFINISHED"))
  expect_length(i, 1L)
  g <- ferx:::.ferx_warning_guidance(ws$category[i], message = ws$message[i])
  expect_match(g, "some predictions are NaN", fixed = TRUE)
  expect_match(g, "raise ode_max_steps", fixed = TRUE)
})

test_that("the ODE tolerance-settlement tokens are still in the engine", {
  # The two fixtures above are transcribed; this requires the tokens the
  # guidance keys on to still be the engine's, at the pinned revision.
  core_src <- .core_src_at_pin()
  skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")
  f <- .core_file(core_src, "estimation", "ode_tolerance_check.rs")
  ln <- readLines(f, warn = FALSE)
  expect_true(any(grepl('"W_ODE_OFV_NOT_SETTLED"', ln, fixed = TRUE)))
  expect_true(any(grepl('"W_ODE_OFV_SETTLEMENT_UNCHECKED"', ln, fixed = TRUE)))
  # The phrase the guidance splits the NOT_SETTLED arms on.
  expect_true(any(grepl("gives a non-finite objective", ln, fixed = TRUE)))
})

test_that("a real fit over an unorderable ODE timeline prints the timeline guidance", {
  # End to end, like the init_outside_bounds test above: the engine emits the
  # abandoned-walk clause (ferx-core #1234), the glue carries it into
  # fit$warnings_structured under `ode_solver`, and ferx_get_warnings() prints
  # the guidance under it. Unlike the transcribed fixtures, this message comes
  # from the pinned engine itself, so it runs in CI as well.
  #
  # The fixture follows ferx-core's own (a_fit_over_an_unorderable_timeline_says_so):
  # a two-state ODE model and one subject whose dose time is not finite. The
  # engine test uses NaN, but a CSV cannot carry one any more: since ferx-core
  # #1501 the reader treats `NaN` like `.`, `NA` and a blank (a missing cell,
  # read as 0), so the timeline would be ordered. `Inf` still parses as a
  # number, and nothing upstream rejects it - the engine's data checks cover
  # dose attributes (ALAG / F / D / R), not record times.
  model <- tempfile(fileext = ".ferx")
  writeLines(c(
    "[parameters]",
    "  theta TVCL(1.0, 0.1, 50.0)",
    "  theta TVV(10.0, 1.0, 500.0)",
    "  theta KFAST(1.0, 1e-6, 1e6)",
    "  omega ETA_CL ~ 0.04",
    "  sigma PROP ~ 0.04",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V  = TVV",
    "  KF = KFAST",
    "[structural_model]",
    "  ode(obs_cmt=central, states=[central, periph])",
    "[odes]",
    "  d/dt(central) = -(CL / V) * central - KF * central + KF * periph",
    "  d/dt(periph)  = KF * central - KF * periph",
    "[error_model]",
    "  DV ~ proportional(PROP)"
  ), model)
  obs_t <- c(0.5, 2, 8, 24)
  subject <- function(id, dose_time, scale) {
    data.frame(ID = id, TIME = c(dose_time, obs_t),
               DV = c(0, scale * 50 / (1 + obs_t)),
               EVID = c(1, 0, 0, 0, 0), AMT = c(100, 0, 0, 0, 0),
               CMT = 1, MDV = c(1, 0, 0, 0, 0))
  }
  data <- tempfile(fileext = ".csv")
  utils::write.csv(rbind(subject(1, Inf, 1.0), subject(2, 0, 1.2)), data,
                   row.names = FALSE)
  on.exit(unlink(c(model, data)))

  fit <- ferx_fit(model, data, method = "focei", settings = list(maxiter = 1L),
                  covariance = FALSE, verbose = FALSE)
  ws <- ferx_get_warnings(fit, as_df = TRUE)
  # Since ferx-core #2994 the category carries a second warning on this fit:
  # the post-fit tolerance check cannot run over an abandoned timeline and says
  # so. Pick the statistics warning by its token, and check the other one gets
  # its own advice end to end (its reason names the abandoned timeline, which
  # must not pull in the timeline guidance).
  i <- which(ws$category == "ode_solver" &
               startsWith(ws$message, "W_ODE_SOLVER_DIAGNOSTICS"))
  expect_length(i, 1L)
  expect_match(ws$message[i], "could not be ordered", fixed = TRUE)
  j <- which(ws$category == "ode_solver" &
               startsWith(ws$message, "W_ODE_OFV_SETTLEMENT_UNCHECKED"))
  expect_length(j, 1L)
  gj <- ferx:::.ferx_warning_guidance(ws$category[j], message = ws$message[j])
  expect_match(gj, "could not be completed", fixed = TRUE)
  expect_false(grepl("Nothing was integrated", gj, fixed = TRUE))

  g <- ferx:::.ferx_warning_guidance(ws$category[i], message = ws$message[i])
  expect_match(g, "Nothing was integrated for some subjects", fixed = TRUE)
  expect_false(.recommends_solver_settings(g))

  # ... and it actually prints. Whitespace-normalised: the printer wraps at 70.
  out <- capture.output(ferx_get_warnings(fit))
  flat <- gsub("[[:space:]]+", " ", paste(out, collapse = " "))
  expect_true(grepl("Nothing was integrated for some subjects", flat, fixed = TRUE))
})

test_that("the ode_solver phrases the guidance keys on are still in the engine", {
  # The fixtures above are transcribed, so on their own they cannot notice
  # ferx-core rewording a clause. This reads the string literals of the function
  # that builds the warning, at the pinned revision, and requires every phrase
  # `.ferx_ode_solver_anchors()` matches on to still be in one of them.
  #
  # Skipped without a sibling ferx-core checkout, like the other source guards
  # in this file: CI builds the pinned crate, and a pin bump happens on a
  # developer machine, where this runs.
  core_src <- .core_src_at_pin()
  skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")
  postfit <- .core_file(core_src, "api", "postfit.rs")

  ln <- readLines(postfit, warn = FALSE)
  start <- grep("fn ode_solver_diagnostics_warning(", ln, fixed = TRUE)
  expect_length(start, 1L)
  if (length(start) == 1L) {
    # A top-level fn closes on a bare `}` in column one.
    end <- start + which(ln[(start + 1L):length(ln)] == "}")[1]
    body <- ln[start:end]
    # Drop `//` comments (they quote the message text too), then rejoin Rust's
    # backslash-continued literals, as the covariance inventory guard does.
    body <- body[!grepl("^[[:space:]]*//", body)]
    joined <- gsub("\\\\\n[[:space:]]*", "", paste(body, collapse = "\n"))
    lits <- regmatches(joined,
                       gregexpr('"(?:[^"\\\\]|\\\\.)*"', joined, perl = TRUE))[[1]]
    expect_gt(length(lits), 5L)            # the function was found and understood

    for (phrase in unlist(ferx:::.ferx_ode_solver_anchors(), use.names = FALSE)) {
      expect_true(any(grepl(phrase, lits, fixed = TRUE)),
                  info = paste0("no longer in ode_solver_diagnostics_warning(): ",
                                phrase))
    }
  }
  # The escalation note's token is a const outside the function.
  expect_true(any(grepl('"W_ODE_SOLVER_ESCALATION_NOTE"', ln, fixed = TRUE)))
})

# ---------------------------------------------------------------------------
# #308: the codes that used to print no guidance, and the two split codes
# ---------------------------------------------------------------------------
# Each `msg` is ferx-core's own text at the pinned revision with its `{}`
# placeholders filled in. Every case is routed through the engine's real
# classifier first, so a pairing production never emits cannot pass here: the
# case asserts the category ferx-core gives the message, then the guidance that
# category earns, then that the `general` door (a loaded fit) gives the same.
.engine_routed_cases <- function() {
  list(
    list(cat = "boundary_estimate", sev = "warning",
         msg = paste0("Parameter estimate(s) pinned to an optimizer bound: TVKA ",
                      "(50.0000 at upper bound). This often indicates ",
                      "non-identifiability or a too-tight bound; inspect the ",
                      "affected parameter(s) and consider relaxing the bound or ",
                      "simplifying the model."),
         ok = "declared bounds"),
    list(cat = "inflated_rse", sev = "warning",
         msg = paste0("High relative standard error (RSE > 50%): TVKA (84.2%). ",
                      "These parameter(s) are imprecisely estimated — often a ",
                      "sign of over-parameterization or data that do not inform ",
                      "them; consider simplifying the model."),
         ok = "imprecisely estimated"),
    list(cat = "high_correlation", sev = "warning",
         msg = paste0("Highly correlated parameter pair(s) (|r| >= 0.95): TVCL ~ ",
                      "TVV (0.97). Highly correlated estimates indicate ",
                      "over-parameterization or non-identifiability; consider ",
                      "fixing or removing one of each pair."),
         ok = "fit$cor_matrix"),
    list(cat = "eta_shrinkage", sev = "warning",
         msg = paste0("High ETA shrinkage (≥ 30%): ETA_KA (54%). EBE-based ",
                      "diagnostics for these random effects are unreliable and ",
                      "the data poorly inform their individual estimates; ",
                      "consider removing the IIV on the affected parameter(s) or ",
                      "collecting more informative data."),
         ok = "do not screen covariates"),
    list(cat = "eps_shrinkage", sev = "warning",
         msg = paste0("EPS shrinkage is notably negative (-35.0%): mean(IWRES^2) ",
                      "> 1, which means the residual error model does not absorb ",
                      "the residuals at the final EBE etas. Common causes: SAEM ",
                      "converged to a local optimum with under-fit sigma (try ",
                      "`method = [saem, focei]` to polish with FOCEI, or ",
                      "different starts); model misspecification on a subset of ",
                      "subjects; sigma at a bound. Inspect the IWRES distribution ",
                      "in the sdtab."),
         ok = "IWRES"),
    list(cat = "flat_parameter", sev = "warning",
         msg = paste0("[parameters] `TVX` has no effect on the objective ",
                      "(gradient ≈ 0 at the initial estimate) — it is ",
                      "likely computed but never used (unmapped, or dropped from ",
                      "the structural / scaling model). Freezing it at its ",
                      "initial value (1) so the remaining parameters can be ",
                      "estimated; map or remove `TVX` to silence this."),
         ok = "not estimated"),
    list(cat = "experimental", sev = "warning",
         msg = paste0("Stochastic differential equations ([diffusion] / Extended ",
                      "Kalman Filter) are an EXPERIMENTAL feature: validated only ",
                      "on a small set of toy examples, with estimator support ",
                      "limited to FOCE/FOCEI. Standard errors and convergence ",
                      "behaviour are not yet proven across diverse datasets ",
                      "— validate results carefully before relying on them. ",
                      "See the Feature Maturity page in the documentation."),
         ok = "experimental"),
    list(cat = "absorption_twin_declined", sev = "warning",
         msg = paste0("This absorption model's ODE equivalent could not be built, ",
                      "so the model stays closed-form. Subjects needing the ODE ",
                      "fallback (time-varying covariates, a `TIME`-dependent ",
                      "parameter, IOV, steady-state or infusion doses, or the ",
                      "flip-flop regime) will be rejected with an explicit error ",
                      "instead of silently rerouting (W_ABSORPTION_TWIN_DECLINED, ",
                      "#1008). Reason: unknown symbol `Q`."),
         ok = "no ODE fallback"),
    # flip_flop, both emitters.
    list(cat = "flip_flop", sev = "warning",
         msg = paste0("one_cpt_transit disposition rate (2.5000) ≥ transit ",
                      "rate KTR = (n+1)/mtt (2.0000) at typical values (subject ",
                      "1): the flip-flop regime, outside the analytic absorption ",
                      "closed form's convergence domain. ferx automatically ",
                      "evaluates the equivalent ODE transit() model for such ",
                      "parameters (correct, but slower than the closed form) ",
                      "— check the MTT / CL starting estimates if the ",
                      "flip-flop is unexpected."),
         ok = "Informational", never = "degenerate"),
    list(cat = "flip_flop", sev = "warning",
         msg = paste0("2 subject(s) [3, 7] enter the analytic absorption closed ",
                      "form's clamp region — the flip-flop regime ",
                      "(disposition rate ≥ transit rate KTR = (n+1)/mtt), or ",
                      "(for a 2-cpt model) coincident disposition eigenvalues ",
                      "— at their fitted empirical-Bayes estimates, where the ",
                      "closed form returns an identically-zero concentration ",
                      "profile, silently degenerating those subjects' likelihood ",
                      "contributions."),
         ok = "degenerate", never = "Informational"),
    list(cat = "simulation", sev = "warning",
         msg = paste0("W_TTE_DEGENERATE_HAZARD: subject '4' (CMT=2) drew a ",
                      "non-positive / non-finite effective hazard rate; no event ",
                      "was generated and the subject is censored at the ",
                      "observation window (#763). Check the hazard parameters / ",
                      "covariate values."),
         ok = "degenerate hazard"),
    list(cat = "simulation", sev = "warning",
         msg = paste0("W_RTTE_DEGENERATE: subject '4' (CMT=2) has a degenerate ",
                      "recurrent hazard (~1.000e7 events expected before horizon ",
                      "100); its event stream was skipped and the subject ",
                      "censored at the horizon (#762). Check the hazard ",
                      "parameters / covariate values."),
         ok = "degenerate hazard"),
    # mu_referencing: one code, two severities, two answers.
    list(cat = "mu_referencing", sev = "warning",
         msg = paste0("individual parameter(s) not mu-referenced: KA. This can ",
                      "strongly affect convergence; prefer forms such as ",
                      "`CL = TVCL * exp(ETA_CL)` when possible."),
         ok = "not mu-referenced", never = "informational"),
    list(cat = "mu_referencing", sev = "info",
         msg = paste0("covariate mu-reference on CL (reads WT) is not used: its ",
                      "random effect has no variance."),
         ok = "informational", never = "not mu-referenced"),
    # optimizer_config: likewise.
    list(cat = "optimizer_config", sev = "warning",
         msg = "global_search disabled: CRS2-LM initialisation failed",
         ok = "could not start", never = "informational"),
    list(cat = "optimizer_config", sev = "info",
         msg = paste0("global_search = true with n_starts = 4: CRS2-LM only runs ",
                      "on start 0 (it ignores the starting point and would ",
                      "override the theta perturbation on starts 1..4)"),
         ok = "informational", never = "could not start")
  )
}

test_that("the engine routes each #308 message to the category its guidance keys on", {
  cases <- .engine_routed_cases()
  cl <- ferx:::ferx_rust_classify_warnings(vapply(cases, `[[`, "", "msg"))
  for (i in seq_along(cases)) {
    case <- cases[[i]]
    expect_identical(cl$category[i], case$cat, info = case$msg)
    expect_identical(cl$severity[i], case$sev, info = case$msg)
  }
})

test_that("each #308 message gets its own guidance, through either door", {
  for (case in .engine_routed_cases()) {
    g <- ferx:::.ferx_warning_guidance(case$cat, message = case$msg)
    expect_true(is.character(g) && length(g) == 1L && nzchar(g), info = case$msg)
    expect_match(g, case$ok, fixed = TRUE, info = case$msg)
    if (!is.null(case$never)) {
      expect_false(grepl(case$never, g, fixed = TRUE), info = case$msg)
    }
  }
})

test_that("the #308 message texts are still what the engine emits", {
  # The cases above are hand-copied; this reads a fixed fragment of each back
  # out of ferx-core at the pinned revision, so a reworded emitter fails here
  # rather than leaving the cases testing a message nobody sends.
  core_src <- .core_src_at_pin()
  skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")
  rs <- list.files(core_src, pattern = "\\.rs$", recursive = TRUE, full.names = TRUE)
  rs <- rs[!grepl("tests?(/|\\.rs$)|_tests\\.rs$", rs)]
  # Join backslash-continued string literals so a fragment spanning a line
  # break in the source still matches.
  src <- paste(vapply(rs, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"),
                      ""), collapse = "\n")
  src <- gsub("\\\\\n[[:space:]]*", "", src)
  fragments <- c(
    "pinned to an optimizer bound: {list}",
    "High relative standard error (RSE > {:.0}%)",
    "Highly correlated parameter pair(s)",
    "EBE-based diagnostics for these random effects are unreliable",
    "EPS shrinkage is notably negative",
    "has no effect on the objective",
    "are an EXPERIMENTAL feature",
    "(W_ABSORPTION_TWIN_DECLINED, #1008)",
    "ferx automatically evaluates the equivalent ODE",
    "identically-zero concentration profile, silently degenerating",
    "W_TTE_DEGENERATE_HAZARD: subject",
    "W_RTTE_DEGENERATE: subject",
    "individual parameter(s) not mu-referenced",
    "global_search disabled: {}",
    "CRS2-LM only runs on start 0",
    "fd_hessian_step must be positive and finite",
    "the score cross-product matrix S is singular"
  )
  for (f in fragments) {
    expect_true(grepl(f, src, fixed = TRUE), info = f)
  }
})

test_that("a loaded fit carries the fresh fit's structured warnings (#760)", {
  # The bundle holds the structured warnings, `details` payloads included, and
  # ferx_load_fit() hands them over as they are: nothing is re-derived from the
  # flat strings in R.
  fit <- warning_anchor_fit()
  path <- tempfile(fileext = ".fitrx")
  on.exit(unlink(path))
  ferx_save_fit(fit, path)
  loaded <- ferx_load_fit(path)

  # Several categories, and at least one row with a payload, so the identity
  # below covers what the round trip could lose.
  expect_gte(length(unique(fit$warnings_structured$category)), 3L)
  fresh_df <- ferx_get_warnings(fit, as_df = TRUE)
  expect_true(any(!vapply(fresh_df$details, is.null, logical(1))))

  expect_identical(loaded$warnings_structured, fit$warnings_structured)
  expect_identical(loaded$warning_details, fit$warning_details)
  expect_identical(ferx_get_warnings(loaded, as_df = TRUE), fresh_df)
})

test_that("a fresh fit's warnings come back exactly as its structured table", {
  # On a fresh fit every flat message is already in the table, so the merge
  # must add nothing - no duplicate rows under a second category.
  fit <- warning_anchor_fit()
  df <- ferx_get_warnings(fit, as_df = TRUE)
  expect_identical(df[names(df) != "details"],
                   fit$warnings_structured[, c("severity", "category", "message",
                                               "source_method")])
})

test_that("a loaded fit keeps its older warnings after ferx_covariance()", {
  fit <- warning_anchor_fit()
  path <- tempfile(fileext = ".fitrx")
  on.exit(unlink(path))
  ferx_save_fit(fit, path)
  loaded <- ferx_load_fit(path)
  before <- ferx_get_warnings(loaded, as_df = TRUE)
  expect_gt(nrow(before), 0L)

  recov <- suppressWarnings(ferx_covariance(loaded))
  expect_true(is.data.frame(recov$warnings_structured))
  after <- ferx_get_warnings(recov, as_df = TRUE)
  # Every warning the loaded fit showed is still shown, under its category --
  # a replayed covariance message included, since ferx_covariance() classifies
  # it with the engine rather than labelling it `covariance` (#611).
  for (i in seq_len(nrow(before))) {
    j <- match(before$message[i], after$message)
    expect_false(is.na(j), info = before$message[i])
    if (!is.na(j)) {
      expect_identical(after$category[j], before$category[i], info = before$message[i])
    }
  }
})

test_that("a loaded fit keeps its older warnings after ferx_sir()", {
  ex <- ferx_example("warfarin")
  fit <- ferx_fit(ex$model, ex$data, method = "focei", covariance = TRUE,
                  verbose = FALSE, settings = list(maxiter = 30L))
  skip_if(is.null(fit$cov_matrix), "covariance step did not produce a matrix")
  # Give the loaded fit an older warning of a known category to track.
  old <- "Outer optimization did not converge"
  fit <- fitrx_edit_fit(fit, function(w) {
    w$warnings <- c(w$warnings, old)
    w
  })
  path <- tempfile(fileext = ".fitrx")
  on.exit(unlink(path))
  ferx_save_fit(fit, path)
  loaded <- ferx_load_fit(path)
  expect_true(is.data.frame(loaded$warnings_structured))

  sired <- suppressWarnings(ferx_sir(loaded, sir_samples = 200L,
                                     sir_resamples = 50L, sir_seed = 1L))
  ws <- ferx_get_warnings(sired, as_df = TRUE)
  expect_true(old %in% ws$message)
  expect_identical(ws$category[ws$message == old], "convergence")
  expect_identical(ws$severity[ws$message == old], "critical")
})

test_that("print() of a reloaded fit tallies the recovered severities", {
  fit <- warning_anchor_fit()
  path <- tempfile(fileext = ".fitrx")
  on.exit(unlink(path))
  ferx_save_fit(fit, path)
  loaded <- ferx_load_fit(path)
  expect_true(is.data.frame(loaded$warnings_structured))
  out <- paste(capture.output(print(loaded)), collapse = "\n")
  # The anchor fit's covariance failure is critical; before the fix a loaded
  # fit printed only "N warning(s) -- inspect fit$warnings".
  expect_match(out, "critical", fixed = TRUE)
  expect_match(out, "covariance_failed", fixed = TRUE)
  expect_false(grepl("inspect fit$warnings", out, fixed = TRUE))
})

test_that("the gn rank and twin-analytical notes get their own guidance (ferx-core #2438, #1580)", {
  # gauss_newton.rs gn_rank_deficient_warning() at 13e6c8bf, counts filled in.
  gn <- paste0(
    "Gauss-Newton (BHHH): 6 subjects for 7 free parameters, so the BHHH ",
    "information has rank at most 6 and is singular; its steps can stall short ",
    "of the optimum. Use method = gn_hybrid, or a different optimizer."
  )
  for (cat in c("convergence", "optimizer_health", "general")) {
    g <- ferx:::.ferx_warning_guidance(cat, message = gn)
    expect_match(g, "gn_hybrid", fixed = TRUE, info = cat)
    expect_false(grepl("n_starts", g, fixed = TRUE), info = cat)
  }
  # Another Gauss-Newton warning keeps the category's advice.
  other <- "Gauss-Newton (BHHH): trust radius collapsed without convergence."
  expect_false(grepl("rank", ferx:::.ferx_warning_guidance("convergence", message = other)))

  # api/fit.rs derived_cmt_warnings() since ferx-core #3258.
  twin <- paste0(
    "W_DERIVED_CMT_TWIN_ANALYTICAL: closed-form transit/IG model with subjects its ",
    "ODE equivalent serves (for example a steady-state or infusion dose, a ",
    "TIME-reading parameter, or an inverse-Gaussian flip-flop) - compartment states are ",
    "not available for those subjects; [derived] expressions that reference ",
    "compartments[i] evaluate to NaN for them."
  )
  g <- ferx:::.ferx_warning_guidance("general", message = twin)
  expect_match(g, "explicit ODE transit() / igd() model", fixed = TRUE)
  expect_match(g, "IPRED and the fit are unaffected", fixed = TRUE)
})

test_that("the #777 review's guidance refinements hold (S-singular arms, kmmc floor)", {
  # covariance.rs s_singular_msg() at 13e6c8bf: the all-zero arm names nothing.
  all_zero <- paste0(
    "Covariance step failed: the score cross-product matrix S is singular ",
    "(covariance_method = s). The per-subject score is zero for every free ",
    "parameter, so no subject's likelihood depends on the estimated parameters ",
    "as scored. SE estimates not available."
  )
  g <- ferx:::.ferx_warning_guidance("covariance_failed", message = all_zero)
  expect_match(g, "no subject's likelihood depends on any estimated parameter", fixed = TRUE)
  expect_false(grepl("the parameters the message names", g, fixed = TRUE))
  expect_false(grepl("covariance_method = \"r\")", g, fixed = TRUE))
  design <- paste0(
    "Covariance step failed: the score cross-product matrix S is singular ",
    "(covariance_method = s). With 6 subjects and 7 free parameters S has rank ",
    "at most 6, so it is singular on this design at any estimate. Use ",
    "covariance_method = r or rsr, which never invert S; both need R positive ",
    "definite at the estimate, which after saem, imp, impmap or vi it may not ",
    "be. SE estimates not available."
  )
  expect_match(ferx:::.ferx_warning_guidance("covariance_failed", message = design),
               "after saem, imp, impmap or vi", fixed = TRUE)

  # vpc_tte.rs empty_stratum_warning(): kmmc's third reason carries the floor.
  floor <- paste0(
    "W_VPC_EMPTY_STRATUM: stratum `all` has no band at any grid time. At most 0 ",
    "of the 20 replicate curves are defined at any grid time, and a band point ",
    "needs 19. A replicate curve counts at a time only while at least ",
    "`min_at_risk = 10` subjects are at risk there."
  )
  expect_match(ferx:::.ferx_vpc_warning_guidance(floor),
               "lower min_at_risk, raise n_sim", fixed = TRUE)
})

test_that("lower_optimum_probe guidance follows the code its message starts with", {
  # ferx-core #3366 gives one category two codes: W_LOWER_OPTIMUM_FOUND
  # (Critical, the reported estimates are a local optimum) and
  # W_LOWER_OPTIMUM_NOT_FOUND (Info). Messages abridged from
  # src/api/lower_optimum_probe.rs at the pinned revision.
  g <- function(msg) ferx:::.ferx_warning_guidance("lower_optimum_probe",
                                                   message = msg)
  found <- g(paste0(
    "W_LOWER_OPTIMUM_FOUND: the fit converged with a near-singular omega ",
    "correlation (rho(ETA_CL, ETA_V) = 0.9950), so ferx refit once from the ",
    "final theta and sigma with the initial omega. That refit reached OFV ",
    "2685.9100, 0.76 below the reported 2686.6700, so the reported estimates ",
    "are a local optimum."))
  expect_match(found, "local optimum", fixed = TRUE)
  expect_match(found, "n_starts = 4L", fixed = TRUE)
  expect_match(found, "details (refit)", fixed = TRUE)
  expect_false(grepl("informational", found, ignore.case = TRUE))

  not_found <- g(paste0(
    "W_LOWER_OPTIMUM_NOT_FOUND: the fit converged with a near-singular omega ",
    "correlation (rho(ETA_CL, ETA_V) = 0.9950), so ferx refit once from the ",
    "final theta and sigma with the initial omega. That refit reached OFV ",
    "2686.6000 against the reported 2686.6700, not more than 0.5 lower, so it ",
    "found no lower optimum."))
  expect_match(not_found, "informational", fixed = TRUE)
  expect_match(not_found, "No action needed", fixed = TRUE)
  expect_false(grepl("local optimum|refit from|n_starts", not_found))
})
