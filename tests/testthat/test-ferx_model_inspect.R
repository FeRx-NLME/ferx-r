# ferx_model_get_section
# ---------------------------------------------------------------------------



test_that("ferx_model(template=) created file is parseable by ferx_model_inspect()", {
  for (tmpl in c("1cpt_oral", "1cpt_iv", "2cpt_oral", "2cpt_iv")) {
    path <- tempfile(fileext = ".ferx")
    on.exit(unlink(path), add = TRUE)
    ferx_model(template = tmpl, path = path, edit = FALSE)
    result <- ferx_model_inspect(path)
    expect_false(is.null(result$model_type),
                 info = paste("template", tmpl, "model_type is NULL"))
  }
})
test_that("ferx_model_inspect() returns correct theta_names for warfarin", {
  ex <- ferx_example("warfarin")
  result <- ferx_model_inspect(ex$model)
  expect_equal(result$theta_names, c("TVCL", "TVV", "TVKA"))
})
test_that("ferx_model_inspect() returns correct model_type for warfarin", {
  ex <- ferx_example("warfarin")
  result <- ferx_model_inspect(ex$model)
  expect_equal(result$model_type, "1-cpt oral")
})
test_that("ferx_model_inspect() returns correct iiv for warfarin", {
  ex <- ferx_example("warfarin")
  result <- ferx_model_inspect(ex$model)
  expect_equal(result$iiv, c("ETA_CL", "ETA_V", "ETA_KA"))
})
test_that("ferx_model_inspect() returns iov = character(0) when no kappa lines", {
  ex <- ferx_example("warfarin")
  result <- ferx_model_inspect(ex$model)
  expect_equal(result$iov, character(0))
})
test_that("ferx_model_inspect() returns residual = 'proportional' for warfarin", {
  ex <- ferx_example("warfarin")
  result <- ferx_model_inspect(ex$model)
  expect_equal(result$residual, "proportional")
})
test_that("ferx_model_inspect() returns residual = 'additive'", {
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)", "  sigma ADD_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ additive(ADD_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$residual, "additive")
})
test_that("ferx_model_inspect() returns residual = 'combined'", {
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)", "  sigma ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ combined(ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$residual, "combined")
})
test_that("ferx_model_inspect() returns residual = 'unknown' and warns for unrecognised type", {
  path <- write_test_model(list(
    parameters    = "  theta TVCL(1.0, 0.001, 100.0)",
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ custom_error(ERR)"
  ))
  on.exit(unlink(path))

  expect_warning(result <- ferx_model_inspect(path), regexp = "Unrecognised")
  expect_equal(result$residual, "unknown")
})
test_that("ferx_model_inspect() returns list invisibly", {
  ex <- ferx_example("warfarin")
  result <- withVisible(ferx_model_inspect(ex$model))
  expect_false(result$visible)
  expect_type(result$value, "list")
})
test_that("ferx_model_inspect() prints filename in header", {
  ex <- ferx_example("warfarin")
  out <- capture.output(ferx_model_inspect(ex$model))
  expect_true(any(grepl(basename(ex$model), out, fixed = TRUE)))
})
test_that("ferx_model_inspect() errors on missing file", {
  expect_error(
    ferx_model_inspect(file.path(tempdir(), "no_such.ferx")),
    regexp = "File not found"
  )
})
test_that("ferx_model_inspect() errors on wrong extension", {
  path <- tempfile(fileext = ".txt")
  writeLines("hello", path)
  on.exit(unlink(path))

  expect_error(ferx_model_inspect(path), regexp = "\\.ferx")
})
test_that("ferx_model_inspect() dispatches on ferx_fit object", {
  ms <- list(
    theta_names = c("TVCL", "TVV"),
    model_type  = "1-cpt oral",
    iiv         = c("ETA_CL", "ETA_V"),
    iov         = character(0),
    residual    = "proportional"
  )
  fit <- make_ferx_fit_stub(model_structure = ms, model_name = "mymodel")
  result <- ferx_model_inspect(fit)

  expect_equal(result$theta_names, c("TVCL", "TVV"))
  expect_equal(result$model_type,  "1-cpt oral")
  expect_equal(result$iiv,         c("ETA_CL", "ETA_V"))
  expect_equal(result$residual,    "proportional")
})
test_that("ferx_model_inspect() errors on ferx_fit with NULL model_structure", {
  fit <- make_ferx_fit_stub(model_structure = NULL)
  expect_error(ferx_model_inspect(fit), regexp = "No model_structure")
})
test_that("ferx_model_inspect() detects ODE model type", {
  path <- write_test_model(list(
    parameters       = "  theta TVPARAM(1.0, 0.001, 100.0)",
    structural_model = "  ode(obs_cmt=central, states=[depot, central])",
    error_model      = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$model_type, "ODE")
})
test_that("ferx_model_inspect() detects 2-cpt IV model type", {
  path <- write_test_model(list(
    parameters       = "  theta TVCL(5.0, 0.1, 100.0)",
    structural_model = "  pk two_cpt_iv(cl=CL, v1=V1, q=Q, v2=V2)",
    error_model      = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$model_type, "2-cpt IV")
})

# ---- header from test-model-inspect.R ----
write_ferx <- function(content, path = tempfile(fileext = ".ferx")) {
  writeLines(content, path)
  path
}

# --- .ferx_extract_blocks ---



test_that("ferx_model_inspect errors on missing file", {
  expect_error(ferx::ferx_model_inspect("/nonexistent/path.ferx"), "File not found")
})
test_that("ferx_model_inspect errors on non-.ferx extension", {
  path <- tempfile(fileext = ".txt")
  writeLines("dummy", path)
  on.exit(unlink(path))
  expect_error(ferx::ferx_model_inspect(path), "\\.ferx")
})
test_that("ferx_model_inspect prints structure and returns list invisibly", {
  path <- write_ferx(c(
    "[parameters]",
    "  theta TVCL(0.2)",
    "  theta TVV(10.0)",
    "  omega ETA_CL ~ 0.09",
    "  sigma PROP_ERR ~ 0.02",
    "[structural_model]",
    "  pk one_cpt_oral(cl=CL, v=V, ka=KA)",
    "[error_model]",
    "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  out <- capture.output(s <- ferx::ferx_model_inspect(path))
  expect_type(s, "list")
  expect_named(s, c("theta_names", "model_type", "iiv", "iov", "iov_weights", "residual"))
  expect_true(any(grepl("Structural", out)))
  expect_true(any(grepl("1-cpt oral", out)))
  expect_true(any(grepl("proportional", out)))
})
test_that("ferx_model_inspect accepts a ferx_fit object", {
  ms <- list(
    theta_names = c("TVCL", "TVV"),
    model_type  = "1-cpt oral",
    iiv         = c("ETA_CL", "ETA_V"),
    iov         = character(0),
    residual    = "proportional"
  )
  fit <- structure(
    list(model_structure = ms, model_name = "warfarin"),
    class = "ferx_fit"
  )

  out <- capture.output(s <- ferx::ferx_model_inspect(fit))
  expect_identical(s, ms)
  expect_true(any(grepl("warfarin", out)))
  expect_true(any(grepl("1-cpt oral", out)))
  expect_true(any(grepl("ETA_CL", out)))
})
test_that("ferx_model_inspect errors when ferx_fit has no model_structure", {
  fit <- structure(list(model_structure = NULL), class = "ferx_fit")
  expect_error(ferx::ferx_model_inspect(fit), "No model_structure")
})

# ---- header from test-model-structure-canonical.R ----
# Pins the contract that ferx_fit() returns `$model_structure` sourced from
# the Rust engine (built from the parsed CompiledModel) rather than re-parsed
# in R from the .ferx file. See ferx-core#49.
#
# Uses the shared `warfarin_fit()` helper (helper-warfarin-fit.R) so the
# real FOCEI fit is reused across test files.



test_that("fit$model_structure has the documented shape", {
  fit <- warfarin_fit()
  ms <- fit$model_structure
  expect_type(ms, "list")
  expect_named(ms, c("theta_names", "model_type", "iiv", "iov", "iov_weights", "residual"))
})
test_that("fit$model_structure reflects what ferx-core actually parsed (warfarin = 1-cpt oral, proportional)", {
  fit <- warfarin_fit()
  ms <- fit$model_structure

  # Warfarin declares TVCL, TVV, TVKA in [parameters].
  expect_setequal(ms$theta_names, c("TVCL", "TVV", "TVKA"))

  # Structural form is unambiguous (one_cpt_oral) — model_type is set, not NULL.
  expect_equal(ms$model_type, "1-cpt oral")

  # IIV: one omega per PK parameter.
  expect_setequal(ms$iiv, c("ETA_CL", "ETA_V", "ETA_KA"))

  # No IOV in the warfarin example.
  expect_identical(ms$iov, character(0))

  # Proportional residual error model.
  expect_equal(ms$residual, "proportional")
})
test_that("pre-fit structure lists block_omega etas as the engine does (#358)", {
  ex <- ferx_example("warfarin_block_omega")

  pre <- ferx_model_inspect(ex$model)
  expect_equal(pre$iiv, c("ETA_CL", "ETA_V", "ETA_KA"))
  expect_output(print(ferx_model(ex$data, ex$model)),
                "IIV:\\s+ETA_CL, ETA_V, ETA_KA")

  fit <- ferx_fit(ex$model, ex$data, method = "focei", verbose = FALSE,
                  covariance = FALSE, settings = list(maxiter = 0L))
  expect_equal(pre$iiv, fit$model_structure$iiv)
})
test_that("pre-fit eta order matches the engine with a diagonal between two blocks (#358)", {
  # warfarin_block_omega is block-then-diagonal, so it pins only that shape.
  # The engine walks [parameters] line by line, which this interleaving would
  # expose if it ever grouped the block forms instead.
  ex <- ferx_example("warfarin")
  path <- tempfile(fileext = ".ferx")
  on.exit(unlink(path))
  writeLines(c(
    "[parameters]",
    "  theta TVCL(0.2, 0.001, 10.0)",
    "  theta TVV1(10.0, 0.1, 500.0)",
    "  theta TVQ(0.5, 0.001, 50.0)",
    "  theta TVV2(20.0, 0.1, 500.0)",
    "  theta TVKA(1.5, 0.01, 50.0)",
    "  block_omega (ETA_CL, ETA_V1) = [0.09, 0.01, 0.09]",
    "  omega ETA_Q ~ 0.04",
    "  block_omega (ETA_V2, ETA_KA) = [0.04, 0.01, 0.09]",
    "  sigma PROP_ERR ~ 0.02",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V1 = TVV1 * exp(ETA_V1)",
    "  Q  = TVQ  * exp(ETA_Q)",
    "  V2 = TVV2 * exp(ETA_V2)",
    "  KA = TVKA * exp(ETA_KA)",
    "[structural_model]",
    "  pk two_cpt_oral(cl=CL, v1=V1, q=Q, v2=V2, ka=KA)",
    "[error_model]",
    "  DV ~ proportional(PROP_ERR)"
  ), path)

  pre <- ferx_model_inspect(path)
  expect_equal(pre$iiv, c("ETA_CL", "ETA_V1", "ETA_Q", "ETA_V2", "ETA_KA"))

  fit <- ferx_fit(path, ex$data, method = "focei", verbose = FALSE,
                  covariance = FALSE, settings = list(maxiter = 0L))
  expect_equal(pre$iiv, fit$model_structure$iiv)
})
test_that("pre-fit structure matches a maxiter = 0 fit for every bundled model (#363)", {
  # Generalises the warfarin_block_omega comparison above to every model
  # ferx_example() ships, so the next divergence between the pre-fit reader
  # and the engine is a failing test rather than a bug report. theta_names is
  # left out: a fit expands data-dependent thetas (mbma_placebo's per-level
  # contrasts) that no reading of the file alone can know.
  skip_on_cran()
  for (nm in ferx_example()) {
    ex <- ferx_example(nm)
    capture.output(pre <- ferx_model_inspect(ex$model))
    fit <- suppressWarnings(suppressMessages(
      ferx_fit(ex$model, ex$data, verbose = FALSE, covariance = FALSE,
               settings = list(maxiter = 0L))
    ))
    for (f in c("model_type", "iiv", "iov", "iov_weights", "residual")) {
      expect_identical(pre[[f]], fit$model_structure[[f]],
                       label = sprintf("pre-fit %s of '%s'", f, nm))
    }
  }
})
test_that("the regex fallback reads IIV/IOV names as the engine does for every bundled model (#363)", {
  # .ferx_parse_structure() only takes the regex path for a file the engine
  # refuses, so no bundled model exercises it any more - which is how the
  # mirror drifted unnoticed before (#358). Pin the fields it was written to
  # match. theta_names, model_type and residual are independent
  # implementations whose labels are known to differ (e.g. "1-cpt IG" vs
  # "1-cpt ig", SDE diffusion thetas), so they are not compared.
  # The fallback takes the engine's zero-FIX drop (ferx-core #3150, #3201,
  # #3381), so a model whose every omega is `~ 0 FIX` compares as empty IIV on
  # both sides under a foce / focei / laplace chain with no kappa and no
  # [mixture] (ferx-core zero_fix_drops, #3583).
  declares_omega <- function(path) {
    any(grepl("^\\s*(omega|block_omega)\\b", readLines(path, warn = FALSE)))
  }
  all_dropped <- character()
  for (nm in ferx_example()) {
    path <- ferx_example(nm)$model
    eng <- ferx:::ferx_rust_model_structure(normalizePath(path))
    rx  <- suppressWarnings(ferx:::.ferx_parse_structure_regex(path))
    if (!length(eng$iiv) && declares_omega(path)) all_dropped <- c(all_dropped, nm)
    for (f in c("iiv", "iov", "iov_weights")) {
      expect_identical(rx[[f]], as.character(eng[[f]]),
                       label = sprintf("regex %s of '%s'", f, nm))
    }
  }
  # The all-eta drop is exercised by bundled models, not only by the
  # synthetic cases below.
  expect_true(all(c("ss_absorption", "infusion_absorption",
                    "adaptive_vanco_loading") %in% all_dropped))
})
test_that("the regex fallback drops the ~ 0 FIX placeholders the engine drops (ferx-core #3150, #3201, #3381)", {
  # The engine takes a zero FIX omega or kappa out of the model; it takes out
  # every eta only under a FOCE / FOCEI / Laplace method chain with no kappa
  # and no [mixture], and never the last kappa. One case per rule: each is
  # checked against the engine and against the names expected, so a rule
  # both sides lost still fails (#860 review r1, row 1).
  model <- function(params, error = NULL, extra = NULL,
                    indiv = c("  CL = TVCL * exp(ETA_CL)", "  V = TVV * exp(ETA_V)")) {
    path <- tempfile(fileext = ".ferx")
    writeLines(c(
      "[parameters]",
      "  theta TVCL(1, 0.01, 10)",
      "  theta TVV(10, 1, 100)",
      params,
      "  sigma PROP_ERR ~ 0.1",
      "[individual_parameters]",
      indiv,
      "[structural_model]",
      "  pk one_cpt_iv(cl=CL, v=V)",
      "[error_model]",
      "  DV ~ proportional(PROP_ERR)",
      error,
      extra
    ), path)
    path
  }
  zero_both <- c("  omega ETA_CL ~ 0 FIX", "  omega ETA_V ~ 0.0 FIX")
  both <- c("ETA_CL", "ETA_V")
  method <- function(m) c("[fit_options]", paste("  method =", m))
  # name = list(path, expected iiv, expected iov, expected iov_weights)
  cases <- list(
    default_method = list(model(zero_both), character(0)),
    foce_laplace   = list(model(zero_both, extra = method("[foce, laplace]")), character(0)),
    # One unbracketed token, which the engine reads as FOCEI.
    unbracketed    = list(model(zero_both, extra = method("saem, foce_interaction")),
                          character(0)),
    gn_hybrid      = list(model(zero_both, extra = method("gn_hybrid")), both),
    saem_chain     = list(model(zero_both, extra = method("[saem, focei]")), both),
    mixture        = list(model(zero_both, extra = c("[mixture]", "  nsub = 2",
                                                     "  logit(1) = 0")), both),
    empty_mixture  = list(model(zero_both, extra = "[mixture]"), character(0)),
    one_of_two     = list(model(c("  omega ETA_CL ~ 0 FIX", "  omega ETA_V ~ 0.1")), "ETA_V"),
    zero_not_fixed = list(model(c("  omega ETA_CL ~ 0", "  omega ETA_V ~ 0.0 FIX")), "ETA_CL"),
    zero_block     = list(model(c("  block_omega (ETA_CL, ETA_V) = [0,", "    0, 0] FIX")),
                          character(0)),
    bare_fix_line  = list(model(c("  block_omega (ETA_CL, ETA_V) = [0, 0, 0]", "  FIX")),
                          character(0)),
    nonzero_block  = list(model(c("  block_omega (ETA_CL, ETA_V) = [0.1, 0, 0.1] FIX")), both),
    prior          = list(model(c("  omega ETA_CL ~ 0 FIX prior(0.1, rse = 30%)",
                                  "  omega ETA_V ~ 0 FIX")), "ETA_CL"),
    error_mention  = list(model(zero_both, error = "  iiv_on_ruv = ETA_CL"), "ETA_CL"),
    # A mention in another case keeps the placeholder too, as in the engine.
    any_case       = list(model(zero_both, extra = c("[output]", "  eta_cl")), "ETA_CL"),
    initial_values = list(model(c("  omega ETA_CL ~ 0 FIX", "  omega ETA_V ~ 0.1"),
                                extra = c("[initial_values]", "  ETA_CL = 0")), "ETA_V"),
    # ETA_CL is also a kappa's name, so its declaration is not its one mention.
    named_twice    = list(model(c(zero_both, "  kappa ETA_CL ~ 0.1")), "ETA_CL", "ETA_CL"),
    with_kappa     = list(model(c(zero_both, "  kappa KAPPA_CL ~ 0 FIX", "  kappa KAPPA_V ~ 0.1")),
                          both, "KAPPA_V"),
    last_kappa     = list(model(c(zero_both, "  kappa KAPPA_CL ~ 0 FIX")), both, "KAPPA_CL"),
    weighted_kappa = list(model(c(zero_both, "  kappa KAPPA_CL ~ 0 FIX weight = NARM",
                                  "  kappa KAPPA_V ~ 0.1 weight = NARM"),
                                indiv = c("  CL = TVCL * exp(ETA_CL + KAPPA_CL)",
                                          "  V = TVV * exp(ETA_V + KAPPA_V)")),
                          both, "KAPPA_V", "NARM")
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    expected <- list(iiv = cs[[2L]],
                     iov = if (length(cs) > 2L) cs[[3L]] else character(0),
                     iov_weights = if (length(cs) > 3L) cs[[4L]] else character(0))
    eng <- suppressWarnings(ferx:::ferx_rust_model_structure(normalizePath(cs[[1L]])))
    rx  <- suppressWarnings(ferx:::.ferx_parse_structure_regex(cs[[1L]]))
    for (f in names(expected)) {
      expect_identical(as.character(eng[[f]]), expected[[f]],
                       label = sprintf("engine %s, %s", f, nm))
      expect_identical(rx[[f]], as.character(eng[[f]]),
                       label = sprintf("regex %s, %s", f, nm))
    }
  }
  # A [fit_options] block the engine refuses keeps the placeholders, as the
  # engine's own pass does before it reports the error.
  refused <- model(zero_both, extra = c("[fit_options]", "  bogus_key = 1"))
  expect_error(ferx:::ferx_rust_model_structure(normalizePath(refused)))
  expect_identical(suppressWarnings(ferx:::.ferx_parse_structure_regex(refused))$iiv, both)
  # A file the engine refuses after reading its blocks still has its
  # placeholders dropped: ferx-core's zero_fix_drops answers for it (#3583),
  # and these are the files the fallback reads (#871 review r1, row 3).
  one_zero <- c("  omega ETA_CL ~ 0 FIX", "  omega ETA_V ~ 0.1")
  bad_pk <- model(one_zero)
  writeLines(sub("one_cpt_iv", "no_such_pk", readLines(bad_pk), fixed = TRUE), bad_pk)
  late_refusals <- list(
    bogus_key = model(one_zero, extra = c("[fit_options]", "  bogus_key = 1")),
    bad_pk    = bad_pk
  )
  for (nm in names(late_refusals)) {
    path <- late_refusals[[nm]]
    expect_error(ferx:::ferx_rust_model_structure(normalizePath(path)), label = nm)
    expect_identical(suppressWarnings(ferx:::.ferx_parse_structure_regex(path))$iiv,
                     "ETA_V", label = nm)
  }
})
test_that("ferx_model_inspect(fit) reads from the Rust-supplied structure post-fit", {
  fit <- warfarin_fit()
  out <- capture.output(s <- ferx_model_inspect(fit))
  # Returned invisibly — must equal the attached structure.
  expect_identical(s, fit$model_structure)
  expect_true(any(grepl("1-cpt oral", out)))
  expect_true(any(grepl("proportional", out)))
})

# ---- header from test-multi-endpoint.R ----
# Multi-endpoint (per-CMT) residual error models - ferx-core #14.
#
# The emax_pkpd example declares a per-CMT [error_model] (proportional on the
# plasma endpoint CMT=2, additive on the PD endpoint CMT=3). These tests pin
# the pre-fit model-structure surface; they do not run the (heavy ODE) fit.



test_that("emax_pkpd example ships with model and data files", {
  ex <- ferx_example("emax_pkpd")
  expect_true(file.exists(ex$model))
  expect_true(file.exists(ex$data))
})
test_that("ferx_model_inspect reports the per-CMT residual structure", {
  ex <- ferx_example("emax_pkpd")
  out <- capture.output(s <- ferx_model_inspect(ex$model))

  # Residual label enumerates each endpoint's error model, ordered by CMT.
  expect_equal(s$residual, "per-CMT (CMT2=proportional, CMT3=additive)")
  expect_true(any(grepl("per-CMT", out)))
})
test_that("single-endpoint models still report a bare residual type", {
  ex <- ferx_example("warfarin")
  s <- ferx_model_inspect(ex$model)
  expect_equal(s$residual, "proportional")
})
test_that("unrecognised per-CMT error type warns and reports 'unknown' (no NA label)", {
  # Pre-fit reparser path: an unknown error type on a CMT= line must warn and
  # fall back to "unknown" rather than emitting a label like "CMT2=NA".
  f <- tempfile(fileext = ".ferx")
  writeLines(c(
    "[parameters]",
    "  theta TVCL(1.0)",
    "  omega ETA_CL ~ 0.1",
    "  sigma S1 ~ 0.1",
    "  sigma S2 ~ 0.1",
    "[individual_parameters]",
    "  CL = TVCL",
    "[structural_model]",
    "  ode(states=[central, effect])",
    "[error_model]",
    "  CMT=2: DV ~ bogus(S1)",
    "  CMT=3: DV ~ additive(S2)"
  ), f)
  on.exit(unlink(f), add = TRUE)

  expect_warning(
    s <- suppressMessages(ferx_model_inspect(f)),
    "Unrecognised per-CMT"
  )
  expect_equal(s$residual, "unknown")
  expect_false(grepl("NA", s$residual, fixed = TRUE))
})

# Sample-size-weighted IOV (ferx-core #1031) --------------------------------

test_that("ferx_model_inspect() reports a kappa's weight = expression", {
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_CL ~ 2.0 (sd) weight = NARM",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$iov, "KAPPA_CL")
  expect_equal(result$iov_weights, "NARM")
})
test_that("ferx_model_inspect() annotates the IOV line with the weight", {
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_CL ~ 2.0 (sd) weight = NARM",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  out <- capture.output(ferx_model_inspect(path))
  expect_true(any(grepl("IOV:\\s+KAPPA_CL \\(weight = NARM\\)", out)))
})
test_that("ferx_model_inspect() leaves iov_weights empty for an unweighted kappa", {
  # The `weight =` modifier must not leak onto models that do not declare it -
  # an all-NA vector here would add a column of noise to every IOV model.
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_CL ~ 0.01",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$iov, "KAPPA_CL")
  expect_equal(result$iov_weights, character(0))
  expect_true(any(grepl("IOV:\\s+KAPPA_CL$",
                        capture.output(ferx_model_inspect(path)))))
})
test_that("ferx_model_inspect() keeps per-kappa weights aligned when only one is weighted", {
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_CL ~ 0.01",
                      "  kappa KAPPA_V ~ 2.0 (sd) weight = NARM",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$iov, c("KAPPA_CL", "KAPPA_V"))
  expect_equal(result$iov_weights, c(NA_character_, "NARM"))
})

# Pre-fit weight detection must match the engine's `split_weight_modifier()`
# (ferx-core parser/model_parser.rs). Any divergence makes ferx_model_inspect()
# call a weighted model unweighted, on exactly the models whose point is the
# weight.
test_that(".ferx_split_weight_modifier() matches the engine's rules", {
  f <- ferx:::.ferx_split_weight_modifier

  # Plain modifier, and the engine's case-insensitive keyword match.
  expect_equal(f("kappa K ~ 2.0 (sd) weight = NARM"), "NARM")
  expect_equal(f("kappa K ~ 2.0 (sd) WEIGHT = NARM"), "NARM")
  expect_equal(f("kappa K ~ 2.0 (sd) Weight=NARM"), "NARM")

  # Whole-word only: `WEIGHTED` / `X_weight` are not the modifier.
  expect_true(is.na(f("kappa K ~ 2.0 (sd) WEIGHTED = NARM")))
  expect_true(is.na(f("kappa K ~ 2.0 (sd) X_weight = NARM")))

  # Depth 0 only: a covariate named `weight` inside a magnitude expression
  # (ferx-core #484) is not the modifier.
  expect_true(is.na(f("kappa K ~ f(weight = 3)")))
  expect_equal(f("kappa K ~ f(weight = 3) weight = NARM"), "NARM")

  # A single `=`: `==` is a comparison, and the expression keeps its own.
  expect_true(is.na(f("kappa K ~ 2.0 (sd) weight == NARM")))
  expect_equal(f("kappa K ~ 2.0 (sd) weight = NARM * (FLAG == 1)"),
               "NARM * (FLAG == 1)")

  # First match wins, and the whole remainder is the expression.
  expect_equal(f("kappa K ~ 2.0 weight = A weight = B"), "A weight = B")

  # No modifier, an empty right-hand side, and a bare modifier with no
  # statement in front of it all report "no weight".
  expect_true(is.na(f("kappa K ~ 0.01")))
  expect_true(is.na(f("kappa K ~ 2.0 (sd) weight =   ")))
  expect_true(is.na(f("weight = NARM")))
})

test_that("ferx_model_inspect() detects an uppercase WEIGHT modifier", {
  # The engine matches the keyword case-insensitively, so a model written with
  # `WEIGHT =` fits with the weight applied. Reporting it as unweighted here
  # would tell the user the opposite of what the engine does.
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_EMAX ~ 2.0 (sd) WEIGHT = NARM",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$iov, "KAPPA_EMAX")
  expect_equal(result$iov_weights, "NARM")
  expect_true(any(grepl("IOV:\\s+KAPPA_EMAX \\(weight = NARM\\)",
                        capture.output(ferx_model_inspect(path)))))
})

test_that("ferx_model_inspect() keeps a weight expression containing == intact", {
  # A greedy `.*weight\\s*=\\s*` strip would capture `1)` from the trailing
  # comparison instead of the whole expression.
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  kappa KAPPA_CL ~ 2.0 (sd) weight = NARM * (FLAG == 1)",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  expect_equal(ferx_model_inspect(path)$iov_weights, "NARM * (FLAG == 1)")
})

# Declaration keyword case -------------------------------------------------
# The engine's theta_re / omega_re / sigma_re / kappa_re all carry `(?i)`, so
# an uppercase-keyword model fits exactly like the lowercase spelling. Matching
# case-sensitively here reported an entirely blank structure for it.

test_that("ferx_model_inspect() reads declarations whatever the keyword case", {
  decls <- list(
    lower = c("  theta TVCL(1.0, 0.001, 100.0)", "  omega ETA_CL ~ 0.09",
              "  kappa KAPPA_CL ~ 0.01", "  sigma PROP_ERR ~ 0.01"),
    upper = c("  THETA TVCL(1.0, 0.001, 100.0)", "  OMEGA ETA_CL ~ 0.09",
              "  KAPPA KAPPA_CL ~ 0.01", "  SIGMA PROP_ERR ~ 0.01"),
    mixed = c("  Theta TVCL(1.0, 0.001, 100.0)", "  Omega ETA_CL ~ 0.09",
              "  Kappa KAPPA_CL ~ 0.01", "  Sigma PROP_ERR ~ 0.01")
  )
  for (nm in names(decls)) {
    path <- write_test_model(list(
      parameters       = decls[[nm]],
      structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
      error_model      = "  DV ~ proportional(PROP_ERR)"
    ))
    result <- ferx_model_inspect(path)
    expect_equal(result$theta_names, "TVCL", info = nm)
    expect_equal(result$iiv, "ETA_CL", info = nm)
    expect_equal(result$iov, "KAPPA_CL", info = nm)
    unlink(path)
  }
})

test_that("ferx_model_inspect() reads an uppercase kappa's uppercase WEIGHT", {
  path <- write_test_model(list(
    parameters    = c("  THETA TVCL(1.0, 0.001, 100.0)",
                      "  KAPPA KAPPA_EMAX ~ 2.0 (sd) WEIGHT = NARM",
                      "  SIGMA PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  result <- ferx_model_inspect(path)
  expect_equal(result$iov, "KAPPA_EMAX")
  expect_equal(result$iov_weights, "NARM")
})

test_that("ferx_model_inspect() warns when it recognises no declaration at all", {
  # The safety net for the next time this parser drifts from the engine's: a
  # [parameters] block with content but nothing recognisable in it is not a
  # plausible model, and an empty structure is the wrong thing to report
  # silently.
  path <- write_test_model(list(
    parameters    = c("  thetta TVCL(1.0, 0.001, 100.0)",
                      "  omgea ETA_CL ~ 0.09"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))

  expect_warning(result <- ferx:::.ferx_parse_structure(path),
                 "No parameter declarations recognised")
  expect_equal(result$theta_names, character(0))
  expect_equal(result$iiv, character(0))
})

test_that("ferx_model_inspect() does not warn on models it does parse", {
  # block_* forms have never been read into $iiv / $iov, so they must still
  # count as recognised or the net fires on a perfectly ordinary model.
  path <- write_test_model(list(
    parameters    = c("  theta TVCL(1.0, 0.001, 100.0)",
                      "  block_omega(ETA_CL, ETA_V) = [0.09, 0.01, 0.04]",
                      "  sigma PROP_ERR ~ 0.01"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path))
  expect_silent(ferx:::.ferx_parse_structure(path))

  # A block of nothing but comments is stripped to zero lines - nothing to
  # complain about.
  path2 <- write_test_model(list(
    parameters    = c("  # nothing here yet", "  # TODO"),
    structural_model = "  pk one_cpt_oral(cl=1, v=10, ka=1)",
    error_model   = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(path2), add = TRUE)
  expect_silent(ferx:::.ferx_parse_structure(path2))
})

test_that("an endpoint-only model is labelled by its endpoints, with no residual (#790)", {
  # These models have no [structural_model]; the engine stores a placeholder
  # `one_cpt_iv` there, which used to print as "1-cpt IV" with a residual of
  # "per-CMT ()". ferx-core's has_structural_model() (#3342) tells them apart.
  structure_of <- function(path) ferx:::ferx_rust_model_structure(normalizePath(path))
  cases <- c(
    binary_logistic = "none (binary_model)",
    count_poisson = "none (count_model poisson)",
    count_negbin = "none (count_model negbin)",
    tte_weibull = "none (event_model tte)",
    rtte_exponential = "none (event_model rtte)"
  )
  for (nm in names(cases)) {
    s <- structure_of(ferx_example(nm)$model)
    expect_identical(s$model_type, cases[[nm]], label = nm)
    expect_false("residual" %in% names(s), label = nm)
  }
  markov <- function(f) test_path("fixtures", "markov", f)
  expect_identical(structure_of(markov("ctmm_2state.ferx"))$model_type,
                   "none (markov_model ctmm)")
  expect_identical(structure_of(markov("dtmm_2state_at_nonmem.ferx"))$model_type,
                   "none (markov_model dtmm)")

  # A TTE whose hazard reads a declared PK model keeps its structural label.
  s <- structure_of(ferx_example("pktte_joint")$model)
  expect_identical(s$model_type, "ODE")
  expect_false(is.null(s$residual))

  out <- capture.output(res <- ferx_model_inspect(ferx_example("binary_logistic")$model))
  expect_false("residual" %in% names(res))
  expect_true(any(grepl("Structural:  none (binary_model)", out, fixed = TRUE)))
  expect_false(any(grepl("Residual:", out, fixed = TRUE)))
})
