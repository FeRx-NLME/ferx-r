# An estimating IMP/IMPMAP fit's `ofv` is a final Laplace pass, not the
# importance-sampling marginal (ferx-core #2654): print() and summary() say so,
# as the engine's own report does (#714).

ofv_is_imp_laplace <- getFromNamespace(".ferx_ofv_is_imp_laplace", "ferx")

test_that("the label follows the engine's rule on the stage labels", {
  rule <- function(method, chain, ...) {
    ofv_is_imp_laplace(list(method = method, method_chain = chain, ...))
  }
  # Estimating IMP / IMPMAP, alone or after another estimator.
  expect_true(rule("IMP", c("FOCEI", "IMP")))
  expect_true(rule("IMPMAP", "IMPMAP"))
  expect_true(rule("IMPMAP", c("FOCEI", "IMPMAP")))
  # A trailing imp_eval_only leaves the IMPMAP objective in `ofv`.
  expect_true(rule("IMPMAP", c("IMPMAP", "IMP")))
  # A standalone imp_eval_only run counts too (engine rule), as does a fit
  # with no chain on record.
  expect_true(rule("IMP", "IMP"))
  expect_true(rule("IMP", character()))
  # A trailing imp_eval_only after a non-IMP estimator: the method stays the
  # estimator's, and so does the plain label.
  expect_false(rule("FOCEI", c("FOCEI", "IMP")))
  # A trailing AGQ evaluation replaces the objective.
  expect_false(rule("LAPLACE", c("IMP", "LAPLACE")))
  expect_false(rule("FOCEI", "FOCEI"))
  # A SAEM fit's objective is named by saem_objective instead.
  expect_false(rule("IMP", c("SAEM", "IMP"), saem_objective = list(kind = "imp")))
})

test_that("the explanatory line withholds the NONMEM advice for a partial marginal", {
  imp_laplace_line <- getFromNamespace(".ferx_imp_laplace_line", "ferx")
  fit <- function(is) list(method = "IMP", method_chain = c("FOCEI", "IMP"),
                           importance_sampling = is)
  full <- imp_laplace_line(fit(list(kappa_treatment = "not_applicable")))
  expect_match(full, "compare NONMEM METHOD=IMP objectives with the IS marginal",
               fixed = TRUE)
  # IOV with kappa fixed at its EBE: the IS value is a partial marginal.
  partial <- imp_laplace_line(fit(list(kappa_treatment = "fixed_at_mode")))
  expect_match(partial, "final Laplace pass", fixed = TRUE)
  expect_match(partial, "partial", fixed = TRUE)
  expect_false(grepl("compare NONMEM", partial, fixed = TRUE))
  expect_match(imp_laplace_line(fit(NULL)), "carries no IS marginal", fixed = TRUE)
  expect_null(imp_laplace_line(list(method = "FOCEI", method_chain = "FOCEI")))
})

imp_label_fit <- function(...) {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  suppressWarnings(ferx_fit(ex$model, ex$data, method = c("focei", "imp"),
    settings = c(list(imp_samples = 200L, imp_auto = FALSE, imp_seed = 1L),
                 list(...)),
    covariance = FALSE, verbose = FALSE))
}

test_that("an estimating IMP fit labels its OFV as Laplace in print() and summary()", {
  fit <- imp_label_fit()
  expect_identical(fit$method, "IMP")
  expect_type(fit$importance_sampling, "list")

  out <- paste(capture.output(print(fit)), collapse = "\n")
  expect_match(out, sprintf(" OFV (Laplace): %.4f    AIC:", fit$ofv), fixed = TRUE)
  expect_match(out, "OFV, AIC and BIC come from a final Laplace pass", fixed = TRUE)
  expect_match(out, "compare NONMEM METHOD=IMP objectives with the IS marginal",
               fixed = TRUE)

  sout <- paste(capture.output(print(summary(fit))), collapse = "\n")
  expect_match(sout, sprintf("OFV (Laplace): %.4f  AIC:", fit$ofv), fixed = TRUE)
  expect_match(sout, "OFV, AIC and BIC come from a final Laplace pass", fixed = TRUE)
})

test_that("an imp_eval_only fit and a non-IMP fit keep the plain OFV label", {
  fits <- list(imp_label_fit(imp_eval_only = TRUE), warfarin_fit())
  for (fit in fits) {
    expect_false(fit$method %in% c("IMP", "IMPMAP"))
    out <- paste(capture.output(print(fit)), collapse = "\n")
    expect_match(out, sprintf(" OFV: %.4f    AIC:", fit$ofv), fixed = TRUE)
    expect_false(grepl("Laplace", out, fixed = TRUE))
    sout <- paste(capture.output(print(summary(fit))), collapse = "\n")
    expect_match(sout, sprintf("\nOFV: %.4f  AIC:", fit$ofv), fixed = TRUE)
    expect_false(grepl("Laplace", sout, fixed = TRUE))
  }
})
