# Simulating a fit's subjects at their EBEs (ferx-r #836, ferx-core #3424), and
# the occasion labels of `fit$ebe_kappas` that make it possible. The oracle is
# the fit's own sdtab IPRED, bit for bit: a subject simulated at its eta-hat and
# kappa-hat on its fitted records has the individual prediction the fit scored.
#
# Fixtures: warfarin_iov (one-cpt oral, analytic), and iov_dose_only, the same
# data where subject 1 has a dose-only occasion 7 at t = 60 inside occasion 1
# and subject 2's first dose is a dose-only occasion 1 before its observation
# occasions 2 and 3. Core orders a subject's kappa-hat groups observation
# occasions first, then dose-only ones, so the labels are 1 2 7 and 2 3 1.

etas_fixture <- local({
  cache <- list()
  function(name, settings = list(), method = "foce") {
    key <- paste(name, method, deparse(settings), collapse = "")
    if (is.null(cache[[key]])) {
      model <- ferx_example("warfarin_iov")$model
      data <- switch(name,
        warfarin_iov = ferx_example("warfarin_iov")$data,
        iov_dose_only = test_path("fixtures", "iov_dose_only", "iov_dose_only.csv")
      )
      fit <- suppressWarnings(ferx_fit(model, data, method = method, covariance = FALSE,
                                       verbose = FALSE, settings = settings))
      cache[[key]] <<- list(model = model, data = data, fit = fit)
    }
    cache[[key]]
  }
})

occ_by_id <- function(fit) split(fit$ebe_kappas$OCC, fit$ebe_kappas$ID)[c("1", "2")]

test_that("ebe_kappas$OCC is core's label for each kappa-hat (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  # The rebuild from the observation occasions gave 1 2 3 and 2 3 3 (a
  # duplicated key) here.
  expect_identical(occ_by_id(f), list(`1` = c(1L, 2L, 7L), `2` = c(2L, 3L, 1L)))
  expect_identical(nrow(f$ebe_kappas), 22L)  # 10 subjects x 2, plus 2 dose-only
})

test_that("the labels survive a save / load round trip (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  path <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(f, path))
  loaded <- ferx_load_fit(path)
  expect_identical(loaded$ebe_kappas, f$ebe_kappas)
  expect_identical(occ_by_id(loaded), list(`1` = c(1L, 2L, 7L), `2` = c(2L, 3L, 1L)))
})

test_that("a fit saved before core recorded labels: observation labels, then NA (#836)", {
  skip_on_cran()
  f <- etas_fixture("iov_dose_only")$fit
  old <- fitrx_edit_fit(f, function(w) {
    w$iov$ebe_kappa_occasions <- NULL
    w
  })
  # The observation occasions come first in core's order, so their labels are
  # exact; the dose-only occasion's label is unknown, never invented.
  expect_identical(occ_by_id(old), list(`1` = c(1L, 2L, NA), `2` = c(2L, 3L, NA)))
  # The kappas themselves are untouched.
  expect_identical(old$ebe_kappas$KAPPA_CL, f$ebe_kappas$KAPPA_CL)
})

# Each simulated replicate-1 row is the sdtab row in the same place, and its
# IPRED is the sdtab IPRED bit for bit.
expect_ipred_is_sdtab <- function(sim, fit) {
  s1 <- sim[sim$SIM == 1L, ]
  expect_identical(as.character(s1$ID), as.character(fit$sdtab$ID))
  expect_identical(s1$TIME, fit$sdtab$TIME)
  expect_identical(s1$IPRED, fit$sdtab$IPRED)
}

# The simulated rows without their attributes, for comparing two runs.
sim_rows <- function(sim) as.data.frame(sim)[c("SIM", "ID", "TIME", "IPRED", "DV_SIM")]

# The condition `expr` raises, for its class, code and message.
refusal_of <- function(expr) tryCatch({ expr; NULL }, error = function(e) e)

test_that("etas = fit reproduces the sdtab IPRED on warfarin_iov (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  sim <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 1L)
  expect_ipred_is_sdtab(sim, x$fit)
  # Control: drawn random effects are another individual's prediction.
  drawn <- ferx_simulate(x$model, x$data, fit = x$fit, seed = 1L)
  expect_gt(max(abs(drawn$IPRED / x$fit$sdtab$IPRED - 1)), 0.1)
})

test_that("etas = fit reproduces the sdtab IPRED with dose-only occasions (#836)", {
  skip_on_cran()
  x <- etas_fixture("iov_dose_only")
  sim <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 1L)
  expect_ipred_is_sdtab(sim, x$fit)
})

test_that("a loaded fit simulates at its EBEs as the live one does (#836)", {
  skip_on_cran()
  x <- etas_fixture("iov_dose_only")
  path <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(x$fit, path))
  loaded <- ferx_load_fit(path)
  live <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 3L)
  again <- ferx_simulate(x$model, x$data, fit = loaded, etas = loaded, seed = 3L)
  expect_identical(sim_rows(again), sim_rows(live))
})

test_that("etas = ebe_etas, kappas = ebe_kappas is etas = fit (#836)", {
  skip_on_cran()
  for (name in c("warfarin_iov", "iov_dose_only")) {
    x <- etas_fixture(name)
    by_fit <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 5L)
    by_table <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit$ebe_etas,
                              kappas = x$fit$ebe_kappas, seed = 5L)
    expect_identical(sim_rows(by_table), sim_rows(by_fit), label = name)
    # Without `kappas` the table's kappas are drawn: another IPRED.
    eta_only <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit$ebe_etas,
                              seed = 5L)
    expect_false(identical(eta_only$IPRED, by_fit$IPRED), label = name)
  }
})

test_that("etas = fit under an iov_occasion rule reproduces the sdtab IPRED (#836)", {
  skip_on_cran()
  # The glue passes the rule the fit derived its occasions under, or core
  # refuses the kappa-hat (they would land on other occasions).
  for (rule in c("dose", "time(60, 120, 180)")) {
    x <- etas_fixture("warfarin_iov", settings = list(iov_occasion = rule))
    expect_identical(x$fit$iov_occasion, rule)
    sim <- suppressWarnings(
      ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 1L)
    )
    expect_ipred_is_sdtab(sim, x$fit)
  }
})

test_that("etas = a fit without kappa labels is refused in R's words (#836)", {
  skip_on_cran()
  x <- etas_fixture("iov_dose_only")
  old <- fitrx_edit_fit(x$fit, function(w) {
    w$iov$ebe_kappa_occasions <- NULL
    w
  })
  e <- refusal_of(ferx_simulate(x$model, x$data, etas = old))
  expect_s3_class(e, "ferx_engine_error")
  expect_identical(e$code, "E_SUPPLIED_ETAS")
  expect_match(conditionMessage(e), "Refit, or supply", fixed = TRUE)
  expect_match(conditionMessage(e), "`kappas =`", fixed = TRUE)
  expect_no_match(conditionMessage(e), "SuppliedEtas", fixed = TRUE)
  # Its kappa table cannot stand in either: its NA labels are refused in R.
  e <- refusal_of(ferx_simulate(x$model, x$data, etas = old, kappas = old$ebe_kappas))
  expect_match(conditionMessage(e), "`kappas$OCC` must be a whole, non-negative", fixed = TRUE)
  expect_match(conditionMessage(e), "2 row(s) are not", fixed = TRUE)
  expect_match(conditionMessage(e), "refit, or drop those rows", fixed = TRUE)
})

test_that("match with etas is refused in R's words (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  e <- refusal_of(ferx_simulate(x$model, x$data, etas = x$fit, match = TRUE))
  expect_identical(e$code, "E_SUPPLIED_ETAS")
  msg <- conditionMessage(e)
  expect_match(msg, "`match` cannot be combined with supplied random effects", fixed = TRUE)
  expect_match(msg, "Leave `match = FALSE`", fixed = TRUE)
  expect_match(msg, "call `ferx_simulate()` without `etas` to match", fixed = TRUE)
  expect_no_match(msg, "match_method", fixed = TRUE)
  expect_no_match(msg, "simulate_with_options_diag", fixed = TRUE)
})

test_that("n_sim replicates share the EBEs and redraw the residual (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  sim <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, n_sim = 3L, seed = 2L)
  expect_identical(sort(unique(sim$SIM)), 1:3)
  by_sim <- split(sim, sim$SIM)
  expect_identical(by_sim[["2"]]$IPRED, by_sim[["1"]]$IPRED)
  expect_identical(by_sim[["3"]]$IPRED, by_sim[["1"]]$IPRED)
  expect_false(identical(by_sim[["2"]]$DV_SIM, by_sim[["1"]]$DV_SIM))
})

test_that("etas = fit with no fit uses it as the fit (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  both <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 4L)
  alone <- ferx_simulate(x$model, x$data, etas = x$fit, seed = 4L)
  expect_identical(sim_rows(alone), sim_rows(both))
})

test_that("a subject without eta or kappa rows is refused, never drawn (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  e <- refusal_of(ferx_simulate(x$model, x$data, fit = x$fit,
                                etas = x$fit$ebe_etas[x$fit$ebe_etas$ID != "1", ]))
  expect_identical(e$code, "E_SUPPLIED_ETAS")
  expect_match(conditionMessage(e), "1 subject(s) in the population have no supplied", fixed = TRUE)
  # `kappas` replaces every kappa-hat `etas = fit` carries: one subject's rows
  # leave the others without.
  e <- refusal_of(ferx_simulate(x$model, x$data, etas = x$fit,
                                kappas = x$fit$ebe_kappas[x$fit$ebe_kappas$ID == "1", ]))
  expect_identical(e$code, "E_SUPPLIED_ETAS")
  expect_match(conditionMessage(e), "9 subject(s) in the population have no supplied", fixed = TRUE)
})

test_that("ferx_simulate refuses malformed etas / kappas in R (#836)", {
  x <- list(model = ferx_example("warfarin_iov")$model, data = ferx_example("warfarin_iov")$data)
  etas <- data.frame(ID = "1", ETA_CL = 0, ETA_V = 0, ETA_KA = 0)
  kap <- data.frame(ID = "1", OCC = 1L, KAPPA_CL = 0)
  expect_error(ferx_simulate(x$model, x$data, kappas = kap),
               "`kappas` needs `etas`", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = list(ID = 1)),
               "`etas` must be a ferx_fit (its subjects at their EBEs) or a data frame", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas, kappas = kap[0, ]),
               "`kappas` has no rows", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas,
                             kappas = transform(kap, OCC = NA_integer_)),
               "`kappas$OCC` must be a whole, non-negative occasion label; 1 row(s)", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas, kappas = transform(kap, OCC = -1L)),
               "`kappas$OCC` must be a whole", fixed = TRUE)
  # Past the integer range a label would become NA in as.integer() and match
  # no occasion (#840 review r1 #3).
  expect_error(ferx_simulate(x$model, x$data, etas = etas, kappas = transform(kap, OCC = 3e9)),
               "`kappas$OCC` must be a whole", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas, kappas = transform(kap, OCC = 1.5)),
               "`kappas$OCC` must be a whole", fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas, kappas = kap[c("ID", "KAPPA_CL")]),
               "`kappas` must be a data frame with ID and OCC columns and one column per kappa",
               fixed = TRUE)
  expect_error(ferx_simulate(x$model, x$data, etas = etas[c("ETA_CL", "ETA_V")]),
               "`etas` must be a data frame with an ID column and one column per eta",
               fixed = TRUE)
  twice <- etas
  names(twice) <- c("ID", "ETA_CL", "ETA_CL", "ETA_KA")
  expect_error(ferx_simulate(x$model, x$data, etas = twice),
               "`etas` has more than one column named `ETA_CL`", fixed = TRUE)
})

test_that("etas without a fit simulates at the model's initial values (#836)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  etas <- x$fit$ebe_etas
  base <- ferx_simulate(x$model, x$data, etas = etas, seed = 6L)
  etas$ETA_CL[etas$ID == "1"] <- etas$ETA_CL[etas$ID == "1"] + 0.5
  moved <- ferx_simulate(x$model, x$data, etas = etas, seed = 6L)
  one <- base$ID == "1"
  expect_true(all(moved$IPRED[one] != base$IPRED[one]))
  expect_identical(moved$IPRED[!one], base$IPRED[!one])
  # The model file's initial theta, not the fit's: another IPRED than at the fit.
  at_fit <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit$ebe_etas, seed = 6L)
  expect_false(identical(base$IPRED, at_fit$IPRED))
})

test_that("etas = another fit than fit is refused in R (#840 review r1 #1)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  # Same rule, other estimates: would mix silently. Other rule: core's rule
  # refusal, spelled in Rust. Both stop in R first.
  other <- etas_fixture("warfarin_iov", settings = list(iov_occasion = "dose"))
  e <- refusal_of(suppressWarnings(
    ferx_simulate(x$model, x$data, fit = x$fit, etas = other$fit)
  ))
  msg <- conditionMessage(e)
  expect_match(msg, "`etas` is another fit than `fit`", fixed = TRUE)
  expect_match(msg, "estimated under its own parameters", fixed = TRUE)
  expect_match(msg, "Pass the same fit (`etas = fit`)", fixed = TRUE)
  expect_match(msg, "`etas = other$ebe_etas, kappas = other$ebe_kappas`", fixed = TRUE)
  expect_no_match(msg, "SimulateOptions", fixed = TRUE)
  # Same rule, other estimates: no core refusal to fall back on (#840 r2 verify).
  focei <- etas_fixture("warfarin_iov", method = "focei")
  expect_identical(focei$fit$iov_occasion, x$fit$iov_occasion)
  e <- refusal_of(suppressWarnings(
    ferx_simulate(x$model, x$data, fit = x$fit, etas = focei$fit)
  ))
  expect_match(conditionMessage(e), "`etas` is another fit than `fit`", fixed = TRUE)
  # The table route is the deliberate one, and runs.
  sim <- ferx_simulate(x$model, x$data, fit = x$fit, etas = other$fit$ebe_etas, seed = 1L)
  expect_identical(nrow(sim), nrow(x$fit$sdtab))
})

test_that("etas = the same fit saved and loaded is not another fit (#840 review r2)", {
  skip_on_cran()
  x <- etas_fixture("warfarin_iov")
  path <- withr::local_tempfile(fileext = ".fitrx")
  suppressWarnings(ferx_save_fit(x$fit, path))
  loaded <- ferx_load_fit(path)
  # New bytes, same estimates and EBEs.
  expect_false(identical(loaded$bundle, x$fit$bundle))
  live <- ferx_simulate(x$model, x$data, fit = x$fit, etas = x$fit, seed = 7L)
  mixed <- ferx_simulate(x$model, x$data, fit = x$fit, etas = loaded, seed = 7L)
  expect_identical(sim_rows(mixed), sim_rows(live))
})

test_that("etas on a [mixture] model is refused in R's words (#836)", {
  skip_on_cran()
  f <- mixture_override_fit()
  e <- refusal_of(muffle_mixl_lint(ferx_simulate(
    test_path("fixtures", "mixture_override.ferx"), test_path("fixtures", "mixture_iv.csv"),
    etas = f
  )))
  expect_identical(e$code, "E_SUPPLIED_ETAS")
  expect_match(conditionMessage(e), "[mixture] model", fixed = TRUE)
  expect_match(conditionMessage(e), "`ferx_simulate(etas = )` draws each", fixed = TRUE)
  expect_no_match(conditionMessage(e), "simulate_at_etas_diag", fixed = TRUE)
})
