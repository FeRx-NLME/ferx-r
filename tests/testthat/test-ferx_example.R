test_that("known name returns list with $model and $data", {
  ex <- ferx_example("warfarin")
  expect_true(is.list(ex))
  expect_true(all(c("model", "data") %in% names(ex)))
})
test_that("$model path exists on disk", {
  ex <- ferx_example("warfarin")
  expect_true(file.exists(ex$model))
})
test_that("$data path exists on disk", {
  ex <- ferx_example("warfarin")
  expect_true(file.exists(ex$data))
})
test_that("$model has .ferx extension", {
  ex <- ferx_example("warfarin")
  expect_true(grepl("\\.ferx$", ex$model))
})
test_that("$data has .csv extension", {
  ex <- ferx_example("warfarin")
  expect_true(grepl("\\.csv$", ex$data))
})
test_that("no-arg call returns character vector of available names", {
  res <- ferx_example()
  expect_type(res, "character")
  expect_true(length(res) > 0L)
  expect_true("warfarin" %in% res)
})
test_that("unknown name errors with available names in message", {
  expect_error(ferx_example("not_a_real_example"), regexp = "warfarin")
})
test_that("$data path exists on disk for every bundled example", {
  # Every example -- whether it ships its own dataset or resolves to one via the
  # .data_aliases map in ferx_example() -- must point at a CSV that exists.
  # Driven off ferx_example() rather than a hand-maintained list so newly added
  # examples and aliases are covered automatically (a previous hardcoded list
  # silently missed every alias added after it was written).
  for (nm in ferx_example()) {
    ex <- ferx_example(nm)
    expect_true(
      is.character(ex$data) && nzchar(ex$data) && file.exists(ex$data),
      label = paste0("$data for '", nm, "' must exist on disk")
    )
  }
})
test_that("every bundled example passes ferx_model_validate() with its data (#410, #306)", {
  # The path checks above never parse a model, so three examples whose omega
  # start the engine refuses (E_OMEGA_INIT_AT_RAIL, ferx-core #1229) shipped
  # reported INVALID by the package's own validator; four binary/TTE examples
  # were reported INVALID by an R-side required-section list (#306).
  for (nm in ferx_example()) {
    ex <- ferx_example(nm)
    out <- capture.output(res <- ferx_model_validate(ex$model, ex$data))
    expect_true(isTRUE(res$ok),
                label = paste0("'", nm, "' validates (", paste(out, collapse = "\n"), ")"))
  }
})
test_that("emax_timecourse bundles a compartment-free model and synthetic data", {
  ex <- ferx_example("emax_timecourse")

  structural <- ferx:::.ferx_extract_blocks(ex$model)$structural_model
  expect_true(any(grepl("^EFF\\s*=", structural)))
  expect_true(any(grepl("^y\\s*=", structural)))
  expect_false(any(grepl("^(pk|ode|ode_template)\\b", structural)))
  capture.output(s <- ferx_model_inspect(ex$model))
  expect_equal(s$model_type, "compartment-free")

  dat <- utils::read.csv(ex$data)
  expect_identical(names(dat), c("ID", "TIME", "DV", "MDV"))
  expect_equal(nrow(dat), 240L)
  expect_equal(length(unique(dat$ID)), 30L)
  expect_false("AMT" %in% names(dat))
})
test_that("emax_pkpd leaves the gradient on the default auto route (ferx-core #1625)", {
  # Its per-CMT y[CMT=N] readouts are analytic (ferx-core #439). A forced
  # `gradient = fd` made optimizer = auto pick BOBYQA, which stopped short in
  # the PD parameters (OFV -34.13 vs -36.94, both "converged"). ferx-core's
  # tests/multi_endpoint.rs pins ferx-core's copy of the file, not this one.
  ex <- ferx_example("emax_pkpd")
  blocks <- ferx:::.ferx_extract_blocks(ex$model)
  expect_true(length(blocks$fit_options) > 0L)
  expect_false(any(grepl("^gradient\\s*=", blocks$fit_options)))
  expect_true(any(grepl("^y\\[CMT=3\\]\\s*=", blocks$scaling)))
})
test_that("warfarin_derived $data points to warfarin.csv (alias check)", {
  ex <- ferx_example("warfarin_derived")
  expect_true(grepl("warfarin\\.csv$", ex$data))
})

# -- mbma_placebo (#370) -------------------------------------------------------
# A model-based meta-analysis of synthetic arm-level data: 6 studies x 4 visits
# = 24 (STUDY, TIME) cells in a PLACEBO[STUDY, TIME] level block, 18 of them
# free under sum_to_zero_within. With TVE0, EMAX, ED50, ET50, omega and gamma^2
# that is 24 estimated parameters, the most the analytic outer gradient takes.

mbma_cols <- c("ID", "STUDY", "OCC", "TIME", "DV", "MDV", "NARM", "SE", "DOSE")

# The generator's truth (T2 ties every value back to it). TVE0 is the realised
# one: under sum_to_zero_within TVE0 + ETA_E0 is a study's mean placebo level
# over its own visits, 50 + eta_s + mean_t P(s, t), so the truth is the mean of
# that over the 6 studies. GAMMA2 is the between-arm variance of a 1-patient
# arm.
mbma_truth <- c(TVE0 = 48.1949, EMAX = 12, ED50 = 40, ET50 = 3, GAMMA2 = 100)

# Fit the example once for T3-T5. Engine warnings land in fit$warnings; R-level
# warnings raised on the way are kept beside the fit.
mbma_fit <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      ex <- ferx_example("mbma_placebo")
      r_warnings <- character(0)
      fit <- withCallingHandlers(
        ferx_fit(ex$model, ex$data, verbose = FALSE),
        warning = function(w) {
          r_warnings <<- c(r_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      cached <<- list(fit = fit, r_warnings = r_warnings)
    }
    cached
  }
})

test_that("T1: mbma_placebo bundles a level-block MBMA model and its arm-level data", {
  ex <- ferx_example("mbma_placebo")
  expect_true(file.exists(system.file("examples", "ex_mbma_placebo.R", package = "ferx")))
  expect_true(file.exists(
    system.file("examples", "mbma_placebo", "simulate_dataset.R", package = "ferx")
  ))

  blocks <- ferx:::.ferx_extract_blocks(ex$model)
  expect_true(any(grepl("^theta PLACEBO\\[STUDY, TIME", blocks$parameters)))
  expect_true(any(grepl("^kappa KAPPA_ARM .*weight = NARM$", blocks$parameters)))
  expect_true(any(grepl("^sigma ADD_ERR .*FIX$", blocks$parameters)))
  expect_true(any(grepl("^DV ~ additive\\(ADD_ERR\\) weight = SE$", blocks$error_model)))
  capture.output(s <- ferx_model_inspect(ex$model))
  expect_equal(s$model_type, "compartment-free")

  d <- utils::read.csv(ex$data)
  expect_identical(names(d), mbma_cols)
  expect_equal(nrow(d), 88L)
  expect_equal(length(unique(d$STUDY)), 6L)
  expect_equal(nrow(unique(d[c("STUDY", "TIME")])), 24L)
  expect_identical(d$ID, d$STUDY)
  expect_true(all(d$NARM > 0))
  expect_true(all(d$SE > 0))
})

test_that("T2: the bundled CSV is what mbma_placebo/simulate_dataset.R writes", {
  skip_on_cran()
  ex <- ferx_example("mbma_placebo")
  gen <- system.file("examples", "mbma_placebo", "simulate_dataset.R", package = "ferx")
  env <- new.env()
  env$mbma_out_csv <- tempfile(fileext = ".csv")
  on.exit(unlink(env$mbma_out_csv), add = TRUE)
  capture.output(suppressMessages(sys.source(gen, envir = env)))

  # The draws were measured bit-identical (17 significant digits) on aarch64
  # macOS (R 4.6.1) and on rocker/r-ver 4.4.2 under linux/amd64 and
  # linux/arm64, so this holds on CI too.
  expect_equal(utils::read.csv(env$mbma_out_csv), utils::read.csv(ex$data),
               tolerance = 1e-12)
  # mbma_truth is what the generator used ...
  expect_equal(env$tve0_realised, mbma_truth[["TVE0"]], tolerance = 1e-5)
  expect_identical(
    c(EMAX = env$EMAX, ED50 = env$ED50, ET50 = env$ET50, GAMMA2 = env$GAMMA2),
    mbma_truth[c("EMAX", "ED50", "ET50", "GAMMA2")]
  )
  # ... and so is the truth table the example script prints.
  script <- readLines(system.file("examples", "ex_mbma_placebo.R", package = "ferx"))
  truth_line <- grep("^truth <- c\\(", script, value = TRUE)
  expect_length(truth_line, 1L)
  expect_identical(eval(parse(text = sub("^truth <- ", "", truth_line))),
                   mbma_truth[c("TVE0", "EMAX", "ED50", "ET50")])
})

test_that("T3: the mbma_placebo fit recovers its simulation truth", {
  skip_on_cran()
  fit <- mbma_fit()$fit

  expect_true(fit$converged)
  expect_identical(fit$covariance_status, "computed")
  expect_false(any(grepl("regulari[sz]", unlist(fit$warnings), ignore.case = TRUE)))

  tl <- fit$theta_levels
  expect_equal(nrow(tl), 24L)
  expect_identical(tl$contrast, rep("sum_to_zero_within", 24L))
  # One derived level per study; every other level is a named fitted theta.
  expect_identical(sort(tl$group[is.na(tl$theta_name)]), 0:5)
  expect_equal(sum(!is.na(tl$theta_name)), 18L)
  expect_true(all(tl$theta_name[!is.na(tl$theta_name)] %in% names(fit$theta)))

  for (p in c("TVE0", "EMAX", "ED50", "ET50")) {
    z <- (fit$theta[[p]] - mbma_truth[[p]]) / fit$se_theta[[p]]
    expect_lt(abs(z), 1.96, label = paste0("|z| for ", p))
  }
  # weight = NARM: the kappa estimate is the unweighted gamma^2.
  z_gamma2 <- (fit$omega_iov[1, 1] - mbma_truth[["GAMMA2"]]) / fit$se_kappa[[1]]
  expect_lt(abs(z_gamma2), 1.96, label = "|z| for gamma^2")
  expect_lt(fit$shrinkage_kappa[[1]], 0.30)
})

test_that("T4: the mbma_placebo fit raises no false 'not referenced' warning", {
  skip_on_cran()
  # Every free PLACEBO level is read through the block, so none is unused.
  # Before ferx-core#1640 (#1628) each of the 18 drew this warning.
  res <- mbma_fit()
  expect_false(any(grepl("not referenced", unlist(res$fit$warnings))))
  expect_false(any(grepl("not referenced", res$r_warnings)))
})

test_that("T5: PLACEBO on its own line fits like the shipped form (to 1e-8)", {
  skip_on_cran()
  ex <- ferx_example("mbma_placebo")
  fit <- mbma_fit()$fit

  txt <- readLines(ex$model)
  shipped <- "  BASE = TVE0 + PLACEBO + ETA_E0 + KAPPA_ARM"
  expect_equal(sum(txt == shipped), 1L)
  txt[txt == shipped] <- "  PL   = PLACEBO\n  BASE = TVE0 + PL + ETA_E0 + KAPPA_ARM"
  split <- tempfile(fileext = ".ferx")
  on.exit(unlink(split), add = TRUE)
  writeLines(txt, split)

  # Before ferx-core#1640 (#1628) the split form left every level at its init:
  # OFV 284.76 against 97.07. The two texts may compile to differently ordered
  # expressions, so they are compared to 1e-8 rather than bit for bit.
  fit_split <- suppressWarnings(ferx_fit(split, ex$data, verbose = FALSE))
  expect_equal(fit_split$ofv, fit$ofv, tolerance = 1e-8)
  expect_equal(fit_split$theta, fit$theta, tolerance = 1e-8)
})

# -- nested_levels (ferx-core #1082) -------------------------------------------
# Sponsor (ID) -> study -> arm on ferx-core's NONMEM anchor nested_levels_3
# (12 sponsors x 2 studies x 2 arms, 5 visits). The model starts from NONMEM's
# initial estimates (nonmem_anchor/nested_levels_3.ctl), not its converged
# ones, so both ends of the NONMEM run are oracles: iteration 0 (OBJ
# 111.94476022 in nonmem_anchor/results/nested_levels_3.ext) and the optimum
# (107.04357106, nonmem_anchor/results/nested_levels_3_eval.ext).

nested_ofv_start <- 111.94476022
nested_ofv_optimum <- 107.04357106
# NONMEM's estimates (final row of nonmem_anchor/results/nested_levels_3.ext,
# 6 significant digits); ADD is the variance.
nested_nonmem <- c(TVE0 = 10.1818, TVEMAX = 22.0140, ED50 = 33.4048,
                   ET50 = 3.20150, ETA_SP = 0.0699388, K_ST = 0.0904362,
                   K_ARM = 3.75478, ADD = 0.255164)

test_that("N1: nested_levels bundles the anchor data under a three-level model", {
  ex <- ferx_example("nested_levels")
  expect_true(file.exists(system.file("examples", "ex_nested_levels.R", package = "ferx")))
  blocks <- ferx:::.ferx_extract_blocks(ex$model)
  expect_true("level STUDY by STUDY in ID" %in% blocks$parameters)
  expect_true("level ARM by ARM in STUDY" %in% blocks$parameters)
  expect_true(any(grepl("^kappa K_ST ~ .* at STUDY", blocks$parameters)))
  expect_true(any(grepl("^kappa K_ARM ~ .* at ARM weight = NARM", blocks$parameters)))

  # The very rows of ferx-core's anchor: fixtures/nested_levels_3.csv is a
  # byte copy of nonmem_anchor/nested_levels_3.csv.
  expect_identical(unname(tools::md5sum(ex$data)),
                   unname(tools::md5sum(test_path("fixtures", "nested_levels_3.csv"))))
})

test_that("N2: nested_levels starts where NONMEM's estimation started", {
  skip_on_cran()
  ex <- ferx_example("nested_levels")
  fit0 <- suppressWarnings(ferx_fit(ex$model, ex$data, covariance = FALSE,
                                    verbose = FALSE, settings = list(maxiter = 0L)))
  # Measured 111.9447600389 (dOFV -1.8e-7): the start is NONMEM's, and well
  # away from the optimum, so the fit in N3 has to travel.
  expect_lt(abs(fit0$ofv - nested_ofv_start), 1e-4)
  expect_gt(fit0$ofv - nested_ofv_optimum, 4)
})

test_that("N3: the nested_levels fit reaches NONMEM's optimum from its own start", {
  skip_on_cran()
  ex <- ferx_example("nested_levels")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE))

  expect_true(fit$converged)
  expect_identical(fit$covariance_status, "computed")
  # Measured 107.0435709 (dOFV -1.4e-7) on aarch64 macOS.
  expect_lt(abs(fit$ofv - nested_ofv_optimum), 1e-4)
  got <- c(fit$theta, ETA_SP = fit$omega[1, 1], diag(fit$omega_iov),
           ADD = fit$sigma[[1]]^2)
  # Each estimate on its own (measured worst 3.3e-6, K_ST). A tolerance on
  # expect_equal() pools the error over the vector, so the large thetas would
  # hide a 10% miss on ETA_SP.
  rel <- abs(got[names(nested_nonmem)] / nested_nonmem - 1)
  expect_lt(max(rel), 1e-4, label = paste0("worst |rel diff| (", names(which.max(rel)), ")"))

  expect_identical(fit$kappa_levels, c(K_ST = "STUDY", K_ARM = "ARM"))
  expect_identical(vapply(fit$ebe_kappas_by_level, nrow, 1L),
                   c(STUDY = 24L, ARM = 48L))
  expect_false(any(grepl("not declared in \\[covariates\\]", unlist(fit$warnings))))
})

test_that("nested_levels with a [covariates] block does not call its level columns undeclared", {
  skip_on_cran()
  # ferx-core #2166 (#2175). With a [covariates] block, `level STUDY by STUDY
  # in ID` and `level ARM by ARM in STUDY` used to add "Covariate(s) used in
  # model expressions but not declared in [covariates]: ARM, STUDY", though no
  # expression reads either column. The fit is unchanged (OFV 107.0435709
  # before and after the fix, aarch64 macOS).
  ex <- ferx_example("nested_levels")
  txt <- readLines(ex$model)
  at <- grep("^\\[individual_parameters\\]", txt)
  expect_length(at, 1L)
  txt <- append(txt, c("[covariates]", "  DOSE continuous", "  NARM continuous", ""),
                after = at - 1L)
  model <- withr::local_tempfile(fileext = ".ferx")
  writeLines(txt, model)
  fit <- suppressWarnings(ferx_fit(model, ex$data, verbose = FALSE))
  expect_true(fit$converged)
  expect_lt(abs(fit$ofv - nested_ofv_optimum), 1e-4)
  expect_false(any(grepl("not declared in [covariates]", fit$warnings, fixed = TRUE)))
})

# -- mbma_naproxen (#831) ------------------------------------------------------
# The published MBMA case study of Boucher & Bennetts, CPT:PSP 2018;7:288-297
# (doi:10.1002/psp4.12299). The CSV is ferx-core's data/mbma_naproxen.csv byte
# for byte (sha256 4370af48...41ab4); the md5 below pins that, since
# tools::md5sum is in every R version and tools::sha256sum only from R 4.5.0.
# The data are CC BY-NC 4.0, shipped by the authors' permission, so
# the licence text and the provenance note must ship beside them.

naproxen_cols <- c("ID", "ARM", "TIME", "DV", "TRT", "FLARE", "WPSE", "NIND", "MDV")

test_that("mbma_naproxen bundles ferx-core's CSV unchanged, with its licence and provenance", {
  ex <- ferx_example("mbma_naproxen")
  expect_true(file.exists(system.file("examples", "ex_mbma_naproxen.R", package = "ferx")))
  readme <- system.file("examples", "mbma_naproxen", "README.md", package = "ferx")
  expect_true(file.exists(readme))
  lic <- system.file("licenses", "CC-BY-NC-4.0.txt", package = "ferx")
  expect_true(file.exists(lic))
  expect_true(any(grepl("Attribution-NonCommercial 4.0 International", readLines(lic),
                        fixed = TRUE)))

  expect_identical(unname(tools::md5sum(ex$data)), "4381c2ce2d54fe5864ea6c0a16713260")
  d <- utils::read.csv(ex$data)
  expect_identical(names(d), naproxen_cols)
  expect_equal(nrow(d), 122L)
  expect_equal(length(unique(d$ID)), 18L)
  expect_equal(nrow(unique(d[c("ID", "ARM")])), 36L)
  expect_true(all(d$WPSE > 0))

  # The licence and the permission are named wherever the file is described.
  for (f in c(readme, system.file("COPYRIGHTS", package = "ferx"))) {
    text <- paste(readLines(f), collapse = "\n")
    for (needle in c("mbma_naproxen.csv", "CC BY-NC 4.0", "doi:10.1002/psp4.12299",
                     "2026-12-04", "PSP4-7-288-s007.csv")) {
      expect_true(grepl(needle, text, fixed = TRUE), label = paste(basename(f), needle))
    }
  }

  # The CSV is a modified copy, so the script and the model header say
  # "derived from" (CC BY-NC 4.0 s3(a)(1)(B) asks for modifications to be
  # indicated), and ?ferx_example links the licence (#835).
  for (f in c(system.file("examples", "ex_mbma_naproxen.R", package = "ferx"), ex$model)) {
    text <- paste(readLines(f), collapse = "\n")
    expect_true(grepl("derived from the article's", text, fixed = TRUE), label = basename(f))
    expect_true(grepl("columns renamed, DV divided by", text, fixed = TRUE), label = basename(f))
    expect_false(grepl("are the article's supplementary file", text, fixed = TRUE),
                 label = basename(f))
  }
  # The source Rd when the tests run from a checkout, else the installed one.
  rd_src <- testthat::test_path("..", "..", "man", "ferx_example.Rd")
  rd <- if (file.exists(rd_src)) {
    paste(readLines(rd_src, warn = FALSE), collapse = "\n")
  } else {
    paste(as.character(tools::Rd_db("ferx")[["ferx_example.Rd"]]), collapse = "")
  }
  expect_true(grepl("https://creativecommons.org/licenses/by-nc/4.0/", rd, fixed = TRUE))
})

test_that("the mbma_naproxen fit reproduces the published naproxen effect on Emax", {
  skip_on_cran()
  ex <- ferx_example("mbma_naproxen")
  fit <- ferx_fit(ex$model, ex$data, verbose = FALSE)
  expect_true(fit$converged)
  expect_identical(fit$covariance_status, "computed")

  # Boucher & Bennetts Table 2 reports -0.79 in BUGS, NONMEM and nlme (the
  # model subtracts a positive EMAX, so the sign flips). Two decimals make
  # +-0.005 the rounding band of the published value; measured 0.79297
  # (aarch64 macOS), 0.0030 from it, as ferx-core's
  # tests/mbma_naproxen_case_study.rs finds (0.7930).
  expect_lt(abs(fit$theta[["B_EMAX_TRT"]] - 0.79), 0.005)
  # The paper's engines give its SE as 0.06 / 0.09 / 0.07; asserted as that
  # spread, widened by the 2-dp rounding. Measured 0.0646.
  se <- fit$se_theta[["B_EMAX_TRT"]]
  expect_gte(se, 0.055)
  expect_lte(se, 0.095)
})

# -- mbma_canakinumab ----------------------------------------------------------
# Case Study 2 of Bracis et al., CPT:PSP 2026;15:e70158 (doi:10.1002/psp4.70158).
# The CSV is ferx-core's tests/data/mbma_canakinumab/mbma_canakinumab.csv byte
# for byte (sha256 ecc4a9fb...f738); the md5 below pins that. The data are
# CC BY-NC-ND 4.0, shipped by the authors' permission, so the provenance note
# must ship beside them.

canakinumab_cols <- c("ID", "ARM", "TIME", "DV", "NARM", "ABATA", "ADALI", "CANAKI", "MDV")

test_that("mbma_canakinumab bundles ferx-core's CSV unchanged, with its licence and provenance", {
  ex <- ferx_example("mbma_canakinumab")
  script <- system.file("examples", "ex_mbma_canakinumab.R", package = "ferx")
  expect_true(file.exists(script))
  readme <- system.file("examples", "mbma_canakinumab", "README.md", package = "ferx")
  expect_true(file.exists(readme))

  expect_identical(unname(tools::md5sum(ex$data)), "0c69247da629fae2d52b500fe94531a7")
  d <- utils::read.csv(ex$data)
  expect_identical(names(d), canakinumab_cols)
  expect_equal(nrow(d), 140L)
  expect_equal(length(unique(d$ID)), 9L)
  expect_equal(nrow(unique(d[c("ID", "ARM")])), 15L)
  expect_true(all(d$NARM > 0))

  # The licence and the permission are named wherever the file is described.
  for (f in c(readme, system.file("COPYRIGHTS", package = "ferx"))) {
    text <- paste(readLines(f, encoding = "UTF-8"), collapse = "\n")
    for (needle in c("mbma_canakinumab.csv", "CC BY-NC-ND 4.0",
                     "https://creativecommons.org/licenses/by-nc-nd/4.0/",
                     "doi:10.1002/psp4.70158", "December 2026", "data_9studies.csv",
                     "PSP4-15-e70158-s002.zip",
                     # The permission's scope (#877 review): nothing beyond the
                     # two places it names.
                     "covers ferx-core and the ferx R package only",
                     "fork or mirror")) {
      expect_true(grepl(needle, text, fixed = TRUE), label = paste(basename(f), needle))
    }
  }

  # The CSV is a modified copy, and the authors' permission asks for the
  # transformations to be documented, so the script and the model header say
  # "derived from" and what was changed.
  for (f in c(script, ex$model)) {
    text <- paste(readLines(f), collapse = "\n")
    expect_true(grepl("derived from the article's", text, fixed = TRUE), label = basename(f))
    expect_true(grepl("DV = transY / sqrt(Narm)", text, fixed = TRUE), label = basename(f))
  }
  # The source Rd when the tests run from a checkout, else the installed one.
  rd_src <- testthat::test_path("..", "..", "man", "ferx_example.Rd")
  rd <- if (file.exists(rd_src)) {
    paste(readLines(rd_src, warn = FALSE), collapse = "\n")
  } else {
    paste(as.character(tools::Rd_db("ferx")[["ferx_example.Rd"]]), collapse = "")
  }
  expect_true(grepl("https://creativecommons.org/licenses/by-nc-nd/4.0/", rd, fixed = TRUE))
})

test_that("the mbma_canakinumab fit reproduces NONMEM's FOCE-I optimum", {
  skip_on_cran()
  ex <- ferx_example("mbma_canakinumab")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE))
  expect_true(fit$converged)
  expect_identical(fit$covariance_status, "computed")

  # NONMEM 7.6.0 FOCE-I on the same model (ferx-core's
  # tests/mbma_canakinumab_case_study.rs: NM_OFV, NM_THETA, NM_SIGMA_SD,
  # NM_OMEGA_VAR, NM_KAPPA_VAR), at that test's tolerances: 1e-5 on the OFV
  # (TOL_NM_OFV) and 1e-4 on the worst relative error over all nine estimates
  # (TOL_NM_REL, whose realised worst in ferx-core is 1.19e-5, on omega^2).
  # Measured on aarch64 macOS: OFV -277.8623542216 (|diff| 3.6e-8); worst
  # relative error 9.6e-6 (omega^2), so the 1e-4 bound has ~10x headroom.
  # Reading sigma as a variance instead of an SD gives 1.46.
  expect_lt(abs(fit$ofv - (-277.86235425800453)), 1e-5)
  nonmem <- c(EMAX_POP = 0.42551719936241678, B_EMAX_ABA = 1.5142037978083973,
              B_EMAX_ADA = 1.3168971074091260, B_EMAX_CAN = 1.1464410527615598,
              T50_POP = 4.1205572542075855, B_T50_ADA = -0.71141436059298790,
              sigma_sd = 2.4603771283118130, omega_var = 0.11769542907483575,
              kappa_var = 1.4048880306803866)
  got <- c(fit$theta[names(nonmem)[1:6]],
           sigma_sd = fit$sigma[[1]],
           omega_var = fit$omega[1, 1],
           kappa_var = fit$omega_iov[1, 1])
  expect_true(all(is.finite(got)))
  rel <- abs(got[names(nonmem)] / nonmem - 1)
  expect_lt(max(rel), 1e-4, label = paste0("worst |rel diff| (", names(which.max(rel)), ")"))
})

test_that("logit_f/simulate_datasets.R writes the bundled logit-F CSVs", {
  skip_on_cran()
  gen <- system.file("examples", "logit_f", "simulate_datasets.R", package = "ferx")
  env <- new.env()
  env$logit_f_out_dir <- tempfile("logit_f")
  dir.create(env$logit_f_out_dir)
  on.exit(unlink(env$logit_f_out_dir, recursive = TRUE), add = TRUE)
  sys.source(gen, envir = env)
  # Byte-identical on aarch64 macOS (R 4.6.1). DV is written to 4 decimals
  # from exp()/plogis(), so another libm could flip a last digit: compare the
  # values, not the text.
  for (nm in c("bioavailability", "bioavailability_ode", "warfarin_logit_f")) {
    expect_equal(
      utils::read.csv(file.path(env$logit_f_out_dir, paste0(nm, ".csv")), na.strings = "."),
      utils::read.csv(ferx_example(nm)$data, na.strings = "."),
      tolerance = 1e-6, label = nm
    )
  }
})
