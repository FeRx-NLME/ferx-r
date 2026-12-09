# ferx_update_model() / ferx_save_fit(write_model = TRUE) (#678): the fitted
# model written back with its final estimates as inits.

# Warfarin with a block omega, a FIX theta, an `(sd)` omega and an `(sd)`
# sigma: every declaration form the round trip has to keep.
update_model_fixture <- function() {
  write_test_model(list(
    parameters = c(
      "  theta TVCL(0.134, 0.001, 10.0)   # L/h",
      "  # volume",
      "  theta TVV(8.1, 0.1, 500.0)",
      "  theta TVKA(1.0, FIX)",
      "",
      "  block_omega (ETA_CL, ETA_V) = [0.07, 0.02, 0.02] # CL-V block",
      "  omega ETA_KA ~ 0.6 (sd)  // absorption",
      "",
      "  sigma PROP_ERR ~ 0.01 (sd)  # proportional"
    ),
    individual_parameters = c(
      "  CL = TVCL * exp(ETA_CL)",
      "  V  = TVV  * exp(ETA_V)",
      "  KA = TVKA * exp(ETA_KA)"
    ),
    structural_model = "  pk one_cpt_oral(cl=CL, v=V, ka=KA)",
    error_model = "  DV ~ proportional(PROP_ERR)"
  ))
}

update_model_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      model <- update_model_fixture()
      fit <<- ferx_fit(model, ferx_example("warfarin")$data, method = "focei",
                       verbose = FALSE, covariance = FALSE,
                       settings = list(maxiter = 30L))
    }
    fit
  }
})

test_that("a refit from the written model starts at the fit's OFV (#678)", {
  fit <- update_model_fit()
  out <- tempfile(fileext = ".ferx")
  on.exit(unlink(out), add = TRUE)
  expect_identical(ferx_update_model(fit, out), out)

  refit <- ferx_fit(out, ferx_example("warfarin")$data, method = "focei",
                    verbose = FALSE, covariance = FALSE,
                    settings = list(maxiter = 0L))
  expect_equal(refit$ofv, fit$ofv, tolerance = 1e-6)
  expect_equal(refit$theta, fit$theta, tolerance = 1e-10)
  expect_equal(refit$omega, fit$omega, tolerance = 1e-10)
  expect_equal(refit$sigma, fit$sigma, tolerance = 1e-10)
})

test_that("the written model keeps bounds, FIX, (sd), blocks and comments (#678)", {
  fit <- update_model_fit()
  text <- ferx_update_model(fit)
  expect_type(text, "character")
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  par <- trimws(lines)

  # Every other block is untouched.
  src <- readLines(fit$model_path)
  expect_identical(lines[seq(which(lines == "[individual_parameters]"), length(lines))],
                   src[seq(which(src == "[individual_parameters]"), length(src))])

  # The FIX theta is left as declared; the estimated ones keep their bounds,
  # and a whole-line comment stays where it was.
  expect_true("theta TVKA(1.0, FIX)" %in% par)
  expect_true(any(grepl("^theta TVCL\\([^,]+, 0\\.001, 10\\.0\\)   # L/h$", par)))
  expect_true(any(grepl("^theta TVV\\([^,]+, 0\\.1, 500\\.0\\)$", par)))
  expect_identical(par[which(par == "# volume") + 1L],
                   grep("^theta TVV", par, value = TRUE))
  tvcl <- as.numeric(sub("^theta TVCL\\(([^,]+),.*$", "\\1",
                         grep("^theta TVCL", par, value = TRUE)))
  expect_equal(tvcl, fit$theta[["TVCL"]], tolerance = 1e-12)

  # The block keeps its structure and takes the fitted lower triangle.
  blk <- grep("^block_omega \\(ETA_CL, ETA_V\\) = \\[", par, value = TRUE)
  expect_length(blk, 1L)
  expect_match(blk, "\\] # CL-V block$")
  tri <- as.numeric(strsplit(sub("^.*\\[(.*)\\].*$", "\\1", blk), ",")[[1]])
  om <- fit$omega
  expect_equal(tri, c(om[1, 1], om[2, 1], om[2, 2]), tolerance = 1e-12)

  # `(sd)` declarations take the SD.
  ka <- grep("^omega ETA_KA ~ ", par, value = TRUE)
  expect_match(ka, "\\(sd\\)  // absorption$")
  expect_equal(as.numeric(sub("^omega ETA_KA ~ (\\S+) \\(sd\\).*$", "\\1", ka)),
               sqrt(om[3, 3]), tolerance = 1e-12)
  sg <- grep("^sigma PROP_ERR ~ ", par, value = TRUE)
  expect_match(sg, "\\(sd\\)  # proportional$")
  expect_equal(as.numeric(sub("^sigma PROP_ERR ~ (\\S+) \\(sd\\).*$", "\\1", sg)),
               unname(fit$sigma[[1]]), tolerance = 1e-12)
})

test_that("ferx_update_model() takes the fitted text, not the edited file (#678)", {
  fit <- update_model_fit()
  before <- ferx_update_model(fit)
  copy <- fit
  copy$model_path <- tempfile(fileext = ".ferx")
  writeLines("not a model", copy$model_path)
  on.exit(unlink(copy$model_path), add = TRUE)
  expect_identical(ferx_update_model(copy), before)
})

test_that("ferx_update_model() refuses to overwrite unless asked (#678)", {
  fit <- update_model_fit()
  out <- tempfile(fileext = ".ferx")
  on.exit(unlink(out), add = TRUE)
  writeLines("keep me", out)
  expect_error(ferx_update_model(fit, out), "already exists")
  expect_identical(readLines(out), "keep me")
  ferx_update_model(fit, out, overwrite = TRUE)
  expect_identical(paste(readLines(out), collapse = "\n"),
                   sub("\n$", "", ferx_update_model(fit)))
  expect_error(ferx_update_model(list()), "ferx_fit object")
  expect_error(ferx_update_model(fit, NA_character_), "`path`")
})

test_that("ferx_save_fit(write_model = TRUE) writes <name>_final.ferx (#678)", {
  fit <- update_model_fit()
  dir <- tempfile("fitrx_dir_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  ferx_save_fit(fit, file.path(dir, "run1"), write_model = TRUE)
  expect_true(file.exists(file.path(dir, "run1.fitrx")))
  final <- file.path(dir, "run1_final.ferx")
  expect_true(file.exists(final))
  expect_identical(rawToChar(readBin(final, "raw", file.size(final))),
                   ferx_update_model(fit))

  # The default writes no model.
  ferx_save_fit(fit, file.path(dir, "run2.fitrx"))
  expect_false(file.exists(file.path(dir, "run2_final.ferx")))
  expect_error(ferx_save_fit(fit, file.path(dir, "run3"), write_model = NA),
               "write_model")
})

test_that("ferx_save_fit(write_model = TRUE) never overwrites the fit's model (#678)", {
  fit <- update_model_fit()
  dir <- tempfile("fitrx_dir_")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  copy <- fit
  copy$model_path <- file.path(dir, "run1_final.ferx")
  file.copy(fit$model_path, copy$model_path)
  expect_error(ferx_save_fit(copy, file.path(dir, "run1.fitrx"), write_model = TRUE),
               "overwrite the fit's own model file")
  expect_false(file.exists(file.path(dir, "run1.fitrx")))
})

test_that("a reloaded fit writes the same model (#678)", {
  fit <- update_model_fit()
  tmp <- tempfile(fileext = ".fitrx")
  on.exit(unlink(tmp), add = TRUE)
  ferx_save_fit(fit, tmp)
  expect_identical(ferx_update_model(ferx_load_fit(tmp)), ferx_update_model(fit))
})

# A free `block_sigma` (ferx-core #847) estimates both SDs and their
# correlation; the engine's edit leaves it alone, so the glue writes it.
block_sigma_case <- function(sigma_line) {
  dir <- tempfile("ferx-update-rho-")
  dir.create(dir)
  model <- file.path(dir, "rho.ferx")
  data  <- file.path(dir, "rho.csv")
  writeLines(c(
    "[parameters]",
    "  theta TVCL(1.0, 0.01, 10.0)",
    "  theta TVV(10.0, 0.1, 100.0)",
    "  omega ETA_CL ~ 0.04",
    sigma_line,
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V  = TVV",
    "[structural_model]",
    "  pk one_cpt_iv(cl=CL, v=V)",
    "[error_model]",
    "  DV ~ combined(PROP_ERR, ADD_ERR)",
    "[fit_options]",
    "  method = focei"
  ), model)
  write.csv(data.frame(
    ID   = rep(1:3, each = 4),
    TIME = rep(c(0, 1, 3, 8), 3),
    DV   = c(0, 9.1, 6.8, 3.0, 0, 8.4, 6.2, 2.6, 0, 9.7, 7.3, 3.4),
    EVID = rep(c(1, 0, 0, 0), 3),
    AMT  = rep(c(100, 0, 0, 0), 3),
    CMT  = 1,
    MDV  = rep(c(1, 0, 0, 0), 3)
  ), data, row.names = FALSE, quote = FALSE)
  list(model = model, data = data,
       fit = ferx_fit(model, data, verbose = FALSE, covariance = FALSE))
}

test_that("a free block_sigma takes the fitted residual covariance (#678)", {
  case <- block_sigma_case(
    "  block_sigma (PROP_ERR, ADD_ERR) = [0.04, 0.10, 0.30]  # residual block"
  )
  fit <- case$fit
  out <- tempfile(fileext = ".ferx")
  on.exit(unlink(c(out, dirname(case$model)), recursive = TRUE), add = TRUE)
  ferx_update_model(fit, out)

  line <- grep("^ *block_sigma", readLines(out), value = TRUE)
  expect_match(line, "^  block_sigma \\(PROP_ERR, ADD_ERR\\) = \\[.*\\]  # residual block$")
  tri <- as.numeric(strsplit(sub("^.*\\[(.*)\\].*$", "\\1", line), ",")[[1]])
  sd <- unname(fit$sigma)
  rho <- fit$residual_correlations$rho
  expect_equal(tri, c(sd[1]^2, rho * sd[1] * sd[2], sd[2]^2), tolerance = 1e-12)

  refit <- ferx_fit(out, case$data, verbose = FALSE, covariance = FALSE,
                    settings = list(maxiter = 0L))
  expect_equal(refit$ofv, fit$ofv, tolerance = 1e-6)
  expect_equal(refit$sigma, fit$sigma, tolerance = 1e-10)
  expect_equal(refit$residual_correlations$rho, rho, tolerance = 1e-10)
})

test_that("a FIX block_sigma is left as declared (#678)", {
  decl <- "  block_sigma (PROP_ERR, ADD_ERR) = [0.04, 0.10, 0.30] FIX"
  case <- block_sigma_case(decl)
  on.exit(unlink(dirname(case$model), recursive = TRUE), add = TRUE)
  lines <- strsplit(ferx_update_model(case$fit), "\n", fixed = TRUE)[[1]]
  expect_true(decl %in% lines)
})

test_that("comments on a declaration spread over lines are kept (#678)", {
  fit <- update_model_fit()
  copy <- fit
  copy <- unsealed_fit(copy)
  copy$model_text <- NULL
  copy$model_path <- write_test_model(list(
    parameters = c(
      "  theta TVCL(0.134, 0.001, 10.0)",
      "  theta TVV(8.1, 0.1, 500.0)",
      "  theta TVKA(1.0, FIX)",
      "  block_omega (ETA_CL, ETA_V) = [0.07,   # var CL",
      "                                 0.02, 0.02]  # cov, var V",
      "  omega ETA_KA ~ 0.6 (sd)",
      "  sigma PROP_ERR ~ 0.01 (sd)"
    ),
    individual_parameters = c(
      "  CL = TVCL * exp(ETA_CL)",
      "  V  = TVV  * exp(ETA_V)",
      "  KA = TVKA * exp(ETA_KA)"
    ),
    structural_model = "  pk one_cpt_oral(cl=CL, v=V, ka=KA)",
    error_model = "  DV ~ proportional(PROP_ERR)"
  ))
  on.exit(unlink(copy$model_path), add = TRUE)
  copy$model_hash <- NULL
  lines <- strsplit(ferx_update_model(copy), "\n", fixed = TRUE)[[1]]
  blk <- grep("block_omega", lines, value = TRUE)
  expect_length(blk, 1L)
  expect_match(blk, "^  block_omega \\(ETA_CL, ETA_V\\) = \\[[^]]+\\]   # var CL  # cov, var V$")
  expect_false(any(grepl("^ +0\\.02, 0\\.02\\]", lines)))
  expect_identical(lines[which(grepl("block_omega", lines)) + 1L],
                   grep("^  omega ETA_KA", lines, value = TRUE))
})

test_that("a block_sigma written over lines is seeded in place (#678)", {
  decl <- c("  block_sigma (PROP_ERR, ADD_ERR) = [0.04,   # var PROP",
            "                                    0.10, 0.30]  # cov, var ADD")
  case <- block_sigma_case(decl)
  on.exit(unlink(dirname(case$model), recursive = TRUE), add = TRUE)
  fit <- case$fit
  out <- tempfile(fileext = ".ferx")
  on.exit(unlink(out), add = TRUE)
  expect_silent(ferx_update_model(fit, out))
  lines <- readLines(out)
  at <- grep("block_sigma", lines)
  expect_match(lines[at], "^  block_sigma \\(PROP_ERR, ADD_ERR\\) = \\[[^,]+,   # var PROP$")
  expect_match(lines[at + 1L], "^ +[^,]+, [^]]+\\]  # cov, var ADD$")
  nums <- as.numeric(unlist(regmatches(
    paste(sub("#.*$", "", lines[at + 0:1]), collapse = " "),
    gregexpr("[0-9.eE+-]+(?=[],])", paste(sub("#.*$", "", lines[at + 0:1]), collapse = " "),
             perl = TRUE))))
  sd <- unname(fit$sigma)
  rho <- fit$residual_correlations$rho
  expect_equal(nums, c(sd[1]^2, rho * sd[1] * sd[2], sd[2]^2), tolerance = 1e-12)

  refit <- ferx_fit(out, case$data, verbose = FALSE, covariance = FALSE,
                    settings = list(maxiter = 0L))
  expect_equal(refit$ofv, fit$ofv, tolerance = 1e-6)
  expect_equal(refit$residual_correlations$rho, rho, tolerance = 1e-10)
})

test_that("a free block_sigma the fit has no correlation for warns (#678)", {
  decl <- "  block_sigma (PROP_ERR, ADD_ERR) = [0.04, 0.10, 0.30]"
  case <- block_sigma_case(decl)
  on.exit(unlink(dirname(case$model), recursive = TRUE), add = TRUE)
  fit <- case$fit
  fit <- unsealed_fit(fit)
  fit$residual_correlations <- NULL  # as on a fit from an older bundle
  expect_warning(text <- ferx_update_model(fit),
                 "no fitted value in the fit for the ADD_ERR ~ PROP_ERR correlation")
  expect_true(decl %in% strsplit(text, "\n", fixed = TRUE)[[1]])
})

test_that("a level-block theta warns that its levels are not seeded (#678)", {
  ex <- ferx_example("mbma_placebo")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE,
                                   covariance = FALSE,
                                   settings = list(maxiter = 2L)))
  n <- sum(startsWith(fit$theta_names %||% names(fit$theta), "PLACEBO["))
  expect_gt(n, 0L)
  expect_warning(ferx_update_model(fit),
                 sprintf("theta PLACEBO\\[\\.\\.\\.\\] has %d fitted level values", n))
})

test_that("a FIX folded onto block_sigma from the next line is left as declared (#678)", {
  case <- block_sigma_case(c(
    "  block_sigma (PROP_ERR, ADD_ERR) = [0.04, 0.10, 0.30]",
    "    FIX"
  ))
  on.exit(unlink(dirname(case$model), recursive = TRUE), add = TRUE)
  expect_identical(case$fit$residual_correlations$fixed, TRUE)
  lines <- strsplit(ferx_update_model(case$fit), "\n", fixed = TRUE)[[1]]
  at <- grep("block_sigma", lines)
  expect_identical(lines[at + 0:1],
                   c("  block_sigma (PROP_ERR, ADD_ERR) = [0.04, 0.10, 0.30]",
                     "    FIX"))
})

# A two-class [mixture] model with per-class overrides - the shape of
# test-ferx_covariance.R's `mixture_fit()` - on each scale, plus a FIX one.
mixture_update_fit <- function() {
  mod <- tempfile(fileext = ".ferx")
  writeLines(c(
    "[parameters]",
    "  theta TVCL1(0.1, 0.001, 10.0)",
    "  theta TVCL2(0.2, 0.001, 10.0)",
    "  theta TVV(8.0, 0.1, 500.0)",
    "  theta TVKA(1.0, 0.01, 50.0)",
    "  theta P1(0.5, 0.01, 0.99)",
    "  omega ETA_CL ~ 0.07",
    "  omega ETA_V ~ 0.02",
    "  sigma PROP_ERR ~ 0.01",
    "[mixture]",
    "  nsub = 2",
    "  p(1) = P1",
    "  omega(2) ETA_CL ~ 0.10   # class-2 IIV",
    "  omega(2) ETA_V ~ 0.03 FIX",
    "  sigma(2) PROP_ERR ~ 0.15 (sd)",
    "[individual_parameters]",
    "  CL = if (MIXNUM == 1) TVCL1 * exp(ETA_CL) else TVCL2 * exp(ETA_CL)",
    "  V  = TVV * exp(ETA_V)",
    "  KA = TVKA",
    "[structural_model]",
    "  pk one_cpt_oral(cl=CL, v=V, ka=KA)",
    "[error_model]",
    "  DV ~ proportional(PROP_ERR)"
  ), mod)
  suppressWarnings(ferx_fit(mod, ferx_example("warfarin")$data, method = "foce",
                            verbose = FALSE, covariance = FALSE,
                            settings = list(maxiter = 30L)))
}

test_that("omega, FIX and sigma overrides each get a row (ferx-core #2833)", {
  fit <- mixture_update_fit()
  on.exit(unlink(fit$model_path), add = TRUE)
  labels <- c("ETA_CL (class 2)", "ETA_V (class 2)", "PROP_ERR (class 2)")
  expect_identical(
    fit$mixture_override_params,
    data.frame(parameter = labels, kind = c("omega", "omega", "sigma"),
               index = c(1L, 2L, 1L), class = 2L, fixed = c(FALSE, TRUE, FALSE),
               stringsAsFactors = FALSE)
  )
  expect_named(fit$mixture_overrides, labels)
  est <- fit$estimates[labels, ]
  expect_identical(est$estimate, unname(fit$mixture_overrides))
  expect_identical(est$transform, c("variance", "variance", "proportional"))
  expect_identical(est$fixed, c(FALSE, TRUE, FALSE))
  expect_identical(est$class, rep(2L, 3L))
  # The FIX override keeps its declared variance; no covariance step ran.
  expect_equal(est$estimate[2L], 0.03)
  expect_true(all(is.na(est$se)))
  out <- utils::capture.output(suppressWarnings(print(fit)))
  at <- grep("MIXTURE  (per-class overrides)", out, fixed = TRUE)
  rows <- out[at + 2:4]
  expect_true(startsWith(rows[1L], "  ETA_CL (class 2) "))
  expect_true(startsWith(rows[2L], "  ETA_V (class 2) [FIX] "))
  expect_match(rows[2L], "SE = ---", fixed = TRUE)
  # Padded to the omega rows' 20, so the section lines up.
  expect_true(startsWith(rows[3L], "  PROP_ERR (class 2)   [proportional] = "))
  expect_identical(regexpr("[", rows[1L], fixed = TRUE)[[1L]],
                   regexpr("[", rows[3L], fixed = TRUE)[[1L]])
  # The run log lists the same three rows, and its gradient section has a
  # scale for every packed coordinate.
  rl <- strsplit(suppressWarnings(ferx_runlog(fit, verbose = FALSE)), "\n", fixed = TRUE)[[1L]]
  for (nm in labels) expect_length(rl[startsWith(rl, paste0("  ", nm, " "))], 1L)
  expect_match(rl[startsWith(rl, "  ETA_V (class 2) ")], "(FIX)", fixed = TRUE)
  expect_false(any(grepl("parameter count mismatch", rl, fixed = TRUE)))
  expect_match(rows[3L], sprintf("CV%% = %.1f", 100 * est$estimate[3L]), fixed = TRUE)
  expect_identical(out[at + 5L], "")
})

test_that("a [mixture] fit's per-class overrides take their fitted values (#678)", {
  fit <- mixture_update_fit()
  on.exit(unlink(fit$model_path), add = TRUE)
  ov <- fit$mixture_overrides
  expect_length(ov, 3L)  # omega(2) ETA_CL, omega(2) ETA_V, sigma(2) PROP_ERR
  out <- tempfile(fileext = ".ferx")
  on.exit(unlink(out), add = TRUE)
  ferx_update_model(fit, out)
  lines <- trimws(readLines(out))

  cl <- grep("^omega\\(2\\) ETA_CL", lines, value = TRUE)
  expect_match(cl, "   # class-2 IIV$")
  expect_equal(as.numeric(sub("^omega\\(2\\) ETA_CL ~ (\\S+).*$", "\\1", cl)),
               ov[["ETA_CL (class 2)"]], tolerance = 1e-12)
  expect_true("omega(2) ETA_V ~ 0.03 FIX" %in% lines)
  sg <- grep("^sigma\\(2\\) PROP_ERR", lines, value = TRUE)
  expect_equal(as.numeric(sub("^sigma\\(2\\) PROP_ERR ~ (\\S+) \\(sd\\)$", "\\1", sg)),
               ov[["PROP_ERR (class 2)"]], tolerance = 1e-12)

  refit <- suppressWarnings(ferx_fit(out, ferx_example("warfarin")$data,
                                     method = "foce", verbose = FALSE,
                                     covariance = FALSE,
                                     settings = list(maxiter = 0L)))
  expect_equal(refit$ofv, fit$ofv, tolerance = 1e-6)
  expect_equal(refit$mixture_overrides, ov, tolerance = 1e-10)
})

test_that("a [mixture] fit that records its overrides only in its packed estimate seeds them (#803 review)", {
  # A .fitrx saved before #655: the values are read from the packed estimate,
  # omega(k) overrides (one FIX) and the sigma(k) one alike, so the text is
  # the full fit's.
  fit <- mixture_update_fit()
  on.exit(unlink(fit$model_path), add = TRUE)
  legacy <- mixture_fit_without_override_values(fit)
  expect_null(legacy$mixture_overrides)
  expect_length(fit$mixture_overrides, 3L)
  expect_no_warning(text <- ferx_update_model(legacy))
  expect_identical(text, ferx_update_model(fit))
})

test_that("a [mixture] fit without recorded overrides warns and leaves them (#678)", {
  fit <- mixture_update_fit()
  on.exit(unlink(fit$model_path), add = TRUE)
  fit <- unsealed_fit(fit)
  fit$mixture_overrides <- NULL
  # The packed estimate holds them too (#803 review), so it goes as well.
  fit$packed_estimate <- NULL
  expect_warning(text <- ferx_update_model(fit), "left as written")
  expect_true("  omega(2) ETA_CL ~ 0.10   # class-2 IIV" %in%
                strsplit(text, "\n", fixed = TRUE)[[1]])
})

# A `[covariate_model]` relation whose coefficients have no `[parameters]`
# line: `covariate` is the [covariates] line and `relation` the
# [covariate_model] line, with no `=>` clause.
covariate_update_model <- function(covariate, relation) {
  write_test_model(list(
    parameters = c(
      "  theta TVCL(4.0, 0.1, 100.0)",
      "  theta TVV1(40.0, 1.0, 500.0)",
      "  theta TVQ(8.0, 0.1, 100.0)",
      "  theta TVV2(80.0, 1.0, 500.0)",
      "  theta TVKA(1.0, 0.01, 10.0)",
      "  omega ETA_CL ~ 0.15",
      "  omega ETA_V1 ~ 0.15",
      "  sigma PROP_ERR ~ 0.04 (sd)"
    ),
    individual_parameters = c(
      "  CL = TVCL * exp(ETA_CL)",
      "  V1 = TVV1 * exp(ETA_V1)",
      "  Q  = TVQ",
      "  V2 = TVV2",
      "  KA = TVKA"
    ),
    covariates = paste0("  ", covariate),
    covariate_model = paste0("  ", relation),
    structural_model = "  pk two_cpt_oral(cl=CL, v1=V1, q=Q, v2=V2, ka=KA)",
    error_model = "  DV ~ proportional(PROP_ERR)"
  ))
}

# The bundled two_cpt_oral_cov data with a categorical `GRP` cycling 1, 2, 2,
# 3 over the subjects, so the mode (2) is neither end of the level set.
covariate_update_data <- function() {
  rows <- utils::read.csv(ferx_example("two_cpt_oral_cov")$data)
  ids <- sort(unique(rows$ID))
  grp <- stats::setNames(rep(c(1, 2, 2, 3), length.out = length(ids)), ids)
  rows$GRP <- grp[as.character(rows$ID)]
  path <- tempfile(fileext = ".csv")
  utils::write.csv(rows, path, row.names = FALSE, quote = FALSE, na = ".")
  path
}

covariate_update_cases <- list(
  "power, center = 70"     = c("WT continuous", "CL ~ WT power(center = 70)"),
  "power, center = median" = c("WT continuous", "CL ~ WT power(center = median)"),
  # The level path: `levels = auto` takes the theta count from the fit's level
  # set and `ref = mode` the reference, so each coefficient is written with
  # its `level = v` (#847 review, 5).
  "categorical, ref = mode" = c("GRP categorical(levels = auto)",
                                "CL ~ GRP categorical(ref = mode)")
)

for (case in names(covariate_update_cases)) {
  test_that(sprintf("each [covariate_model] coefficient takes its fitted value, %s (#821)", case), {
    skip_on_cran()
    spec <- covariate_update_cases[[case]]
    data <- covariate_update_data()
    on.exit(unlink(data), add = TRUE)
    fit <- ferx_fit(covariate_update_model(spec[1], spec[2]), data,
                    method = "focei", verbose = FALSE, covariance = FALSE,
                    settings = list(maxiter = 30L))
    coefs <- grep("^THETA_CL_", names(fit$theta), value = TRUE)
    expect_gte(length(coefs), 1L)
    out <- tempfile(fileext = ".ferx")
    on.exit(unlink(out), add = TRUE)
    ferx_update_model(fit, out)
    line <- grep("^\\s*CL ~ ", readLines(out), value = TRUE)
    # Before #821 the relation was written back with no `=>` clause, so each
    # coefficient restarted at the form's default.
    for (nm in coefs) {
      written <- regmatches(line, regexec(paste0(nm, "\\(([^),]+)"), line))[[1]]
      expect_length(written, 2L)
      expect_identical(as.numeric(written[2]), fit$theta[[nm]], label = nm)
    }
    # Each level coefficient names its level (`THETA_CL_GRP_3(..., level = 3)`).
    # A refit binds the levels by position either way, so only the text shows
    # a lost `level = v`.
    if (startsWith(case, "categorical")) {
      for (nm in coefs) {
        expect_match(line, sprintf("%s\\([^)]*, level = %s\\)", nm, sub(".*_", "", nm)),
                     label = nm)
      }
    }

    refit <- ferx_fit(out, data, method = "focei", verbose = FALSE,
                      covariance = FALSE, settings = list(maxiter = 0L))
    expect_equal(refit$ofv, fit$ofv, tolerance = 1e-6)
    expect_equal(refit$theta, fit$theta, tolerance = 1e-10)
  })
}

# A fit without the statistics a symbolic centre binds to (an older bundle with
# no `covariate_stats`, or one whose level layout could not be made, for which
# R passes no bindings) keeps the relation as written, with a warning, and
# still has its [parameters] block updated, as before #821 (#847 review, 1).
test_that("ferx_update_model keeps the coefficients of an unbindable relation as written (#821)", {
  skip_on_cran()
  data <- covariate_update_data()
  on.exit(unlink(data), add = TRUE)
  model <- covariate_update_model("WT continuous", "CL ~ WT power(center = median)")
  fit <- ferx_fit(model, data, method = "focei", verbose = FALSE,
                  covariance = FALSE, settings = list(maxiter = 2L))
  written <- grep("^\\s*CL ~ ", readLines(model), value = TRUE)
  stripped <- list(
    "no covariate_stats" = function(f) {
      f$covariate_stats <- NULL
      f
    },
    "unavailable_theta_levels" = function(f) {
      f$unavailable_theta_levels <- list(code = "E_TEST", message = "test")
      f
    }
  )
  for (why in names(stripped)) {
    out <- tempfile(fileext = ".ferx")
    on.exit(unlink(out), add = TRUE)
    expect_warning(
      ferx_update_model(stripped[[why]](unsealed_fit(fit)), out),
      "\\[covariate_model\\] coefficients left as written", label = why
    )
    lines <- readLines(out)
    expect_identical(grep("^\\s*CL ~ ", lines, value = TRUE), written, label = why)
    tvcl <- sub(".*TVCL\\(([^,]+),.*", "\\1", grep("theta TVCL", lines, value = TRUE))
    # The [parameters] block is written with 15 significant digits.
    expect_equal(as.numeric(tvcl), fit$theta[["TVCL"]], tolerance = 1e-12, label = why)
  }
})
