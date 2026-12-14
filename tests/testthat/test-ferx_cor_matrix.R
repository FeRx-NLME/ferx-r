
# ---- header from test-fit.R ----
# Return structure — Tier 1




















# These tests require the covariance step to have succeeded. With maxiter = 30L
# the outer optimisation may not converge on all machines, so we skip rather
# than fail — a skip here means "covariance step needs more iterations", not
# a bug. A full-convergence run (no maxiter cap) is tested manually / locally.









# fd_hessian_step argument — Tier 1 (R-side validation, no Rust call)








# ferx_check_init — Tier 1




# fit$cor_matrix — Tier 1, requires covariance = TRUE





# -- Diagnostic fields (Step 3 feature-parity) --------------------------------




# -- IOV: shrinkage_kappa_by_occ (Step 1 feature-parity) ---------------------




test_that("fit$cor_matrix has same dimnames as $cov_matrix", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge — skipping")
  expect_true(is.matrix(fit$cor_matrix))
  expect_equal(dimnames(fit$cor_matrix), dimnames(fit$cov_matrix))
})
test_that("fit$cor_matrix diagonal is all 1s", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge — skipping")
  expect_true(all(diag(fit$cor_matrix) == 1))
})
test_that("fit$cor_matrix off-diagonal values are in [-1, 1]", {
  fit <- warfarin_fit_cov()
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge — skipping")
  cor <- fit$cor_matrix
  d <- nrow(cor)
  if (d > 1L) {
    off <- cor[row(cor) != col(cor)]
    expect_true(all(abs(off) <= 1))
  }
})
test_that("fit$cor_matrix is NULL when covariance was FALSE", {
  fit <- warfarin_fit()
  expect_null(fit$cor_matrix)
})

# ---- cor_matrix: the engine's matrix (ferx-core #3605) and R's warnings ----
# The engine computes fit$cor_matrix; R reads it off the wire
# (.ferx_cor_matrix_from_wire()) and warns about a cov_matrix whose
# correlations are NA for a reason other than a held coordinate
# (.ferx_check_cor_matrix()).

.from_wire <- getFromNamespace(".ferx_cor_matrix_from_wire", "ferx")
.check_cor <- getFromNamespace(".ferx_check_cor_matrix", "ferx")

test_that("the wire's correlations read back row-major, NaN as NA, named like cov_matrix", {
  cm <- diag(3)
  dimnames(cm) <- list(c("A", "B", "C"), c("A", "B", "C"))
  # Row-major: entry (1, 2) is 0.5 and (2, 1) is 0.25, so a column-major read
  # would swap them.
  wire <- c(1, 0.5, NaN, 0.25, 1, NaN, NaN, NaN, NaN)
  cor <- .from_wire(wire, cm)
  expect_identical(dimnames(cor), dimnames(cm))
  expect_identical(cor[["A", "B"]], 0.5)
  expect_identical(cor[["B", "A"]], 0.25)
  expect_true(all(is.na(cor[3, ])) && !any(is.nan(cor)))
  # No matrix, or one the engine could not map (empty wire): NULL.
  expect_null(.from_wire(wire, NULL))
  expect_null(.from_wire(numeric(), cm))
})

# -- Held (FIX) coordinates in cov_matrix (#424) ------------------------------
#
# The covariance step gives a coordinate it held an all-zero row and column.
# `fit$cov_fixed` is the engine's mask of those; cor_matrix is NA there
# without a warning, and R still warns for an NA row on a parameter that was
# estimated. Which rows are NA is the engine's call (natural scale, #3605), so
# these tests hand the check the cor_matrix the engine would return.

# A correlation matrix with the given rows NA, the rest an identity.
cor_na <- function(n, na_rows, names = NULL) {
  m <- diag(n)
  m[na_rows, ] <- NA_real_
  m[, na_rows] <- NA_real_
  dimnames(m) <- if (!is.null(names)) list(names, names)
  m
}

test_that("cor_matrix warns, naming it, for an NA row on an estimated parameter", {
  cm <- diag(c(-1, 0, 4))
  dimnames(cm) <- list(c("A", "B", "C"), c("A", "B", "C"))
  # B is held; A was estimated and came back negative. Exactly one warning.
  w <- testthat::capture_warnings(
    .check_cor(cor_na(3, 1:2), cm, fixed = c(FALSE, TRUE, FALSE)))
  expect_identical(w, paste0("Non-positive variance for estimated parameter(s) A",
                             "; their correlations are NA."))
})

test_that("cor_matrix keys on the mask: an all-zero row the engine says it estimated warns", {
  # Without a mask this row would read as held; with one saying "estimated",
  # a zero variance is degenerate and the user is told.
  expect_warning(.check_cor(cor_na(3, 2), diag(c(1, 0, 4)),
                            fixed = c(FALSE, FALSE, FALSE)),
                 "estimated parameter\\(s\\) #2;")
  # A row the mask holds that is not zero: the mask and the matrix disagree.
  # (A held row that IS zero stays quiet: B in the test above.)
  cm <- diag(c(1, 2, 4))
  dimnames(cm) <- list(c("A", "B", "C"), c("A", "B", "C"))
  w <- testthat::capture_warnings(
    .check_cor(cor_na(3, 2), cm, fixed = c(FALSE, TRUE, FALSE)))
  expect_identical(w, paste0("cov_matrix has non-zero entries for held parameter(s) B; ",
                             "their correlations are NA."))
})

test_that("the warnings follow the engine's NA rows, not cov_matrix's diagonal", {
  # A block omega row is judged on the natural scale (#3605), where its
  # variance is not the packed one. A row the packed diagonal calls fine but
  # the engine left NA is named; a held, non-zero row the engine gave
  # correlations is not claimed NA. Mutation: `na` read from diag(cov_matrix)
  # <= 0 again (the first expectation goes quiet).
  cm <- diag(c(1, 2, 4))
  expect_warning(.check_cor(cor_na(3, 2), cm, fixed = c(FALSE, FALSE, FALSE)),
                 "estimated parameter\\(s\\) #2;")
  expect_no_warning(.check_cor(diag(3), cm, fixed = c(FALSE, TRUE, FALSE)))
})

test_that("the derived-fields step hands fit$cov_fixed to the cor_matrix check", {
  # The step ferx_fit(), ferx_covariance() and ferx_load_fit() share. The
  # mask calls an all-zero row estimated, so it warns; reading zeros instead
  # would take the row as held and stay quiet.
  populate <- getFromNamespace(".ferx_populate_derived_fields", "ferx")
  fit <- make_fake_fit(cov_matrix = diag(c(1, 0)), cov_fixed = c(FALSE, FALSE),
                       cor_matrix = cor_na(2, 2),
                       theta = c(CL = 1), omega = matrix(0.1, 1, 1),
                       eta_names = "ETA_CL", data_path = NA_character_)
  expect_warning(populate(fit), "estimated parameter\\(s\\) #2;")
})

test_that("cor_matrix without a mask reads only an all-zero row and column as held", {
  # A bundle written before #424 carries no mask.
  expect_no_warning(.check_cor(cor_na(2, 1), matrix(c(0, 0, 0, 4), 2, 2)))
  # A zero variance with a non-zero covariance is not how a held row looks.
  expect_warning(.check_cor(cor_na(2, 1), matrix(c(0, 0.1, 0.1, 4), 2, 2)),
                 "estimated parameter\\(s\\) #1;")
  # No matrix, or none the engine could map: nothing to warn about.
  expect_null(.check_cor(NULL, NULL))
  expect_null(.check_cor(NULL, diag(2)))
})

# -- Block omega: the natural scale (ferx-core #3605) -------------------------

test_that("a block omega fit's cor_matrix is the natural-scale one max_abs_correlation reads", {
  # Before #3605 R took the correlation of cov_matrix, which holds a block
  # omega as its packed Cholesky factor: the block rows came out on the wrong
  # scale (this fit: r(ETA_CL, ETA_V ~ ETA_CL) 0.0789 packed against 0.1556
  # natural; NONMEM's .cor at its own estimates reads 0.1617), and
  # disagreed with the engine's max_abs_correlation. Mutation: cor_matrix
  # computed as cov2cor(cov_matrix) again (the block-row check and, on this
  # fit, the max check fail).
  skip_on_cran()
  ex <- ferx_example("warfarin_block_omega")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE))
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge - skipping")
  cor <- fit$cor_matrix
  expect_identical(dimnames(cor), dimnames(fit$cov_matrix))
  off <- abs(cor[row(cor) != col(cor)])
  expect_identical(max(off[is.finite(off)]), fit$max_abs_correlation)
  # The structural zeros of the block (`ETA_KA ~ ETA_CL`) are all-zero rows,
  # which cov2cor() warns about.
  packed <- suppressWarnings(stats::cov2cor(fit$cov_matrix))
  # The thetas, ETA_KA and PROP_ERR are each one packed coordinate through a
  # diagonal Jacobian, which cancels out of a correlation: equal among them.
  plain <- c("TVCL", "TVV", "TVKA", "ETA_KA", "PROP_ERR")
  expect_equal(cor[plain, plain], packed[plain, plain], tolerance = 1e-10)
  # The block's own rows are mapped onto omega_ij, so they are not.
  block <- c("ETA_CL", "ETA_V ~ ETA_CL", "ETA_V")
  expect_gt(max(abs(cor[block, block] - packed[block, block])), 1e-3)
  # An oracle independent of the engine: the delta method by hand. The block
  # is packed as log(L11), L21, log(L22) of omega = L L', so the Jacobian of
  # (omega11, omega21, omega22) on those rows is below, and the natural
  # covariance is J C J'. Measured 2.8e-17 off the engine; the Jacobian
  # without the log on the diagonal misses by 0.32.
  om <- fit$omega[c("ETA_CL", "ETA_V"), c("ETA_CL", "ETA_V")]
  L <- t(chol(om))
  J <- diag(nrow(fit$cov_matrix))
  idx <- match(block, rownames(fit$cov_matrix))
  J[idx, idx] <- rbind(c(2 * L[1, 1]^2, 0, 0),
                       c(L[2, 1] * L[1, 1], L[1, 1], 0),
                       c(0, 2 * L[2, 1], 2 * L[2, 2]^2))
  nat <- J %*% fit$cov_matrix %*% t(J)
  est <- !is.na(diag(cor))
  expect_equal(unname(cor[est, est]),
               unname(stats::cov2cor(nat[est, est])), tolerance = 1e-10)
  # A save / load gives the same matrix.
  f <- withr::local_tempfile(fileext = ".fitrx")
  ferx_save_fit(fit, f)
  expect_identical(unname(ferx_load_fit(f)$cor_matrix), unname(cor))
})

# A warfarin fit holding a theta in the middle of the packed layout and the
# sigma at its end, so a mask shifted by one coordinate lands on an estimated
# row.
warfarin_fix_fit <- function(covariance = TRUE) {
  ex <- ferx_example("warfarin")
  txt <- readLines(ex$model)
  txt <- sub("^(\\s*theta TVV\\(.*\\))\\s*$", "\\1 FIX", txt)
  txt <- sub("^(\\s*sigma PROP_ERR ~ .*\\(sd\\))\\s*$", "\\1 FIX", txt)
  stopifnot(sum(grepl("FIX$", txt)) == 2L)
  mod <- tempfile(fileext = ".ferx")
  writeLines(txt, mod)
  ferx_fit(mod, ex$data, method = "focei", verbose = FALSE,
           covariance = covariance, settings = list(maxiter = 30L))
}

test_that("a fit with FIX parameters is quiet, and cor_matrix is NA exactly on them", {
  expect_no_warning(fit <- warfarin_fix_fit(), message = "[Nn]on-positive|held parameter")
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge - skipping")
  held <- c(TVCL = FALSE, TVV = TRUE, TVKA = FALSE, ETA_CL = FALSE,
            ETA_V = FALSE, ETA_KA = FALSE, PROP_ERR = TRUE)
  expect_identical(fit$cov_fixed, held)
  expected <- outer(held, held, "|")
  expect_identical(is.na(fit$cor_matrix), expected)
  expect_identical(unname(diag(fit$cor_matrix)[!held]), rep(1, sum(!held)))

  # The mask, and with it the matrix, survives a save / load, quietly.
  f <- tempfile(fileext = ".fitrx")
  on.exit(unlink(f), add = TRUE)
  ferx_save_fit(fit, f)
  expect_no_warning(fit2 <- ferx_load_fit(f), message = "[Nn]on-positive|held parameter")
  # unname(): ferx_load_fit() does not restore cov_matrix's dimnames, a gap
  # that predates #424 (#417). The values have to match.
  expect_identical(unname(fit2$cov_fixed), unname(fit$cov_fixed))
  expect_identical(unname(fit2$cor_matrix), unname(fit$cor_matrix))
})

test_that("ferx_covariance() on a FIX fit carries the mask and is quiet", {
  fit <- warfarin_fix_fit(covariance = FALSE)
  expect_null(fit$cov_fixed)
  expect_no_warning(out <- ferx_covariance(fit), message = "[Nn]on-positive|held parameter")
  skip_if(is.null(out$cov_matrix), "covariance step did not converge - skipping")
  expect_identical(names(which(out$cov_fixed)), c("TVV", "PROP_ERR"))
  expect_identical(which(is.na(diag(out$cor_matrix))), c(TVV = 2L, PROP_ERR = 7L))
})

test_that("the bundled mbma_placebo fit (sigma FIX, weight = SE) is quiet, in fit and reload", {
  skip_on_cran()
  ex <- ferx_example("mbma_placebo")
  expect_no_warning(fit <- ferx_fit(ex$model, ex$data, verbose = FALSE),
                    message = "[Nn]on-positive|held parameter")
  skip_if(is.null(fit$cov_matrix), "covariance step did not converge - skipping")
  # 22 thetas, ETA_E0, then ADD_ERR (FIX), then KAPPA_ARM: the packed order
  # puts sigma before kappa. Before #437 the kappa segment was counted as omega,
  # the labels came up one short, and the matrix carried no names at all.
  labels <- c(names(fit$theta), "ETA_E0", "ADD_ERR", "KAPPA_ARM")
  expect_length(labels, 25L)
  expect_identical(dimnames(fit$cov_matrix), list(labels, labels))
  expect_identical(dimnames(fit$cor_matrix), list(labels, labels))
  expect_identical(which(fit$cov_fixed), c(ADD_ERR = 24L))
  expect_identical(unname(is.na(fit$cor_matrix)),
                   outer(1:25 == 24L, 1:25 == 24L, "|"))
  f <- tempfile(fileext = ".fitrx")
  on.exit(unlink(f), add = TRUE)
  ferx_save_fit(fit, f)
  expect_no_warning(fit2 <- ferx_load_fit(f), message = "[Nn]on-positive|held parameter")
  # unname(): the reload does not restore cov_matrix's dimnames (#417).
  expect_identical(unname(fit2$cov_fixed), unname(fit$cov_fixed))
  expect_identical(unname(fit2$cor_matrix), unname(fit$cor_matrix))
})
