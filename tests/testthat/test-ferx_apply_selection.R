
# ---- header from test-data-selection.R ----
# Tests for [data_selection] / ferx_apply_selection() / ferx_fit(ignore=) support.

# .sel_attr()/warfarin_sel_fit() come from helper-selection.R

# ---------------------------------------------------------------------------
# 1. Plain warfarin fit has NULL exclusions
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 2. [data_selection] model populates exclusions
# ---------------------------------------------------------------------------



# ---------------------------------------------------------------------------
# 3. ferx_fit(data, ignore = ...) produces exclusions matching model-file path
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 4. ferx_apply_selection() pure-R preview
# ---------------------------------------------------------------------------







# ---------------------------------------------------------------------------
# 5. ferx_data passed directly to ferx_fit()
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 6. print.ferx_fit() shows DATA SELECTION block
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 7. ferx_runlog() shows exclusion line
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 8. persist round-trip preserves exclusions
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 9. print.ferx_data
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 10. ferx_apply_selection(excluded = TRUE) on a ferx_data
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 11. accept= and ignore_ids= coverage for ferx_apply_selection()
# ---------------------------------------------------------------------------



# ---------------------------------------------------------------------------
# 12. ferx_apply_selection() data.frame input
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 13. ferx_apply_selection(fit, excluded = TRUE) replays fired conditions
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 14. ferx_apply_selection(fit, excluded = TRUE) NULL exclusions path
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 15. ferx_fit() type validation stops for ignore/accept/ignore_ids
# ---------------------------------------------------------------------------



# ---------------------------------------------------------------------------
# 16. ferx_fit() accept= and ignore_ids= settings_parts code paths
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# 17. print.ferx_fit fired_accept and excluded_subject_ids display paths
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 18. ferx_runlog fired_accept and excluded_subject_ids display paths
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# 19. .cmp() operator coverage (pure R, via ferx_apply_selection() with inline df)
# ---------------------------------------------------------------------------

# .sel_test_df() comes from helper-selection.R





# ---------------------------------------------------------------------------
# 20. .parse_filter_expr() coverage: character rhs, &&, !found
# ---------------------------------------------------------------------------





test_that("plain warfarin fit has NULL exclusions", {
  skip_on_cran()
  fit <- warfarin_fit()
  expect_null(fit$exclusions)
})
test_that("data_selection fit has positive n_obs_excluded", {
  skip_on_cran()
  fit <- warfarin_sel_fit()
  ex  <- fit$exclusions
  expect_false(is.null(ex))
  expect_true(ex$n_obs_excluded > 0L)
})
test_that("data_selection exclusions total is consistent", {
  skip_on_cran()
  fit <- warfarin_sel_fit()
  ex  <- fit$exclusions
  expect_equal(
    ex$n_records_total,
    ex$n_obs_excluded + ex$n_dose_excluded + ex$n_other_excluded +
      fit$n_obs + fit$n_subjects,
    tolerance = 0L
  )
})
test_that("exclusions$fired_ignore is non-empty for data_selection model", {
  skip_on_cran()
  fit <- warfarin_sel_fit()
  expect_true(length(fit$exclusions$fired_ignore) > 0L)
})
test_that("ferx_fit(ignore=) produces same exclusion count as [data_selection] model", {
  skip_on_cran()
  ex     <- ferx_example("warfarin")         # base model, no data_selection
  ex_sel <- ferx_example("warfarin_data_selection")  # has [data_selection] ignore = DV < 1.0

  # R-arg path: base model + explicit ignore arg
  fit_arg <- ferx_fit(
    ex$model, ex$data,
    ignore  = "DV < 1.0",
    verbose = FALSE,
    settings = list(maxiter = 5L)
  )
  # Model-file path: data_selection model, same dataset
  fit_mod <- ferx_fit(
    ex_sel$model, ex_sel$data,
    verbose = FALSE,
    settings = list(maxiter = 5L)
  )

  expect_equal(
    fit_arg$exclusions$n_obs_excluded,
    fit_mod$exclusions$n_obs_excluded
  )
})
test_that("an unknown column never matches in the engine as in the preview (#776)", {
  skip_on_cran()
  # Pins what ?ferx_apply_selection says the engine does, so the docs fail a
  # test rather than drift: an ignore warns W_FILTER_COLUMN_ABSENT and excludes
  # nothing, an accept excludes every record.
  ex  <- ferx_example("warfarin")
  fit_on <- function(...) {
    suppressWarnings(ferx_fit(ex$model, ex$data, ..., verbose = FALSE,
                              settings = list(maxiter = 2L)))
  }
  fit <- fit_on(ignore = "FOO == 1")
  expect_true(any(startsWith(fit$warnings, "W_FILTER_COLUMN_ABSENT")))
  expect_equal(fit$exclusions$n_obs_excluded, 0)
  expect_error(fit_on(accept = "FOO == 1"), "E_NO_SCORED_OBSERVATIONS", fixed = TRUE)
  n <- nrow(utils::read.csv(ex$data))
  expect_warning(sel <- ferx_apply_selection(ex$data, ignore = "FOO == 1"),
                 "W_FILTER_COLUMN_ABSENT", fixed = TRUE)
  expect_equal(nrow(sel), n)
  expect_warning(sel <- ferx_apply_selection(ex$data, accept = "FOO == 1"),
                 "exclude every record", fixed = TRUE)
  expect_equal(nrow(sel), 0L)
})
test_that("ferx_apply_selection() returns ferx_data S3 class", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  expect_s3_class(sel, "ferx_data")
  expect_s3_class(sel, "data.frame")
})
test_that("ferx_apply_selection() preview n_obs_excluded matches fit$exclusions", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  fit <- warfarin_sel_fit()

  expect_equal(
    .sel_attr(sel, "exclusions")$n_obs_excluded,
    fit$exclusions$n_obs_excluded
  )
  expect_equal(
    .sel_attr(sel, "exclusions")$n_records_total,
    fit$exclusions$n_records_total
  )
})
test_that("ferx_apply_selection() retained + excluded rows total original nrow", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")

  expect_equal(nrow(sel) + nrow(.sel_attr(sel, "excluded_rows")), nrow(df))
})
test_that("ferx_apply_selection() n_obs_excluded matches manual count", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")

  expected_excl <- sum(df$DV < 1.0 & df$EVID == 0L & (is.na(df$MDV) | df$MDV == 0L),
                       na.rm = TRUE)
  expect_equal(.sel_attr(sel, "exclusions")$n_obs_excluded, expected_excl)
})
test_that("ferx_apply_selection() source_path is set when path supplied", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  expect_equal(.sel_attr(sel, "source_path"), ex$data)
})
test_that("ferx_apply_selection() fired_ignore contains the matched rule", {
  skip_on_cran()
  ex    <- ferx_example("warfarin")
  sel   <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  fired <- .sel_attr(sel, "exclusions")$fired_ignore
  expect_true(any(grepl("DV < 1.0", fired, fixed = TRUE)))
})
test_that("ferx_apply_selection() returns 0 excluded for condition that never fires", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 0.05")
  expect_equal(.sel_attr(sel, "exclusions")$n_obs_excluded, 0L)
  expect_equal(length(.sel_attr(sel, "exclusions")$fired_ignore), 0L)
})
test_that("ferx_fit accepts ferx_data as data argument", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  fit <- ferx_fit(ex$model, sel, verbose = FALSE, settings = list(maxiter = 5L))
  expect_false(is.null(fit$exclusions))
  expect_true(fit$exclusions$n_obs_excluded > 0L)
})
test_that("ferx_save/ferx_load preserves NULL exclusions", {
  skip_on_cran()
  fit  <- warfarin_fit()
  path <- tempfile(fileext = ".fitrx")
  on.exit(unlink(path), add = TRUE)

  ferx_save_fit(fit, path)
  loaded <- ferx_load_fit(path)
  expect_null(loaded$exclusions)
})
test_that("print.ferx_data shows retention summary header", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  out <- capture.output(print(sel))
  expect_true(any(grepl("ferx_data", out, fixed = TRUE)))
  expect_true(any(grepl("retained", out, fixed = TRUE)))
  expect_true(any(grepl("excluded", out, fixed = TRUE)))
  expect_true(any(grepl("Fired ignore", out, fixed = TRUE)))
})
test_that("print.ferx_data shows no excluded message when filter does not fire", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  sel <- ferx_apply_selection(ex$data, ignore = "DV < 0.05")
  out <- capture.output(print(sel))
  expect_true(any(grepl("ferx_data", out, fixed = TRUE)))
  expect_false(any(grepl("excluded = TRUE", out, fixed = TRUE)))
})
test_that("ferx_apply_selection(sel, excluded = TRUE) returns a data.frame with .exclude_reason", {
  skip_on_cran()
  ex   <- ferx_example("warfarin")
  sel  <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_s3_class(excl, "data.frame")
  expect_true(nrow(excl) > 0L)
  expect_true(".exclude_reason" %in% names(excl))
})
test_that("ferx_apply_selection() accept= excludes records failing the condition", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  # keep only obs with DV > 5; MDV=1 / dose rows (DV=0) also fail this accept
  sel <- ferx_apply_selection(ex$data, accept = "DV > 5")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_s3_class(excl, "data.frame")
  expect_true(nrow(excl) > 0L)
  # retained rows all satisfy DV > 5 (for non-dose rows)
  fired <- .sel_attr(sel, "exclusions")$fired_accept
  expect_true(any(grepl("DV > 5", fired, fixed = TRUE)))  # accept: DV > 5
  # round-trip: retained + excluded == original
  expect_equal(nrow(sel) + nrow(excl), nrow(df))
})
test_that("ferx_apply_selection() ignore_ids= excludes entire subject", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  sel <- ferx_apply_selection(ex$data, ignore_ids = 1L)
  excl <- ferx_apply_selection(sel, excluded = TRUE)

  # subject 1 rows are all excluded
  expect_true(all(excl$ID == 1L))
  # subject 1 is in excluded_subject_ids
  expect_true("1" %in% .sel_attr(sel, "exclusions")$excluded_subject_ids)
  # retained data has no subject 1
  expect_false(1L %in% sel$ID)
  # total count preserved
  expect_equal(nrow(sel) + nrow(excl), nrow(df))
})
test_that("ferx_apply_selection() fired_ignore format matches fit$exclusions format", {
  skip_on_cran()
  ex    <- ferx_example("warfarin_data_selection")
  sel   <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  fired <- .sel_attr(sel, "exclusions")$fired_ignore
  fit   <- warfarin_sel_fit()

  # Both R preview and Rust engine use "ignore: <expr>" format consistently.
  expect_true("ignore: DV < 1.0" %in% fired)
  expect_true("ignore: DV < 1.0" %in% fit$exclusions$fired_ignore)
  expect_equal(fired, fit$exclusions$fired_ignore)
})
test_that("ferx_apply_selection() accepts a data.frame and sets source_path to NULL", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  sel <- ferx_apply_selection(df, ignore = "DV < 1.0")
  expect_s3_class(sel, "ferx_data")
  expect_null(.sel_attr(sel, "source_path"))
  expect_equal(.sel_attr(sel, "exclusions")$n_obs_excluded, 2L)
})
test_that("ferx_fit fits a ferx_data built from a data.frame as one built from its path (#419)", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  df  <- utils::read.csv(ex$data, stringsAsFactors = FALSE, check.names = FALSE)
  sel_df   <- ferx_apply_selection(df, ignore = "DV < 1.0")
  sel_path <- ferx_apply_selection(ex$data, ignore = "DV < 1.0")
  expect_identical(.sel_attr(sel_df, "source_data"), df)
  expect_null(.sel_attr(sel_path, "source_data"))
  fit_df   <- ferx_fit(ex$model, sel_df, verbose = FALSE, threads = 1L,
                       settings = list(maxiter = 5L))
  fit_path <- ferx_fit(ex$model, sel_path, verbose = FALSE, threads = 1L,
                       settings = list(maxiter = 5L))
  expect_identical(fit_df$ofv, fit_path$ofv)
  # The engine applied the rule to the whole frame, so it counts what the rule
  # removed - as it does for the path - rather than seeing the rows already gone.
  expect_identical(fit_df$exclusions, fit_path$exclusions)
  expect_true("ignore: DV < 1.0" %in% fit_df$exclusions$fired_ignore)
})
test_that("ferx_apply_selection(fit, excluded = TRUE) returns excluded rows with .exclude_reason", {
  skip_on_cran()
  fit  <- warfarin_sel_fit()
  excl <- ferx_apply_selection(fit, excluded = TRUE)
  expect_s3_class(excl, "data.frame")
  expect_true(nrow(excl) > 0L)
  expect_true(".exclude_reason" %in% names(excl))
  # row count matches fit$exclusions count
  expect_equal(nrow(excl), fit$exclusions$n_obs_excluded +
                 fit$exclusions$n_dose_excluded + fit$exclusions$n_other_excluded)
})
test_that("ferx_apply_selection(fit, excluded = TRUE) messages when no data-selection rules", {
  skip_on_cran()
  fit <- warfarin_fit()   # plain fit; fit$exclusions is NULL
  expect_message(ferx_apply_selection(fit, excluded = TRUE), "No data-selection rules")
})
test_that("ferx_fit errors when ignore is not character", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_fit(ex$model, ex$data, ignore = 123L, verbose = FALSE),
    regexp = "character vector"
  )
})
test_that("ferx_fit errors when accept is not character", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_fit(ex$model, ex$data, accept = 42.0, verbose = FALSE),
    regexp = "character vector"
  )
})
test_that("ferx_fit errors when ignore_ids is not numeric or character", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_fit(ex$model, ex$data, ignore_ids = list("1"), verbose = FALSE),
    regexp = "numeric or character vector"
  )
})
test_that("ferx_fit with accept= runs and populates fit$exclusions", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  # DV < 100 keeps all warfarin obs; filter is still active -> exclusions struct returned
  fit <- ferx_fit(ex$model, ex$data, accept = "DV < 100", verbose = FALSE,
                  settings = list(maxiter = 3L))
  # exclusions is non-NULL whenever the filter is active
  expect_false(is.null(fit$exclusions))
})
test_that("ferx_fit with ignore_ids= excludes a subject and populates excluded_subject_ids", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  fit <- ferx_fit(ex$model, ex$data, ignore_ids = 1L, verbose = FALSE,
                  settings = list(maxiter = 3L))
  expect_false(is.null(fit$exclusions))
  expect_true("1" %in% fit$exclusions$excluded_subject_ids)
})
test_that("ferx_apply_selection() == operator excludes matching row", {
  skip_on_cran()
  sel <- ferx_apply_selection(.sel_test_df(), ignore = "DV == 2.0")
  expect_equal(nrow(ferx_apply_selection(sel, excluded = TRUE)), 1L)
  expect_equal(ferx_apply_selection(sel, excluded = TRUE)$DV, 2.0)
})
test_that("ferx_apply_selection() != operator excludes non-matching rows", {
  skip_on_cran()
  sel <- ferx_apply_selection(.sel_test_df(), ignore = "DV != 2.0")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_true(nrow(excl) > 0L)
  expect_true(all(excl$DV != 2.0))
})
test_that("ferx_apply_selection() <= operator excludes rows at or below threshold", {
  skip_on_cran()
  sel  <- ferx_apply_selection(.sel_test_df(), ignore = "DV <= 0.5")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_equal(nrow(excl), 1L)
  expect_equal(excl$DV, 0.5)
})
test_that("ferx_apply_selection() >= operator excludes rows at or above threshold", {
  skip_on_cran()
  sel  <- ferx_apply_selection(.sel_test_df(), ignore = "DV >= 5.5")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_equal(nrow(excl), 1L)
  expect_equal(excl$DV, 5.5)
})
test_that("ferx_apply_selection() handles character rhs (quoted string)", {
  skip_on_cran()
  df <- data.frame(
    ID = c("A", "B", "A"), DV = c(1, 2, 3),
    EVID = 0L, AMT = 0, MDV = 0L,
    stringsAsFactors = FALSE
  )
  sel  <- ferx_apply_selection(df, ignore = "ID == 'B'")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_equal(nrow(excl), 1L)
  expect_equal(excl$ID, "B")
})
test_that("ferx_apply_selection() handles && (AND) multi-part expression", {
  skip_on_cran()
  # Only the row where DV >= 3 AND ID == 2 should be excluded.
  sel  <- ferx_apply_selection(.sel_test_df(), ignore = "DV >= 3.0 && ID == 2")
  excl <- ferx_apply_selection(sel, excluded = TRUE)
  expect_true(nrow(excl) > 0L)
  expect_true(all(excl$ID == 2L))
  expect_true(all(excl$DV >= 3.0))
})
test_that("ferx_apply_selection() ignores unparseable expression (returns nothing excluded)", {
  skip_on_cran()
  # No operator AND not a lone identifier (a bare token like `C` is now the valid
  # IGNORE=C shorthand) -> .parse_filter_expr returns NULL -> .eval_expr returns
  # FALSE -> no exclusion.
  sel <- ferx_apply_selection(.sel_test_df(), ignore = "UNPARSEABLE EXPR HERE")
  expect_equal(nrow(ferx_apply_selection(sel, excluded = TRUE)), 0L)
  expect_equal(length(.sel_attr(sel, "exclusions")$fired_ignore), 0L)
})
test_that("ferx_apply_selection() accept on a never-matching condition excludes every record (#776)", {
  skip_on_cran()
  # The same never-match that makes an ignore exclude nothing makes an accept
  # exclude everything: accept drops !mask. One case per cause: an unknown
  # column, an ordered comparison against a non-numeric value, and an
  # expression with no operator.
  df <- .sel_test_df()
  for (expr in c("FOO == 1", "DV < abc", "UNPARSEABLE EXPR HERE")) {
    # Only the unknown column warns, as the engine does (#846).
    absent <- if (expr == "FOO == 1") "W_FILTER_COLUMN_ABSENT" else NA
    expect_warning(sel <- ferx_apply_selection(df, accept = expr), absent,
                   fixed = TRUE)
    excl <- ferx_apply_selection(sel, excluded = TRUE)
    expect_equal(nrow(sel), 0L, info = expr)
    expect_equal(nrow(excl), nrow(df), info = expr)
    expect_identical(unique(excl$.exclude_reason), paste0("accept: ", expr),
                     info = expr)
    expect_identical(.sel_attr(sel, "exclusions")$fired_accept,
                     paste0("accept: ", expr), info = expr)
    # The ignore twin of the same condition excludes nothing.
    expect_warning(twin <- ferx_apply_selection(df, ignore = expr), absent,
                   fixed = TRUE)
    expect_equal(nrow(twin), nrow(df), info = expr)
  }
})

# ---- header from test-selection-helpers.R ----
# Unit tests for the pure-R data-selection helpers in selection.R:
# .parse_filter_expr(), .cmp() and .get_col_sel(). No model fit required.

# ---------------------------------------------------------------------------
# .parse_filter_expr
# ---------------------------------------------------------------------------








# ---------------------------------------------------------------------------
# .cmp
# ---------------------------------------------------------------------------



# ---------------------------------------------------------------------------
# .get_col_sel
# ---------------------------------------------------------------------------


test_that(".parse_filter_expr parses a single numeric comparison and keeps the column as written", {
  res <- ferx:::.parse_filter_expr("AMT == 0")
  expect_length(res, 1L)
  expect_identical(res[[1L]]$col, "AMT")
  expect_identical(res[[1L]]$op, "==")
  expect_identical(res[[1L]]$rhs, 0)            # numeric coercion
})
test_that(".parse_filter_expr strips quotes and keeps the value as a string", {
  res <- ferx:::.parse_filter_expr("MDV != '.'")
  expect_identical(res[[1L]]$op, "!=")
  expect_identical(res[[1L]]$rhs, ".")          # quotes removed, stays character
})
test_that(".parse_filter_expr handles && chains and prefers >= over >", {
  res <- ferx:::.parse_filter_expr("TIME >= 24 && CMT > 1")
  expect_length(res, 2L)
  expect_identical(res[[1L]]$op, ">=")          # two-char operator matched first
  expect_identical(res[[1L]]$rhs, 24)
  expect_identical(res[[2L]]$op, ">")
  expect_identical(res[[2L]]$col, "CMT")
})
test_that(".parse_filter_expr returns NULL on malformed clauses", {
  expect_null(ferx:::.parse_filter_expr("no operator here"))
  expect_null(ferx:::.parse_filter_expr("AMT == "))   # empty rhs
  expect_null(ferx:::.parse_filter_expr("== 5"))       # empty lhs
})
test_that(".parse_filter_expr expands a bare identifier to COL == COL (IGNORE=C)", {
  # NONMEM `IGNORE=C` shorthand: a lone column name drops rows whose column
  # holds the literal label. Mirrors ferx-core; without it the preview would
  # report zero exclusions while the Rust fit drops the flagged rows.
  res <- ferx:::.parse_filter_expr("C")
  expect_length(res, 1L)
  expect_identical(res[[1L]]$col, "C")     # column kept as written (#846)
  expect_identical(res[[1L]]$op, "==")
  expect_identical(res[[1L]]$rhs, "C")     # RHS case preserved to match raw cell
})
test_that(".parse_filter_expr treats non-finite numeric spellings as label strings", {
  # `NaN` / `Inf` parse as doubles but could never match numerically, so they
  # are label strings (matching ferx-core's filter_expr parser).
  res_nan <- ferx:::.parse_filter_expr("FLAG == NaN")
  expect_identical(res_nan[[1L]]$rhs, "NaN")
  res_inf <- ferx:::.parse_filter_expr("FLAG == Inf")
  expect_identical(res_inf[[1L]]$rhs, "Inf")
  # A finite literal is still numeric.
  res_num <- ferx:::.parse_filter_expr("FLAG == 70")
  expect_identical(res_num[[1L]]$rhs, 70)
})
test_that(".parse_filter_expr rejects an ordered comparison against a non-numeric RHS", {
  # ferx-core errors on `BW < abc` (ordered op needs a numeric value); the lenient
  # R preview mirrors that by returning NULL (the clause never matches: an
  # ignore excludes nothing, an accept excludes every record) instead of a silent
  # lexical string comparison that the Rust fit never performs.
  expect_null(ferx:::.parse_filter_expr("BW < abc"))
  expect_null(ferx:::.parse_filter_expr("BW >= abc"))
  expect_null(ferx:::.parse_filter_expr("BW < 'abc'"))   # quoted is no different
  # A whole && clause is dropped if any ordered sub-expression is non-numeric.
  expect_null(ferx:::.parse_filter_expr("EVID == 0 && BW < abc"))
  # Ordered comparison against a numeric RHS is still parsed.
  res <- ferx:::.parse_filter_expr("BW < 48")
  expect_identical(res[[1L]]$op, "<")
  expect_identical(res[[1L]]$rhs, 48)
})
test_that(".parse_filter_expr expands a bare identifier regardless of ignore/accept context", {
  # The parser is context-free: ferx-core routes both ignore and accept clauses
  # through the same FilterClause::parse, so a bare token expands to COL == COL in
  # either. ferx_apply_selection() applies it on both paths; this locks that intent.
  res <- ferx:::.parse_filter_expr("STUDY")
  expect_identical(res[[1L]]$col, "STUDY")
  expect_identical(res[[1L]]$op, "==")
  expect_identical(res[[1L]]$rhs, "STUDY")
})
test_that(".cmp compares numeric columns and treats NA lhs as FALSE", {
  expect_identical(ferx:::.cmp(c("1", "2", "3"), "==", 2), c(FALSE, TRUE, FALSE))
  expect_identical(ferx:::.cmp(c("1", NA, "3"), ">", 1), c(FALSE, FALSE, TRUE))
  expect_identical(ferx:::.cmp(c("1", "2", "3"), "<=", 2), c(TRUE, TRUE, FALSE))
})
test_that(".cmp compares character columns when the rhs is a string", {
  expect_identical(ferx:::.cmp(c("a", "b"), "==", "b"), c(FALSE, TRUE))
  expect_identical(ferx:::.cmp(c("a", "b"), "!=", "b"), c(TRUE, FALSE))
})
test_that(".cmp returns all FALSE for NA / NaN rhs", {
  expect_identical(ferx:::.cmp(c("1", "2"), "==", NA), c(FALSE, FALSE))
  expect_identical(ferx:::.cmp(c("1", "2"), "==", NaN), c(FALSE, FALSE))
})
test_that(".get_col_sel matches column names case-insensitively, else NULL", {
  df <- data.frame(AMT = c(10, 0), TIME = c(0, 1))
  expect_identical(ferx:::.get_col_sel(df, "amt"), c(10, 0))
  expect_identical(ferx:::.get_col_sel(df, "time"), c(0, 1))
  expect_null(ferx:::.get_col_sel(df, "dv"))
})

# ---------------------------------------------------------------------------
# ferx_apply_selection(model = ) applies the model's [data] column map
# (ferx-r #405 review)
# ---------------------------------------------------------------------------

# Warfarin with TIME and ID renamed, and a model mapping them back. `extra` is
# appended to the model (a [data_selection] block, say).
mapped_sel_warfarin <- function(extra = character(0), env = parent.frame()) {
  d <- example_rows()
  names(d)[names(d) == "TIME"] <- "TAFD"
  names(d)[names(d) == "ID"]   <- "SUBJ"
  csv <- normalizePath(write_nonmem_csv(d, env))
  model <- model_with_lines(
    c("[data]", paste0("  path = ", csv), "  TIME = TAFD", "  ID = SUBJ", "",
      extra), env
  )
  list(model = model, data = csv)
}

test_that("ferx_apply_selection(model = ) evaluates filters on mapped columns", {
  ex <- ferx_example("warfarin")
  mapped <- mapped_sel_warfarin()

  plain <- ferx_apply_selection(ex$data, ignore = "TIME > 24",
                                ignore_ids = 1)
  via_map <- ferx_apply_selection(mapped$data, ignore = "TIME > 24",
                                  ignore_ids = 1, model = mapped$model)

  expect_identical(attr(via_map, "exclusions"), attr(plain, "exclusions"))
  expect_identical(nrow(via_map), nrow(plain))
  # The returned rows keep the dataset's own headers.
  expect_true(all(c("TAFD", "SUBJ") %in% names(via_map)))
  expect_false("TIME" %in% names(via_map))

  # A ferx_model is accepted too.
  expect_identical(
    attr(ferx_apply_selection(mapped$data, ignore = "TIME > 24",
                              model = ferx_model(mapped$data, mapped$model)),
         "exclusions")$n_obs_excluded,
    attr(ferx_apply_selection(ex$data, ignore = "TIME > 24"),
         "exclusions")$n_obs_excluded
  )

  # Without the model, TIME matches no column and nothing is excluded.
  unmapped <- ferx_apply_selection(mapped$data, ignore = "TIME > 24")
  expect_identical(nrow(unmapped), nrow(example_rows()))
})

test_that("ferx_apply_selection(model = ) rejects a model that is not a file", {
  ex <- ferx_example("warfarin")
  expect_error(
    ferx_apply_selection(ex$data, ignore = "TIME > 24", model = 1),
    "`model` must be"
  )
})

test_that("the mapped preview agrees with the engine's exclusions, and a fit replays them", {
  skip_on_cran()
  mapped <- mapped_sel_warfarin(c("[data_selection]", "  ignore = TIME > 24"))
  # A 5-iteration fit: its convergence warnings are not the point here.
  fit <- suppressWarnings(
    ferx_fit(mapped$model, mapped$data, method = "foce", verbose = FALSE,
             covariance = FALSE, settings = list(maxiter = 5L))
  )
  # The block's clause is not restated: `model =` applies it (#794).
  preview <- attr(
    ferx_apply_selection(mapped$data, model = mapped$model),
    "exclusions"
  )

  expect_gt(fit$exclusions$n_obs_excluded, 0L)
  for (f in c("n_obs_excluded", "n_dose_excluded", "n_other_excluded")) {
    expect_equal(preview[[f]], fit$exclusions[[f]], info = f)
  }

  # ferx_apply_selection(fit) replays the fired rule through the fit's model.
  replayed <- ferx_apply_selection(fit, excluded = TRUE)
  expect_equal(nrow(replayed),
               fit$exclusions$n_obs_excluded + fit$exclusions$n_dose_excluded +
                 fit$exclusions$n_other_excluded)
  expect_true("TAFD" %in% names(replayed))
})

# ---------------------------------------------------------------------------
# A [data] source resolves by the engine's column rule (ferx-r #851, ferx-core
# #3530): the header spelt as written, else the single header it is the
# all-upper- or all-lower-case spelling of; two such headers are ambiguous.
# ---------------------------------------------------------------------------

map851 <- function(actual, target = "XBW") {
  data.frame(target = target, actual = actual, stringsAsFactors = FALSE)
}

# Both header orders: the old first-hit fold renamed `bW` for `Bw` over
# `bW,Bw`, so that order fails without the fix.
for (headers in list(c("bW", "Bw"), c("Bw", "bW"))) {
  test_that(sprintf("headers %s: `XBW = Bw` renames the header spelt Bw (#851)",
                    paste(headers, collapse = ",")), {
    df <- stats::setNames(data.frame(1:2, 3:4), headers)
    out <- ferx:::.ferx_apply_column_map(df, map851("Bw"))
    expect_identical(out$XBW, df$Bw)
    expect_identical(out$bW, df$bW)
    expect_setequal(names(out), c("XBW", "bW"))
  })
}

test_that("a source two headers match by case alone is refused (#851)", {
  df <- data.frame(Bw = 1:2, bW = 3:4)
  expect_error(ferx:::.ferx_apply_column_map(df, map851("BW")),
               "E_DATA_AMBIGUOUS_COLUMN: [data]: mapped column `BW` (renamed to `XBW`)",
               fixed = TRUE)
})

test_that("a mixed-case source no longer reads a lone differently cased header (#851)", {
  # `Bw` is neither `BW`'s all-upper nor all-lower spelling: not found, and
  # skipped (the fit reports it), so no column is renamed.
  df <- data.frame(BW = 1:2, ID = 1:2)
  expect_identical(ferx:::.ferx_apply_column_map(df, map851("Bw")), df)
  # An all-upper / all-lower source still reads its one header.
  expect_identical(names(ferx:::.ferx_apply_column_map(df, map851("bw"))),
                   c("XBW", "ID"))
  expect_identical(
    names(ferx:::.ferx_apply_column_map(data.frame(bw = 1:2), map851("BW"))),
    "XBW"
  )
})

# Warfarin with case-twin covariates `bW` and `Bw` (different values), a
# model mapping `XBW = <source>` and ignoring on XBW.
twin851_case <- function(headers, source, env = parent.frame()) {
  d <- example_rows()
  for (i in seq_along(headers)) {
    d[[headers[[i]]]] <- ifelse(d$ID %% (i + 1L) == 0L, 40, 20)
  }
  csv <- normalizePath(write_nonmem_csv(d, env))
  model <- model_with_lines(
    c("[data]", paste0("  path = ", csv), paste0("  XBW = ", source), "",
      "[data_selection]", "  ignore = XBW >= 30"), env
  )
  list(model = model, data = csv, rows = d)
}

for (headers in list(c("bW", "Bw"), c("Bw", "bW"))) {
  test_that(sprintf("headers %s: the preview reads the fit's [data] source (#851)",
                    paste(headers, collapse = ",")), {
    skip_on_cran()
    case <- twin851_case(headers, "Bw")
    fit <- suppressWarnings(
      ferx_fit(case$model, case$data, method = "foce", verbose = FALSE,
               covariance = FALSE, settings = list(maxiter = 2L))
    )
    preview <- ferx_apply_selection(case$data, model = case$model)
    expect_identical(attr(preview, "exclusions"), fit$exclusions)
    # `Bw`'s values decided it, not `bW`'s.
    expect_identical(nrow(preview), sum(case$rows$Bw < 30))
    expect_false(sum(case$rows$Bw < 30) == sum(case$rows$bW < 30))
  })
}

# Record columns (ID, TIME, ...) read by the engine's record-column rule
# (core #3529): any casing of one header reads; case twins are refused, even
# when no clause reads them (#852 review, 2).
twin_record_data <- function(extra, env = parent.frame()) {
  d <- example_rows()
  d[[extra]] <- d[[toupper(extra)]] + 100
  normalizePath(write_nonmem_csv(d, env))
}

test_that("record-column case twins are refused by the preview as by the fit (#852)", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  data <- twin_record_data("time")
  expect_error(ferx_apply_selection(data, ignore = "TIME > 24"),
               "E_DATA_AMBIGUOUS_RECORD_COLUMN", fixed = TRUE)
  expect_error(
    suppressWarnings(ferx_fit(ex$model, data, method = "foce", verbose = FALSE,
                              covariance = FALSE, settings = list(maxiter = 2L),
                              ignore = "TIME > 24")),
    "E_DATA_AMBIGUOUS_RECORD_COLUMN", fixed = TRUE
  )
  # Refused whatever the clause reads, and with no clause at all.
  dv_twins <- twin_record_data("dv")
  expect_error(ferx_apply_selection(dv_twins, ignore = "TIME > 24"),
               "E_DATA_AMBIGUOUS_RECORD_COLUMN", fixed = TRUE)
  expect_error(ferx_apply_selection(dv_twins),
               "E_DATA_AMBIGUOUS_RECORD_COLUMN", fixed = TRUE)
})

test_that("a lone record column of any casing still reads (#852)", {
  d <- example_rows()
  names(d)[names(d) == "TIME"] <- "Time"
  data <- normalizePath(write_nonmem_csv(d))
  expect_identical(nrow(ferx_apply_selection(data, ignore = "TIME > 24")),
                   sum(!(d$Time > 24)))
})

test_that("an ambiguous [data] source is refused by the preview as by the fit (#851)", {
  skip_on_cran()
  case <- twin851_case(c("Bw", "bW"), "BW")
  expect_error(ferx_apply_selection(case$data, model = case$model),
               "E_DATA_AMBIGUOUS_COLUMN", fixed = TRUE)
  expect_error(
    suppressWarnings(ferx_fit(case$model, case$data, method = "foce",
                              verbose = FALSE, covariance = FALSE,
                              settings = list(maxiter = 2L))),
    "E_DATA_AMBIGUOUS_COLUMN", fixed = TRUE
  )
})

# ---------------------------------------------------------------------------
# ferx_apply_selection(model = ) applies the model's [data_selection] block
# (ferx-r #794)
# ---------------------------------------------------------------------------

ferx_rust_model_data_selection <-
  getFromNamespace("ferx_rust_model_data_selection", "ferx")

# A 2-iteration fit: only its exclusions and call settings are read.
sel794_fit <- function(model, data, ...) {
  suppressWarnings(
    ferx_fit(model, data, method = "foce", verbose = FALSE,
             covariance = FALSE, settings = list(maxiter = 2L), ...)
  )
}

test_that("model = applies the block: the preview keeps the fit's records (path)", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  sel <- ferx_apply_selection(ex$data, model = ex$model)
  ex_fit <- sel794_fit(ex$model, ex$data)$exclusions
  expect_identical(nrow(sel), 118L)
  expect_identical(
    nrow(sel),
    as.integer(ex_fit$n_records_total - ex_fit$n_obs_excluded -
                 ex_fit$n_dose_excluded - ex_fit$n_other_excluded)
  )
  expect_identical(attr(sel, "exclusions"), ex_fit)
  # The block's clause is recorded on the ferx_data.
  expect_identical(attr(sel, "ignore"), "DV < 1.0")
})

test_that("model = applies the block: the preview keeps the fit's records (data.frame)", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  df  <- utils::read.csv(ex$data, na.strings = ".")
  sel <- ferx_apply_selection(df, model = ex$model)
  expect_identical(nrow(sel), 118L)
  expect_identical(attr(sel, "exclusions"), sel794_fit(ex$model, df)$exclusions)
})

test_that("model = with excluded = TRUE returns the block's excluded rows", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  out <- ferx_apply_selection(ex$data, model = ex$model, excluded = TRUE)
  expect_identical(nrow(out), 2L)
  expect_identical(unique(out$.exclude_reason),
                   sel794_fit(ex$model, ex$data)$exclusions$fired_ignore)
})

test_that("a quoted block value is applied in the engine's spelling", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  m  <- model_with_lines(c("[data_selection]", '  ignore = "DV < 1.0"'),
                         environment())
  sel <- ferx_apply_selection(ex$data, model = m)
  expect_identical(nrow(sel), 118L)
  expect_identical(attr(sel, "exclusions"), sel794_fit(m, ex$data)$exclusions)
})

test_that("block clauses go first and fired rules run in first-excluded-row order", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  m  <- model_with_lines(c("[data_selection]", "  ignore = DV < 1.0"),
                         environment())
  sel <- ferx_apply_selection(ex$data, model = m, ignore = "DV < 2",
                              accept = "TIME < 100", ignore_ids = 1)
  fit <- sel794_fit(m, ex$data, ignore = "DV < 2", accept = "TIME < 100",
                    ignore_ids = 1)
  pre <- attr(sel, "exclusions")
  expect_identical(pre$fired_ignore[1L], "ignore_subjects: 1")
  expect_true(all(c("ignore: DV < 1.0", "ignore: DV < 2") %in% pre$fired_ignore))
  expect_identical(pre, fit$exclusions)
})

test_that("fired accept rules run in first-excluded-row order too", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  # Subject 1's first record fails `ID != 1` before any record fails
  # `TIME < 100`, so the engine lists the second clause first.
  acc <- c("TIME < 100", "ID != 1")
  pre <- attr(ferx_apply_selection(ex$data, accept = acc), "exclusions")
  fit <- sel794_fit(ex$model, ex$data, accept = acc)
  expect_identical(pre$fired_accept, c("accept: ID != 1", "accept: TIME < 100"))
  expect_identical(pre, fit$exclusions)
})

test_that("fitting a model = ferx_data does not restate the model's clauses", {
  skip_on_cran()
  ex   <- ferx_example("warfarin_data_selection")
  via  <- sel794_fit(ex$model, ferx_apply_selection(ex$data, model = ex$model))
  base <- sel794_fit(ex$model, ex$data)
  expect_identical(via$call_settings, base$call_settings)
  expect_identical(via$exclusions, base$exclusions)
})

test_that("no block clause kind is restated: ignore, accept and ignore_subjects", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  # One clause of each kind, so each half of the merge's subtraction is live.
  m  <- model_with_lines(
    c("[data_selection]", "  ignore = DV < 1.0", "  accept = TIME < 100",
      "  ignore_subjects = [2]"),
    environment()
  )
  sel <- ferx_apply_selection(ex$data, model = m)
  expect_identical(attr(sel, "accept"), "TIME < 100")
  expect_identical(attr(sel, "ignore_ids"), "2")
  via  <- sel794_fit(m, sel)
  base <- sel794_fit(m, ex$data)
  expect_identical(via$call_settings, base$call_settings)
  expect_identical(via$exclusions, base$exclusions)
})

test_that("a ferx_data built against another model sends the clauses this one lacks", {
  skip_on_cran()
  ex  <- ferx_example("warfarin_data_selection")
  sel <- ferx_apply_selection(ex$data, model = ex$model)
  fit <- sel794_fit(ferx_example("warfarin")$model, sel)
  expect_identical(fit$exclusions$n_obs_excluded, 2L)
  expect_identical(fit$call_settings$ignore, "DV < 1.0")
})

test_that("a model the engine cannot parse is refused by the fit, ferx_data or not", {
  skip_on_cran()
  ex  <- ferx_example("warfarin")
  bad <- model_with_lines(c("[data_selection]", "  ignore = DV <"),
                          environment())
  sel <- ferx_apply_selection(ex$data)
  e_path <- tryCatch(sel794_fit(bad, ex$data), error = identity)
  e_sel  <- tryCatch(sel794_fit(bad, sel), error = identity)
  expect_s3_class(e_path, "error")
  expect_identical(class(e_sel), class(e_path))
  expect_identical(conditionMessage(e_sel), conditionMessage(e_path))
})

test_that("a fit's replay applies its fired rules, not a later block edit", {
  skip_on_cran()
  ex <- ferx_example("warfarin_data_selection")
  m  <- withr::local_tempfile(fileext = ".ferx")
  file.copy(ex$model, m)
  fit <- sel794_fit(m, ex$data)
  cat("  ignore = TIME > 100\n", file = m, append = TRUE)
  expect_true("TIME > 100" %in%
                ferx_rust_model_data_selection(normalizePath(m))$ignore)
  out <- ferx_apply_selection(fit, excluded = TRUE)
  expect_identical(nrow(out), as.integer(fit$exclusions$n_obs_excluded))
})

test_that("a replayed selection of a fit that used ignore_ids can be fitted", {
  skip_on_cran()
  ex <- ferx_example("warfarin")
  f  <- sel794_fit(ex$model, ex$data, ignore_ids = 1, ignore = "TIME > 100")
  r  <- ferx_apply_selection(f)
  expect_identical(attr(r, "ignore"), "TIME > 100")
  expect_identical(attr(r, "ignore_ids"), "1")
  expect_identical(sel794_fit(ex$model, r)$exclusions, f$exclusions)
})

test_that("subject IDs are matched and reported as the file spells them (02 is not 2)", {
  skip_on_cran()
  d <- example_rows()
  d$ID <- as.character(d$ID)
  d$ID[d$ID == "2"] <- "02"
  csv <- write_nonmem_csv(d, environment())
  ex  <- ferx_example("warfarin")

  # Call-time ignore_ids.
  fit <- sel794_fit(ex$model, csv, ignore_ids = "02")
  expect_gt(fit$exclusions$n_obs_excluded, 0L)
  expect_identical(fit$exclusions$excluded_subject_ids, "02")
  pre <- ferx_apply_selection(csv, ignore_ids = "02")
  expect_identical(attr(pre, "exclusions"), fit$exclusions)

  # A block's ignore_subjects, through model =.
  m <- model_with_lines(c("[data_selection]", "  ignore_subjects = [02]"),
                        environment())
  expect_identical(
    attr(ferx_apply_selection(csv, model = m), "exclusions"),
    sel794_fit(m, csv)$exclusions
  )

  # The replay of the fit, and a refit of it.
  out <- ferx_apply_selection(fit, excluded = TRUE)
  expect_identical(nrow(out), as.integer(fit$exclusions$n_obs_excluded +
                                           fit$exclusions$n_dose_excluded +
                                           fit$exclusions$n_other_excluded))
  expect_identical(sel794_fit(ex$model, ferx_apply_selection(fit))$exclusions,
                   fit$exclusions)

  # A space-padded ID field: the engine trims it, so ` 2` is subject `2`
  # (#795 review, round 2).
  lines <- readLines(write_nonmem_csv(example_rows(), environment()))
  padded <- withr::local_tempfile(fileext = ".csv")
  writeLines(c(lines[1L], paste0(" ", lines[-1L])), padded)
  pfit <- sel794_fit(ex$model, padded, ignore_ids = "2")
  expect_gt(pfit$exclusions$n_obs_excluded, 0L)
  expect_identical(
    attr(ferx_apply_selection(padded, ignore_ids = "2"), "exclusions"),
    pfit$exclusions
  )
  expect_identical(nrow(ferx_apply_selection(pfit, excluded = TRUE)),
                   as.integer(pfit$exclusions$n_obs_excluded +
                                pfit$exclusions$n_dose_excluded +
                                pfit$exclusions$n_other_excluded))
  afit <- sel794_fit(ex$model, padded, accept = "ID != 3")
  expect_identical(afit$exclusions$excluded_subject_ids, "3")
  expect_identical(
    attr(ferx_apply_selection(padded, accept = "ID != 3"), "exclusions"),
    afit$exclusions
  )
})

test_that("ferx_rust_model_data_selection returns the block in the engine's spelling", {
  m <- model_with_lines(
    c("[data_selection]", '  ignore = "DV < 1.0"',
      "  accept = BW >= 30 && BW < 48", '  ignore_subjects = [3, "A"]'),
    environment()
  )
  s <- ferx_rust_model_data_selection(normalizePath(m))
  expect_identical(s$ignore, "DV < 1.0")
  expect_identical(s$accept, "BW >= 30 && BW < 48")
  expect_identical(s$ignore_subjects, c("3", "A"))

  none <- ferx_rust_model_data_selection(
    normalizePath(ferx_example("warfarin")$model))
  expect_identical(none,
                   list(ignore = character(0), accept = character(0),
                        ignore_subjects = character(0)))
})

# ---------------------------------------------------------------------------
# Covariate columns read by ferx-core's column rule (#846, core #3493)
# ---------------------------------------------------------------------------

# Warfarin with covariate columns `cols`, each a different subject-level
# pattern, so a read of the wrong one excludes different records.
case_sel_data <- function(cols, env = parent.frame()) {
  d <- example_rows()
  for (i in seq_along(cols)) {
    d[[cols[[i]]]] <- ifelse(d$ID %% (i + 1L) == 0L, 40, 20)
  }
  normalizePath(write_nonmem_csv(d, env))
}

# The preview's exclusions, and the fit's on the same data and condition.
case_sel_pair <- function(data, ignore) {
  ex <- ferx_example("warfarin")
  list(preview = attr(ferx_apply_selection(data, ignore = ignore), "exclusions"),
       fit = sel794_fit(ex$model, data, ignore = ignore)$exclusions)
}

# Both header orders: the old first-match rule read the first header for both
# conditions, so c("bw", "BW") fails without the fix on "BW >= 30" and
# c("BW", "bw") on "bw >= 30".
for (headers in list(c("BW", "bw"), c("bw", "BW"))) {
  test_that(sprintf("headers %s: each condition reads the header spelt as written (#846)",
                    paste(headers, collapse = ",")), {
    skip_on_cran()
    data <- case_sel_data(headers)
    upper <- case_sel_pair(data, "BW >= 30")
    lower <- case_sel_pair(data, "bw >= 30")
    expect_identical(upper$preview, upper$fit)
    expect_identical(lower$preview, lower$fit)
    d <- utils::read.csv(data, na.strings = ".")
    expect_identical(nrow(ferx_apply_selection(data, ignore = "BW >= 30")),
                     sum(d$BW < 30))
    expect_identical(nrow(ferx_apply_selection(data, ignore = "bw >= 30")),
                     sum(d$bw < 30))
    # The two columns differ, so reading the same one for both would not.
    expect_false(sum(d$BW < 30) == sum(d$bw < 30))
  })
}

test_that("an all-upper or all-lower name reads its single case variant (#846)", {
  skip_on_cran()
  data <- case_sel_data("bw")
  pair <- case_sel_pair(data, "BW >= 30")
  expect_identical(pair$preview, pair$fit)
  expect_gt(pair$preview$n_obs_excluded, 0)
})

test_that("a mixed-case name reads only its own spelling, else warns absent (#846)", {
  skip_on_cran()
  data <- case_sel_data("BW")
  expect_warning(
    sel <- ferx_apply_selection(data, ignore = "Bw >= 30"),
    "W_FILTER_COLUMN_ABSENT: data-selection filter references column(s) not found in the data: Bw.",
    fixed = TRUE
  )
  ex <- ferx_example("warfarin")
  fit <- sel794_fit(ex$model, data, ignore = "Bw >= 30")
  expect_true(any(startsWith(fit$warnings, "W_FILTER_COLUMN_ABSENT") &
                    grepl("not found in the data: Bw.", fit$warnings, fixed = TRUE)))
  expect_identical(attr(sel, "exclusions"), fit$exclusions)
  expect_identical(nrow(sel), nrow(utils::read.csv(data)))
})

for (headers in list(c("Bw", "bW"), c("bW", "Bw"))) {
  test_that(sprintf("headers %s: two headers matching BW only by case are refused (#846)",
                    paste(headers, collapse = ",")), {
    skip_on_cran()
    data <- case_sel_data(headers)
    ex <- ferx_example("warfarin")
    expect_error(ferx_apply_selection(data, ignore = "BW >= 30"),
                 "E_FILTER_AMBIGUOUS_COLUMN", fixed = TRUE)
    expect_error(sel794_fit(ex$model, data, ignore = "BW >= 30"),
                 "E_FILTER_AMBIGUOUS_COLUMN", fixed = TRUE)
    # Refused whether or not the clause would fire.
    expect_error(ferx_apply_selection(data, accept = "BW < 1000"),
                 "E_FILTER_AMBIGUOUS_COLUMN", fixed = TRUE)
  })
}

test_that("standard columns stay case-insensitive (#846)", {
  skip_on_cran()
  data <- case_sel_data(character(0))
  upper <- case_sel_pair(data, "TIME > 24")
  lower <- case_sel_pair(data, "time > 24")
  # A mixed-case spelling, which the covariate rule would read only from a
  # `Time` header: a standard column reads `TIME` in any case (#847 review, 2).
  mixed <- case_sel_pair(data, "Time > 24")
  expect_identical(upper$preview, upper$fit)
  expect_gt(upper$preview$n_obs_excluded, 0)
  for (other in list(lower, mixed)) {
    expect_identical(other$preview$n_obs_excluded, upper$preview$n_obs_excluded)
    expect_identical(other$fit$n_obs_excluded, upper$fit$n_obs_excluded)
  }
  # A standard column the data does not have is not reported absent: the
  # engine reads its default (`SS` false), so nothing is excluded either way.
  expect_no_warning(ss <- case_sel_pair(data, "SS == 1"))
  expect_equal(ss$preview$n_obs_excluded, 0)
  expect_equal(ss$fit$n_obs_excluded, 0)
})

# A standard column the data does not have reads the engine reader's default,
# so a condition on it fires on every record where the default matches. Each
# condition is paired with `TIME > 24`, so it excludes some observations but
# not all of them (#847 review, 3). Before the fix the preview excluded none.
absent_standard_cases <- list(
  SS   = "SS == 0 && TIME > 24",
  MDV  = "MDV == 0 && TIME > 24",
  CENS = "CENS == 0 && TIME > 24",
  CMT  = "CMT == 1 && TIME > 24",
  # Inferred from AMT: the observations have none, so they read EVID 0.
  EVID = "EVID == 0 && TIME > 24"
)
for (col in names(absent_standard_cases)) {
  test_that(sprintf("a condition on an absent %s reads the engine's default (#847)", col), {
    skip_on_cran()
    d <- example_rows()
    d[[col]] <- NULL
    data <- normalizePath(write_nonmem_csv(d))
    pair <- case_sel_pair(data, absent_standard_cases[[col]])
    expect_identical(pair$preview, pair$fit)
    expect_gt(pair$preview$n_obs_excluded, 0)
  })
}
