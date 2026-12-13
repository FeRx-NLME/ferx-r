# Format the structural display string from a model_structure list.
# Combines the optional type label with the population parameter (theta) names.
# A theta block is named once with its coefficient count, whatever its size
# (#538): the glue's rule, shared by print.ferx_fit() and print(summary(fit)).
# The names arrive as a list after a .fitrx round trip; flatten first.
# `profiled_blocks` is the fit's (ferx-core #1065), marking those blocks
# `profiled`; empty for a model that has not been fitted.
.ferx_format_structural <- function(ms, profiled_blocks = character()) {
  theta_names <- as.character(unlist(ms$theta_names, use.names = FALSE))
  theta_str <- if (length(theta_names) > 0L)
    paste(ferx_rust_structural_theta_labels(
      theta_names, as.character(profiled_blocks %||% character())
    ), collapse = ", ")
  else
    NULL
  if (!is.null(ms$model_type) && !is.null(theta_str))
    sprintf("%s  (%s)", ms$model_type, theta_str)
  else if (!is.null(ms$model_type))
    ms$model_type
  else if (!is.null(theta_str))
    theta_str
  else
    "unknown"
}

# Normalise the sample-size-weighted IOV vectors (ferx-core #1031) that come
# off the FFI list or a .fitrx bundle. The engine leaves both empty unless some
# kappa declares `weight = <expr>`, so an ordinary IOV model keeps NULL here.
# When present they are padded/truncated to one entry per kappa and named by
# kappa_names, with NA marking an unweighted kappa in a model where some other
# kappa is weighted. Returns list(kappa_weights = , kappa_weight_typical = ).
.ferx_name_kappa_weights <- function(weights, typical, kappa_names, n_kappa) {
  none <- list(kappa_weights = NULL, kappa_weight_typical = NULL)
  if (is.null(weights) || length(weights) == 0L || n_kappa < 1L) return(none)
  w <- as.character(weights)
  w[!nzchar(w)] <- NA_character_
  if (all(is.na(w))) return(none)
  length(w) <- n_kappa
  tv <- suppressWarnings(as.numeric(typical %||% numeric(0)))
  length(tv) <- n_kappa
  if (!is.null(kappa_names) && length(kappa_names) == n_kappa) {
    names(w) <- kappa_names
    names(tv) <- kappa_names
  }
  list(kappa_weights = w, kappa_weight_typical = tv)
}

# The scale each kappa enters its parameter on (ferx-core #1643), named by
# kappa_names. The engine keeps the vector parallel to kappa_names; a fit or a
# bundle from before #1643 has none, and gets character(0), which every reader
# takes as "unknown" and prints the log-normal CV% it always printed.
.ferx_name_kappa_param_types <- function(types, kappa_names, n_kappa) {
  types <- as.character(unlist(types, use.names = FALSE) %||% character())
  if (n_kappa == 0L || length(types) != n_kappa) return(character())
  if (length(kappa_names) == n_kappa) names(types) <- kappa_names
  types
}

# The level each kappa is drawn at on a model with nested levels (ferx-core
# #1082: `kappa K_ST ... at STUDY` gives "STUDY"), named by kappa_names. The
# engine leaves the vector empty on every other model, a single `level`
# included, and so does a bundle written before #1082 PR4: NULL then, which
# prints no level.
.ferx_name_kappa_levels <- function(levels, kappa_names, n_kappa) {
  levels <- as.character(unlist(levels, use.names = FALSE) %||% character())
  if (n_kappa == 0L || length(levels) != n_kappa) return(NULL)
  if (length(kappa_names) == n_kappa) names(levels) <- kappa_names
  levels
}

# SIR 95% intervals for the IOV kappa variances (ferx-core #1705), from the
# flat [lo1, hi1, lo2, hi2, ...] vector the FFI list carries or the
# [[lo, hi], ...] pair list a .fitrx bundle does (`bundle = TRUE`), as the
# (n_kappa, 2) lower/upper matrix the other sir_ci_* fields are. One row per
# kappa, labelled as .ferx_kappa_labels() labels it. NULL when the model has
# no kappa, SIR did not run, or the bundle predates #1705; an error for a
# malformed vector (.ferx_sir_ci_flat()).
.ferx_sir_ci_kappa <- function(v, kappa_names, bundle = FALSE) {
  v <- .ferx_sir_ci_flat(v, if (bundle) "sir.ci_kappa" else "sir_ci_kappa", bundle)
  if (length(v) == 0L) return(NULL)
  m <- matrix(v, ncol = 2L, byrow = TRUE)
  dimnames(m) <- list(.ferx_kappa_labels(kappa_names, nrow(m)), c("lower", "upper"))
  m
}

# One SIR interval field as the flat [lo1, hi1, lo2, hi2, ...] numeric vector,
# or numeric() when it is empty. The FFI list carries that vector already; a
# .fitrx bundle carries one [lo, hi] array per row, which must be exactly two
# cells of one number each (#557): `unlist()` would otherwise drop a `null`
# cell (a NaN written as JSON) and shift every later row, and an odd count
# would leave no row structure at all. Anything else is refused, naming
# `field`, never dropped or reshaped.
.ferx_sir_ci_flat <- function(v, field, bundle = FALSE) {
  if (length(v) == 0L) return(numeric())
  pair_ok <- function(p) {
    length(p) == 2L && all(lengths(p) == 1L) && is.numeric(unlist(p, use.names = FALSE))
  }
  ok <- if (is.list(v)) all(vapply(v, pair_ok, NA)) else is.numeric(v) && length(v) %% 2L == 0L
  if (!ok) {
    if (bundle) {
      stop("fit.json: `", field, "` is not a list of [lower, upper] number ",
           "pairs; the bundle is corrupt.", call. = FALSE)
    }
    stop("`", field, "` is not a [lower, upper] number pair per row (got ",
         length(unlist(v, use.names = FALSE)), " values).", call. = FALSE)
  }
  as.numeric(unlist(v, use.names = FALSE))
}

# The OMEGA_IOV rows print.ferx_fit() prints: ferx-core's own formatter
# (format_kappa_rows_from, ferx-core #1825) over this fit's fields, so the
# rows, their CV%/SD notes, the weighted-kappa weight line and the
# covariance-status gate are the engine console's, not an R copy of them
# (#470). A character vector, one element per row; empty when there is no IOV.
# `ascii` spells the formatter's arrow and kappa glyphs in ASCII, for a console
# that cannot print UTF-8.
.ferx_kappa_rows <- function(fit, ascii = !isTRUE(l10n_info()[["UTF-8"]])) {
  m <- fit$omega_iov
  if (is.null(m)) return(character())
  if (is.null(dim(m))) m <- matrix(m, 1L, 1L)
  types <- as.character(fit$kappa_param_types %||% character())
  status <- fit$covariance_status %||% "not_requested"
  .ferx_check_row_fields(types, "kappa_param_types", nrow(m), "omega_iov", status)
  rows <- ferx_rust_kappa_rows(
    as.numeric(m), nrow(m),
    .ferx_kappa_labels(fit$kappa_names, nrow(m)),
    if (is.null(fit$kappa_fixed)) NULL else as.logical(fit$kappa_fixed),
    # A kappa held at the guard (ferx-core #2797) prints `N/A`.
    .ferx_se_masked(fit, "kappa", fit$se_kappa, nrow(m)),
    types,
    if (is.null(fit$kappa_weights)) NULL else as.character(fit$kappa_weights),
    if (is.null(fit$kappa_weight_typical)) NULL else as.numeric(fit$kappa_weight_typical),
    as.character(fit$kappa_levels %||% character()),
    as.character(status),
    ascii
  )
  strsplit(rows, "\n", fixed = TRUE)[[1L]]
}

# The OMEGA rows print.ferx_fit() prints: ferx-core's own formatter
# (format_omega_rows_from, ferx-core #1859) over this fit's fields, so the
# rows - the exact log-normal CV%, the SD on an additive or logit ETA's scale,
# `NAME [FIX] ... SE = ---`, and no CV%/SD after a failed or SIR-fallback
# covariance step - are the engine console's and the KAPPA rows' under them,
# not an R copy (#543). The scale tag, the spread at the linked theta and
# `[initial specified as SD]` are the formatter's options, switched on in the
# glue. A character vector, one element per diagonal row; empty for a
# fixed-effects-only fit. Off-diagonal correlations stay in print.ferx_fit().
.ferx_omega_rows <- function(fit) {
  m <- fit$omega
  if (is.null(m)) return(character())
  if (is.null(dim(m))) m <- matrix(m, 1L, 1L)
  n <- nrow(m)
  if (n == 0L) return(character())
  # NULL or empty (a fit from before ferx-core #1643): every ETA's scale is
  # unknown, so each prints the log-normal CV% with no scale tag.
  types <- as.character(fit$eta_param_types %||% character())
  status <- fit$covariance_status %||% "not_requested"
  .ferx_check_row_fields(types, "eta_param_types", n, "omega", status, na_ok = TRUE)
  # Each ETA's linked theta (by name, as the engine resolved it), with its
  # estimate and transform looked up in this fit's theta vector.
  linked <- as.character(fit$eta_linked_theta %||% character())
  if (length(linked) != n) linked <- rep(NA_character_, n)
  idx <- match(linked, names(fit$theta))
  idx[is.na(linked) | !nzchar(linked)] <- NA_integer_
  tf <- as.character(fit$theta_transforms %||% character())
  rows <- ferx_rust_omega_rows(
    as.numeric(m), n,
    .ferx_eta_labels(fit$eta_names, n),
    if (is.null(fit$omega_fixed)) NULL else as.logical(fit$omega_fixed),
    # An ETA variance held at the guard (ferx-core #2797) prints `N/A`.
    .ferx_se_masked(fit, "omega", fit$se_omega, n,
                    function(i) .omega_se_slot(fit$se_omega, n, i)),
    types,
    if (is.null(fit$omega_init_as_sd)) NULL else as.logical(fit$omega_init_as_sd),
    ifelse(is.na(idx), NA_character_, linked),
    as.numeric(unname(fit$theta))[idx],
    if (length(tf) == length(fit$theta)) tf[idx] else rep(NA_character_, n),
    as.character(status)
  )
  strsplit(rows, "\n", fixed = TRUE)[[1L]]
}

# The off-diagonal pairs print.ferx_fit()'s `--- Correlations ---` blocks
# report, under the OMEGA rows and a block_kappa's KAPPA rows: ferx-core's own
# offdiag_corrs (ferx-core #2231), so which pairs are reported (|cov| > 1e-15,
# row-major lower triangle) and each one's correlation (the param_corr entry,
# else cov / sqrt(var_i * var_j), 0 when a variance is not positive) are the
# engine console's, not an R copy (#547). The lines themselves keep R's label
# convention, so they are formatted by the caller. A data frame with one row
# per pair: i, j (1-based, j < i), cov, corr, and param_corr (TRUE when corr
# came from the param_corr matrix, FALSE for the fallback).
.ferx_offdiag_corrs <- function(m, param_corr = NULL) {
  if (is.null(dim(m))) m <- matrix(m, 1L, 1L)
  if (!is.null(param_corr)) {
    param_corr <- as.matrix(param_corr)
    storage.mode(param_corr) <- "double"
  }
  out <- ferx_rust_offdiag_corrs(as.numeric(m), nrow(m), param_corr)
  as.data.frame(out, stringsAsFactors = FALSE)
}

# The label of each parameter in output: its declared name, or its entry in
# `fallback` (AGENTS.md, Output Label Convention) when the fit carries no
# names, the wrong number of them, or an empty / NA one. The one rule every
# label helper below applies, element by element (#557).
.ferx_param_labels <- function(names, fallback) {
  if (length(names) != length(fallback)) return(fallback)
  out <- as.character(names)
  bad <- is.na(out) | !nzchar(out)
  out[bad] <- fallback[bad]
  out
}

# The label of each of `n` ETAs: OMEGA(i,i) when its name is missing.
.ferx_eta_labels <- function(eta_names, n) {
  .ferx_param_labels(eta_names, sprintf("OMEGA(%d,%d)", seq_len(n), seq_len(n)))
}

# SIR 95% intervals for theta, omega and sigma, from the flat
# [lo1, hi1, lo2, hi2, ...] vectors the FFI list carries or the [[lo, hi], ...]
# pair lists a .fitrx bundle does (`bundle = TRUE`), as (n, 2) lower/upper
# matrices. Rows follow the output label convention (AGENTS.md): the bare
# declared name, THETA<i> / OMEGA(i,i) / SIGMA(i) for each one missing
# (.ferx_param_labels()). One rule for ferx_fit(), ferx_sir() and
# ferx_load_fit() (#482). NULL for an empty vector; an error for a malformed
# one (.ferx_sir_ci_flat()).
.ferx_sir_ci_matrices <- function(ci_theta, ci_omega, ci_sigma,
                                  theta_names, eta_names, sigma_names,
                                  bundle = FALSE) {
  reshape <- function(v, field, nms, fallback) {
    v <- .ferx_sir_ci_flat(v, if (bundle) paste0("sir.", field) else paste0("sir_", field), bundle)
    if (length(v) == 0L) return(NULL)
    n <- length(v) %/% 2L
    rn <- .ferx_param_labels(nms, fallback(seq_len(n)))
    matrix(v, ncol = 2L, byrow = TRUE, dimnames = list(rn, c("lower", "upper")))
  }
  list(
    sir_ci_theta = reshape(ci_theta, "ci_theta", theta_names, function(i) paste0("THETA", i)),
    sir_ci_omega = reshape(ci_omega, "ci_omega", eta_names, function(i) paste0("OMEGA(", i, ",", i, ")")),
    sir_ci_sigma = reshape(ci_sigma, "ci_sigma", sigma_names, function(i) paste0("SIGMA(", i, ")"))
  )
}

# The label of each of `n` kappas: KAPPA<i> when its name is missing. The
# rows, the correlations under them, the SHRINKAGE line and sir_ci_kappa all
# read this.
.ferx_kappa_labels <- function(kappa_names, n) {
  .ferx_param_labels(kappa_names, paste0("KAPPA", seq_len(n)))
}

# The fields .ferx_kappa_rows() and .ferx_omega_rows() cannot hand to
# ferx-core's formatters: a `types` vector (the fit field named by
# `types_field`) that is neither empty nor one scale per row of the `n`-row
# matrix `rows_field` (#562: the formatters read a missing scale as
# log-normal, so a short vector printed an additive or logit effect's spread
# as a log-normal CV%), an unknown scale in it, an NA one unless `na_ok`, and
# an NA, empty or unknown covariance status (#545). An empty vector is a fit
# from before ferx-core #1643 and stays readable: every row unknown. Without
# this print() itself aborted with extendr's bare "Must not be NA." or the
# glue's "unknown covariance_status". Refuses with a `ferx_fit_field_error`
# naming the field; `field` carries its name. The known scales and statuses
# come from the glue that reads them, never a copy here (#551).
.ferx_check_row_fields <- function(types, types_field, n, rows_field, status, na_ok = FALSE) {
  .ferx_check_row_count(types, types_field, n, rows_field)
  known_types <- ferx_rust_known_eta_param_types()
  bad <- if (na_ok) !is.na(types) & !types %in% known_types else is.na(types) | !types %in% known_types
  if (any(bad)) {
    .ferx_fit_field_error(types_field, sprintf(
      "fit$%s has %s at position %s; expected one of %s.", types_field,
      paste(ifelse(is.na(types[bad]), "NA", sprintf("\"%s\"", types[bad])), collapse = ", "),
      paste(which(bad), collapse = ", "), paste(known_types, collapse = ", ")
    ))
  }
  # The glue reads a status in any case, underscores optional (a loaded
  # .fitrx spells it in CamelCase); compare the same way.
  status_key <- function(x) tolower(gsub("_", "", as.character(x), fixed = TRUE))
  known_status <- ferx_rust_known_covariance_statuses()
  key <- if (length(status) == 1L && !is.na(status)) status_key(status) else NA_character_
  if (is.na(key) || !key %in% status_key(known_status)) {
    .ferx_fit_field_error("covariance_status", sprintf(
      "fit$covariance_status is %s; expected one of %s.",
      if (length(status) == 1L && !is.na(status)) sprintf("\"%s\"", status)
      else paste(deparse(status), collapse = ""),
      paste(known_status, collapse = ", ")
    ))
  }
  invisible(NULL)
}

# The length rule of .ferx_check_row_fields(), on its own: a `types` vector
# (the fit field named by `types_field`) must be empty or carry one entry per
# row of the `n`-row matrix `rows_field`. Also applied by
# .ferx_compute_estimates() to its `scale` column (#566), so the estimates
# table and print() accept and refuse the same fits.
.ferx_check_row_count <- function(types, types_field, n, rows_field) {
  if (length(types) > 0L && length(types) != n) {
    .ferx_fit_field_error(types_field, sprintf(
      "fit$%s has %d %s; expected %d, one per row of fit$%s, or none.",
      types_field, length(types), ngettext(length(types), "entry", "entries"),
      n, rows_field
    ))
  }
  invisible(NULL)
}

# Stop with a `ferx_fit_field_error`: a field of a fit object that the code
# reading it cannot interpret. `field` names it.
.ferx_fit_field_error <- function(field, message) {
  stop(errorCondition(message, class = "ferx_fit_field_error", field = field,
                      call = NULL))
}

# Kappa labels for a model_structure list, with a sample-size-weighted kappa
# (ferx-core #1031) annotated by its weight expression: `KAPPA_EMAX (weight =
# NARM)`. `iov_weights` is absent (or all NA) for every model that declares no
# weight. `model_structure` is persisted verbatim in interface_extras and read back
# with `simplifyVector = FALSE`, so after a save/load round-trip both vectors
# arrive as *lists* whose NA slots are NULL holes - `is.na()` is FALSE for
# those and `as.character(NULL)` is "NULL", which would render
# `(weight = NULL)`. Flatten first.
#
# Every surface that reports IOV must go through this, so print.ferx_fit(),
# print.ferx_summary() and ferx_model_inspect() cannot disagree about whether
# a model is weighted. Returns character(0) for a model with no IOV.
.ferx_iov_labels <- function(ms) {
  iov_lbl <- as.character(.fitrx_unwrap_opt_chr_vec(ms$iov) %||% character())
  wts <- as.character(.fitrx_unwrap_opt_chr_vec(ms$iov_weights) %||% character())
  if (length(iov_lbl) > 0L && length(wts) == length(iov_lbl)) {
    has_w <- !is.na(wts) & nzchar(wts)
    iov_lbl[has_w] <- sprintf("%s (weight = %s)", iov_lbl[has_w], wts[has_w])
  }
  iov_lbl
}

# Print the structural detail lines (Structural / IIV / IOV / Residual). An
# endpoint-only model has no residual error, so no Residual line (#790).
# The caller is responsible for any preceding header line.
.ferx_print_structure <- function(ms, profiled_blocks = character()) {
  cat(sprintf("  Structural:  %s\n", .ferx_format_structural(ms, profiled_blocks)))
  cat(sprintf("  IIV:         %s\n",
    if (length(ms$iiv) > 0L) paste(ms$iiv, collapse = ", ") else "none"))
  iov_lbl <- .ferx_iov_labels(ms)
  cat(sprintf("  IOV:         %s\n",
    if (length(iov_lbl) > 0L) paste(iov_lbl, collapse = ", ") else "none"))
  if (!is.null(ms$residual)) cat(sprintf("  Residual:    %s\n", ms$residual))
  invisible(NULL)
}

# Assemble the structured-warning data frame for a fit result. Core supplies
# the severity/category/message triples it classified (parallel vectors on the
# raw FFI list); the R side appends only diagnostics it computes itself and
# that core never sees: the condition-number flag and the per-ETA Shapiro-Wilk
# normality flags. Returns a data frame with columns severity, category,
# message - always a data frame (zero rows when there are no warnings).
.ferx_assemble_structured_warnings <- function(raw, result) {
  df <- data.frame(
    severity      = as.character(raw$warnings_severity      %||% character(0)),
    category      = as.character(raw$warnings_category      %||% character(0)),
    message       = as.character(raw$warnings_message       %||% character(0)),
    source_method = as.character(raw$warnings_source_method %||% character(0)),
    stringsAsFactors = FALSE
  )
  extra <- list()
  # Condition number (NONMEM convention: > 1000 flags ill-conditioning).
  if (.ferx_cn_flagged(result$condition_number)) {
    extra[[length(extra) + 1L]] <- data.frame(
      severity      = "critical",
      category      = "condition_number",
      message       = sprintf(
        "High condition number (%.1f) -- parameter space may be ill-conditioned",
        result$condition_number
      ),
      source_method = "",
      stringsAsFactors = FALSE
    )
  }
  # Per-ETA Shapiro-Wilk normality flags (computed R-side from the EBEs),
  # folded into a single warning that lists every flagged ETA (ferx-core#163).
  nn_msg <- .ferx_eta_normality_warning(result$eta_normality)
  if (!is.null(nn_msg)) {
    extra[[length(extra) + 1L]] <- data.frame(
      severity      = "warning",
      category      = "eta_normality",
      message       = nn_msg,
      source_method = "",
      stringsAsFactors = FALSE
    )
  }
  # Columns asked for in `[output]` that never reached sdtab (#367).
  do_msg <- .ferx_dropped_output_warning(result)
  if (!is.null(do_msg)) {
    extra[[length(extra) + 1L]] <- data.frame(
      severity      = "warning",
      category      = "output",
      message       = do_msg,
      source_method = "",
      stringsAsFactors = FALSE
    )
  }
  if (length(extra) > 0L) {
    extra <- do.call(rbind, extra)
    # A loaded fit's warnings already hold these, classified by message.
    df <- rbind(df[!df$message %in% extra$message, , drop = FALSE], extra)
    rownames(df) <- NULL
  }
  df
}

# Warn about `[output]` columns the fit did not deliver (#367).
#
# The engine refuses an `[output]` name it does not recognise
# (`E_OUTPUT_UNKNOWN_COLUMN`), and its validation pass downgrades a name it
# recognises but cannot write - an eta, or one of the columns sdtab always
# carries - to `W_OUTPUT_DUPLICATE`. That warning is raised by
# `validate_model_file()`, which `fit()` does not run, so on the fitting path
# an eta named in `[output]` was accepted, silently dropped, and never
# mentioned: the requested column was simply absent from `fit$sdtab`. This
# re-derives the finding from what the fit already carries - the model text and
# the delivered sdtab - so the column cannot go missing quietly.
#
# Returns NULL when nothing was dropped, or when the fit carries no model text
# to read the block from.
.ferx_dropped_output_warning <- function(result) {
  txt <- result$model_text
  if (is.null(txt) || length(txt) == 0L || !nzchar(txt[[1L]])) return(NULL)
  lines <- unlist(strsplit(paste(as.character(txt), collapse = "\n"), "\n", fixed = TRUE))
  requested <- .ferx_extract_blocks_from_lines(lines)[["output"]]
  if (is.null(requested) || length(requested) == 0L) return(NULL)
  # Entries are bare names, one or more per line, whitespace-separated.
  requested <- unlist(strsplit(trimws(requested), "[[:space:]]+"))
  requested <- requested[nzchar(requested)]
  if (length(requested) == 0L) return(NULL)

  # No sdtab at all is a different situation from a column missing out of one -
  # say nothing rather than report every declared name as dropped.
  if (!is.data.frame(result$sdtab) || ncol(result$sdtab) == 0L) return(NULL)
  # The engine matches an `[output]` name as written, in all upper case or in
  # all lower case, and refuses any other spelling (ferx-core #3476). A
  # case-insensitive compare covers those three, so a name the engine
  # delivered under another case is not reported as dropped.
  delivered <- tolower(names(result$sdtab))
  # `ROW` is the engine's own column, the data-file row (ferx-core #3591): an
  # `[output] ROW` arrives as that, never as a data column of the name, and the
  # engine's W_OUTPUT_DUPLICATE saying so comes from the validation pass.
  is_row <- toupper(requested) == "ROW"
  dropped <- requested[!(tolower(requested) %in% delivered) & !is_row]
  parts <- character(0)
  if (any(is_row)) {
    parts <- c(parts, paste0(
      "`", requested[is_row][[1L]], "` named in [output] is the data-file row ",
      "ferx writes itself, not a data column of that name; to keep such a ",
      "column, rename it in [data] (e.g. `SRCROW = ROW`) and name the new ",
      "name in [output]"
    ))
  }
  if (length(dropped) == 0L && length(parts) == 0L) return(NULL)

  etas <- tolower(result$eta_names %||% character(0))
  is_eta <- tolower(dropped) %in% etas
  if (any(is_eta)) {
    parts <- c(parts, sprintf(
      "%s named in [output] %s; sdtab holds per-observation rows only, so the declaration was ignored - the per-subject values are in `fit$ebe_etas`",
      paste(sprintf("`%s`", dropped[is_eta]), collapse = ", "),
      if (sum(is_eta) == 1L) "is an ETA estimate" else "are ETA estimates"
    ))
  }
  if (any(!is_eta)) {
    parts <- c(parts, sprintf(
      "%s named in [output] %s not written to sdtab",
      paste(sprintf("`%s`", dropped[!is_eta]), collapse = ", "),
      if (sum(!is_eta) == 1L) "was" else "were"
    ))
  }
  paste0(paste(parts, collapse = "; "), ".")
}

# Fold the per-ETA Shapiro-Wilk flags into a single warning message that lists
# every ETA flagged as possibly non-normal, with its p-value. Returns NULL when
# the normality frame is missing/empty or no ETA is flagged. Firing once instead
# of once per ETA keeps the warnings panel readable (ferx-core#163). The
# explanatory hint (high shrinkage / sparse data, prefer QQ-plots) is attached
# by the eta_normality category guidance in ferx_get_warnings().
.ferx_eta_normality_warning <- function(eta_normality) {
  if (is.null(eta_normality) || !is.data.frame(eta_normality) ||
        nrow(eta_normality) == 0L) {
    return(NULL)
  }
  flagged <- eta_normality[
    !is.na(eta_normality$flag) & nzchar(eta_normality$flag) &
      !is.na(eta_normality$p_val), ,
    drop = FALSE
  ]
  if (nrow(flagged) == 0L) {
    return(NULL)
  }
  parts <- sprintf("%s (p=%.4f)", flagged$eta, flagged$p_val)
  noun <- if (nrow(flagged) == 1L) "ETA" else "ETAs"
  sprintf(
    "Shapiro-Wilk flags possible non-normal distribution for %d %s: %s",
    nrow(flagged), noun, paste(parts, collapse = ", ")
  )
}

# Internal: name the rows and columns of `cov_matrix` with the labels the glue
# ships next to it (`cov_labels`), one per packed coordinate in the engine's
# own order - theta, omega, sigma, IOV kappa, mixture overrides, block_sigma
# rho. R used to rebuild them from counts, which read the kappa segment as
# omega and so dropped every name on an IOV model (#437). The glue walks the
# same template as `cov_fixed`, but with its own copy of the packing order:
# only the length is checked here, so a vector of the wrong length leaves the
# matrix unnamed, while one of the right length in the wrong order would not
# be caught. The end-to-end tests in test-ferx_covariance.R pin the order.
.ferx_cov_dimnames <- function(m, labels) {
  labels <- as.character(unlist(labels, use.names = FALSE))
  if (length(labels) == nrow(m)) rownames(m) <- colnames(m) <- labels
  m
}

# Internal: is entry `i` of a fit's FIX flag vector (`theta_fixed`,
# `omega_fixed`, `sigma_fixed`, `kappa_fixed`) TRUE? The engine reports SE 0
# for a FIX entry, so print() and fit$estimates key on this flag - never on
# SE == 0, which a free parameter also reaches when its covariance step is
# regularized. An absent or short vector (a fit saved before #449) reads as
# not fixed: an unknown flag never claims FIXED, and such a fit shows the SE
# the engine reported.
.ferx_is_fixed <- function(flags, i) {
  length(flags) >= i && isTRUE(as.logical(flags[[i]]))
}

# Internal: is omega element (i, j) held? The engine holds every Cholesky
# element whose row or column belongs to a FIX eta (the parser only accepts
# FIX on a whole block), so an off-diagonal is fixed when either eta is.
.ferx_omega_is_fixed <- function(omega_fixed, i, j) {
  .ferx_is_fixed(omega_fixed, i) || .ferx_is_fixed(omega_fixed, j)
}

# R's condition-number flag: NONMEM's convention, a condition number above
# 1000 flags an ill-conditioned parameter space. ferx-core computes the number
# but raises no warning for it, so the critical `condition_number` row in
# `warnings_structured` is R's own.
.ferx_cn_flagged <- function(cn) {
  !is.null(cn) && length(cn) == 1L && is.finite(cn) && cn > 1000
}

# The critical warning categories R raises itself and the engine's
# `FitResult::status()` therefore never sees: today only the condition-number
# flag. Drop an entry once ferx-core emits that warning itself.
.ferx_r_critical_categories <- function(result) {
  if (.ferx_cn_flagged(result$condition_number)) "condition_number" else character(0)
}

# `result` with R's own critical flags folded into the engine's verdict
# (#737 review, finding 1). Without this, a fit whose only critical warning is
# R's condition-number flag read `CONVERGED` with no reason, while
# `ferx_get_warnings()` counted a critical warning. Each flag joins
# `status_reasons` where core puts a critical warning code: after
# `evaluation_only` / `budget_spent` and before `covariance_failed` /
# `collapsed_at_guard`. It turns `converged` into `converged_with_issues`,
# core's rule for a converged fit with a reason. A not-converged verdict stays
# not converged. A category core already lists is not added twice.
.ferx_status_with_r_flags <- function(result) {
  add <- setdiff(.ferx_r_critical_categories(result), result$status_reasons)
  if (length(add) == 0L || !is.character(result$status)) return(result)
  r <- as.character(result$status_reasons %||% character(0))
  tail_at <- which(r == "covariance_failed" | startsWith(r, "collapsed_at_guard"))
  pos <- if (length(tail_at) > 0L) min(tail_at) - 1L else length(r)
  result$status_reasons <- append(r, add, after = pos)
  if (identical(result$status, "converged")) {
    result$status <- "converged_with_issues"
    result$status_label <- "CONVERGED WITH ISSUES"
  }
  result
}

# The engine's usability verdict on a fit (ferx-core #2799): `token`
# (`converged`, `converged_with_issues`, `not_converged`), `label` (the
# console's `CONVERGED WITH ISSUES`) and `reasons` (character, in the engine's
# order). Every fit the glue builds or loads carries all three; a fit object
# made before they existed falls back to `converged` alone, with no reasons.
.ferx_fit_status <- function(fit) {
  token <- fit$status
  label <- fit$status_label
  if (is.character(token) && length(token) == 1L &&
      is.character(label) && length(label) == 1L) {
    return(list(token = token, label = label,
                reasons = as.character(fit$status_reasons %||% character(0))))
  }
  ok <- isTRUE(fit$converged)
  list(token = if (ok) "converged" else "not_converged",
       label = if (ok) "CONVERGED" else "NOT CONVERGED",
       reasons = character(0))
}

# Whether parameter `i` of the family `kind` ("theta", "omega", "sigma" or
# "kappa") has no standard error to report: it is in `fit$held_at_bound`
# (ferx-core #2797), a profiled level on its declared bound or a coordinate
# collapsed onto the engine's internal guard. The engine keeps such an SE as 0
# when its step held it (as for FIX) and as the unconditional value when it did
# not; neither is a standard error, and ferx-core's console prints `N/A` for
# both. A fit object made before the field existed falls back to
# `profiled_levels_at_bound` for its thetas. A `[mixture]` per-class override
# row (non-NA `class`, ferx-core #2809) names the base it overrides by kind and
# index but is not that base, so it never marks the base's SE.
.ferx_se_held <- function(fit, kind, i) {
  h <- fit$held_at_bound
  if (is.data.frame(h)) {
    return(any(.ferx_held_is_base(h) & h$kind == kind & h$index == i))
  }
  identical(kind, "theta") && isTRUE(names(fit$theta)[i] %in% fit$profiled_levels_at_bound)
}

# Which rows of `held_at_bound` (a list from the glue, or its data frame) are
# base parameters rather than `[mixture]` per-class overrides (ferx-core #2809):
# those with an NA `class`. A fit object made before the column existed has
# only base rows.
.ferx_held_is_base <- function(h) {
  n <- length(h$kind)
  cls <- h$class
  if (is.null(cls)) return(rep(TRUE, n))
  is.na(as.integer(cls))
}

# `fit$mixture_override_params` as its data frame (ferx-core #2833), from the
# glue's parallel columns or a frame already built: one row per entry of
# `fit$mixture_overrides`, labelled `<base> (class <k>)` as `cov_matrix` and
# `held_at_bound` label it. `mixture_overrides` and `se_mixture_overrides` take
# those labels as names. Zero rows, and both vectors left as they are, for a
# model without overrides and for a bundle written before the descriptors
# existed, whose values cannot be named.
.ferx_name_mixture_overrides <- function(result) {
  p <- result$mixture_override_params
  parameter <- as.character(p$parameter %||% character(0))
  n <- length(parameter)
  result$mixture_override_params <- data.frame(
    parameter = parameter,
    kind = as.character(p$kind %||% character(0)),
    index = as.integer(p$index %||% integer(0)),
    class = as.integer(p$class %||% integer(0)),
    fixed = as.logical(p$fixed %||% logical(0)),
    stringsAsFactors = FALSE
  )
  if (n > 0L) {
    for (field in c("mixture_overrides", "se_mixture_overrides")) {
      if (length(result[[field]]) == n) names(result[[field]]) <- parameter
    }
  }
  result
}

# `fit$starts` as its data frame (ferx-core #2867), from the glue's parallel
# columns or a frame already built: one row per start of a multi-start fit, in
# start order, zero rows for a single-start fit. `start` is the engine's index
# (0 = the model file's initial values), as the `multi_start` warning line
# numbers the starts. `status_reasons` and `theta` are list columns; each
# `theta` is named by `theta_names` and empty for a start that failed.
.ferx_starts_frame <- function(s, theta_names = character(0)) {
  start <- as.integer(s$start %||% integer(0))
  n <- length(start)
  per_start <- function(x, as) {
    x <- x %||% vector("list", n)
    if (length(x) != n) x <- vector("list", n)
    lapply(x, function(v) as(unlist(v, use.names = FALSE) %||% as(NULL)))
  }
  theta <- lapply(per_start(s$theta, as.numeric), function(v) {
    if (length(v) > 0L && length(v) == length(theta_names)) names(v) <- theta_names
    v
  })
  column <- function(x, as, na) {
    if (length(x) != n) rep(na, n) else as(x)
  }
  out <- data.frame(
    start = start,
    ofv = column(s$ofv, as.numeric, NA_real_),
    penalized = column(s$penalized, as.logical, NA),
    objective = column(s$objective, as.numeric, NA_real_),
    converged = column(s$converged, as.logical, NA),
    status = column(s$status, as.character, NA_character_),
    n_iterations = column(s$n_iterations, as.integer, NA_integer_),
    wall_time_secs = column(s$wall_time_secs, as.numeric, NA_real_),
    selected = column(s$selected, as.logical, NA),
    error = column(s$error, as.character, NA_character_),
    error_code = column(s$error_code, as.character, NA_character_),
    stringsAsFactors = FALSE
  )
  out$status_reasons <- I(per_start(s$status_reasons, as.character))
  out$theta <- I(theta)
  out[c("start", "ofv", "penalized", "objective", "converged", "status",
        "status_reasons", "n_iterations", "wall_time_secs", "theta",
        "selected", "error", "error_code")]
}

# The engine's `Multi-start: N starts, M converged; ...` line (ferx-core #2867)
# from a multi-start fit's warnings, which says whether its starts agree. The
# engine words it from `fit$starts`; R only finds it. It is matched by its own
# opening, not by the `Multi-start:` prefix alone: a fit with a failed start
# also carries `Multi-start: k of n starts failed: <messages>`, pushed before
# it (core `api/fit.rs`). When a fit has start rows but no such line (a fit
# object edited by hand), a count. NULL for a single-start fit.
.ferx_multi_start_line <- function(fit) {
  s <- fit$starts
  if (!is.data.frame(s) || nrow(s) == 0L) return(NULL)
  w <- as.character(unlist(fit$warnings, use.names = FALSE) %||% character(0))
  line <- w[grepl("^Multi-start: [0-9]+ starts, ", w)]
  if (length(line) > 0L) return(line[[1L]])
  sprintf("Multi-start: %d starts", nrow(s))
}

# The `[mixture]` per-class override rows every R surface shows (ferx-core
# #2833), in `fit$mixture_overrides` order: `fit$mixture_override_params` with
# each override's `estimate` (a class variance for an omega override, a class
# sigma for a sigma one), its `se` and `held`. `held` is TRUE for an override
# in `fit$held_at_bound` under its own class, kind and base index; matching on
# kind and index alone would name the base parameter (`.ferx_se_held()`). `se`
# is NA for a held or FIX override - the engine's 0 there is not a standard
# error - and when the covariance step gave none. NULL when the fit has no
# override, or records values without one descriptor each.
.ferx_mixture_override_rows <- function(fit) {
  p <- fit$mixture_override_params
  v <- as.numeric(fit$mixture_overrides %||% numeric())
  if (!is.data.frame(p) || nrow(p) == 0L || nrow(p) != length(v)) return(NULL)
  se <- as.numeric(fit$se_mixture_overrides %||% numeric())
  if (length(se) != length(v)) se <- rep(NA_real_, length(v))
  h <- fit$held_at_bound
  held <- vapply(seq_len(nrow(p)), function(k) {
    is.data.frame(h) && !is.null(h$class) &&
      any(!is.na(h$class) & h$class == p$class[k] &
            h$kind == p$kind[k] & h$index == p$index[k])
  }, NA)
  se[held | p$fixed] <- NA_real_
  cbind(p, estimate = v, se = se, held = held, stringsAsFactors = FALSE)
}

# The omega rows of print.ferx_fit()'s per-class override section: the engine's
# OMEGA row formatter (.ferx_omega_rows()) over the class variances, each read
# on its base ETA's scale and against its base's linked theta, so an override
# row carries the same CV% / SD note, `[FIX]` and `N/A` as a base row. `rows`
# is .ferx_mixture_override_rows(); a character vector, one element per omega
# override.
.ferx_override_omega_rows <- function(fit, rows) {
  o <- rows[rows$kind == "omega", , drop = FALSE]
  if (nrow(o) == 0L) return(character())
  n_eta <- NROW(fit$omega)
  of_base <- function(v) if (length(v) == n_eta) v[o$index] else NULL
  .ferx_omega_rows(list(
    omega = diag(o$estimate, nrow(o)),
    eta_names = o$parameter,
    omega_fixed = o$fixed,
    # NULL when the covariance step gave no SE at all, as `se_omega` is.
    se_omega = if (is.null(fit$se_mixture_overrides)) NULL else o$se,
    eta_param_types = of_base(fit$eta_param_types),
    eta_linked_theta = of_base(fit$eta_linked_theta),
    theta = fit$theta,
    theta_transforms = fit$theta_transforms,
    covariance_status = fit$covariance_status
  ))
}

# The names of every theta with no standard error: the entries of kind
# "theta" in `held_at_bound` (a list from the glue, or its data frame), and
# `profiled_levels_at_bound` for a fit object made before `held_at_bound`
# existed.
.ferx_held_theta_names <- function(fit) {
  h <- fit$held_at_bound
  from_held <- if (!is.null(h$kind)) {
    as.character(h$parameter)[.ferx_held_is_base(h) & as.character(h$kind) == "theta"]
  } else {
    character(0)
  }
  unique(c(as.character(fit$profiled_levels_at_bound %||% character(0)), from_held))
}

# `se` with NA at each entry of family `kind` that `.ferx_se_held()` marks,
# for a formatter that prints a missing SE as `N/A`. `slot(i)` maps the
# family's i-th parameter to its entry of `se` (the identity, except for a block
# omega's lower triangle).
.ferx_se_masked <- function(fit, kind, se, n, slot = function(i) i) {
  if (is.null(se)) return(NULL)
  se <- as.numeric(se)
  for (i in seq_len(n)) {
    k <- slot(i)
    if (!is.na(k) && k <= length(se) && .ferx_se_held(fit, kind, i)) se[k] <- NA_real_
  }
  se
}

# The entry of `se_omega` that holds the variance of ETA `i`: its diagonal
# entry, or its slot in a block omega's column-major lower triangle (the
# layout `.omega_se_at()` reads).
.omega_se_slot <- function(se_omega, n_eta, i) {
  n_lt <- n_eta * (n_eta + 1L) / 2L
  if (length(se_omega) == n_lt && n_lt != n_eta) {
    col_offset <- if (i == 1L) 0L else (i - 1L) * n_eta - (i - 1L) * (i - 2L) / 2L
    as.integer(col_offset + 1L)
  } else {
    i
  }
}

# Internal: look up SE for omega element (i, j) from se_omega vector.
# se_omega may be diagonal-only (length n_eta) or full lower-triangle
# (length n_eta*(n_eta+1)/2, column-major).
.omega_se_at <- function(se_omega, n_eta, i, j) {
  if (is.null(se_omega)) return(NA_real_)
  # Ensure r >= c (symmetric)
  r <- max(i, j); c <- min(i, j)
  n_lt <- n_eta * (n_eta + 1L) / 2L
  if (length(se_omega) == n_lt && n_lt != n_eta) {
    # Full lower-triangle (block omega)
    col_offset <- if (c == 1L) 0L else (c - 1L) * n_eta - (c - 1L) * (c - 2L) / 2L
    idx <- col_offset + (r - c) + 1L  # 1-based
    if (idx >= 1L && idx <= length(se_omega)) se_omega[idx] else NA_real_
  } else {
    # Diagonal-only
    if (r == c && r <= length(se_omega)) se_omega[r] else NA_real_
  }
}

.dw_label <- function(dw) {
  if (dw < 1.5) "positive autocorrelation"
  else if (dw > 2.5) "negative autocorrelation"
  else "no autocorrelation"
}

# Resolve once whether cli colour output is available. Called at the top of
# ferx_get_warnings() and from print.ferx_fit() so the capability check is not
# repeated inside per-row loops.
#
# We deliberately do NOT gate on `isatty(stdout())`. Inside RStudio's console
# `stdout()` is a pipe (so isatty() returns FALSE), yet RStudio renders ANSI
# escape codes correctly - and RStudio is the primary interactive audience
# for ferx. `cli::num_ansi_colors()` already performs its own RStudio /
# terminal / R.app detection and returns > 1 only when colour will render,
# so it is sufficient by itself.
.ferx_use_cli <- function() {
  tryCatch(
    requireNamespace("cli", quietly = TRUE) &&
      cli::num_ansi_colors() > 1L,
    error = function(e) FALSE
  )
}

# Apply an ANSI style to text.  use_cli must be pre-computed by .ferx_use_cli()
# and passed in so the capability check is not repeated on every call.
# Falls back to the plain string when use_cli is FALSE.
.ferx_style <- function(text, style, use_cli = .ferx_use_cli()) {
  if (!use_cli) return(text)
  switch(style,
    bold   = cli::style_bold(text),
    green  = cli::col_green(cli::style_bold(text)),
    red    = cli::col_red(cli::style_bold(text)),
    yellow = cli::col_yellow(text),
    dim    = cli::col_grey(text),
    text
  )
}

.ferx_inv_logit <- function(x) 1 / (1 + exp(-x))

# Inverse of the above, vectorised to match it.  `NA` outside the open
# interval, where the logit is not finite, so callers formatting a range get
# "unknown" rather than `-Inf`.
.ferx_logit <- function(p) {
  p   <- suppressWarnings(as.numeric(p))
  out <- rep(NA_real_, length(p))
  ok  <- !is.na(p) & p > 0 & p < 1
  out[ok] <- log(p[ok] / (1 - p[ok]))
  out
}

# Internal: format a per-iteration trace data frame as a character vector of
# fixed-width table lines (header + rows).  Called by ferx_runlog (truncated)
# and ferx_runlog_iters (full).
.runlog_iter_table <- function(tr, truncate = TRUE,
                               trunc_total = 30L,
                               trunc_head  = 10L,
                               trunc_tail  = 10L) {
  if (is.null(tr) || nrow(tr) == 0L) return("  (no iterations recorded)")
  n <- nrow(tr)

  # Detect method category
  methods  <- unique(tr$method[!is.na(tr$method)])
  is_saem  <- any(methods == "saem")
  is_gn    <- !is_saem && any(grepl("^gn", methods))

  # OFV proxy column (for SAEM, tr$ofv already holds cond_nll as proxy)
  ofv_main <- tr$ofv

  # Delta-OFV: use ofv_delta for GN when populated, else diff()
  if (is_gn && "ofv_delta" %in% names(tr) && any(!is.na(tr$ofv_delta))) {
    dofv <- tr$ofv_delta
  } else {
    dofv <- c(NA_real_, diff(ofv_main))
  }

  # Column visibility
  show_grad  <- !is_saem && "grad_norm"      %in% names(tr) && any(!is.na(tr$grad_norm))
  show_step  <- !is_saem && "step_norm"      %in% names(tr) && any(!is.na(tr$step_norm))
  show_lm    <- is_gn    && "lm_lambda"      %in% names(tr) && any(!is.na(tr$lm_lambda))
  show_acc   <- is_gn    && "step_accepted"  %in% names(tr) && any(!is.na(tr$step_accepted))
  show_mh    <- is_saem  && "mh_accept_rate" %in% names(tr) && any(!is.na(tr$mh_accept_rate))
  show_gamma <- is_saem  && "gamma"          %in% names(tr) && any(!is.na(tr$gamma))
  show_ebe   <- "n_ebe_unconverged" %in% names(tr) &&
                any(tr$n_ebe_unconverged > 0L, na.rm = TRUE)
  show_phase <- !is_saem && "phase" %in% names(tr) &&
                any(nzchar(tr$phase) & !is.na(tr$phase))
  show_saem_phase <- is_saem && "phase" %in% names(tr) &&
                     any(nzchar(tr$phase) & !is.na(tr$phase))

  # Header
  ofv_label  <- if (is_saem) "COND_NLL"  else "OFV"
  dofv_label <- if (is_saem) "dCOND_NLL" else "dOFV"
  hdr <- sprintf("  %4s  %13s  %13s", "ITER", ofv_label, dofv_label)
  bar <- sprintf("  %4s  %13s  %13s", "----", "-------------", "-------------")

  # Optional columns in display order, as (label, width) pairs. Collecting them
  # first and folding once keeps the header and its underline derived from a
  # single list - the two used to be grown side by side through `<<-`, which is
  # what the linter objects to and what would let them drift apart.
  opt_cols <- if (!is_saem) {
    list(
      if (show_grad) list("GRAD_NORM", 11L),
      if (show_step) list("STEP_NORM", 11L),
      if (show_lm)   list("TR_RADIUS", 11L),
      if (show_acc)  list("ACC",        5L)
    )
  } else {
    list(
      if (show_saem_phase) list("PHASE",     10L),
      if (show_gamma)      list("GAMMA",      9L),
      if (show_mh)         list("MH_ACCEPT",  9L)
    )
  }
  opt_cols <- c(opt_cols, list(if (show_ebe) list("EBE_WARN", 8L)))
  for (col in Filter(Negate(is.null), opt_cols)) {
    w   <- col[[2L]]
    fmt <- paste0("  %", w, "s")
    hdr <- paste0(hdr, sprintf(fmt, col[[1L]]))
    bar <- paste0(bar, sprintf(fmt, strrep("-", w)))
  }

  # Helpers
  na_w  <- function(w) sprintf(paste0("%", w, "s"), "NA")
  fmt_f <- function(x, w, d) {
    if (is.null(x) || is.na(x) || !is.finite(x)) na_w(w)
    else sprintf(paste0("%", w, ".", d, "g"), x)
  }
  fmt_d <- function(x) {
    if (is.na(x) || !is.finite(x)) sprintf("%13s", "---")
    else sprintf("%+13.6g", x)
  }

  make_row <- function(i) {
    r <- sprintf("  %4d  %13.6g  %s", as.integer(tr$iter[i]), ofv_main[i], fmt_d(dofv[i]))
    if (!is_saem) {
      if (show_grad) r <- paste0(r, fmt_f(tr$grad_norm[i],      13, 4))
      if (show_step) r <- paste0(r, fmt_f(tr$step_norm[i],      13, 4))
      if (show_lm)   r <- paste0(r, fmt_f(tr$lm_lambda[i],      13, 4))
      if (show_acc) {
        v   <- tr$step_accepted[i]
        r   <- paste0(r, if (is.na(v)) sprintf("  %5s", "NA") else
                         if (v == 1)   sprintf("  %5s", "YES")  else sprintf("  %5s", "NO"))
      }
    } else {
      if (show_saem_phase) {
        ph <- tr$phase[i]
        r  <- paste0(r, sprintf("  %10s", if (is.na(ph) || !nzchar(ph)) "" else ph))
      }
      if (show_gamma) r <- paste0(r, fmt_f(tr$gamma[i],           11, 4))
      if (show_mh)    r <- paste0(r, fmt_f(tr$mh_accept_rate[i],  11, 4))
    }
    if (show_ebe) {
      v <- tr$n_ebe_unconverged[i]
      r <- paste0(r, if (is.na(v)) sprintf("  %8s", "NA") else sprintf("  %8d", as.integer(v)))
    }
    r
  }

  # Build rows for a set of indices, inserting phase-change separators
  build_rows <- function(indices) {
    out      <- character(0)
    prev_ph  <- NULL
    for (i in indices) {
      if (show_phase) {
        ph <- tr$phase[i]
        if (is.na(ph)) ph <- ""
        if (!is.null(prev_ph) && nzchar(ph) && ph != prev_ph) {
          label <- paste0("-- phase: ", ph, " ")
          out   <- c(out, sprintf("  %s%s", label, strrep("-", max(0L, 40L - nchar(label)))))
        }
        prev_ph <- ph
      }
      out <- c(out, make_row(i))
    }
    out
  }

  # Apply truncation
  if (truncate && n > trunc_total) {
    idx_head  <- seq_len(trunc_head)
    idx_tail  <- seq(n - trunc_tail + 1L, n)
    n_omitted <- n - trunc_head - trunc_tail
    rows <- c(
      build_rows(idx_head),
      sprintf("  ... %d rows not shown (use ferx_runlog_iters() for full table) ...", n_omitted),
      build_rows(idx_tail)
    )
  } else {
    rows <- build_rows(seq_len(n))
  }

  c(hdr, bar, rows)
}

# -- The raw FFI list -> `ferx_fit` conversion --------------------------------
#
# Extracted from `ferx_fit()` so there is exactly one construction path for a
# fresh fit. The search tools (`ferx_covsearch()`, `ferx_allometry()`) receive
# the engine's winning `FitResult` as the same raw list and must present it as
# the object a user already knows; re-deriving any of this beside them would be
# a second implementation to keep in step.
#
# `gradient_arg`, `settings_used` and `model_file_opts` describe the *call* that
# produced the fit. A search candidate was fitted by the engine's own options,
# so those default to "nothing stated here".
#
# @param raw The list `ferx_rust_fit()` (or a tool binding) returned.
# @param model,data Paths to the model and dataset, for the name / path /
#   source fields the engine does not carry.
# @param loaded TRUE when `raw` came from a bundle (`ferx_load_fit()`): the
#   fit is not being made now, so nothing is announced or read from the
#   engine's trace file.
# @return A `ferx_fit` object, sealed read-only (`.ferx_fit_seal()`) unless
#   `loaded`, whose caller seals it. Saving it (`output=`) stays with the caller.
.ferx_fit_from_raw <- function(raw,
                               model,
                               data,
                               gradient_arg = "",
                               settings_used = list(),
                               model_file_opts = list(),
                               fit_started_at = Sys.time(),
                               loaded = FALSE) {
  # Structure the result
  result <- raw

  # The bundle bytes (#711): the engine could not serialize this fit, which
  # costs its `ferx_save_fit()`, not the fit.
  if (!is.null(result$bundle_error)) {
    warning("This fit could not be serialized, so ferx_save_fit() will refuse ",
            "it: ", result$bundle_error, call. = FALSE)
  }
  result$bundle_error <- NULL

  # Name the theta vector
  if (length(result$theta) > 0 && length(result$theta_names) > 0) {
    names(result$theta) <- result$theta_names
  }
  # ... and sigma, as ferx_load_fit() names it from the bundle (#417).
  if (length(result$sigma) > 0 &&
        length(result$sigma_names) == length(result$sigma)) {
    names(result$sigma) <- result$sigma_names
  }

  # Theta level-block bindings (#370): rebuilt through the one constructor
  # `ferx_load_fit()` uses, so a reloaded fit is identical to this one. Zero
  # rows for a model with no level block.
  tl <- result$theta_levels
  result$theta_levels <- .ferx_theta_levels_frame(
    tl$block, tl$index, tl$label, tl$group, tl$contrast, tl$theta_name,
    tl$value, tl$se, tl$sir_lo, tl$sir_hi, tl$profiled
  )
  result$profiled_blocks <- as.character(result$profiled_blocks %||% character(0))
  result$profiled_levels_at_bound <- as.character(result$profiled_levels_at_bound %||% character(0))
  # The coordinates the covariance step reports no SE for (ferx-core #2797),
  # one row each; zero rows for a fit that holds none. `class` is the
  # `[mixture]` class of a per-class override (ferx-core #2809), NA for a base
  # parameter.
  h <- result$held_at_bound
  parameter <- as.character(h$parameter %||% character(0))
  result$held_at_bound <- data.frame(
    parameter = parameter,
    kind = as.character(h$kind %||% character(0)),
    index = as.integer(h$index %||% integer(0)),
    reason = as.character(h$reason %||% character(0)),
    class = as.integer(h$class %||% rep(NA_integer_, length(parameter))),
    stringsAsFactors = FALSE
  )
  # The `[mixture]` per-class overrides (ferx-core #2833): one descriptor row
  # per value, which names the values and their standard errors.
  result <- .ferx_name_mixture_overrides(result)
  # What each start of a multi-start fit did (ferx-core #2867); zero rows for
  # a single-start fit.
  result$starts <- .ferx_starts_frame(result$starts, result$theta_names)
  # The engine's verdict (ferx-core #2799): reasons as a character vector,
  # empty for a clean fit.
  result$status_reasons <- as.character(unlist(result$status_reasons, use.names = FALSE) %||% character(0))
  # `[covariate_model]` statistics (#412), through the constructor
  # `ferx_load_fit()` uses. Zero rows for a model with no symbolic centre.
  cs <- result$covariate_stats
  result$covariate_stats <- .ferx_covariate_stats_frame(
    cs$covariate, cs$median, cs$mean, cs$min, cs$max, cs$mode, cs$levels
  )

  # Reshape omega into a matrix. A model with no random effects (n_eta = 0 - e.g.
  # a fixed-effects `[binary_model]`) returns an empty omega; keep it a 0x0 matrix
  # rather than a bare numeric(0), so downstream `nrow(result$omega)` is 0, not
  # NULL (the latter poisons the eta-metadata guards below with NA - #271).
  if (length(result$omega) > 0 && !is.null(result$omega_dim)) {
    d <- result$omega_dim
    result$omega <- matrix(result$omega, nrow = d, ncol = d)
    eta_nms_om <- result$eta_names
    omega_dim_nms <- if (!is.null(eta_nms_om) && length(eta_nms_om) == d) eta_nms_om else paste0("OMEGA(", seq_len(d), ",", seq_len(d), ")")
    rownames(result$omega) <- colnames(result$omega) <- omega_dim_nms
  } else {
    result$omega <- matrix(numeric(0), nrow = 0L, ncol = 0L)
  }

  # Name SE vectors
  if (length(result$se_theta) > 0 && length(result$theta_names) > 0) {
    names(result$se_theta) <- result$theta_names
  }
  if (length(result$se_theta) == 0) result$se_theta <- NULL
  if (length(result$se_omega) == 0) result$se_omega <- NULL
  if (length(result$se_sigma) == 0) result$se_sigma <- NULL
  # The omega and sigma SEs, and the eta shrinkage, by the names `omega` and
  # `sigma` carry (#722): a vector of another length stays unnamed. The glue
  # labels `se_omega` with the function that labels `cov_matrix`'s rows, so a
  # block covariance is `ETA_V ~ ETA_CL` in both.
  n_eta_nm <- nrow(result$omega)
  om_se_nms <- as.character(unlist(result$se_omega_labels, use.names = FALSE))
  if (length(result$se_omega) > 0L && length(om_se_nms) == length(result$se_omega)) {
    names(result$se_omega) <- om_se_nms
  }
  result$se_omega_labels <- NULL
  if (length(result$se_sigma) > 0L && length(result$sigma_names) == length(result$se_sigma)) {
    names(result$se_sigma) <- result$sigma_names
  }
  if (length(result$shrinkage_eta) > 0L && length(result$shrinkage_eta) == n_eta_nm) {
    names(result$shrinkage_eta) <- rownames(result$omega)
  }

  # SIR: NaN ess => not computed; flat [lo, hi, lo, hi, ...] => (n, 2) matrix
  if (is.null(result$sir_ess) || !is.finite(result$sir_ess)) {
    result$sir_ess <- NULL
  }
  ci <- .ferx_sir_ci_matrices(
    result$sir_ci_theta, result$sir_ci_omega, result$sir_ci_sigma,
    result$theta_names, result$eta_names, result$sigma_names
  )
  result$sir_ci_theta <- ci$sir_ci_theta
  result$sir_ci_omega <- ci$sir_ci_omega
  result$sir_ci_sigma <- ci$sir_ci_sigma
  result$sir_ci_kappa <- .ferx_sir_ci_kappa(result$sir_ci_kappa, result$kappa_names)
  # No kept draws is NULL on all three, whichever step made the fit.
  if (length(result$sir_resamples) == 0L) {
    result[c("sir_resamples", "sir_resamples_n", "sir_resamples_dim",
             "sir_resamples_columns")] <- NULL
  } else if (!is.null(result$sir_resamples_columns)) {
    # One row per draw column (ferx-core #1863), as the engine describes it.
    result$sir_resamples_columns <- as.data.frame(
      result$sir_resamples_columns, stringsAsFactors = FALSE
    )
  }

  # The variational-inference result (#507), through the constructor
  # `ferx_load_fit()` uses. NULL for every method but VI.
  result$vi <- .ferx_vi_from_raw(result$vi, result$eta_names, result$kappa_names)

  # Normalize trace_path: NULL/empty means no trace was written
  tp <- result$trace_path
  if (is.null(tp) || length(tp) == 0L || !nzchar(tp[[1L]])) {
    result$trace_path <- NULL
    result$trace <- NULL
  } else if (!loaded) {
    .ferx_state$last_trace_path <- result$trace_path
    .ferx_state$last_trace_time <- fit_started_at
    .ferx_state$last_trace_model <- model
    # Read the trace CSV into the fit object itself, not just its path, so
    # it survives a save/load round-trip and callers don't need to re-read
    # a temp file that may since have been deleted (see ferx_trace()).
    result$trace <- tryCatch(.ferx_read_trace_csv(result$trace_path),
                              error = function(e) NULL)
  }

  # Normalize shrinkage: NaN ? NA (consistent with other optional numerics)
  if (!is.null(result$shrinkage_eta)) {
    result$shrinkage_eta[!is.finite(result$shrinkage_eta)] <- NA_real_
  }
  if (!is.null(result$shrinkage_eps) && !is.finite(result$shrinkage_eps)) {
    result$shrinkage_eps <- NA_real_
  }
  if (!is.null(result$dw_statistic) && !is.finite(result$dw_statistic)) {
    result$dw_statistic <- NA_real_
  }
  if (!is.null(result$iwres_lag1_r) && !is.finite(result$iwres_lag1_r)) {
    result$iwres_lag1_r <- NA_real_
  }

  # The estimator that produced the covariance matrix (ferx-core #1382, ferx-r
  # #659): the glue sends "" when there is no matrix, NA here.
  result$covariance_method <- .fitrx_unwrap_opt_chr(result$covariance_method) %||%
    NA_character_
  # Normalize covariance_status: missing from older binaries ? "not_requested"
  if (is.null(result$covariance_status)) {
    result$covariance_status <- "not_requested"
  }

  # Model-selection surface (ferx-core #1177). `max_abs_correlation` arrives as
  # NaN when the fit has no covariance matrix to read one off, and the two
  # tri-state verdicts arrive absent when the engine recorded none. Normalize
  # both to NA so check_strictness() meets a single "no input" shape whether
  # the fit came from here or from ferx_load_fit().
  if (!is.null(result$max_abs_correlation) &&
        !is.finite(result$max_abs_correlation)) {
    result$max_abs_correlation <- NA_real_
  }
  result$left_init <- .fitrx_unwrap_opt_lgl(result$left_init)
  result$stalled_at_init <- .fitrx_unwrap_opt_lgl(result$stalled_at_init)
  # The packed Omega / kappa layout, same tri-state shape. ferx_save_fit()
  # writes these so a reader can undo the Cholesky parameterisation before
  # reading correlations off the covariance matrix.
  result$omega_is_diagonal <- .fitrx_unwrap_opt_lgl(result$omega_is_diagonal)
  result$kappa_is_diagonal <- .fitrx_unwrap_opt_lgl(result$kappa_is_diagonal)

  # Fitted `block_sigma` residual correlations as a tidy frame, or NULL when
  # the model declares none. The FFI ships them as parallel vectors.
  result$residual_correlations <- .ferx_residual_corr_frame(result)
  for (k in c("residual_correlation_i", "residual_correlation_j",
              "residual_correlation_rho", "residual_correlation_fixed",
              "residual_correlation_names", "se_residual_correlation")) {
    result[[k]] <- NULL
  }

  # Reshape cov_matrix into a named square matrix (param ? param)
  d <- result$cov_matrix_dim %||% 0L
  if (!is.null(result$cov_matrix) && length(result$cov_matrix) > 0L && d > 0L) {
    m <- matrix(result$cov_matrix, nrow = d, ncol = d, byrow = TRUE)
    m <- .ferx_cov_dimnames(m, result$cov_labels)
    result$cov_matrix <- m
  } else {
    result$cov_matrix <- NULL
  }
  result$cov_matrix_dim <- NULL
  result$cov_labels <- NULL
  result$cor_matrix <- .ferx_cor_matrix_from_wire(result$cor_matrix, result$cov_matrix)
  # Which of those coordinates the engine held (#424), named like the rows.
  result$cov_fixed <- .ferx_cov_fixed_named(result$cov_fixed, result$cov_matrix)

  result <- .ferx_apply_cov_sentinels(result)

  # ETA normality (Shapiro-Wilk) - computed in R from per-subject EBEs.
  # Fold every flagged ETA into a single warning rather than one per ETA
  # (ferx-core#163).
  result$eta_normality <- .ferx_compute_eta_normality(result$ebe_etas)
  nn_msg <- .ferx_eta_normality_warning(result$eta_normality)
  if (!is.null(nn_msg)) {
    result$warnings <- union(result$warnings, nn_msg)
  }

  # Reshape omega_iov into a named matrix (NULL when no IOV)
  d_iov <- result$omega_iov_dim %||% 0L
  if (!is.null(result$omega_iov) && length(result$omega_iov) > 0L && d_iov > 0L) {
    m_iov <- matrix(result$omega_iov, nrow = d_iov, ncol = d_iov)
    if (length(result$kappa_names) == d_iov) {
      rownames(m_iov) <- colnames(m_iov) <- result$kappa_names
    }
    result$omega_iov <- m_iov
    if (length(result$kappa_names) > 0L && length(result$shrinkage_kappa) == length(result$kappa_names)) {
      names(result$shrinkage_kappa) <- result$kappa_names
    }
    if (length(result$se_kappa) == 0L) {
      result$se_kappa <- NULL
    } else if (length(result$se_kappa) == d_iov) {
      # One SE per kappa, the diagonal, block_kappa included (ferx-core
      # postfit.rs): off-diagonal kappa SEs are not reported (#470).
      names(result$se_kappa) <- result$kappa_names
    }
    # Per-occasion shrinkage: set column names from kappa_names; NULL when
    # the Rust glue returned an empty/NULL frame (no IOV or unbalanced design).
    if (is.data.frame(result$shrinkage_kappa_by_occ) &&
        nrow(result$shrinkage_kappa_by_occ) > 0L) {
      kn <- result$kappa_names
      # Columns are: occ, <kappa1>, <kappa2>, ... already named by Rust glue
      # but guard against older binaries that may omit kappa column names.
      if (!is.null(kn) && length(kn) == ncol(result$shrinkage_kappa_by_occ) - 1L) {
        colnames(result$shrinkage_kappa_by_occ) <- c("occ", kn)
      }
    } else {
      result$shrinkage_kappa_by_occ <- NULL
    }
    # Sample-size-weighted IOV (ferx-core #1031). The engine leaves both vectors
    # empty unless some kappa carries `weight = <expr>`, so NULL them out on the
    # ordinary IOV path and keep them parallel to kappa_names otherwise.
    result[c("kappa_weights", "kappa_weight_typical")] <-
      .ferx_name_kappa_weights(result$kappa_weights, result$kappa_weight_typical,
                               result$kappa_names, d_iov)
    result$kappa_param_types <- .ferx_name_kappa_param_types(
      result$kappa_param_types, result$kappa_names, d_iov
    )
    # Nested levels (ferx-core #1082): each kappa's level and each level's
    # kappa estimates once per group; NULL on every other model.
    result$kappa_levels <- .ferx_name_kappa_levels(result$kappa_levels,
                                                   result$kappa_names, d_iov)
    if (length(result$ebe_kappas_by_level) == 0L) result$ebe_kappas_by_level <- NULL
  } else {
    result$omega_iov <- NULL
    result$se_kappa <- NULL
    result$shrinkage_kappa <- NULL
    result$shrinkage_kappa_by_occ <- NULL
    result$kappa_names <- NULL
    result$ebe_kappas <- NULL
    result$kappa_weights <- NULL
    result$kappa_weight_typical <- NULL
    result$kappa_param_types <- NULL
    result$kappa_levels <- NULL
    result$ebe_kappas_by_level <- NULL
  }

  # Reshape omega_param_corr into a square matrix using omega_dim to guard
  # against unexpected vector lengths (NULL when diagonal or absent).
  if (!is.null(result$omega_param_corr) && length(result$omega_param_corr) > 0L) {
    d_pc <- result$omega_dim %||% 0L
    if (d_pc > 0L && length(result$omega_param_corr) == d_pc * d_pc) {
      result$omega_param_corr <- matrix(
        result$omega_param_corr, nrow = d_pc, ncol = d_pc, byrow = TRUE
      )
      if (isTRUE(nrow(result$omega) == d_pc)) {
        dimnames(result$omega_param_corr) <- dimnames(result$omega)
      }
    } else {
      result$omega_param_corr <- NULL
    }
  } else {
    result$omega_param_corr <- NULL
  }

  # Reshape omega_iov_param_corr into a square matrix (NULL when diagonal or absent)
  if (!is.null(result$omega_iov_param_corr) && length(result$omega_iov_param_corr) > 0L) {
    d_ipc <- result$omega_iov_dim %||% 0L
    if (d_ipc > 0L && length(result$omega_iov_param_corr) == d_ipc * d_ipc) {
      result$omega_iov_param_corr <- matrix(
        result$omega_iov_param_corr, nrow = d_ipc, ncol = d_ipc, byrow = TRUE
      )
      if (is.matrix(result$omega_iov) && isTRUE(nrow(result$omega_iov) == d_ipc)) {
        dimnames(result$omega_iov_param_corr) <- dimnames(result$omega_iov)
      }
    } else {
      result$omega_iov_param_corr <- NULL
    }
  } else {
    result$omega_iov_param_corr <- NULL
  }

  # eta_log_transformed: empty vector -> NULL
  if (is.null(result$eta_log_transformed) || length(result$eta_log_transformed) == 0L) {
    result$eta_log_transformed <- NULL
  }

  # Parameter transform metadata - fall back gracefully for older ferx-core binaries
  # that don't populate these vectors (empty character() from FFI ? treat as absent).
  n_eta_fit   <- if (!is.null(result$omega)) nrow(result$omega) else 0L
  n_theta_fit <- length(result$theta)
  n_sigma_fit <- length(result$sigma)

  # An engine that classified no ETA gives an empty vector, kept as it is, the
  # same "unknown" a loaded bundle without `eta_param_info` carries: NA in
  # `fit$estimates$scale` on both paths, and print()'s own log-normal default
  # (#447). A wrong-length vector cannot come from the glue, which emits one
  # entry per ETA (NA for one no statement classifies) or none.
  if (is.null(result$eta_param_types)) {
    result$eta_param_types <- character()
  }
  if (is.null(result$eta_linked_theta) || length(result$eta_linked_theta) != n_eta_fit) {
    result$eta_linked_theta <- rep("", n_eta_fit)
  }
  if (is.null(result$theta_transforms) || length(result$theta_transforms) != n_theta_fit) {
    result$theta_transforms <- rep("identity", n_theta_fit)
  }
  if (is.null(result$sigma_types) || length(result$sigma_types) != n_sigma_fit) {
    result$sigma_types <- rep("proportional", n_sigma_fit)
  }
  names(result$theta_transforms) <- names(result$theta)
  names(result$sigma_types)      <- names(result$sigma)

  # Clean up internal fields
  result$theta_names <- NULL
  result$omega_dim <- NULL
  result$omega_iov_dim <- NULL

  # Print mu-referencing detections as informational messages.
  if (!loaded) {
    for (eta_names in .ferx_mu_ref_detection_names(result$warnings)) {
      message("Mu-referencing detected for: ", eta_names)
    }
  }

  # Store the dataset name (basename without extension) from the data path
  result$data_name <- tools::file_path_sans_ext(basename(data))

  # Fall back to the model file's basename when the .ferx file declares no
  # `model NAME` line. The glue reports that case as "" - it maps the engine's
  # placeholder name in `declared_model_name()` (src/rust/src/lib.rs), so R never
  # sees it (#34).
  if (is.null(result$model_name) || !nzchar(result$model_name)) {
    result$model_name <- tools::file_path_sans_ext(basename(model))
  }

  # `result$model_structure` is now populated by the Rust engine in
  # `fit_result_to_list()` from the parsed CompiledModel (ferx-core#49), so it
  # reflects exactly what ferx-core ran. `.ferx_parse_structure()` serves the
  # pre-fit `ferx_model_inspect(path)` workflow from the same engine list
  # (`ferx_rust_model_structure()`), with a regex fallback for a file the
  # engine refuses.

  # Store the requested gradient method, and the method the engine actually
  # resolved to. The engine reports `gradient_method_inner` as one of
  # Map verbose engine labels to the short tokens used
  # by the `gradient` argument so the two values can be compared directly
  # (e.g. requested "auto" -> used "ad"). When the engine omitted the field
  # (older binaries return ""), `gradient_used` is NA.
  # `gradient` defaults to NULL ("defer to the model file / engine default").
  # Assigning that raw NULL would drop the field entirely (and with it the
  # RUN INFO line), so resolve it to the requested token: the explicit arg when
  # given, otherwise the model-file value, otherwise the engine default "auto".
  result$gradient <- if (nzchar(gradient_arg)) {
    gradient_arg
  } else {
    mf_grad <- if ("gradient" %in% names(model_file_opts)) {
      model_file_opts[["gradient"]]
    } else if ("gradient_method" %in% names(model_file_opts)) {
      model_file_opts[["gradient_method"]]
    } else {
      NULL
    }
    if (!is.null(mf_grad)) tolower(as.character(mf_grad)) else "auto"
  }
  result$gradient_used <- .ferx_short_gradient_label(result$gradient_method_inner)

  # Store effective settings (already serialised from settings_parts above)
  result$call_settings <- settings_used

  # Raw [fit_options] from the model file, for inspection and conflict auditing.
  result$model_file_settings <- if (length(model_file_opts) > 0L)
    as.list(model_file_opts) else list()

  # Stash inputs so ferx_save_fit() can embed `model.ferx` and (optionally)
  # `data.csv` into a portable .fitrx bundle. Read failures here must not
  # break the fit, so wrap in tryCatch.
  result$model_source <- tryCatch(
    paste(readLines(model, warn = FALSE), collapse = "\n"),
    error = function(e) ""
  )

  # Source-file provenance. The Rust binding emits the four fields
  # directly (paths as the caller-supplied strings, hashes via
  # `ferx_core::io::hash::sha256_file`). Always run `normalizePath` on
  # the path fields here, regardless of source: the old R-side behavior
  # was to store absolute paths (`normalizePath(data)`), and downstream
  # code (notably ferx_save_fit, where `fit$data_path` is opened from a
  # potentially-different working directory at save time) depends on
  # that. Falling back to NULL ? NA when the binding returns nothing
  # keeps older binaries working.
  empty_to_null <- function(x) {
    if (is.null(x) || length(x) == 0L || !nzchar(x[[1L]])) NULL else as.character(x)
  }
  normalize_or_na <- function(path_str) {
    if (is.null(path_str)) return(NA_character_)
    tryCatch(normalizePath(path_str, mustWork = FALSE),
             error = function(e) NA_character_)
  }
  result$model_path <- normalize_or_na(
    empty_to_null(result$model_path) %||% model
  )
  result$data_path <- normalize_or_na(
    empty_to_null(result$data_path) %||% data
  )
  # Data passed as a data.frame was read from a session-temporary file; the
  # fit keeps that file's text, so the steps that re-read the data still find
  # it once the file is gone (#419). NULL for a fit of the user's own CSV.
  # A file that has become unreadable costs this field, not the fit: a step that
  # rebuilds a fit has the text already.
  result$data_source <- tryCatch(.ferx_data_cache_text(result$data_path),
                                 error = function(e) NULL)
  result$model_hash <- empty_to_null(result$model_hash) %||% NA_character_
  result$data_hash <- empty_to_null(result$data_hash) %||% NA_character_
  # The IOV occasion rule the fit ran with (ferx-core #1783), in the
  # `settings = list(iov_occasion = ...)` spelling. ferx-core records one for
  # every fit ("column" by default), so NULL here would mean an engine that
  # recorded none. ferx_sir() / ferx_covariance() hand it back (#512).
  result$iov_occasion <- empty_to_null(result$iov_occasion)
  # The reader settings the fit read its data with and the fingerprint of the
  # population it read (#462), as the engine's own JSON: opaque on purpose,
  # compared by the engine, never read in R (`fit$exclusions` is the readable
  # record of what was dropped). NULL when the engine recorded none.
  result$reader_settings <- empty_to_null(result$reader_settings)
  result$population_fingerprint <- empty_to_null(result$population_fingerprint)

  # The dropped-`[output]` finding also goes into the flat vector, not only the
  # structured table, as every view of a fit derives it here, so the row and the
  # flat line cannot disagree. Deduplicated
  # by exact string so a future engine-side `W_OUTPUT_DUPLICATE` cannot double
  # it up with an identical message.
  do_msg <- .ferx_dropped_output_warning(result)
  if (!is.null(do_msg)) {
    result$warnings <- unique(c(result$warnings, do_msg))
  }

  # Assemble the structured-warning table. Core supplies severity/category for
  # every warning it emitted (including Durbin-Watson autocorrelation); the R
  # side appends only the diagnostics it computes itself (condition number,
  # ETA normality, dropped `[output]` columns). No string re-parsing of core
  # messages happens here.
  result$warnings_structured <- .ferx_assemble_structured_warnings(raw, result)
  # The verdict counts the critical flags R raises itself (#737 review,
  # finding 1), which the engine's `status()` cannot see.
  result <- .ferx_status_with_r_flags(result)
  # The structured warnings' `details` payloads (ferx-core #2268).
  result$warning_details <- .ferx_parse_warning_details(raw$warning_details)

  # Reconstruct the per-iteration IMPMAP parameter trace as a data.frame.
  # The Rust side passes flat vectors + metadata; NULL when not collected.
  # Belt-and-suspenders: only keep it when the caller actually asked for it
  # (settings= arg or [fit_options] in the model file) - guards against the
  # trace leaking onto the fit object from an intermediate stage of a method
  # chain (e.g. c("impmap", "focei")) even when impmap_trace was never
  # requested for that chain.
  impmap_requested <- .ferx_impmap_trace_requested(settings_used, model_file_opts)
  if (!is.null(result$impmap_trace)) {
    result$impmap_trace <- if (impmap_requested) {
      .reconstruct_impmap_trace(result$impmap_trace)
    } else {
      NULL
    }
  }

  # Derived fields (estimates, eta_cov) and the cor_matrix warnings - shared with
  # ferx_load_fit() via .ferx_populate_derived_fields() so the two
  # construction paths can't diverge. Uses result$data_path (normalised
  # above), not the raw `data` argument, so a fresh fit and a loaded fit of
  # the same model resolve the dataset identically.
  result <- .ferx_populate_derived_fields(result)

  # What this interface adds goes into the bytes, so a fit's list and its bytes
  # agree from here on; a loaded fit's bytes hold it already.
  if (!loaded && is.raw(result$bundle)) {
    result$bundle <- ferx_rust_bundle_with_extras(
      result$bundle, .fitrx_interface_extras(result)
    )
  }

  # Read-only from here (#713): a loaded fit is sealed by `.ferx_fit_view()`,
  # once it has added what needs the model file.
  if (loaded) {
    class(result) <- "ferx_fit"
    return(result)
  }
  .ferx_fit_seal(result)
}

# One line reporting the parameter-prior split of a fit's objective, or NULL
# when the model declares no `prior(...)` (ferx-core #254). `fit$ofv` is the
# penalized total on a priored fit, so a reader comparing it against an
# unpriored run of the same model needs `ofv_data` - which is also what AIC and
# BIC were computed from. Printed under the OFV line by print.ferx_fit() and
# print.ferx_summary() alike, so the two cannot disagree.
.ferx_prior_ofv_line <- function(x) {
  penalty <- .ferx_ofv_prior(x)
  if (penalty <= 0) return(NULL)
  ps <- x$prior_summary
  # A fit loaded from a pre-#366 bundle carries the penalty (recovered from the
  # stored AIC) but no per-parameter report, so the count is dropped rather than
  # the line - the split is the part a reader comparing objectives needs.
  n <- if (is.data.frame(ps)) nrow(ps) else 0L
  what <- if (n > 0L) {
    sprintf("prior on %d parameter%s", n, if (n == 1L) "" else "s")
  } else {
    "prior"
  }
  # Under a SAEM fit's SAEM objective (ferx-core #2973) the data half is not a
  # likelihood either, and there is no AIC/BIC to build from it.
  ic <- if (identical(x$saem_objective$kind, "saem")) {
    "no AIC/BIC: not a likelihood"
  } else {
    "AIC/BIC use the data half"
  }
  sprintf(
    "  (%s: data OFV %.4f + prior penalty %.4f; %s)",
    what, as.numeric(x$ofv_data %||% NA_real_), penalty, ic
  )
}
