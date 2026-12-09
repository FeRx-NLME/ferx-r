#' Write a fitted model with its final estimates as initial values
#'
#' Writes the model a fit was made with as a \code{.ferx} file whose initial
#' values are the fit's final estimates - NONMEM's \code{final.mod}, Pharmpy's
#' \code{update_inits}. Refitting from the written file starts at the fit's
#' optimum: its objective function value at iteration 0 is the fit's OFV. When
#' some estimate cannot be written (below), a warning names it, so a file that
#' is not the fit's optimum is never returned silently.
#'
#' The edit is the engine's own (\code{ModelEdit::SeedInits} in ferx-core),
#' the one every search uses to write its \code{final.ferx}. Only the numbers
#' in the \code{[parameters]} block and the coefficients of the
#' \code{[covariate_model]} relations change:
#' \itemize{
#'   \item each \code{[covariate_model]} coefficient with no \code{theta}
#'     line of its own is written into its relation's \code{=>} clause as
#'     \code{NAME(estimate)}, keeping the form's default bounds, or the bounds
#'     the clause states (#821). A coefficient fixed with \code{fix = v} is
#'     left as written. So is every coefficient, with a warning, when a
#'     relation's symbolic centre or levels (\code{center = median},
#'     \code{ref = mode}, \code{levels = auto}) cannot be bound to the fit's
#'     own statistics: a fit saved before they were recorded, or one whose
#'     level layout could not be made;
#'   \item each \code{theta} init takes the fitted value; its bounds are kept;
#'   \item each \code{omega} / \code{kappa} takes the fitted variance, or its
#'     square root on a declaration marked \code{(sd)};
#'   \item each \code{sigma} takes the fitted value on the declaration's own
#'     scale (variance, or SD with \code{(sd)});
#'   \item a \code{block_omega} / \code{block_kappa} takes the fitted lower
#'     triangle, keeping its block structure;
#'   \item a \code{block_sigma} takes the fitted residual covariance, lower
#'     triangle on the variance scale it is declared on: \code{sigma_i^2} on
#'     the diagonal, \code{rho_ij * sigma_i * sigma_j} off it. Each number is
#'     replaced in place, so a bracket written over several lines keeps its
#'     lines. A free block the fit holds no value for (a fit from an older
#'     bundle without \code{residual_correlations}) is left as written, with a
#'     warning;
#'   \item a \code{[mixture]} fit's per-class \code{omega(k)} /
#'     \code{sigma(k)} overrides take their fitted class values
#'     (\code{fit$mixture_overrides}), on each line's own scale; a fit that
#'     records none leaves them as written, with a warning;
#'   \item a \code{FIX}ed parameter is left as declared, as is any estimate
#'     that is not finite.
#' }
#' A theta level block (\code{theta NAME[N]} or \code{theta NAME[COL, ...]})
#' cannot be written: the model language gives a block one
#' \code{(init, lower, upper)} for all its levels, and a constrained
#' (\code{contrast = ...}) block must start at 0, so its fitted level values
#' have no place in the file. Such a block is left as declared, with a warning
#' naming it; a refit then starts its levels at the declared value, not at
#' the fit's OFV.
#' Comments - whole-line ones and those at the end of a rewritten
#' declaration - formatting and every other block are kept as written. A
#' declaration written over several lines is rewritten onto its first line,
#' carrying the comments of the others.
#'
#' The model text is the one that was fitted (\code{fit$model_text}, when it
#' still hashes to \code{fit$model_hash}), whatever has happened to the file at
#' \code{fit$model_path} since. A fit that does not carry it falls back to that
#' file, with a warning of class \code{ferx_model_edited_warning} when the file
#' has been edited since the fit.
#'
#' @param fit A \code{ferx_fit} object returned by \code{\link{ferx_fit}} or
#'   \code{\link{ferx_load_fit}}.
#' @param path Where to write the model. \code{NULL} (default) writes nothing
#'   and returns the text instead.
#' @param overwrite Logical. When \code{FALSE} (default), an existing file at
#'   \code{path} is an error.
#' @return With \code{path}, the path written, invisibly. Without, the updated
#'   model text as a single character string.
#'
#' @examples
#' ex  <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, method = "gn", covariance = FALSE)
#' final <- ferx_update_model(fit, tempfile(fileext = ".ferx"))
#' cat(ferx_model_get_section(final, "parameters"), sep = "\n")
#'
#' @seealso \code{\link{ferx_save_fit}} (\code{write_model = TRUE} writes this
#'   file next to the bundle), \code{\link{ferx_fit}}
#' @family model-editing
#' @export
ferx_update_model <- function(fit, path = NULL, overwrite = FALSE) {
  if (!inherits(fit, "ferx_fit")) {
    stop("`fit` must be a ferx_fit object (returned by ferx_fit()).")
  }
  if (!is.null(path) &&
      (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path))) {
    stop("`path` must be NULL or a single character path.")
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be TRUE or FALSE.")
  }
  if (!is.null(path) && file.exists(path) && !overwrite) {
    stop(path, " already exists. Use overwrite = TRUE to replace it.")
  }

  text <- .ferx_updated_model_text(fit)
  if (is.null(path)) return(text)
  writeBin(charToRaw(text), path)
  invisible(path)
}

# The fitted model's text with the fit's estimates written in as inits. Shared
# by `ferx_update_model()` and `ferx_save_fit(write_model = TRUE)`.
.ferx_updated_model_text <- function(fit) {
  model_text <- .ferx_fit_source_text(fit)
  omega <- fit$omega
  if (!is.matrix(omega) || nrow(omega) != ncol(omega)) {
    stop("`fit$omega` must be a square matrix.")
  }
  theta <- as.numeric(fit$theta)
  theta_names <- as.character(fit$theta_names %||% names(fit$theta) %||%
                                character())
  sigma <- as.numeric(fit$sigma)
  sigma_names <- as.character(fit$sigma_names %||% names(fit$sigma) %||%
                                character())
  eta_names <- as.character(fit$eta_names %||% rownames(omega) %||% character())
  iov <- .ferx_omega_iov_args(fit)
  kappa_names <- if (iov$omega_iov_dim > 0L) {
    as.character(fit$kappa_names %||% rownames(fit$omega_iov) %||% character())
  } else {
    character()
  }
  res <- ferx_rust_update_model(
    model_text     = model_text,
    theta          = theta,
    theta_names    = theta_names,
    omega_flat     = as.numeric(t(omega)),  # row-major
    omega_dim      = as.integer(nrow(omega)),
    eta_names      = eta_names,
    sigma          = sigma,
    sigma_names    = sigma_names,
    omega_iov_flat = iov$omega_iov_flat,
    omega_iov_dim  = iov$omega_iov_dim,
    kappa_names    = kappa_names,
    # Fitted `block_sigma` correlations by sigma pair: the engine's edit does
    # not seed `block_sigma`, so the glue writes the residual covariance.
    residual_rho       = .ferx_residual_rho_vec(fit),
    residual_rho_pairs = .ferx_residual_rho_pairs(fit),
    # A [mixture] fit's per-class omega(k) / sigma(k) overrides, which the
    # engine's edit does not read either (numeric(0) when none).
    mixture_overrides  = as.numeric(fit$mixture_overrides %||% numeric()),
    # Their source when the fit records none (a .fitrx saved before #655):
    # the engine reads them from the packed estimate (#675, #803 review).
    packed_estimate    = as.numeric(fit$packed_estimate %||% numeric()),
    # The fit's own `[covariate_model]` statistics, so a relation with a
    # symbolic centre declares the coefficients written back (#821). Without
    # them (a fit whose level layout could not be made) a relation with a
    # symbolic centre keeps its coefficients as written, with a note; the
    # rest of the model is still updated.
    fit_bindings       = if (is.null(fit$unavailable_theta_levels)) {
      .ferx_fit_binding_args(fit)$fit_bindings
    } else {
      list()
    }
  )
  for (note in res$notes) warning("ferx_update_model: ", note, call. = FALSE)
  res$text
}

# The text the fit was made from: `fit$model_text` when it is the fitted one
# (see `.fitrx_fitted_model_text()`), otherwise the file at `fit$model_path`
# as it is now, warning when that file has been edited since the fit.
.ferx_fit_source_text <- function(fit) {
  txt <- .fitrx_fitted_model_text(fit)
  if (!is.null(txt)) return(txt)
  model_path <- fit$model_path
  if (is.character(model_path) && length(model_path) == 1L &&
      !is.na(model_path) && nzchar(model_path) && file.exists(model_path)) {
    .fitrx_warn_model_edited(model_path, fit$model_hash)
    txt <- rawToChar(readBin(model_path, "raw", n = file.size(model_path)))
    Encoding(txt) <- "UTF-8"
    return(txt)
  }
  if (is.character(fit$model_text) && length(fit$model_text) == 1L &&
      !is.na(fit$model_text)) {
    return(fit$model_text)
  }
  stop("The fit carries no model text (fit$model_text) and its model file ",
       "(fit$model_path) cannot be read.")
}

# `fit$model_text` as UTF-8, when it is the text that was fitted: its bytes
# hash to `fit$model_hash`. NULL otherwise - no text, no hash to check it
# against, or a text that is not the fitted one (see the model.ferx block in
# `ferx_save_fit()`). The hash is the engine's own (`sha256_bytes`), so this
# check needs no file and works on every R version.
.fitrx_fitted_model_text <- function(fit) {
  txt <- fit$model_text
  hash <- fit$model_hash
  if (!is.character(txt) || length(txt) != 1L || is.na(txt)) return(NULL)
  if (!is.character(hash) || length(hash) != 1L || is.na(hash) ||
      !nzchar(hash)) {
    return(NULL)
  }
  txt <- enc2utf8(txt)
  if (!validUTF8(txt)) return(NULL)
  if (!identical(ferx_rust_sha256_text(txt), tolower(hash))) return(NULL)
  txt
}

# The file is about to stand in for the fitted text: warn when it is not that text.
.fitrx_warn_model_edited <- function(model_path, model_hash) {
  if (length(model_hash) != 1L || is.na(model_hash) || !nzchar(model_hash)) {
    return(invisible())
  }
  sha256 <- get0("sha256sum", envir = asNamespace("tools"), mode = "function")
  if (is.null(sha256)) return(invisible())
  now <- unname(sha256(model_path))
  if (identical(tolower(now), tolower(model_hash))) return(invisible())
  warning(warningCondition(sprintf(paste0(
    "ferx_update_model(): the model file %s has changed since the fit (its ",
    "SHA-256 no longer matches fit$model_hash). The bundle carries the ",
    "file as it is now; on reload the theta level layout cannot be made, and ",
    "ferx_sir() / ferx_covariance() refuse the fit. Restore the file and ",
    "save again, or refit."), model_path),
    class = "ferx_model_edited_warning"))
}
