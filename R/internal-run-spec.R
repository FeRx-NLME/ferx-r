# The file a simulation runs from: `model`, or the run spec `spec` (ferx-core #948),
# never both. A run spec names its model and runs at that model's parameters, so an
# argument of `...` that brings others is refused with it.
.ferx_run_file <- function(model, spec, who, no_model, ...) {
  is_spec <- function(x) {
    is.character(x) && length(x) == 1L && tolower(tools::file_ext(x)) == "ferxsim"
  }
  no_model <- no_model || is.null(model)
  if (is.null(spec)) {
    if (no_model) stop(who, ": pass `model` or `spec`.", call. = FALSE)
    if (is_spec(model)) {
      stop(who, ": `model` is a run spec (.ferxsim); pass it as `spec`.", call. = FALSE)
    }
    return(model)
  }
  if (!no_model) {
    stop(who, ": pass `model` or `spec`, not both; the run spec names its model.",
         call. = FALSE)
  }
  given <- names(Filter(Negate(is.null), list(...)))
  if (length(given) > 0L) {
    stop(who, ": `", given[1L], "` does not go with `spec`: a run spec runs at the ",
         "parameters of its model file. Use `model` for a run from a fit.",
         call. = FALSE)
  }
  if (!is_spec(spec)) stop(who, ": `spec` must be a .ferxsim file.", call. = FALSE)
  spec
}

# The path of the dataset of a run from `file`. NULL only for a run spec whose own
# `[data]` block decides: the engine reads that.
.ferx_run_data <- function(data, file, fit, spec) {
  if (is.null(data) && is.null(spec)) {
    data <- .ferx_default_data(file, fit)
    if (is.null(data)) {
      stop(
        "No data supplied. Pass `data`, or add a `[data]` block ",
        "(`path = ...`) to the model file."
      )
    }
  }
  data <- .ferx_data_arg(data)
  arg <- if (is.null(spec)) "model" else "spec"
  .ferx_run_exists(file, arg)
  if (!is.null(data)) .ferx_run_exists(data, "data")
  data
}

.ferx_run_exists <- function(path, arg) {
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    stop("`", arg, "` must be the path of one file.", call. = FALSE)
  }
  if (!file.exists(path)) {
    stop("`", arg, "`: there is no file ", path, ".", call. = FALSE)
  }
}

# An integer argument for the glue, which takes a zero-length one as left out: so a
# value that is no single integer is refused here, not dropped there.
.ferx_run_int <- function(x, arg) {
  if (is.null(x)) return(integer(0))
  x <- suppressWarnings(as.integer(x))
  if (length(x) != 1L || is.na(x)) {
    stop("`", arg, "` must be a single integer between -", .Machine$integer.max, " and ",
         .Machine$integer.max, ".", call. = FALSE)
  }
  x
}

# The arguments that win over the file's own, for the glue: a zero-length entry is
# one the caller left out. Values are checked here because the glue casts them.
.ferx_run_args <- function(who, data, n_sim = NULL, seed = NULL, verify = NULL,
                           max_decisions = NULL, n_reps = NULL, reference = FALSE,
                           arm_labels = character(0)) {
  if (!is.null(verify) &&
      (length(verify) != 1L || is.na(verify) || !is.logical(verify))) {
    stop("`verify` must be a single TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(n_sim)) {
    n_sim <- as.integer(n_sim)
    if (length(n_sim) != 1L || is.na(n_sim) || n_sim < 1L) {
      stop("`n_sim` must be a single positive integer.", call. = FALSE)
    }
  }
  if (!is.null(n_reps) &&
      (!is.numeric(n_reps) || length(n_reps) != 1L || !is.finite(n_reps) ||
       n_reps != round(n_reps) || n_reps < 1 || n_reps > .Machine$integer.max)) {
    stop(who, ": `n_reps` must be a single whole number ",
         ">= 1 (assay replicates per subject run; 1 is a run without ",
         "replicates).", call. = FALSE)
  }
  max_decisions <- .ferx_run_int(max_decisions, "max_decisions")
  list(
    n_sim = as.integer(n_sim),
    seed = .ferx_run_int(seed, "seed"),
    verify = as.logical(verify),
    max_decisions = max_decisions[max_decisions > 0L],
    n_reps = as.integer(n_reps),
    data = if (is.null(data)) character(0) else normalizePath(data),
    reference = reference,
    arm_labels = unname(arm_labels)
  )
}

# Put the `record` the glue attached to a run back on its final result. A run no file
# can state (`unwritable`) keeps the table and loses the text.
.ferx_run_record <- function(res, record, unwritable) {
  attr(res, "verification") <- record$verification
  attr(res, "resolved_spec") <- if (!unwritable) record$resolved_spec
  res
}

# Whether the text of a run is a run spec, not a complete model file. Block names
# ignore case, as in the engine.
.ferx_is_spec_text <- function(text) {
  any(grepl("^\\s*\\[\\s*model\\s*\\]", strsplit(text, "\n", fixed = TRUE)[[1L]],
            ignore.case = TRUE))
}

# The run record is a table and a whole file: say where it is, do not print it.
#' @export
print.ferx_adaptive_simulation <- function(x, ...) {
  tables <- unclass(x)
  attr(tables, "verification") <- NULL
  attr(tables, "resolved_spec") <- NULL
  print(tables, ...)
  cat("Run record: attr(x, \"verification\")",
      if (!is.null(attr(x, "resolved_spec"))) "and ferx_spec_resolved(x, path)", "\n")
  invisible(x)
}

#' Write the resolved run spec of a simulation
#'
#' A simulation started from a file keeps that file with every run option and
#' default written in and its paths absolute. Run the written file without
#' other arguments and the run repeats, to the bit, as long as the model and
#' data files it names have not changed. The \code{summary_probs},
#' \code{summary_thresholds} and \code{decompose} of
#' \code{\link{ferx_simulate_adaptive}} are no part of the file: they shape the
#' summary tables, not the simulation. Pass them again for the same tables.
#'
#' @section Verification table:
#' \code{attr(result, "verification")} is a data frame of what was run: one row
#' with the SHA-256 of the run spec (\code{CHECK} \code{"spec_hash"}), one with
#' that of the model file (\code{"model_hash"}), and one
#' \code{"override:<key>"} row for each value an argument replaced, with the
#' file's value in \code{EXPECTED} (\code{NA} when it states none) and the
#' argument in \code{FOUND}. The dataset taken from \code{fit} is such a value
#' too. A negative \code{seed} is shown as the unsigned number the engine uses.
#'
#' @param result The result of \code{\link{ferx_simulate}} with \code{spec}, or
#'   of \code{\link{ferx_simulate_adaptive}}.
#' @param path The file to write. Its extension is \code{.ferxsim}. When the
#'   model file itself held a block the run had to write to, the text is a
#'   complete model file, and the extension is \code{.ferx}.
#' @return \code{path}, invisibly.
#'
#' @section Errors:
#' A run no file can state has no resolved spec: one with a data frame as
#' \code{data}, with \code{fit}, \code{etas} or \code{uncertainty}, with
#' \code{horizon} or \code{match}, or with a value a block cannot hold, such
#' as a path with a \code{#}. Nor has a \code{\link{ferx_simulate}} run whose
#' model file holds a \code{[simulation]} block: its text would be a complete
#' model file, whose block \code{ferx_simulate(model = )} does not read.
#'
#' @examples
#' \dontrun{
#' res <- ferx_simulate_adaptive(spec = "vanco_tdm.ferxsim", seed = 7L)
#' attr(res, "verification")
#' ferx_spec_resolved(res, "vanco_tdm_seed7.ferxsim")
#' again <- ferx_simulate_adaptive(spec = "vanco_tdm_seed7.ferxsim")
#' }
#'
#' @family simulation
#' @export
ferx_spec_resolved <- function(result, path) {
  text <- attr(result, "resolved_spec", exact = TRUE)
  if (is.null(text)) {
    stop("ferx_spec_resolved: this result has no resolved spec. A run has one when it ",
         "was started from a file (for ferx_simulate(), from `spec`) and that file can ",
         "state it: not with a data frame as ",
         "`data`, a fit, supplied etas, `horizon` or `match`, a path with a `#`, or, for ",
         "ferx_simulate(), a model file with a [simulation] block.", call. = FALSE)
  }
  is_spec <- .ferx_is_spec_text(text)
  ext <- if (is_spec) "ferxsim" else "ferx"
  if (!identical(tolower(tools::file_ext(path)), ext)) {
    stop("ferx_spec_resolved: `path` must end in .", ext, ": the text is a ",
         if (is_spec) "run spec." else "complete model file.", call. = FALSE)
  }
  writeBin(charToRaw(enc2utf8(text)), path)
  invisible(path)
}
