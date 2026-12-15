#' Quick convergence check with an optimizer trace
#'
#' Runs a short pilot fit (a budget of 5, or 20 SAEM iterations)
#' with \code{optimizer_trace = TRUE} so you can inspect how the optimizer
#' moves from the initial parameter values before committing to a full fit.
#' Useful for diagnosing poor starting values, ill-scaled parameters, or
#' structural model issues.
#'
#' @param model Path to a \code{.ferx} model file, or a \code{ferx_model}
#'   object created by \code{\link{ferx_model}}. When a \code{ferx_model} is
#'   passed and \code{data} is not supplied, the data path on the object is
#'   used.
#' @param data  Path to a NONMEM-format CSV file, or a data.frame (see \code{\link{ferx_fit}}). Optional when \code{model}
#'   is a \code{ferx_model} that already carries a data path, or when the model
#'   file declares a \code{[data]} block (\code{path = ...}).
#' @param method Estimation method string, passed to \code{\link{ferx_fit}}.
#'   Default \code{"focei"}.
#' @param maxiter Budget of the pilot fit. For every method but SAEM it is
#'   passed as the \code{maxiter} setting, in the unit \code{\link{ferx_fit}}
#'   documents for it (objective evaluations on the NLopt optimizers,
#'   iterations otherwise). For SAEM, which does not cap its iterations with
#'   \code{maxiter}, it is the total number of SAEM iterations, split
#'   between \code{n_exploration} (the larger half) and
#'   \code{n_convergence}. Default: 5, or 20 for SAEM (to get a meaningful
#'   accept-rate trajectory).
#' @param ... Additional arguments forwarded verbatim to
#'   \code{\link{ferx_fit}} (e.g. \code{threads}, \code{settings}).
#'
#' @return A named list with:
#'   \item{fit}{The \code{ferx_fit} object from the pilot run}
#'   \item{trace}{The trace data frame (from \code{\link{ferx_trace}})}
#'   \item{summary}{A one-row data frame with \code{n_iter}, \code{ofv_start},
#'     \code{ofv_end}, \code{ofv_drop}, and \code{converged}}
#'
#' @examples
#' \dontrun{
#' ex  <- ferx_example("warfarin")
#'
#' # Check initial values before committing to a full FOCEI fit
#' chk <- ferx_check_init(ex$model, ex$data)
#'
#' # OFV drop confirms the gradient is pointing in the right direction
#' chk$summary   # ofv_start, ofv_end, ofv_drop
#'
#' # Inspect per-iteration trace to spot early divergence or slow descent
#' plot(chk$fit)
#'
#' # Pipe style: data flows in from the ferx_model object
#' ex$data |>
#'   ferx_model(ex$model) |>
#'   ferx_check_init(method = "focei")
#' }
#'
#' @family fitting
#' @export
ferx_check_init <- function(model, data = NULL, method = "focei", maxiter = NULL, ...) {
  if (inherits(model, "ferx_model")) {
    if (is.null(data)) data <- model$data
    model <- model$model
  }
  if (is.null(data)) data <- .ferx_model_data_path(model)
  if (is.null(data)) {
    stop(
      "No data supplied. Pass `data`, or add a `[data]` block ",
      "(`path = ...`) to the model file."
    )
  }
  is_saem <- tolower(method) == "saem"
  if (is.null(maxiter)) maxiter <- if (is_saem) 20L else 5L
  maxiter <- as.integer(maxiter)
  # SAEM reads `maxiter` as its M-step budget, not an iteration cap: the
  # pilot's iterations go to its two phases instead.
  pilot <- if (is_saem) {
    n_convergence <- max(1L, maxiter %/% 2L)
    list(n_exploration = max(1L, maxiter - n_convergence),
         n_convergence = n_convergence)
  } else {
    list(maxiter = maxiter)
  }
  dots <- list(...)
  # The budget flows through settings in ferx_fit (not a dedicated arg);
  # merge with any user-supplied settings, letting the budget win.
  dots$settings <- c(pilot, dots$settings)
  dots$settings <- dots$settings[!duplicated(names(dots$settings))]

  fit <- do.call(ferx_fit, c(
    list(model           = model,
         data            = data,
         method          = method,
         covariance      = FALSE,
         verbose         = FALSE,
         optimizer_trace = TRUE),
    dots
  ))
  tr <- ferx_trace(fit)
  ofv_start <- tr$ofv[1L]
  ofv_end   <- tr$ofv[nrow(tr)]
  summary_df <- data.frame(
    n_iter     = nrow(tr),
    ofv_start  = ofv_start,
    ofv_end    = ofv_end,
    ofv_drop   = ofv_start - ofv_end,
    converged  = isTRUE(fit$converged),
    stringsAsFactors = FALSE
  )
  list(fit = fit, trace = tr, summary = summary_df)
}
