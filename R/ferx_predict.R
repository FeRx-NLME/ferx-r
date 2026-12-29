#' Population predictions from a NLME model
#'
#' Computes population-level predictions (eta = 0) for all subjects.
#'
#' @details
#' Only continuous (Gaussian) endpoints are predicted. A \code{[binary_model]}
#' or \code{[count_model]} endpoint has no rows here: there is no prediction
#' function for it yet (ferx-r #274). The fit's own records carry their
#' probabilities (or mean counts) in \code{fit$sdtab}: \code{PRED} at
#' eta = 0, \code{IPRED} at the EBEs. For other records or times, use
#' \code{\link{ferx_simulate}(..., fit = fit)}: each row carries its draw in
#' \code{DV_SIM} and the probability P(DV = 1) (or the mean count) it was
#' drawn around in \code{IPRED}. With \code{etas = fit} that \code{IPRED} is
#' the value at each fitted subject's EBEs, and with an \code{etas} frame of
#' zeros (on an IOV model, a \code{kappas} frame of zeros too) the value at
#' eta = 0. With drawn etas, the mean of \code{IPRED} over
#' replicates is averaged over the random effects, so once the model has an
#' eta it is neither \code{PRED} nor \code{IPRED}. See the "Binary and count
#' endpoints" section of the simulation article.
#'
#' @param model Path to a .ferx model file
#' @param data Path to a NONMEM-format CSV, or a data.frame (see \code{\link{ferx_fit}}). When omitted, the data
#'   \code{fit} was fitted to (when \code{fit} is given and its data can still
#'   be found), otherwise the model file's \code{[data]} block
#'   (\code{path = ...}).
#'   The \code{DV} column may be left empty (\code{.} / \code{NA}) on the
#'   sampling rows - \code{PRED} is what this function produces and does not
#'   depend on the DV, so an empty cell means "predict here" (only a
#'   \code{[data_selection]} condition can read the DV). Rows marked
#'   \code{MDV = 1} are excluded, as always.
#' @param fit Optional \code{ferx_fit} result. When provided, predictions use
#'   \code{fit$theta} instead of the model file's initial estimate for theta.
#'
#' @return A data.frame with columns: ID, TIME, PRED.
#'
#'   The frame carries a \code{simulation_warnings} attribute (a character
#'   vector, empty for a clean run) holding the engine's non-fit warning
#'   bundle: model-parse, model/data, experimental-feature and ODE-solver
#'   findings, and the engine's data-reader diagnostics for \code{data},
#'   e.g. a record kept as a design point because its \code{DV}
#'   was empty, a dose that never landed, or a covariate with no value for
#'   some subjects. Reader findings the model makes moot (no doses, or a
#'   defaulted \code{CMT}, on a model with no compartments) are left out, as
#'   \code{ferx_fit()} leaves them out. They are also re-emitted as a single
#'   R warning.
#'
#' @inheritParams ferx_simulate
#' @inheritSection ferx_simulate Errors raised by the engine
#' @inheritSection ferx_simulate Theta level blocks
#'
#' @examples
#' ex <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, method = "gn", covariance = FALSE)
#' preds <- ferx_predict(ex$model, ex$data, fit = fit)
#' head(preds)
#'
#' @family simulation
#' @export
ferx_predict <- function(model, data = NULL, fit = NULL,
                         selection = c("all", "fit")) {
  selection <- .ferx_selection_arg(selection, fit, "ferx_predict")
  # `data` as the caller passed it (NULL: the fit's own), for the fit's reading.
  data <- .ferx_data_arg(data)
  data_override <- data
  if (is.null(data)) data <- .ferx_default_data(model, fit)
  if (is.null(data)) {
    stop(
      "No data supplied. Pass `data`, or add a `[data]` block ",
      "(`path = ...`) to the model file."
    )
  }
  data <- .ferx_data_arg(data)
  stopifnot(file.exists(model), file.exists(data))

  # A refusal is an R error, classed like a refused `ferx_fit()` (#385).
  res <- if (is.null(fit)) {
    .ferx_engine_call(
      ferx_rust_predict(
        model_path = normalizePath(model),
        data_path = normalizePath(data)
      ),
      model, data
    )
  } else {
    fit_pieces <- validate_fit_for_params(fit)
    fit_reading <- .ferx_fit_reading(
      fit, selection, "ferx_predict", "Refit, or use selection = \"all\".",
      model_path = model, data_path = data, model = model, data = data_override
    )
    .ferx_engine_call(
      ferx_rust_predict_from_fit(
        model_path = normalizePath(model),
        data_path = normalizePath(data),
        theta = fit_pieces$theta,
        omega_flat = fit_pieces$omega_flat,
        omega_dim = fit_pieces$omega_dim,
        sigma = fit_pieces$sigma,
        omega_iov_flat = fit_pieces$omega_iov_flat,
        omega_iov_dim = fit_pieces$omega_iov_dim,
        residual_rho = fit_pieces$residual_rho,
        residual_rho_pairs = fit_pieces$residual_rho_pairs,
        mixture_overrides = fit_pieces$mixture_overrides,
        packed_estimate   = fit_pieces$packed_estimate,
        fit_bindings = fit_pieces$fit_bindings,
        fit_reading = fit_reading,
        iov_occasion = fit_pieces$iov_occasion
      ),
      model, data
    )
  }

  # Same `simulation_warnings` channel the simulate paths use, carrying the
  # engine's non-fit warning bundle for this pass (ferx-r #283, #426). Unlike
  # simulate it has no capped steady-state equilibration notes: core's
  # `predict_diag` does not report them.
  .ferx_surface_sim_warnings(res, "ferx_predict", selection = selection)
}
