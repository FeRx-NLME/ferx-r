#' BIC variants for model selection
#'
#' The four BIC conventions an automated model search ranks candidates on, as
#' implemented by \code{ferx_core::model_selection::bic()} and by
#' \code{pharmpy.modeling.calculate_bic}. \code{fit$bic} is the classical
#' \code{ofv_data + p * log(n_obs)}, which is the \code{"fixed"} variant here;
#' Pharmpy's \code{modelsearch} and \code{iivsearch} rank on \code{"mixed"} and
#' \code{"iiv"} instead, because penalising a random-effects structure on the
#' observation count systematically favours the wrong model.
#'
#' Every variant is \code{fit$ofv_data}, the -2 log-likelihood of the data,
#' plus a penalty. On a fit with priors that is not \code{fit$ofv}, which also
#' holds the prior's share (\code{fit$ofv_prior}); without priors the two are
#' equal. The penalty is:
#'
#' \describe{
#'   \item{mixed}{Delattre et al. (2014):
#'     \code{n_random * log(n_subjects) + n_fixed * log(n_obs)}, where a free
#'     theta counts as random when it enters an individual parameter carrying
#'     an ETA or KAPPA, every free OMEGA / OMEGA_IOV element is random, and
#'     SIGMA is fixed-class unless the residual error itself carries an ETA.}
#'   \item{iiv}{\code{n_omega * log(n_subjects)} - free BSV OMEGA elements
#'     only, for comparing variability structures.}
#'   \item{random}{\code{n_parameters * log(n_subjects)}.}
#'   \item{fixed}{\code{n_parameters * log(n_obs)} - reproduces \code{fit$bic}.}
#' }
#'
#' ferx-core computes the number from the fit's bundle (\code{fit$bundle}). The
#' class tally is \code{fit$bic_inputs}, which the engine fills from the same
#' packed parameter mask it counts \code{n_parameters} from, so the variants
#' can be recomputed for a saved fit without the model or data in hand.
#'
#' @param fit A \code{ferx_fit} object returned by \code{\link{ferx_fit}} or
#'   \code{\link{ferx_load_fit}}.
#' @param type Which penalty convention to apply: \code{"mixed"} (default),
#'   \code{"fixed"}, \code{"iiv"} or \code{"random"}.
#' @return A single numeric: the BIC under \code{type}. \code{NA_real_}, with
#'   a warning, when ferx-core's \code{bic()} reports \code{NaN}: for example
#'   a tally that disagrees with \code{n_parameters} (an edited or damaged
#'   bundle), a fit with no scored record, or a zero subject count under a
#'   convention that needs its logarithm. A fit with no free parameter returns
#'   its \code{ofv_data} under every convention, as long as it has a scored
#'   record.
#'   A variational-inference fit with no OFV (\code{method = "vi"} under the
#'   default \code{vi_final_ofv = "none"}, whose \code{fit$ofv} is \code{NaN})
#'   gives \code{NA_real_} with a warning that points at
#'   \code{vi_final_ofv = "laplace"} or a \code{c("vi", "laplace")} chain with
#'   \code{agq_eval_only = TRUE}. So does a SAEM fit whose OFV is the SAEM
#'   objective (the default \code{saem_ofv = "saem"}), which is not a
#'   likelihood; refit with \code{saem_ofv = "imp"} for one. So does a fit
#'   with no \code{.fitrx} bundle (one the engine could not serialize, or one
#'   made by an older ferx), since the BIC is computed from the bundle.
#' @examples
#' \dontrun{
#' ex  <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data)
#' ferx_bic(fit)                  # mixed, the search default
#' ferx_bic(fit, "fixed")         # == fit$bic
#' }
#' @seealso \code{\link{check_strictness}} for the eligibility gates a search
#'   applies before ranking on one of these.
#' @family diagnostics
#' @export
ferx_bic <- function(fit, type = c("mixed", "fixed", "iiv", "random")) {
  if (!inherits(fit, "ferx_fit")) {
    stop("`fit` must be a ferx_fit object (from ferx_fit() or ferx_load_fit())",
         call. = FALSE)
  }
  type <- match.arg(type)

  # A VI fit under `vi_final_ofv = none` has no OFV to penalise (#507): say
  # why, rather than passing its NaN on as a BIC.
  if (.ferx_vi_ofv_missing(fit)) {
    warning(.ferx_vi_ofv_note(), call. = FALSE)
    return(NA_real_)
  }
  # Likewise a SAEM fit whose OFV is the SAEM objective (ferx-core #2973): not a
  # likelihood, so there is nothing to build a BIC from.
  if (identical(fit$saem_objective$kind, "saem")) {
    warning("The fit's OFV is the SAEM objective (NONMEM SAEMOBJ), not a ",
            "likelihood, so it has no BIC. Refit with ",
            "settings = list(saem_ofv = \"imp\") for an importance-sampled -2 log L.",
            call. = FALSE)
    return(NA_real_)
  }

  # The BIC is computed from the fit's bytes. A fit the engine could not
  # serialize is still a fit (only a save refuses it), so NA, not an error:
  # a refit would fail to serialize the same way.
  bundle <- fit$bundle
  if (!is.raw(bundle) || !length(bundle)) {
    warning("This fit carries no .fitrx bundle (the engine could not ",
            "serialize it, or an older ferx made it), and ferx_bic() computes ",
            "the BIC from the bundle.", call. = FALSE)
    return(NA_real_)
  }
  # Core's `model_selection::bic()` on the fit's own bytes: the penalty on
  # `ofv_data`, the -2 log L without a prior's share, never `fit$ofv` (#889).
  bic <- ferx_rust_bic(bundle, type)
  # Core gives NaN without a reason. The warning gives core's documented cases
  # as examples rather than re-checking them here, which would copy its logic
  # into R.
  if (is.nan(bic)) {
    warning("ferx-core reports no \"", type, "\" BIC for this fit, for ",
            "example because its parameter tally (bic_inputs) does not add up ",
            "to n_parameters (an edited or damaged bundle), or because the ",
            "convention needs the log of a zero subject or record count.",
            call. = FALSE)
    return(NA_real_)
  }
  bic
}
