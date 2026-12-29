#' Simulate with parameter-uncertainty propagation
#'
#' For each parameter set drawn from the uncertainty distribution, the
#' per-subject random-effect / residual-error simulator runs
#' \code{n_sim_per_draw} times. The result includes both individual
#' variability (etas, epsilons) and parameter uncertainty - useful for
#' uncertainty-aware VPCs, dose-recommendation intervals, and any analysis
#' where treating the ML estimates as fixed would understate variability.
#'
#' Two uncertainty sources are supported:
#' \describe{
#'   \item{\code{method = "asymptotic"}}{Multivariate normal around the ML
#'     estimate in the engine's packed (log-theta, Cholesky-omega, log-sigma)
#'     parameter space, using \code{fit$cov_matrix}. Requires \code{fit}
#'     to come from a \code{ferx_fit()} call with \code{covariance = TRUE}.}
#'   \item{\code{method = "sir"}}{Sample with replacement from
#'     \code{fit$sir_resamples}. Requires SIR draws kept on the fit:
#'     \code{ferx_sir(fit, sir_keep_samples = TRUE)}, or
#'     \code{ferx_fit(..., sir = TRUE, settings = list(sir_keep_samples = TRUE))}.
#'     A fit saved with \code{ferx_save_fit()} keeps them through
#'     \code{ferx_load_fit()}.}
#' }
#'
#' @section Bounded thetas and \code{logit_probability} draws:
#' A theta used as \code{inv_logit(logit(THETA) + ETA)} (a
#' \code{logit_probability} theta, such as \code{THETA_F} in the bundled
#' \code{bioavailability} example) is drawn on the logit scale, not the packed
#' log scale. Its centre is \code{logit(THETA)} and its variance comes from
#' \code{fit$cov_matrix} by the delta method, the same one behind the
#' natural-scale confidence interval \code{\link{ferx_estimates}} reports for
#' that theta. Each draw is then mapped back through \code{inv_logit()}, so
#' every draw lies strictly inside (0, 1) and follows the logit-normal
#' distribution the fit implies. SIR proposals are built the same way. Before
#' ferx-core #1548 these draws were log-normal: draws above a declared upper
#' bound below 1 were rejected, which truncated the distribution, and draws
#' above 1 were clamped to a probability of 1.
#'
#' A FIX'd \code{logit_probability} theta is not drawn. A free one whose
#' estimate is not strictly inside (0, 1) has no logit, so the engine refuses
#' to draw it. Declare its upper bound below 1 (e.g. \code{0.999}) and refit.
#'
#' @param model Path to a .ferx model file
#' @param data Path to a NONMEM-format CSV, or a data.frame (see \code{\link{ferx_fit}}), (provides population structure).
#'   The \code{DV} column may be left empty (\code{.} / \code{NA}) on the
#'   sampling rows - the DV is what the simulation produces, so an empty cell
#'   means "simulate here" (a placeholder value is not needed). Rows marked
#'   \code{MDV = 1} are excluded, as always. Kept empty-DV records are reported
#'   in the \code{simulation_warnings} attribute and re-emitted as an R warning:
#'   \code{ferx_fit()} skips those same records, so simulated rows at those
#'   times have no counterpart in a fit's \code{sdtab} (do not overlay the two,
#'   e.g. in a VPC). Every other data-reader diagnostic the engine raises for
#'   \code{data} - a dose that never landed, a covariate with no value for some
#'   subjects, and so on - travels the same channel, as do the model/data and
#'   ODE-solver findings \code{ferx_simulate()} reports and a note naming each
#'   parameter draw skipped because it landed in the flip-flop regime of a
#'   twin-less inverse-Gaussian model (a transit model has none, ferx-core #3258).
#' @param fit A \code{ferx_fit} result. Must carry either \code{cov_matrix}
#'   (asymptotic) or \code{sir_resamples} (SIR) depending on \code{method}.
#' @param n_uncertainty_draws Number of parameter sets to draw from the
#'   uncertainty distribution
#' @param n_sim_per_draw Number of eta/eps replicates per parameter draw
#' @param method Either \code{"asymptotic"} (default) or \code{"sir"}
#' @param seed Random seed for reproducibility
#' @param horizon Optional administrative censoring time for time-to-event
#'   (TTE) endpoints, applied to every draw, as in \code{\link{ferx_simulate}}
#'   (ferx-core #2003). A finite, positive \code{horizon} is required to
#'   simulate a repeated-event (\code{type = rtte}) or drug-driven (joint
#'   PK-TTE) model; without one such a model is refused
#'   (\code{E_SIMULATE_HORIZON}). Purely-Gaussian models ignore it. \code{NULL}
#'   (default) leaves it unset.
#'
#' @return A data.frame with columns: DRAW, SIM, ID, TIME, CMT, IPRED, DV_SIM,
#'   OBSERVED, each holding what it holds in \code{\link{ferx_simulate}}:
#'   \code{CMT} is the observation compartment, and \code{OBSERVED} is the
#'   event indicator of a TTE row (1 = the event fired before \code{horizon},
#'   0 = censored) and \code{NA} on every other row. It never echoes the input
#'   \code{DV}.
#'   A \code{[mixture]} model adds an integer \code{MIXNUM} column, the class
#'   each subject was drawn into for that \code{DRAW} and \code{SIM}; it is
#'   absent for any other model. A record simulated from a data file adds an
#'   integer \code{ROW} column, last: its data-file row, as in
#'   \code{\link{ferx_simulate}}.
#'   Row count: \code{n_uncertainty_draws * n_sim_per_draw * n_obs}.
#'
#'   The frame carries the parameters each subject was drawn with - under its
#'   own \code{DRAW}'s theta - as \code{attr(sim, "parameters")}, one row per
#'   \code{(DRAW, SIM, ID)}; read it with \code{\link{ferx_sim_parameters}},
#'   which documents its columns and the first-observation-row
#'   (\code{FIRSTONLY}) convention its values follow.
#'
#' @section Mixture models:
#' On a \code{[mixture]} fit each subject draws its class from the mixing
#' probabilities afresh in every \code{DRAW} and \code{SIM}, as NONMEM's
#' \code{$SIM} does under \code{$MIX}, and is simulated under that class's
#' Omega and Sigma, drawn with the rest of the parameters: a per-class override
#' (\code{omega(k)} / \code{sigma(k)} in \code{[mixture]}) is drawn around its
#' fitted value in \code{fit$mixture_overrides}, and a FIX one, or one collapsed
#' onto the internal guard and listed in \code{fit$held_at_bound}, is held there.
#' \code{MIXNUM} reports the class drawn.
#'
#' @param selection Which records of \code{data} are read: \code{"all"}
#'   (default), every record, or \code{"fit"}, the data as \code{fit} read
#'   them. See \code{selection} in \code{\link{ferx_simulate}}, which
#'   describes both with a \code{fit}.
#' @inheritParams ferx_simulate
#' @inheritSection ferx_simulate Errors raised by the engine
#' @inheritSection ferx_simulate Theta level blocks
#'
#' @examples
#' \dontrun{
#' ex  <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, covariance = TRUE)
#'
#' # Asymptotic (default): fast, MVN draws around the ML estimate
#' sims <- ferx_simulate_with_uncertainty(
#'   ex$model, ex$data, fit,
#'   n_uncertainty_draws = 200, n_sim_per_draw = 10
#' )
#' head(sims)         # SIM, ID, TIME, IPRED, DV_SIM
#' range(sims$DV_SIM) # sanity check on simulated range
#'
#' # SIR method: requires sir = TRUE + sir_keep_samples = TRUE at fit time
#' fit_sir <- ferx_fit(ex$model, ex$data,
#'                     covariance = TRUE, sir = TRUE,
#'                     settings = list(sir_keep_samples = TRUE))
#' sims_sir <- ferx_simulate_with_uncertainty(
#'   ex$model, ex$data, fit_sir,
#'   n_uncertainty_draws = 200, n_sim_per_draw = 10,
#'   method = "sir"
#' )
#'
#' # Summarise: 90% prediction interval per time point
#' pi90 <- aggregate(DV_SIM ~ TIME, data = sims,
#'                   FUN = function(x) quantile(x, c(0.05, 0.5, 0.95)))
#' }
#'
#' @family simulation
#' @export
ferx_simulate_with_uncertainty <- function(model, data, fit,
                                           n_uncertainty_draws = 100L,
                                           n_sim_per_draw = 1L,
                                           method = c("asymptotic", "sir"),
                                           seed = 42L,
                                           horizon = NULL,
                                           selection = c("all", "fit")) {
  selection <- .ferx_selection_arg(selection, fit,
                                   "ferx_simulate_with_uncertainty")
  data <- .ferx_data_arg(data)
  stopifnot(file.exists(model), file.exists(data))
  method <- match.arg(method)
  if (!is.null(horizon) &&
      (length(horizon) != 1L || !is.numeric(horizon) || !is.finite(horizon) ||
         horizon <= 0)) {
    stop("`horizon` must be a single finite positive number (or NULL).",
         call. = FALSE)
  }

  # Check the cheap, user-facing arg constraints before the fit-object
  # validation so callers passing `n_uncertainty_draws = 0` see the obvious
  # error rather than a follow-on complaint about `cov_matrix` / `sir_resamples`.
  if (n_uncertainty_draws < 1L) {
    stop("`n_uncertainty_draws` must be >= 1.")
  }
  if (n_sim_per_draw < 1L) {
    stop("`n_sim_per_draw` must be >= 1.")
  }

  fit_pieces <- validate_fit_for_params(fit)
  unc_pieces <- validate_fit_for_uncertainty(fit, method)
  fit_reading <- .ferx_fit_reading(
    fit, selection, "ferx_simulate_with_uncertainty",
    "Refit, or use selection = \"all\".",
    model_path = model, data_path = data, model = model, data = data
  )

  # A refusal is an R error, classed like a refused `ferx_fit()` (#385). A
  # horizon refusal names the engine's option, backticked when it is missing
  # and bare when a value is refused (one below a subject's entry time); here
  # it is this argument either way, so the bare name is swapped.
  res <- .ferx_engine_spelling(.ferx_engine_call(
    ferx_rust_simulate_with_uncertainty(
      model_path           = normalizePath(model),
      data_path            = normalizePath(data),
      theta                = fit_pieces$theta,
      omega_flat           = fit_pieces$omega_flat,
      omega_dim            = fit_pieces$omega_dim,
      sigma                = fit_pieces$sigma,
      omega_iov_flat       = fit_pieces$omega_iov_flat,
      omega_iov_dim        = fit_pieces$omega_iov_dim,
      method               = method,
      cov_matrix_flat      = unc_pieces$cov_matrix_flat,
      cov_matrix_dim       = unc_pieces$cov_matrix_dim,
      sir_resamples_flat   = unc_pieces$sir_resamples_flat,
      sir_resamples_n      = unc_pieces$sir_resamples_n,
      sir_resamples_dim    = unc_pieces$sir_resamples_dim,
      residual_rho         = fit_pieces$residual_rho,
      residual_rho_pairs   = fit_pieces$residual_rho_pairs,
      # The fitted per-class overrides (ferx-core #1765); each subject runs
      # under its drawn class's Omega and Sigma (ferx-core #2163).
      mixture_overrides    = fit_pieces$mixture_overrides,
      packed_estimate      = fit_pieces$packed_estimate,
      fit_bindings         = fit_pieces$fit_bindings,
      fit_reading          = fit_reading,
      iov_occasion         = fit_pieces$iov_occasion,
      n_uncertainty_draws  = as.integer(n_uncertainty_draws),
      n_sim_per_draw       = as.integer(n_sim_per_draw),
      seed                 = as.integer(seed),
      # -1 is the glue's "unset", as in `ferx_simulate()`.
      horizon              = if (is.null(horizon)) -1 else as.numeric(horizon)
    ),
    model, data
  ), "E_SIMULATE_HORIZON", "SimulateUncertaintyOptions.horizon", "horizon")

  # Same `simulation_warnings` channel `ferx_simulate()` uses - here it carries
  # the engine's warning bundle for the run, skipped draws included (ferx-r #426).
  .ferx_surface_sim_warnings(res, "ferx_simulate_with_uncertainty",
                             selection = selection)
}

# Internal: pull the uncertainty payload out of a ferx_fit result, validate it
# matches the requested method, and return flat representations for FFI. The
# empty branches give the Rust side something to ignore - it switches on
# `method` and only inspects the relevant arrays.
validate_fit_for_uncertainty <- function(fit, method) {
  if (method == "none") {
    # No uncertainty requested (`ferx_simulate_adaptive()` without
    # `uncertainty`): the empty payload, whatever the fit carries.
    return(list(
      cov_matrix_flat    = numeric(0),
      cov_matrix_dim     = 0L,
      sir_resamples_flat = numeric(0),
      sir_resamples_n    = 0L,
      sir_resamples_dim  = 0L
    ))
  }
  if (method == "asymptotic") {
    cov <- fit$cov_matrix
    if (is.null(cov) || length(cov) == 0L) {
      stop("`fit$cov_matrix` is empty - re-fit with `covariance = TRUE` for ",
           "asymptotic uncertainty.")
    }
    # `cov` is a square R matrix after `process_fit_result()`. Flatten
    # row-major to match the engine's `DMatrix::from_row_slice` reader on
    # the Rust side - same convention used for `omega` above. The
    # transpose is mathematically a no-op for any well-formed covariance
    # (which must be symmetric), but the explicit `t()` keeps the FFI
    # contract uniform with `omega_flat` and prevents a future footgun
    # if the Rust reader ever changes.
    if (!is.matrix(cov) || nrow(cov) != ncol(cov)) {
      stop("`fit$cov_matrix` must be a square matrix.")
    }
    list(
      cov_matrix_flat    = as.numeric(t(cov)),
      cov_matrix_dim     = as.integer(nrow(cov)),
      sir_resamples_flat = numeric(0),
      sir_resamples_n    = 0L,
      sir_resamples_dim  = 0L
    )
  } else {
    resamples <- fit$sir_resamples
    n <- fit$sir_resamples_n
    d <- fit$sir_resamples_dim
    if (is.null(resamples) || length(resamples) == 0L ||
        is.null(n) || n == 0L || is.null(d) || d == 0L) {
      why <- if (is.null(fit$sir_settings)) "SIR has not run on this fit"
             else "SIR did not keep its draws"
      stop("`fit$sir_resamples` is empty: ", why, ". ",
           "Run `fit <- ferx_sir(fit, sir_keep_samples = TRUE)`, or fit with ",
           "`ferx_fit(..., sir = TRUE, settings = list(sir_keep_samples = TRUE))`.")
    }
    list(
      cov_matrix_flat    = numeric(0),
      cov_matrix_dim     = 0L,
      sir_resamples_flat = as.numeric(resamples),
      sir_resamples_n    = as.integer(n),
      sir_resamples_dim  = as.integer(d)
    )
  }
}
