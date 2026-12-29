#' Structured warnings from a ferx fit
#'
#' Returns or prints the warnings produced by a fit, classified by severity
#' (\code{critical}, \code{warning}, \code{info}) and category. Severity and
#' category are assigned by the ferx-core engine (for engine warnings) or by
#' the R diagnostics layer (for condition number and ETA normality); the R
#' side never re-parses message text to guess severity. A fit read back with
#' \code{\link{ferx_load_fit}} carries the same table as the fit it was saved
#' from, \code{details} payloads included.
#'
#' @param fit A \code{ferx_fit} object returned by \code{\link{ferx_fit}}.
#' @param as_df Logical. When \code{TRUE}, returns the raw data frame
#'   (\code{severity}, \code{category}, \code{message}, \code{source_method},
#'   \code{details}) instead of pretty-printing. Default \code{FALSE}.
#'   \code{details} is a list column: the warning's structured payload from
#'   ferx-core (for example \code{unusable_subjects} on
#'   \code{W_NONFINITE_OBJECTIVE}), as a named list, or \code{NULL} for a
#'   warning that carries none. The printed summary names the payload's
#'   fields under each warning that has one.
#' @return When \code{as_df = TRUE}, a data frame. Otherwise the same data
#'   frame invisibly, after printing a grouped, colour-coded summary
#'   (critical first, then warning, then info).
#' @examples
#' ex  <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, method = "gn", covariance = FALSE)
#' ferx_get_warnings(fit)
#' ferx_get_warnings(fit, as_df = TRUE)
#' @family diagnostics
#' @export
ferx_get_warnings <- function(fit, as_df = FALSE) {
  if (!inherits(fit, "ferx_fit")) {
    stop("`fit` must be a ferx_fit object")
  }
  df <- .ferx_fit_warnings(fit)
  df$details <- .ferx_row_details(df, fit$warning_details)
  if (isTRUE(as_df)) {
    return(df)
  }

  use_cli   <- .ferx_use_cli()
  model_lbl <- fit$model_name %||% "fit"
  cat(sprintf("ferx fit warnings  (%s)\n", model_lbl))
  cat(strrep("-", 49), "\n", sep = "")

  if (nrow(df) == 0L) {
    cat("  No warnings.\n")
    cat(strrep("-", 49), "\n", sep = "")
    return(invisible(df))
  }

  order_lvl <- c(critical = 1L, warning = 2L, info = 3L)
  sev_key <- order_lvl[df$severity]
  sev_key[is.na(sev_key)] <- 99L
  df_ord <- df[order(sev_key), , drop = FALSE]

  label_for <- function(sev) {
    switch(sev,
      critical = .ferx_style("[CRITICAL]", "red",    use_cli),
      warning  = .ferx_style("[WARNING] ", "yellow", use_cli),
      info     = .ferx_style("[INFO]    ", "dim",    use_cli),
      sprintf("[%s]", toupper(sev))
    )
  }
  wrap_indent <- function(text, indent = "            ", width = 70L) {
    parts <- strwrap(text, width = width)
    paste0(indent, parts, collapse = "\n")
  }

  for (i in seq_len(nrow(df_ord))) {
    row <- df_ord[i, ]
    cat(sprintf("%s %s\n", label_for(row$severity), row$category))
    cat(wrap_indent(row$message), "\n", sep = "")
    guide <- .ferx_warning_guidance(row$category, message = row$message)
    if (!is.null(guide)) {
      cat(.ferx_style(wrap_indent(guide), "dim", use_cli), "\n", sep = "")
    }
    d <- row$details[[1L]]
    if (is.list(d) && length(d) > 0L && !is.null(names(d))) {
      cat(.ferx_style(wrap_indent(paste0(
        "details: ", paste(names(d), collapse = ", "),
        " (ferx_get_warnings(fit, as_df = TRUE)$details)"
      )), "dim", use_cli), "\n", sep = "")
    }
    cat("\n")
  }

  n_crit <- sum(df$severity == "critical")
  n_warn <- sum(df$severity == "warning")
  n_info <- sum(df$severity == "info")
  cat(strrep("-", 49), "\n", sep = "")
  cat(sprintf("%s   %s   %s\n",
    .ferx_style(sprintf("%d CRITICAL", n_crit), if (n_crit > 0) "red" else "dim", use_cli),
    .ferx_style(sprintf("%d WARNING",  n_warn), if (n_warn > 0) "yellow" else "dim", use_cli),
    .ferx_style(sprintf("%d INFO",     n_info), "dim", use_cli)
  ))
  invisible(df)
}

# Each row's `details` payload (ferx-core #2268) from `fit$warning_details`:
# the entry with the row's message and category, NULL for a row without one
# (most rows; every R-side diagnostic). A list column, one element per row.
.ferx_row_details <- function(df, entries) {
  out <- vector("list", nrow(df))
  for (e in entries %||% list()) {
    hit <- which(df$message == (e$message %||% "") & df$category == (e$category %||% ""))
    for (i in hit) out[i] <- list(e$details)
  }
  out
}

# The fit's warnings as one structured table: `fit$warnings_structured`, in
# the four columns `ferx_get_warnings()` reports. A fresh fit and a loaded one
# carry the same table (#760), so nothing is re-derived from the flat strings.
.ferx_fit_warnings <- function(fit) {
  cols <- c("severity", "category", "message", "source_method")
  ws <- fit$warnings_structured
  if (!is.data.frame(ws)) {
    ws <- as.data.frame(setNames(rep(list(character(0)), 4L), cols),
                        stringsAsFactors = FALSE)
  }
  ws[, cols, drop = FALSE]
}

# Guidance for the `mu_referencing` category. ferx-core's classifier gives this
# code two severities: Warning for "not mu-referenced" (a parameter the
# closed-form updates cannot use) and Info for every other mu-referencing note.
.ferx_mu_referencing_guidance <- function(message = "") {
  if (grepl("not mu-referenced", message, ignore.case = TRUE)) {
    return(paste0(
      "The listed individual parameters are not mu-referenced, so the ",
      "closed-form updates SAEM and IMPMAP use for mu-referenced parameters do ",
      "not apply to them and convergence can be slower or less stable. Where ",
      "possible, write them as typical value times exp(ETA), e.g. ",
      "CL = TVCL * exp(ETA_CL)."
    ))
  }
  "Mu-referencing note (informational): it reports how mu-referencing was detected or applied for the listed parameters. No action needed."
}

# Guidance for the `lower_optimum_probe` category (ferx-core #3366): after a
# converged single-start FOCE(I)/Laplace/GN fit with an Omega correlation at
# |rho| >= 0.99, ferx refits once from the initial Omega. Its message starts
# with W_LOWER_OPTIMUM_FOUND (Critical) or W_LOWER_OPTIMUM_NOT_FOUND (Info).
.ferx_lower_optimum_guidance <- function(message = "") {
  if (grepl("W_LOWER_OPTIMUM_FOUND", message, fixed = TRUE)) {
    return(paste0(
      "A refit from the initial Omega reached an OFV more than 0.5 lower, so ",
      "the reported estimates are a local optimum. Refit from the estimates in ",
      "the warning's details (refit), or with settings = list(n_starts = 4L), ",
      "and keep the lower fit."
    ))
  }
  "Lower-optimum check (informational): the fit ended with an Omega correlation of |rho| >= 0.99, so ferx refit once from the initial Omega and found nothing lower. No action needed."
}

# Guidance for the `optimizer_config` category. Warning for "global_search
# disabled" - the CRS2-LM pre-search failed at runtime and the fit ran without
# it - and Info for the other global_search notes.
.ferx_optimizer_config_guidance <- function(message = "") {
  if (grepl("global_search disabled", message, ignore.case = TRUE)) {
    return(paste0(
      "The global pre-search (CRS2-LM) could not start, so the fit ran from the ",
      "declared initial values without it and may have settled in a local ",
      "optimum. Check the reason quoted in the message, or cover the parameter ",
      "space another way, e.g. settings = list(n_starts = 4L)."
    ))
  }
  "Optimizer configuration note (informational)."
}

# Guidance for the `flip_flop` category. Two emitters share it: the auto-reroute
# note (the ODE twin evaluates flip-flop parameters, so the profile is correct)
# and a twin-less model whose subjects silently degenerate at their EBEs.
.ferx_flip_flop_guidance <- function(message = "") {
  if (grepl("automatically evaluates", message, fixed = TRUE)) {
    return(paste0(
      "Informational: the flip-flop parameters are evaluated with the equivalent ",
      "ODE model, so predictions are correct but slower than the closed form. ",
      "Check the absorption starting estimates if flip-flop kinetics are not ",
      "expected."
    ))
  }
  paste0(
    "The listed subjects fall where the analytic absorption closed form returns ",
    "an all-zero concentration profile, and this model has no ODE equivalent to ",
    "fall back on, so their likelihood contributions are silently degenerate. ",
    "Rewrite the absorption as an explicit [odes] model, or revisit the ",
    "absorption and clearance starting estimates."
  )
}

# Guidance for the `sir` category. The proposal-conditioning diagnostics
# (ferx-core#1021) are about the *model*, not about SIR tuning: a direction the
# covariance step had to floor is a direction the data do not inform, and no
# amount of extra samples will recover it. Everything else in the category is a
# SIR-availability or tuning issue, which keeps the original advice.
.ferx_sir_guidance <- function(message = "") {
  if (grepl("rank-deficient", message, ignore.case = TRUE)) {
    return(paste0(
      "The covariance matrix has a direction with no uncertainty left after ",
      "FIXed parameters are excluded - the named parameters are not identified ",
      "by the data (they trade off against each other). SIR holds that ",
      "combination at its ML values, so its CIs are not explored. Fix or drop ",
      "one parameter from each named combination, or re-fit a model the data ",
      "can identify."
    ))
  }
  if (grepl("shrunk", message, ignore.case = TRUE)) {
    return(paste0(
      "The proposal was an order of magnitude wider than the room the named ",
      "parameters have between their estimates and their bounds, which means the ",
      "covariance step floored their curvature: they are effectively ",
      "non-identified. SIR shrank those directions so the run could proceed, but ",
      "the CIs along them understate the true uncertainty - treat them as a lower ",
      "bound, and check the covariance-step warning for the same parameters."
    ))
  }
  paste0(
    "SIR uncertainty step issue. Ensure covariance = TRUE and inspect SIR ",
    "tuning (sir_samples / sir_resamples)."
  )
}

# Guidance for the `ode_rhs_route` category (ferx-core#2681). Two notes share it
# (rhs_route_note() in ferx-core src/parser/rhs_regcode.rs):
# W_ODE_RHS_INTERPRETED names a construct that keeps the bytecode interpreter,
# so the model can be rewritten; W_ODE_RHS_NOT_NATIVE runs as register code for
# a reason outside the model (FERX_NO_RHS_JIT=1, the host, or the program size)
# and names no construct, so rewriting advice would send the user looking for
# one that is not there.
.ferx_ode_rhs_route_guidance <- function(message = "") {
  if (grepl("W_ODE_RHS_NOT_NATIVE", message, fixed = TRUE) ||
      grepl("runs as register code", message, fixed = TRUE)) {
    return(paste0(
      "Informational: the [odes] right-hand side runs as register code rather ",
      "than native code, so the fit is slower; the results are identical. ",
      "Nothing in the model needs rewriting. If the message names ",
      "FERX_NO_RHS_JIT=1, unset that environment variable; otherwise the host ",
      "or the program's size keeps native code off, and there is nothing to ",
      "change."
    ))
  }
  paste0(
    "Informational: the [odes] right-hand side does not run as native code, ",
    "so the fit is slower; the results are unchanged. Rewrite the construct ",
    "the message names to speed it up - a statement-level if (...) { ... } ",
    "block as an inline if expression, for example."
  )
}

# Message phrases that say which clauses an `ode_solver` statistics warning
# carries. ferx-core builds that warning as one message with a clause per
# non-zero solver counter (ode_solver_diagnostics_warning() in
# src/api/postfit.rs), and the guidance below depends on which clauses are
# there.
#
# The warning's `details` payload names every counter, but it never reaches R:
# fit_result_to_list() in src/rust/src/lib.rs passes each warning's severity,
# category, message and source_method, and drops `details`. So the clauses have
# to be told apart by their text. Each phrase below is the one that says what
# its counter measures, and every one except the rejected-escalation phrase is
# also asserted on by ferx-core's own tests
# (src/api/tests/ode_solver_diagnostics_tests.rs), so rewording it breaks a
# core test too. test-ferx_get_warnings.R checks every phrase against the
# engine source at the pinned revision.
.ferx_ode_solver_anchors <- function() {
  list(
    # Counters no solver setting can fix.
    #   abandoned_non_finite_timeline (ferx-core #1234)
    abandoned_timeline = "could not be ordered",
    #   auto_stiff_rejected_jets (ferx-core #1204)
    sensitivity_overflow = "analytic-sensitivity solve",
    # Counters for an integration that ran but not cleanly, where a solver
    # setting is the remedy: kept_clamped_steps, auto_stiff_rejected,
    # auto_fallback_failed, kept_unfinished_segments, stiff_aborted_segments.
    unclean_integration = c(
      "clamped at the minimum step size",
      "stiff escalation(s) chosen by",
      "had both attempts fail",
      "returned segment(s) stopped",
      "were abandoned early"
    )
  )
}

# Guidance for the `ode_solver` category.
#
# Two emitters share this code and disagree about severity: the `auto` guard's
# escalation note is informational - the stiff method coped - while the
# post-fit statistics pass is not. ferx-core prefixes its own token to each
# message and its classifier matches on that, so the token picks between them.
#
# The token cannot tell the statistics warning's clauses apart, and two of them
# are not solver-setting problems. A walk abandoned because the subject's
# timeline could not be ordered never integrated at all (ferx-core #1234), and a
# segment whose analytic sensitivities overflowed was integrated by the stiff
# method without trouble (ferx-core #1204). The engine's clause says so for
# each - no solver setting changes an abandoned walk, and a different
# ode_method will not help an overflow - so advice to change them, printed
# directly beneath, contradicted it. Those two now get their own advice. The
# solver-setting advice is kept for the clauses it does apply to. A message
# carrying neither of the two - including one whose wording is not recognised -
# gets the solver-setting advice as before.
.ferx_ode_solver_guidance <- function(message = "") {
  # ferx-core #2994: the post-fit tolerance check shares the category but is not
  # about an unclean integration, so it is matched on its own tokens first (the
  # unchecked note's reason can name clamped or unfinished segments, which the
  # clause phrases below would otherwise answer).
  if (grepl("W_ODE_OFV_NOT_SETTLED", message, fixed = TRUE)) {
    # The token has two arms in ferx-core (not_settled_warning()): a finite
    # shift above 0.1, or a re-solve whose objective was non-finite, where no
    # size was measured. Only the first may claim a size.
    finding <- if (grepl("non-finite objective", message, fixed = TRUE)) {
      paste0(
        "Re-solving the EBEs and the objective at a tenfold tighter ODE ",
        "tolerance gave a non-finite objective, so how much integration error ",
        "the OFV carries could not be measured. "
      )
    } else {
      paste0(
        "The OFV moved by more than 0.1 when the EBEs and the objective were ",
        "re-solved at a tenfold tighter ODE tolerance, so it carries integration ",
        "error of that size. "
      )
    }
    return(paste0(
      finding,
      "Estimates are unchanged by this check. Refit with tighter ",
      "ode_reltol / ode_abstol (the message names the values) until the OFV ",
      "stops moving, before comparing models by OFV."
    ))
  }
  if (grepl("W_ODE_OFV_SETTLEMENT_UNCHECKED", message, fixed = TRUE)) {
    # Since ferx-core #3157 the same token also reports a check the user
    # switched off; the message then names the setting.
    if (grepl("ode_ofv_check = false", message, fixed = TRUE)) {
      return(paste0(
        "The post-fit OFV settlement check was skipped because ",
        "settings = list(ode_ofv_check = FALSE) asked for it, so whether the ",
        "OFV carries integration error is unknown. Leave ode_ofv_check at its ",
        "default (TRUE) on any fit whose OFV will be compared with another's."
      ))
    }
    return(paste0(
      "The post-fit check of whether the OFV is settled at the ODE tolerance ",
      "could not be completed, so that is unknown; the fit itself is ",
      "unaffected. Refit once with ode_reltol / ode_abstol a decade tighter ",
      "and compare the OFV before comparing models by it."
    ))
  }
  if (grepl("W_ODE_SOLVE_UNFINISHED", message, fixed = TRUE)) {
    # ferx-core #3738: solves that stopped before their last requested time. With
    # none at the estimates the result stands; the search was only kept away.
    finding <- if (grepl("Every solve at the final estimates finished", message, fixed = TRUE)) {
      paste0(
        "Some ODE solves during the search did not finish, so the parameter ",
        "values they belong to were rejected. The predictions at the final ",
        "estimates are complete, but a better fit may lie where a solve failed. "
      )
    } else {
      paste0(
        "Some ODE solves at the final estimates did not finish, so some ",
        "predictions are NaN. "
      )
    }
    return(paste0(
      finding,
      "Leave ode_method at \"auto\" or name a stiff method (\"rodas5p\"), or ",
      "raise ode_max_steps. If a compartment empties completely (elimination by ",
      "a power below 1, or switched off at 0), write the elimination so that it ",
      "falls smoothly to 0."
    ))
  }
  if (grepl("W_ODE_SOLVER_ESCALATION_NOTE", message, fixed = TRUE)) {
    return(paste0(
      "ode_method = \"auto\" escalated to a stiff solver and the stiff ",
      "method coped (informational). To skip the stiffness probe, name the ",
      "stiff method the note names as ode_method (ferx-core #3206), which ",
      "then runs every segment. Do not pin ode_method = \"rk45\" on the ",
      "strength of this note: the escalated segments are the ones the probe ",
      "judged stiff, so an explicit stepper can exhaust its step budget on ",
      "them and move the OFV ",
      "(ferx-core #3154)."
    ))
  }
  anchors <- .ferx_ode_solver_anchors()
  carries <- function(phrases) {
    any(vapply(phrases, grepl, logical(1), x = message, fixed = TRUE))
  }
  abandoned <- carries(anchors$abandoned_timeline)
  overflow  <- carries(anchors$sensitivity_overflow)
  if (!abandoned && !overflow) {
    return(paste0(
      "Integration under the final estimates was not clean: steps clamped at ",
      "the minimum step size, a stiff escalation the auto guard discarded, or ",
      "a segment cut short by ode_stiff_abort_after. The optimizer may still ",
      "have converged. Set ode_method explicitly, or adjust ode_abstol / ",
      "ode_reltol / ode_max_steps."
    ))
  }
  parts <- character(0)
  if (abandoned) {
    parts <- c(parts, paste0(
      "Nothing was integrated for some subjects: their timeline could not be ",
      "ordered (a NaN or infinite dose time, lagtime, route lag or infusion ",
      "duration), so their predictions are NaN. No ode_method or tolerance ",
      "setting changes that. Check those dose records, and any covariate model ",
      "on ALAG / F / D / R that can overflow."
    ))
  }
  if (overflow) {
    parts <- c(parts, paste0(
      "The analytic sensitivities (the gradients FOCE/FOCEI use) overflowed on ",
      "some segments although the predictions stayed finite. A different ",
      "ode_method will not help. Check the model's units and scaling (a state ",
      "in ng rather than mg, an unbounded growth term) before trusting the ",
      "estimates."
    ))
  }
  if (carries(anchors$unclean_integration)) {
    parts <- c(parts, paste0(
      "For the clamped, discarded, unfinished or aborted segments the message ",
      "also reports, set ode_method explicitly, or adjust ode_abstol / ",
      "ode_reltol / ode_max_steps."
    ))
  }
  paste(parts, collapse = " ")
}

# Guidance for the warnings a TTE VPC carries (ferx_vpc_tte(), ferx_vpc_kmmc(),
# ferx_vpc_cif()),
# keyed on the engine's code at the start of the message: they reach R on the
# VPC object, not on a fit, so they never pass through .ferx_warning_guidance()'s
# categories. The VPC print methods show it under the warning. NULL for any
# other message.
#
# W_VPC_RTTE_HORIZON_BELOW_FOLLOW_UP has no entry: ferx-core #2908 cuts the
# observed streams at the horizon instead, and no longer raises it.
.ferx_vpc_warning_guidance <- function(message) {
  if (!is.character(message) || length(message) != 1L || is.na(message)) {
    return(NULL)
  }
  if (startsWith(message, "W_VPC_RTTE_ENDS_ON_EVENT")) {
    return(paste0(
      "A subject whose last record on the endpoint is an event has its ",
      "follow-up end there, which a simulated subject almost never has, so the ",
      "late band is drawn from more follow-up than the observed curve. If those ",
      "subjects were followed on, add one DV = 0 (censoring) record per subject ",
      "on the endpoint's CMT at its end of follow-up, then rerun ferx_vpc_tte()."
    ))
  }
  if (startsWith(message, "W_VPC_EMPTY_STRATUM")) {
    # ferx-core #2947: the panel has no band at any grid time. The message names
    # the stratum and the first reason that applies; each has its own remedy.
    remedy <- if (grepl("fewer than `min_at_risk", message, fixed = TRUE)) {
      "lower min_at_risk, or stratify more coarsely"
    } else if (grepl("Every grid time is past", message, fixed = TRUE)) {
      "give grid times inside the simulated follow-up, or a longer sim horizon"
    } else if (grepl("subjects are at risk there", message, fixed = TRUE)) {
      # vpc_kmmc's third reason with its at-risk floor: replicate curves stop
      # counting below min_at_risk, so more replicates alone may not help.
      "lower min_at_risk, raise n_sim, or stratify more coarsely"
    } else {
      "raise n_sim, or stratify more coarsely"
    }
    return(paste0(
      "This stratum's panel has no simulated band at any grid time, so it ",
      "cannot be judged; the observed curve alone is shown. To get a band, ",
      remedy, "."
    ))
  }
  if (startsWith(message, "W_VPC_KMMC_TIME_VARYING_COVARIATE")) {
    return(paste0(
      "The curve uses each subject's first value of the covariate, not its ",
      "value at the risk time. Check it against a baseline column of its own ",
      "(the first value per subject), or pick a covariate that does not change ",
      "within a subject."
    ))
  }
  NULL
}

# Does this warning belong to the covariance family?
#
# Four categories carry covariance-step messages, not one: ferx-core's
# `covariance_failed` / `covariance_regularized` / `covariance_step`, plus
# `"covariance"`, which `ferx_covariance()` assigned to the engine's flat
# covariance warnings until #611 classified them with the engine's own
# classify_warning. A fit object made before that and kept in memory or an
# `.rds` still carries such rows, so the token stays admitted. Gating on
# `covariance_step` alone made every targeted branch below unreachable.
#
# `general` is admitted on the message text alone, anchored at the start of the
# message (optionally after a `[METHOD]` chain prefix) because every covariance
# warning ferx-core emits begins with "Covariance step", and the engine files
# some of them there itself (the cancelled step, for one). Anchoring keeps
# SIR's diagnostics -- which mention the covariance step in passing -- out
# of this family, where they would be told to re-run with covariance = FALSE,
# the one setting that removes the matrix SIR needs.
#
# `convergence` is admitted on the same anchor for fits made before ferx-core
# #2158. Its classifier tested "did not converge" ahead of "covariance step
# failed", so the profiled covariance step's "Covariance step failed: the
# profile solve did not converge at the estimates" was filed under
# `convergence`, and a `warnings_structured` table from then (an object kept
# with saveRDS()) still says so. The engine now classes every "Covariance step
# failed" warning `covariance_failed`. No optimizer convergence message begins
# with "Covariance step".
.ferx_is_covariance_warning <- function(category, message = "") {
  if (category %in% c("covariance_failed", "covariance_regularized",
                      "covariance_step", "covariance")) {
    return(TRUE)
  }
  category %in% c("general", "convergence") &&
    grepl("^(\\[[^]]*\\][[:space:]]*)?Covariance step", message)
}

# Remediation guidance keyed by the fixed category vocabulary that ferx-core
# (and the R-side additions) emit. Extend this table when core grows a new
# category. Returns NULL for unknown categories so callers can skip printing
# rather than showing a generic placeholder.
#
# message picks the dw_autocorrelation arm (positive vs negative DW) and, for
# covariance_step, selects targeted advice from the specific failure mode
# embedded in the message text.
#
# No [diffusion] arm here, on purpose. The positive-autocorrelation guidance
# used to append "For ODE models, also consider SDE process noise ([diffusion]
# block)." on every ODE fit. ferx-core dropped the equivalent sentence from its
# own Durbin-Watson warning in ferx-core #1426 (refs ferx-core #1285): ferx
# implements the covariance half of the EKF only, so the state mean stays the
# deterministic ODE solution and is never corrected by the observed values. A
# [diffusion] term re-weights the fit rather than following a subject's drift,
# and is not a remedy for IWRES autocorrelation.
.ferx_warning_guidance <- function(category, message = "") {
  if (category == "dw_autocorrelation") {
    if (grepl("egative", message, ignore.case = TRUE)) {
      return("Negative IWRES autocorrelation suggests over-parameterisation or a misspecified error model. Consider removing a parameter or simplifying the residual model.")
    }
    # On a compartment-free model (MBMA, other algebraic structural models)
    # the engine's own advice names a `correlation ar1(RHO) by ...` line
    # (ferx-core #2815); transit absorption, a compartment or IOV on ka/F do
    # not exist there, so defer to the message.
    if (grepl("`correlation ", message, fixed = TRUE)) return(NULL)
    return(paste0(
      "Positive IWRES autocorrelation suggests missing structural dynamics.",
      " Consider transit absorption, an extra compartment, or IOV on ka/F."
    ))
  }
  if (category == "ode_solver") {
    return(.ferx_ode_solver_guidance(message))
  }
  if (.ferx_is_covariance_warning(category, message)) {
    # Omega non-PD -- checked before general non-PD because omega messages also
    # contain "not positive definite" and "eigenvalue".
    #
    # Matched on "omega matrix is" rather than on a descriptor: ferx-core
    # interpolates one of two into this sentence depending on the sign of the
    # smallest eigenvalue ("not positive definite" / "near-singular",
    # covariance.rs), and pinning the grep to the first sent the second to the
    # generic "standard errors unavailable" fallback instead of here. The text
    # below is unchanged and still speaks of a near-singular omega; wording that
    # distinguishes the two cases is a separate change.
    if (grepl("objective at the estimates is not usable", message, fixed = TRUE)) {
      # ferx-core #3738: no step is run where the fit has no objective. The other
      # warnings on the fit say why.
      return(paste0(
        "The fit has no usable objective at its final estimates, so there are no ",
        "standard errors to compute. The other warnings on this fit say why (for ",
        "an ODE model, often a solve that did not finish). Resolve that and refit."
      ))
    }
    if (grepl("omega matrix is", message, ignore.case = TRUE)) {
      return(paste0(
        "Omega is near-singular at convergence. Consider a diagonal omega ",
        "structure, fixing a small variance to a small positive constant, or ",
        "removing the corresponding ETA from the model."
      ))
    }
    # NonPdHessian path: eigenvalue list is present in the message.
    # The profile objective's non-PD message lists its eigenvalues too since
    # ferx-core #2353; it keeps its own, more specific arm below.
    if (grepl("not positive definite", message, ignore.case = TRUE) &&
        grepl("eigenvalue", message, ignore.case = TRUE) &&
        !grepl("Hessian of the profile objective", message, fixed = TRUE)) {
      return(paste0(
        "Inspect the eigenvalue list in the warning: a near-zero minimum ",
        "(e.g. 1e-6) suggests a near-unidentifiable parameter; a clearly ",
        "negative minimum indicates structural non-identifiability. Consider ",
        "fixing the most collinear parameter, removing it, or switching to a ",
        "diagonal omega structure."
      ))
    }
    # Non-finite or zero Hessian diagonal: parameter name(s) listed in message.
    if (grepl("ill-conditioned entries", message, ignore.case = TRUE)) {
      return(paste0(
        "The named parameter(s) have a flat or non-finite Hessian diagonal, ",
        "meaning the parameter is not informed by the data or the objective ",
        "function overflows near convergence. Consider fixing the parameter, ",
        "tightening its bounds, or increasing fd_hessian_step ",
        "(e.g. ferx_fit(..., fd_hessian_step = 0.05))."
      ))
    }
    # Model evaluation overflow/underflow.
    if (grepl("base ofv is non-finite", message, ignore.case = TRUE)) {
      return(paste0(
        "Model evaluation overflowed or underflowed at convergence. Check for ",
        "extreme parameter values, verify that all DV values are positive for ",
        "proportional error, and consider constraining thetas to physiologically ",
        "plausible ranges."
      ))
    }
    # Off-diagonal FD stencil non-finite. ferx-core emits this on its *success*
    # path: the covariance matrix was produced and the standard errors exist,
    # they are just missing their cross-partial terms. It matches none of the
    # branches above, so without this arm it inherits the "standard errors
    # unavailable" fallback and contradicts the message it prints under.
    #
    # On the hybrid analytic/FD route (ferx-core #1514) the entry already holds
    # the analytically assembled subjects' cross-partial; only the
    # finite-differenced subjects' share is missing, so "set to zero" would
    # overstate the damage there.
    if (grepl("off-diagonal FD stencil", message, ignore.case = TRUE)) {
      lost <- if (grepl("analytically assembled subjects", message,
                        fixed = TRUE)) {
        paste0(
          "The finite-differenced subjects' share of the cross-partial terms ",
          "for the named parameter(s) could not be evaluated and is missing; ",
          "the analytically assembled subjects' share is kept, so their SEs "
        )
      } else {
        paste0(
          "The cross-partial terms for the named parameter(s) could not be ",
          "evaluated and were set to zero, so their SEs "
        )
      }
      return(paste0(
        "Standard errors were produced. ", lost,
        "may be over-optimistic. The message suggests tuning fd_hessian_step; ",
        "cross-check the affected parameters with ferx_sir()."
      ))
    }
    # The S matrix is the sum of per-subject score outer products, so one
    # subject whose score cannot be evaluated takes the whole matrix with it -
    # and the message names that subject, which is the useful half of it.
    if (grepl("quadrature score for subject", message, ignore.case = TRUE)) {
      return(paste0(
        "The score for the named subject could not be evaluated, so the S ",
        "matrix (and any covariance built on it) is unavailable. Inspect that ",
        "subject: very few observations, all-BLOQ records or an extreme ",
        "covariate are the usual causes. The R-matrix covariance does not use ",
        "per-subject scores - ferx_covariance(fit, covariance_method = \"r\") ",
        "- and ferx_sir() estimates uncertainty without a covariance step at ",
        "all."
      ))
    }
    # The sum itself came out non-finite: no single subject is named, so the
    # advice is about the matrix rather than about a record.
    if (grepl("non-finite score cross-product", message, ignore.case = TRUE)) {
      return(paste0(
        "The score cross-product overflowed or contained a non-finite entry, ",
        "so the S matrix is unavailable and no standard errors were produced ",
        "from it. This usually follows extreme parameter values at ",
        "convergence. Check the estimates against their bounds, then try the ",
        "R-matrix covariance (ferx_covariance(fit, covariance_method = \"r\")) ",
        "or ferx_sir()."
      ))
    }
    # An invalid step never reaches the Hessian: nothing about the model was
    # diagnosed, so the identifiability advice in the fallback does not apply.
    if (grepl("fd_hessian_step must be positive and finite", message, fixed = TRUE)) {
      return(paste0(
        "The covariance step did not run because fd_hessian_step is not a ",
        "positive finite number. Set a positive value (the default is 0.01) in ",
        "ferx_fit(..., fd_hessian_step = ) or in [fit_options], and re-run."
      ))
    }
    # covariance_method = "s" alone: the S matrix itself cannot be inverted.
    # Since ferx-core #1780 the message names the cause, and advises the
    # R-matrix estimators only for the design case (fewer subjects than free
    # parameters, every score informative): for a zero or collinear score the
    # objective is flat along the same direction, so R is singular too.
    if (grepl("score cross-product matrix S is singular", message, fixed = TRUE)) {
      if (grepl("covariance_method = r or rsr", message, fixed = TRUE)) {
        return(paste0(
          "The score cross-product S is singular because there are fewer ",
          "subjects than free parameters, so the S-only covariance cannot be ",
          "formed on this design. Use an estimator that does not invert S: ",
          "ferx_covariance(fit, covariance_method = \"r\") or ",
          "covariance_method = \"rsr\". Both need the R matrix positive ",
          "definite at the estimate, which after saem, imp, impmap or vi it ",
          "may not be."
        ))
      }
      # The all-zero case names no parameter: nothing the fit scored depends
      # on any of them.
      if (grepl("zero for every free parameter", message, fixed = TRUE)) {
        return(paste0(
          "The score cross-product S is zero because no subject's likelihood ",
          "depends on any estimated parameter as scored. Check that the model ",
          "reads its parameters and that the data carry scored observations; ",
          "no covariance_method can help until it does."
        ))
      }
      return(paste0(
        "The score cross-product S is singular because the data do not inform ",
        "the parameters the message names (a score that is zero, nearly zero, ",
        "or collinear with another in every subject). Fix or remove those ",
        "parameters as it says; covariance_method = \"r\" or \"rsr\" will not ",
        "help, since the objective is flat along the same direction."
      ))
    }
    # The covariance step of a fit with a `profile` theta level block
    # (ferx-core profile.rs, #1065). Without the arms below every one
    # inherited the generic fallback, which blames identifiability for
    # failures that are about a sparse level or an overflow. The non-PD one
    # lists its eigenvalues since ferx-core #2353, so the generic eigenvalue arm
    # above is told to skip it. (Its "computes `r` only" refusal of `s` / `rsr`
    # went with ferx-core #2108, which runs both.)
    #
    # Re-profiling the levels at the fit's own estimates failed, so the step
    # never reached a Hessian. The parenthesis is ferx-core's ProfileFailure:
    # `Singular` is an unidentified level, `NonFinite` an overflow, and
    # `NotConverged` / `LineSearch` a solve that ran out of steps.
    if (grepl("the profile solve did not converge", message, fixed = TRUE)) {
      why <- if (grepl("(Singular)", message, fixed = TRUE)) {
        paste0(
          "The solve found a level the data do not identify. Check ",
          "fit$theta_levels for sparse levels and merge or remove them."
        )
      } else if (grepl("(NonFinite)", message, fixed = TRUE)) {
        paste0(
          "The objective was not finite there: check for extreme parameter ",
          "values and constrain thetas to plausible ranges."
        )
      } else {
        # NotConverged / LineSearch. The solve's budget is fixed and it
        # warm-starts from the fit's own EBEs, so re-running on a converged
        # fit fails the same way.
        paste0(
          "If fit$converged is FALSE, re-fit first. If it is TRUE, no setting ",
          "reaches this solve and re-running fails the same way: re-fit with ",
          "the block declared without `profile` to get the unprofiled ",
          "covariance step (slower with many levels)."
        )
      }
      return(paste0(
        "The profiled theta level block could not be re-solved at the fit's ",
        "estimates, so no standard errors were produced. ", why
      ))
    }
    # The re-solve of the levels at the estimates went through the
    # optimizer's EBE guard and was rejected (ferx-core #2214). The engine
    # names which trigger fired (profile_resolve_guarded_msg), and the two
    # need different advice. A subject rejected at its inner start is a hard
    # reject (a pathological ODE + IOV warm start, a nested-level subject
    # with no cells, a cancel): no max_unconverged_frac or inner_maxiter
    # moves it. Otherwise the unconverged fraction passed the limit, which
    # the inner budget does reach. This solve is not counted in the fit's
    # EBE-convergence warnings, so the advice points at the message's own
    # counts. Since ferx-core #2420 the second re-solve, with the levels on
    # their bound held there, goes through the same guard and says so.
    if (grepl("subjects' EBEs unconverged and rejected", message, fixed = TRUE)) {
      what <- if (grepl("on their bound held there", message, fixed = TRUE)) {
        "Re-solving the profiled theta levels with the levels on their bound held there"
      } else {
        "Re-solving the profiled theta levels at the estimates"
      }
      if (grepl("whatever max_unconverged_frac is", message, fixed = TRUE)) {
        return(paste0(
          what, " rejected a ",
          "subject at its inner start (its objective at the starting EBEs was ",
          "unusable), so no standard errors were produced. The guard rejects ",
          "that whatever max_unconverged_frac is, and inner_maxiter does not ",
          "reach it. Check the estimates for extreme values and the rejected ",
          "subject's data, occasions and level assignment."
        ))
      }
      return(paste0(
        what, " left more ",
        "subjects' EBEs unconverged than max_unconverged_frac allows (the ",
        "message gives the counts and the limit), so the step stopped ",
        "instead of computing standard errors from them. Re-fit with a ",
        "larger inner_maxiter, or a larger max_unconverged_frac only if ",
        "unconverged EBEs for that many subjects are acceptable."
      ))
    }
    # A level the data do not inform: its conditional curvature is zero, so
    # no finite-difference step can be sized for it.
    if (grepl("a profiled level has no curvature", message, fixed = TRUE)) {
      return(paste0(
        "A level of the profiled theta level block has no curvature at the ",
        "estimate, which means no observation informs it. Check ",
        "fit$theta_levels for a level with no data behind it, and remove it ",
        "from the data or from the block's levels."
      ))
    }
    # D, the levels' own Hessian, is not positive definite: a level (or a set
    # of them) is not identified, rather than a structural parameter.
    if (grepl("in the profiled levels is not positive definite", message,
              fixed = TRUE)) {
      return(paste0(
        "The profiled theta level block's levels are not all identified by ",
        "the data: one is informed by too few observations, or several are ",
        "collinear with each other or with a structural parameter. Check ",
        "fit$theta_levels for sparse levels and merge or remove them."
      ))
    }
    # The Schur complement over the structural parameters, the levels
    # re-profiled, is not positive definite: a structural parameter is not
    # identified once the levels are accounted for.
    if (grepl("the Hessian of the profile objective is not positive definite",
              message, fixed = TRUE)) {
      return(paste0(
        "The Hessian over the structural parameters, with the profiled levels ",
        "re-solved, is not positive definite, so no standard errors were ",
        "produced. Check identifiability: a structural parameter may be ",
        "confounded with the level effects. Consider fixing or removing it."
      ))
    }
    # Non-finite at the estimate itself: overflow, as for the base OFV.
    if (grepl("the profile objective is not finite at the estimate", message,
              fixed = TRUE)) {
      return(paste0(
        "The objective, with the profiled levels re-solved, is not finite at ",
        "the estimates: model evaluation overflowed or underflowed. Check for ",
        "extreme parameter values and constrain thetas to plausible ranges."
      ))
    }
    # Non-finite at a stencil point of the levels' own Hessian D or of the
    # cross terms B. D steps each level by a fixed 0.1 of its conditional SE
    # (profile.rs COV_STEP_SE), which no setting changes; fd_hessian_step
    # reaches only the structural direction of B.
    if (grepl("finite-difference point of the profiled levels", message,
              fixed = TRUE)) {
      return(paste0(
        "The objective is not finite a small step away from a profiled ",
        "level's estimate, so no standard errors were produced: the model ",
        "overflows near that level. Check fit$theta_levels for extreme or ",
        "sparsely informed levels. The level steps are fixed; only the ",
        "structural side of the cross terms follows fd_hessian_step."
      ))
    }
    # The Hessian over the structural parameters, the levels re-solved, holds
    # a NaN or Inf, so its eigenvalues could not be computed (ferx-core
    # #2353): the model overflows on the stencil, not an identifiability
    # finding.
    if (grepl("could not compute eigenvalues of the Hessian of the profile objective",
              message, fixed = TRUE)) {
      return(paste0(
        "The Hessian over the structural parameters, with the profiled levels ",
        "re-solved, is not finite, so no standard errors were produced: the ",
        "model overflows or underflows near the estimates. Check for extreme ",
        "parameter values, constrain thetas to plausible ranges, or try a ",
        "smaller fd_hessian_step (e.g. ferx_fit(..., fd_hessian_step = 0.005))."
      ))
    }
    # Non-finite at a stencil point over the structural parameters: the model
    # overflows near the estimate, not at it.
    if (grepl("not finite at some finite-difference point", message,
              fixed = TRUE)) {
      return(paste0(
        "The objective is not finite at a finite-difference point near the ",
        "estimates, so no standard errors were produced: the model overflows ",
        "close to the optimum. Try a smaller fd_hessian_step ",
        "(e.g. ferx_fit(..., fd_hessian_step = 0.005)) or tighter bounds on ",
        "the structural thetas."
      ))
    }
    # Cancelled part-way (`COV_CANCELLED_MSG`). No standard errors, but nothing
    # was diagnosed about the model either, so the identifiability advice in the
    # fallback would report a finding the engine never made.
    if (grepl("cancelled before completion", message, ignore.case = TRUE)) {
      return(paste0(
        "The covariance step was cancelled before it finished, so no standard ",
        "errors were produced and nothing was diagnosed about the model. Re-run ",
        "and let the step complete if you need them."
      ))
    }
    # Regularisation path -- severity is embedded in the message.
    #
    # ferx-core #1508 (#520) grades the tier on magnitude -- the worst variance
    # inflation the eigenvalue floor caused and |min eig| / max eig -- and the
    # message then carries its own interpretation, chosen by WHICH of the two
    # legs fired. So the guidance restates no mechanism (on the
    # indefiniteness-only cell "the SEs come from the floor" is false) and gives
    # only the action per tier. Older messages (the count-based tiers, still in
    # fits saved before the ferx-core pin moved) carry no "worst inflation"
    # figure; under those "minor" could sit above a 4400x-inflated SE, so it is
    # not told that no action is needed.
    if (grepl("covariance step regularized", message, ignore.case = TRUE)) {
      graded <- grepl("worst inflation of a reported variance", message,
                      fixed = TRUE)
      tier <- if (grepl("severity: severe", message, ignore.case = TRUE)) {
        paste0(
          "Severe Hessian regularisation: do not rely on the reported standard ",
          "errors for the affected parameters. Run ferx_sir() for ",
          "non-parametric confidence intervals."
        )
      } else if (grepl("severity: moderate", message, ignore.case = TRUE)) {
        paste0(
          "Moderate Hessian regularisation: worth a look rather than a sign ",
          "that the fit failed. Interpret the affected standard errors with ",
          "caution and cross-check them with ferx_sir()."
        )
      } else if (graded) {
        # severity: minor (or any unrecognised tier from future core
        # versions) under magnitude grading: the floor moved every reported
        # standard error by less than 1%.
        paste0(
          "Minor Hessian regularisation: the eigenvalue floor needs no ",
          "action. ferx-core grades this on the size of the floor's effect, ",
          "not on how many eigenvalues were clipped; minor means it moved ",
          "every reported standard error by less than 1%."
        )
      } else {
        paste0(
          "Minor Hessian regularisation, graded by an older ferx-core on how ",
          "many eigenvalues were clipped rather than on how far the standard ",
          "errors moved. Check the %RSE of the affected parameters before ",
          "relying on them."
        )
      }
      extra <- character(0)
      # The FD-route clause that declined the exact analytic R-matrix. The
      # rewrite is only a route change when it clears every named clause, which
      # ferx-core says with "no one-line remedy" when it does not. On the hybrid
      # analytic/FD route (ferx-core #1514) the clauses belong to the
      # finite-differenced subjects only -- the rest are already analytic -- so
      # the route change is theirs, not the fit's.
      if (grepl("[scaling] obs_scale", message, fixed = TRUE)) {
        moved <- if (grepl("hybrid analytic/FD R-matrix", message, fixed = TRUE) ||
                     grepl("The finite-differenced subjects declined", message,
                           fixed = TRUE)) {
          "the finite-differenced subjects"
        } else {
          "the fit"
        }
        extra <- c(extra, paste0(
          "The message names [scaling] obs_scale as a reason the exact ",
          "analytic covariance R-matrix was declined: writing the readout as ",
          "an explicit expression ([scaling] y = central / V) clears that ",
          "clause",
          if (grepl("no one-line remedy", message, fixed = TRUE)) {
            paste0(", but the other clauses it names keep ", moved,
                   " on the finite-difference route.")
          } else if (grepl("together move", message, fixed = TRUE)) {
            paste0("; together with the other changes the message lists it ",
                   "moves ", moved, " onto the analytic route.")
          } else {
            paste0(" and moves ", moved, " onto the analytic route - usually ",
                   "a cheaper fix than simplifying the model.")
          }
        ))
      }
      # ODE tolerances looser than the FD stencil's measured accuracy plateau.
      if (grepl("ode_reltol = ", message, fixed = TRUE) &&
          grepl("amplifies integration noise", message, fixed = TRUE)) {
        extra <- c(extra, paste0(
          "The finite-difference covariance amplifies ODE integration noise; ",
          "re-fit at the plateau tolerances with ferx_fit(..., settings = ",
          "list(ode_reltol = 1e-6, ode_abstol = 1e-8))."
        ))
      }
      return(paste(c(tier, extra), collapse = " "))
    }
    # ferx-core's Info-level note about the cost of the step, emitted BEFORE it
    # runs. Matched on the message, never on the `covariance_step` code alone:
    # that code's classification ends in a catch-all, so a future message
    # carrying it need not be the cost note. Without this arm the note inherits
    # the failure fallback and reports a failure that has not happened.
    if (grepl("OFV evaluations", message, fixed = TRUE)) {
      return(paste0(
        "Informational: the covariance step cost scales with the square of the ",
        "parameter count. No action needed; pass covariance = FALSE to skip it ",
        "during development."
      ))
    }
    # ferx-core #1514's informational note after a successful hybrid
    # covariance: the matrix is complete, only the named subjects' information
    # terms were finite-differenced. Matched on its token; without this arm it
    # inherits the failure fallback below.
    if (grepl("W_COV_ANALYTIC_SALVAGE", message, fixed = TRUE)) {
      return(paste0(
        "Informational: standard errors were produced from a complete ",
        "information matrix. The named subjects fell outside the exact ",
        "analytic covariance R-matrix scope, so only their terms were ",
        "finite-differenced; every other subject was assembled analytically. ",
        "No action needed."
      ))
    }
    # ferx-core #2415: a successful `rsr` step on a theta level block, some of
    # whose levels a single subject reads. The step produced every standard
    # error; only those levels' are unusable. Matched on its token; without
    # this arm it inherits the failure fallback below, which says the
    # standard errors are unavailable.
    if (grepl("W_COV_RSR_ONE_SUBJECT_LEVELS", message, fixed = TRUE)) {
      return(paste0(
        "The rsr standard errors were produced, but those of the theta levels ",
        "the message counts are not usable: a level read by a single subject ",
        "has a near-zero score at the estimate, so the sandwich carries almost ",
        "none of its variability and understates its standard error. Read ",
        "those levels' standard errors from ferx_covariance(fit, ",
        "covariance_method = \"r\"); the rsr ones of the other parameters ",
        "stand."
      ))
    }
    # Generic fallback for older or unrecognised covariance messages.
    return(paste0(
      "Standard errors unavailable. Check identifiability; try a simpler ",
      "omega/sigma structure or covariance = FALSE for development."
    ))
  }
  # Two parse/fit notes the engine files under `general`, keyed on their
  # tokens (ferx-core #3150, #1580).
  if (grepl("W_ZERO_FIX_ETA_DROPPED", message, fixed = TRUE)) {
    return(paste0(
      "Informational: the named eta has variance 0 FIX, so it was removed and ",
      "the model fitted is the one written without it (as NONMEM treats ",
      "$OMEGA 0 FIX). It has no row in fit$omega, fit$eta_names, the EBEs, ",
      "the shrinkage tables or the sdtab. Anything sized per eta that you ",
      "supply - an omega from a NONMEM run, a table of etas - must leave it ",
      "out. Delete the line to silence this note."
    ))
  }
  # ferx-core #2438: plain `gn` on fewer subjects than free parameters. Matched
  # on the engine's fixed head and middle (gauss_newton.rs
  # GN_RANK_DEFICIENT_HEAD / _MID), whatever category it arrives under, so the
  # generic convergence advice (other initial values, more starts) cannot
  # contradict the engine's remedy beside it.
  if (grepl("Gauss-Newton (BHHH): ", message, fixed = TRUE) &&
      grepl(" free parameters, so the BHHH information has rank at most ",
            message, fixed = TRUE)) {
    return(paste0(
      "With fewer subjects than free parameters, Gauss-Newton's information ",
      "matrix is singular by construction, so new initial values or more ",
      "starts will not help. Refit with method = \"gn_hybrid\" (its L-BFGS ",
      "polish needs no BHHH matrix) or another method."
    ))
  }
  if (grepl("W_DERIVED_CMT_TWIN_ANALYTICAL", message, fixed = TRUE)) {
    return(paste0(
      "The [derived] columns that read compartments[i] are NaN for the ",
      "subjects the closed-form transit / inverse-Gaussian model solves on its ",
      "ODE equivalent (a steady-state or infusion dose, a TIME-reading ",
      "parameter, inverse-Gaussian flip-flop kinetics); IPRED and the fit are ",
      "unaffected. Write the model as an explicit ODE transit() / igd() model to get ",
      "compartment states for every subject."
    ))
  }
  # ferx-core has no `unused_parameter` code -- its unused-declaration messages
  # fall through `classify_warning` to `general`, so the arm below was
  # unreachable in production. Recover it from the message. The flat-theta
  # message also says "computed but never used", but the engine files it under
  # `flat_parameter`, so the `general` gate keeps it out.
  if (identical(category, "general") &&
      (grepl("declared in [parameters] but not referenced", message, fixed = TRUE) ||
       grepl("computed but never used", message, fixed = TRUE))) {
    category <- "unused_parameter"
  }
  switch(category,
    convergence        = "Optimizer did not reach convergence. Try different initial values, method = c(\"saem\", \"focei\"), or settings = list(n_starts = 4L).",
    # ferx-core #1380. Emitted even when `converged` is TRUE: a fit that never
    # moved has a flat objective trace to plateau on, so the flag cannot be
    # trusted by itself. The engine suppresses it for an evaluation-only run.
    stalled_at_init    = "The fit never left its initial estimates, so the reported OFV is the objective of the starting values and says nothing about the model, even if converged is TRUE. Check fit$final_gradient, try different initial estimates, or a gradient-based optimizer if this fit used a derivative-free one.",
    # ferx-core #1386. The reported fit already uses the better of the two EBE
    # sets; the warning is about how far the EBE-derived output can be trusted.
    ebe_start_dependent = "The empirical Bayes estimates depend on where the inner loop starts, so IPRED, IWRES, CWRES, shrinkage and the covariance step do too. Raise settings = list(inner_maxiter = 500L) to rule out an inner budget a cold start cannot finish within, or inner_restarts for a suspected second mode.",
    # ferx-core #3205 (W_EBE_NOT_STATIONARY): the inner search stalled at a
    # gradient norm of 1 or more and no kink escape checked the point.
    ebe_not_stationary = "The inner search stopped short of a stationary point for the subjects named above, so their EBEs, IPRED, IWRES, CWRES and objective contributions may be off. Refit with settings = list(inner_kick = TRUE), or use the analytic gradient if this fit used gradient = \"fd\".",
    condition_number   = "Parameters are correlated/ill-scaled. Consider fixing or removing a parameter, or reparameterising.",
    # ferx-core #3657: the covariance has a direction whose log-scale SE is
    # large, so the THETAs it names (alone, or only as a combination) are not
    # determined by the data. The engine message names them and the remedy.
    practically_unidentifiable = "The data do not determine the THETAs named above, so their estimates and standard errors are not meaningful. Each weak direction the warning counts needs its own constraint, or data that inform it: fix a THETA named on its own at a literature or earlier-study value; for a combination, fix one THETA in it, or reparameterise to the quantity the data do determine (for one combination of two THETAs, often their ratio or product).",
    optimizer_health   = "Optimizer struggled (trust region / Hessian). Inspect the trace and consider better starting values.",
    # ferx-core #1485: ferx_simulate_with_uncertainty() draws whose typical
    # values fall in a twin-less transit / IG closed form's flip-flop regime.
    uncertainty_draws_skipped = "Some uncertainty draws were not simulated, so the prediction intervals come from a truncated sample and are biased, not just noisier. Rewrite the model as an explicit ODE igd() model to simulate every draw.",
    # ferx-core #2104 (W_DEGENERATE_CL_V): a closed-form model scores such a
    # record as concentration 0 (the dose is dropped) or NaN, where NONMEM
    # would refuse it, so the OFV includes records the model cannot describe.
    degenerate_clearance_or_volume = "The final estimates give at least one record a non-positive or non-finite CL or V, which the closed-form model scores as a zero (dropped-dose) or NaN concentration. Keep the parameter positive - an exponential form such as TVCL * exp(ETA_CL), a positive lower bound on its theta - and check covariate effects that can drive it through zero.",
    vi_bad_basin       = "VI's final ELBO check found that the flat objective is a bad basin, not a usable variational approximation. Refit from different initial values, raise settings = list(n_starts = 4L), or use method = \"focei\".",
    boundary_estimate  = "A THETA estimate finished on one of its declared bounds, so it is not an interior optimum and its standard error is not meaningful. Widen the bound if it is too tight, FIX the parameter if the boundary value is intended, or simplify the model if the data do not inform it.",
    parameter_at_runaway_guard = "A coordinate is pinned to an internal safety limit (an implicit theta cap, or an omega/sigma guard), so this is not an interior optimum. Give the parameter explicit bounds, fix it, or remove the term it belongs to.",
    # The start-side twin of parameter_at_runaway_guard above: same internal
    # rails, but this one fires before the first objective evaluation rather
    # than at convergence. It is deliberately NOT boundary_estimate, which is
    # about where a fit ENDED and which drives three default-on rejection
    # filters (bootstrap's skip_estimate_near_boundary, reject_on_boundary,
    # and .ferx_boundary_detail() in check_strictness.R) - a clamped start
    # wearing that category would silently drop bootstrap replicates.
    #
    # The advice names omega and sigma specifically because that is the whole
    # population of this arm, measured at pin 944cbf1e: a theta start past the
    # hidden 1e9 cap does NOT arrive here, it is the error
    # E_THETA_INIT_OUTSIDE_BOUNDS ("above its own declared upper bound of 1e9")
    # and stops the fit. Only the omega variance rail and the sigma SD rail
    # produce a W_INIT_OUTSIDE_BOUNDS warning row. Neither declaration form
    # (`omega X ~ v`, `sigma X ~ v`) accepts bounds, so advising the reader to
    # declare some -- as this arm first did -- is an instruction they cannot
    # follow, printed directly beneath an engine message that already gives the
    # right one.
    init_outside_bounds = "A start value was clamped onto one of the optimizer's internal rails before the first objective evaluation, so the fit did not begin from what the model file declares. This is an omega variance or a sigma SD, neither of which takes explicit bounds: move the start inside the rail quoted above, or FIX the parameter to hold the declared value.",
    # ferx-core #1307: a start the *packer* moved, before any box existed, so
    # every coordinate it names is inside its box and init_outside_bounds stays
    # silent. Two causes, both log/Fisher-z packing limits: a theta, omega or
    # sigma start at or below the 1e-10 log-packing floor, or a free residual
    # correlation past the Fisher-z rail. The engine message quotes the value
    # the optimizer sees and the specific remedy.
    init_not_representable = "A declared start value cannot be represented on the optimizer's packed scale, so it was moved before the first objective evaluation and the fit began from the value quoted above, not the declared one. The absence of an init_outside_bounds warning does not mean the declared values were used. Raise a theta, omega or sigma start above the 1e-10 log-packing floor (or FIX it), or move a free residual correlation away from +/-1, as the message says.",
    inflated_rse       = "The listed THETAs are imprecisely estimated: the data barely inform them. Check that the design covers them (e.g. absorption-phase samples for KA), consider fixing or removing them, and cross-check their intervals with ferx_sir().",
    # ferx-core #3657: a combination of log-scaled THETAs with a standard error
    # above 1. inflated_rse grades each THETA alone and can miss it.
    practically_unidentifiable = "The data do not determine the combination of THETAs named above to within a factor of e, so their separate values cannot be trusted. Fix one of them from prior knowledge, reparameterise, replace a process that runs toward a limit by that limit, or change the design.",
    high_correlation   = "Highly correlated estimates are not separated by the data. Inspect fit$cor_matrix, then fix or remove one parameter of each pair, or reparameterise.",
    eta_shrinkage      = "EBE-based diagnostics (ETA-versus-covariate plots, IPRED, IWRES) are unreliable for the listed ETAs - do not screen covariates on them. Consider removing that IIV term, or a design that informs it.",
    eps_shrinkage      = "Negative EPS shrinkage means the residuals at the EBEs are larger than the residual error model allows. Inspect IWRES in fit$sdtab; if a SAEM fit, polish with method = c(\"saem\", \"focei\"), otherwise revisit the error model or the subjects it fits poorly.",
    flat_parameter     = "The THETA had no effect on the objective at its initial value, so it was FIXed there and not estimated. Map it into the model (e.g. in [structural_model]) or remove it from [parameters].",
    experimental       = "This model uses a feature marked experimental (SDE [diffusion] or neural-network components), validated on few datasets. Cross-check the result against a model without the feature, and treat its standard errors with caution.",
    absorption_twin_declined = "The absorption model stays closed-form with no ODE fallback, so subjects that need one (time-varying covariates, IOV, steady-state or infusion doses, inverse-Gaussian flip-flop kinetics) will be rejected with an error. Fix the reason quoted after 'Reason:', or write the absorption as an explicit [odes] model.",
    flip_flop          = .ferx_flip_flop_guidance(message),
    simulation         = "A simulated subject drew a degenerate hazard; it was censored at the end of its observation window instead of producing events. Check the hazard parameters and that subject's covariate values.",
    eta_normality      = "ETA distribution may be non-normal. High shrinkage or sparse data can cause this; prefer QQ-plots for diagnosis.",
    bloq_method        = "LOQ censoring note. Set method = \"focei\" explicitly to silence, or review the M3 setup.",
    sir                = .ferx_sir_guidance(message),
    importance_sampling = "Importance-sampling ESS collapsed for some subjects. Raise imp_samples / imp_proposal_df or check EBE quality.",
    data_quality       = "Data issue detected. Review the flagged observations in the dataset.",
    omega_structure    = "Mixed parameterisation in a block omega. Check the [individual_parameters] forms for the correlated etas.",
    ebe_convergence    = "Some subjects' inner EBE search did not converge. Inspect those subjects or relax inner_tol / max_unconverged_frac.",
    gradient_fallback  = "Gradient method fell back (e.g. AD -> FD or HMC -> MH). The fit is valid; expect a longer runtime.",
    mu_referencing     = .ferx_mu_referencing_guidance(message),
    optimizer_config   = .ferx_optimizer_config_guidance(message),
    multi_start        = "Multi-start information (informational).",
    lower_optimum_probe = .ferx_lower_optimum_guidance(message),
    threads            = "Thread-pool sizing note. Consider matching threads to the subject count.",
    ode_rhs_route      = .ferx_ode_rhs_route_guidance(message),
    cancelled          = "The fit was cancelled before completion.",
    unused_parameter   = "A declared parameter is never referenced in [individual_parameters] or [error_model]. Remove it from [parameters] or complete the expression that uses it.",
    output             = "A name in [output] produced no sdtab column. Drop it from the block, or read the quantity where it does live (etas: fit$ebe_etas).",
    NULL
  )
}
