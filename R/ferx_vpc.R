#' Visual predictive check of a fit's continuous, count or binary observations
#'
#' Simulates \code{n_sim} replicates of the fit's design at its estimates and
#' hands them, with the fit's own observations, to \code{vpc::vpc()}, or for
#' a binary endpoint to \code{vpc::vpc_cat()}. With \code{pred_corr = TRUE}
#' the result is a prediction-corrected VPC (pcVPC). Binning, the prediction
#' intervals and the plot are the \pkg{vpc} package's; \code{ferx_vpc()} only
#' decides which rows go in.
#'
#' @details
#' The observations are the rows of \code{fit$sdtab} on one endpoint: the
#' records the fit used, after any \code{[data_selection]} block and with its
#' \code{PRED}. The simulation (\code{\link{ferx_simulate}(..., fit = fit,
#' selection = "fit")}) reads the data as the fit read them, so the records a
#' \code{[data_selection]} rule dropped are not simulated. A fit whose
#' population cannot be re-read is refused: one that recorded its population
#' fingerprint, when its data file changed since the fit
#' (\code{E_POPULATION_MISMATCH}), and one that predates the record of its
#' data selection and was read with a selection its model file does not
#' state (unless its population fingerprint shows that selection removed
#' nothing more). Refit to draw its VPC. Each replicate is
#' matched to the observations by compartment, subject, time and, for repeated
#' times, the order within them - never by position. Simulated records of other
#' endpoints are left out, and every simulated row carries the \code{PRED} of the
#' observation it matches, which is what the pcVPC needs. If a replicate does
#' not match every observation exactly once the call is refused.
#'
#' \strong{Censoring.} An observation with \code{CENS = 1} (below the LLOQ) or
#' \code{CENS = -1} (above the ULOQ) carries the limit, not a measurement, in
#' \code{DV}; \code{ferx_vpc()} hands it to \pkg{vpc} as a value past the
#' limit (\code{lloq - |lloq| - 1}, so -1 for a positive LLOQ, and
#' \code{uloq + |uloq| + 1}), which \pkg{vpc}
#' counts as censored in the observed percentiles and does not plot. (Not as
#' \code{NA}: \pkg{vpc} 1.3.5 and later remove a missing value instead of
#' counting it.) \code{lloq} defaults to the \code{DV} of the \code{CENS = 1} rows and
#' \code{uloq} to that of the \code{CENS = -1} rows; \pkg{vpc} takes one limit,
#' so several values are refused unless you pass \code{lloq =} /
#' \code{uloq =}. It also takes only one of the two, and counts every censored
#' observation past that one limit. So a fit censored on both sides is
#' refused, as is a limit on the other side from the fit's censoring
#' (\code{uloq =} on a fit with \code{CENS = 1} rows, or \code{lloq =} with
#' \code{CENS = -1} rows).
#' \pkg{vpc} draws the limit. A prediction-corrected VPC with a limit needs
#' \pkg{vpc} 1.2.9 or later; older versions censor
#' the simulated values at it and then fail on them, so with those it is
#' refused and \code{pred_corr = FALSE} is the way to show such a fit.
#'
#' \strong{Time after dose.} \code{idv} picks the x axis: any numeric column
#' of \code{fit$sdtab}, such as \code{"TAD"} (time after the most recent dose,
#' steady-state aware) or \code{"TAFD"} (time after the first dose). A
#' simulated row takes the value of the observation it matches, so the
#' observed and simulated rows sit at the same x. Against \code{TAD},
#' \pkg{vpc} bins every dose together; when those doses differ (first dose
#' and steady state, or several dose levels) use \code{pred_corr = TRUE}, or
#' \code{stratify = "OCC"} for one panel per occasion. An observation with no
#' value (\code{TAD} is \code{NaN} before a subject's first dose) has no
#' place on the axis: it is left out of the observed and the simulated rows,
#' with a warning of class \code{ferx_vpc_idv_dropped}. At a dose time the
#' sdtab's \code{TAD} follows record order: a sample listed before its
#' co-timed dose reads the time since the previous dose (ferx-core #3422).
#' After an \code{SS = 1} dose it keeps counting until the next dose in the
#' data, also past \code{II} (ferx-core #3786).
#'
#' \strong{Endpoint kinds.} The model file says what each endpoint is. A
#' continuous (Gaussian) endpoint and a count endpoint (\code{[count_model]})
#' go to \code{vpc::vpc()}: percentiles of the observed and the simulated
#' values per bin. A binary endpoint (\code{[binary_model]}) goes to
#' \code{vpc::vpc_cat()}: the proportion of each outcome per bin, observed
#' against simulated. \code{vpc::vpc_cat()} has no prediction correction or
#' strata, and a quantification limit does not apply to a 0/1 outcome, so for
#' a binary endpoint \code{pred_corr = TRUE}, \code{stratify}, \code{lloq}
#' and \code{uloq} are refused, as is any argument in \code{...} that
#' \code{vpc::vpc_cat()} does not take. With \code{pred_corr = TRUE} a count
#' endpoint's values are prediction-corrected, so they are no longer whole
#' numbers. Under \code{stratify = "CMT"} a limit applies to every stratum, so
#' one with a count stratum and another is refused: draw each with
#' \code{cmt =}. A Markov endpoint (\code{[markov_model]}) has no VPC yet.
#' \code{\link{ferx_simulate}()} draws a discrete-time one's (\code{type =
#' dtmm}) states, in \code{DV_SIM} on its \code{CMT}, from which a VPC can be
#' built by hand; a continuous-time one (\code{type = ctmm}) ferx cannot
#' simulate yet.
#'
#' \strong{Several endpoints.} A fit with more than one endpoint
#' \code{ferx_vpc()} can draw (\code{CMT} values in \code{fit$sdtab}) needs
#' \code{cmt =}, also when only one of them is continuous. A time-to-event
#' endpoint has its own VPC, \code{\link{ferx_vpc_tte}()}; a joint PK-TTE fit's
#' simulation needs \code{horizon =}, even though only the continuous endpoint
#' is shown here.
#'
#' @param fit A \code{ferx_fit} from \code{\link{ferx_fit}()} or
#'   \code{\link{ferx_load_fit}()}. Its model and data files are re-read for
#'   the simulation.
#' @param n_sim Number of simulated replicates.
#' @param seed Random seed for the simulation (a non-negative integer).
#' @param pred_corr \code{TRUE} for a prediction-corrected VPC.
#' @param cmt The compartment of the endpoint to show: continuous, count or
#'   binary. Required when the fit has more than one, unless \code{stratify}
#'   includes \code{"CMT"}, which shows every continuous and count endpoint,
#'   one stratum each (a binary endpoint is never a stratum).
#' @param stratify Optional character vector of data columns to stratify by,
#'   named as the fit's data file spells them (a column the model's
#'   \code{[data]} block renames goes by its new name), or \code{"CMT"}. Each
#'   observation reads them from its own record of the data file, found by
#'   its \code{ROW} (the data-file row) when that record has the
#'   observation's compartment, subject and time, otherwise by those three
#'   and the occurrence among records sharing them (never by row order), and
#'   each simulated row takes the values of the observation it matches.
#'   Refused when an observation has no record there (the data changed since
#'   the fit), and for \code{"ROW"}, the sdtab's own column. Passed to
#'   \code{vpc::vpc()}; refused for a binary endpoint.
#' @param lloq,uloq Lower / upper limit of quantification; at most one. With
#'   both \code{NULL}, each is taken from the fit's \code{CENS = 1} /
#'   \code{CENS = -1} rows.
#' @param horizon Administrative horizon for the simulation; required by a
#'   joint PK-TTE model (see \code{\link{ferx_simulate}()}).
#' @param idv The x axis: the name of a numeric column of \code{fit$sdtab},
#'   such as \code{"TIME"} (the default), \code{"TAD"} or \code{"TAFD"}. Not
#'   \code{"ID"}, \code{"DV"} or \code{"PRED"}, nor a \code{stratify} column.
#' @param ... Further arguments to \code{vpc::vpc()}, for example \code{bins},
#'   \code{n_bins}, \code{pi}, \code{ci}, \code{log_y},
#'   \code{pred_corr_lower_bnd}, \code{xlab} or \code{vpcdb = TRUE}; for a
#'   binary endpoint, to \code{vpc::vpc_cat()} (\code{bins}, \code{n_bins},
#'   \code{ci}, \code{xlab}, \code{vpcdb = TRUE}, ...). The
#'   arguments \code{ferx_vpc()} builds itself (\code{sim}, \code{obs},
#'   \code{sim_cols}, \code{obs_cols}, \code{psn_folder}, \code{software}) are
#'   refused.
#'
#' @return What \code{vpc::vpc()} (or, for a binary endpoint,
#'   \code{vpc::vpc_cat()}) returns: a ggplot object, or with
#'   \code{vpcdb = TRUE} its data (\code{obs} and \code{sim} with \pkg{vpc}'s
#'   column names, the \code{idv} column - \code{TIME} by default - as
#'   \code{idv}).
#'
#' @examples
#' \donttest{
#' if (requireNamespace("vpc", quietly = TRUE)) {
#'   ex <- ferx_example("warfarin")
#'   fit <- ferx_fit(ex$model, ex$data, verbose = FALSE)
#'   ferx_vpc(fit, n_sim = 100)
#'   ferx_vpc(fit, n_sim = 100, pred_corr = TRUE)
#'
#'   # Multiple doses: against time after dose, one panel per occasion
#'   ex <- ferx_example("warfarin_iov")
#'   fit <- ferx_fit(ex$model, ex$data, verbose = FALSE)
#'   ferx_vpc(fit, n_sim = 100, idv = "TAD", stratify = "OCC")
#'
#'   # A binary endpoint: the proportion of 0s and 1s per bin
#'   ex <- ferx_example("binary_logistic")
#'   fit <- ferx_fit(ex$model, ex$data, verbose = FALSE)
#'   ferx_vpc(fit, n_sim = 100)
#' }
#' }
#'
#' @seealso \code{\link{ferx_simulate}}, \code{\link{ferx_vpc_tte}},
#'   \code{\link{ferx_contrast_vpc}}
#' @family simulation
#' @export
ferx_vpc <- function(fit, n_sim = 200L, seed = 42L, pred_corr = FALSE,
                     cmt = NULL, stratify = NULL, lloq = NULL, uloq = NULL,
                     horizon = NULL, idv = "TIME", ...) {
  if (!.ferx_has_vpc()) {
    .ferx_vpc_stop(paste0(
      "ferx_vpc() needs the vpc package. Install it with ",
      "install.packages(\"vpc\")."
    ))
  }
  if (!inherits(fit, "ferx_fit")) {
    .ferx_vpc_stop(
      "`fit` must be a fit from ferx_fit() or ferx_load_fit()."
    )
  }
  dots <- list(...)
  .ferx_vpc_check_dots(dots)
  n_sim <- .ferx_vpc_count(n_sim, "n_sim", min = 1L)
  seed <- .ferx_vpc_count(seed, "seed", min = 0L)
  if (!is.logical(pred_corr) || length(pred_corr) != 1L || is.na(pred_corr)) {
    .ferx_vpc_stop("`pred_corr` must be TRUE or FALSE.")
  }
  lloq <- .ferx_vpc_limit(lloq, "lloq")
  uloq <- .ferx_vpc_limit(uloq, "uloq")
  if (!is.null(stratify) &&
      (!is.character(stratify) || length(stratify) == 0L ||
       anyNA(stratify) || anyDuplicated(stratify))) {
    .ferx_vpc_stop("`stratify` must be NULL or distinct column names.")
  }
  .ferx_vpc_check_idv(idv, stratify)

  fit <- .ferx_fit_canonical(fit, "ferx_vpc")
  frames <- .ferx_vpc_frames(fit, n_sim = n_sim, seed = seed, cmt = cmt,
                             stratify = stratify, lloq = lloq, uloq = uloq,
                             horizon = horizon, pred_corr = pred_corr,
                             idv = idv, dots = dots)

  if (identical(frames$kind, "binary")) {
    args <- c(
      list(
        sim = frames$sim,
        obs = frames$obs,
        sim_cols = list(id = "ID", dv = "DV_SIM", idv = idv, sim = "SIM"),
        obs_cols = list(id = "ID", dv = "DV", idv = idv)
      ),
      dots
    )
    return(do.call(vpc::vpc_cat, args))
  }
  args <- c(
    list(
      sim = frames$sim,
      obs = frames$obs,
      sim_cols = list(id = "ID", dv = "DV_SIM", idv = idv, sim = "SIM",
                      pred = "PRED"),
      obs_cols = list(id = "ID", dv = "DV", idv = idv, pred = "PRED"),
      pred_corr = pred_corr,
      stratify = stratify,
      lloq = frames$lloq,
      uloq = frames$uloq
    ),
    dots
  )
  do.call(vpc::vpc, args)
}

# The one place that asks whether vpc is installed, so a test can mock it
# (testthat cannot mock base::requireNamespace).
.ferx_has_vpc <- function() requireNamespace("vpc", quietly = TRUE)

.ferx_vpc_stop <- function(msg, ...) {
  stop(errorCondition(msg, ..., class = "ferx_vpc_error", call = NULL))
}

# vpc::vpc() arguments ferx_vpc() builds itself, and what to use instead.
.FERX_VPC_OWNED <- c(
  sim = "`n_sim =`, `seed =` and `horizon =`",
  obs = "`fit =`",
  psn_folder = "`fit =`",
  sim_cols = "nothing: ferx_vpc() names the columns itself",
  obs_cols = "nothing: ferx_vpc() names the columns itself",
  software = "nothing: the input is always a ferx fit"
)

.ferx_vpc_check_dots <- function(dots) {
  if (length(dots) == 0L) return(invisible())
  nms <- names(dots)
  if (is.null(nms) || any(!nzchar(nms))) {
    .ferx_vpc_stop("Arguments passed on to vpc through `...` must be named.")
  }
  owned <- intersect(nms, names(.FERX_VPC_OWNED))
  if (length(owned) > 0L) {
    a <- owned[[1L]]
    .ferx_vpc_stop(paste0(
      "`", a, "` is built by ferx_vpc() from the fit and cannot be passed to ",
      "vpc through `...`; use ", .FERX_VPC_OWNED[[a]], " instead. ",
      "To supply your own, call vpc::vpc() or vpc::vpc_cat() directly."
    ))
  }
  invisible()
}

.ferx_vpc_count <- function(x, name, min) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x == round(x) && x >= min
  if (!ok) {
    .ferx_vpc_stop(sprintf("`%s` must be a single whole number >= %d.", name, min))
  }
  as.integer(x)
}

.ferx_vpc_limit <- function(x, name) {
  if (is.null(x)) return(NULL)
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
    .ferx_vpc_stop(sprintf("`%s` must be NULL or a single finite number.", name))
  }
  as.numeric(x)
}

# `idv` before the fit is read: a single name, not one of the columns that
# fill vpc's other roles (id, dv, pred), and not a `stratify` column, which
# is read from the data file and would overwrite it. Whether the sdtab has
# it is checked in .ferx_vpc_frames().
.FERX_VPC_IDV_RESERVED <- c("ID", "DV", "PRED")

.ferx_vpc_check_idv <- function(idv, stratify) {
  if (!is.character(idv) || length(idv) != 1L || is.na(idv) || !nzchar(idv)) {
    .ferx_vpc_stop(paste0(
      "`idv` must be a single column name of fit$sdtab, such as \"TIME\" or ",
      "\"TAD\"."
    ))
  }
  if (idv %in% .FERX_VPC_IDV_RESERVED) {
    .ferx_vpc_stop(paste0(
      "`idv = \"", idv, "\"` is a column the VPC is already built from (",
      paste(.FERX_VPC_IDV_RESERVED, collapse = ", "), "); pick the x axis, ",
      "such as \"TIME\" or \"TAD\"."
    ))
  }
  if (idv %in% stratify) {
    .ferx_vpc_stop(paste0(
      "`idv = \"", idv, "\"` is also in `stratify`; a column cannot be both ",
      "the x axis and a stratum."
    ))
  }
  invisible()
}

# `obs[[idv]]` as numbers, refused unless the sdtab has it as a numeric
# column.
.ferx_vpc_idv_values <- function(obs, idv) {
  if (!idv %in% names(obs)) {
    .ferx_vpc_stop(paste0(
      "`idv = \"", idv, "\"` is not a column of fit$sdtab. Its columns are: ",
      paste(setdiff(names(obs), .FERX_VPC_IDV_RESERVED), collapse = ", "), "."
    ))
  }
  v <- obs[[idv]]
  if (!is.numeric(v)) {
    .ferx_vpc_stop(paste0(
      "`idv = \"", idv, "\"` names a column of fit$sdtab that is not ",
      "numeric, so it cannot be the x axis."
    ))
  }
  as.numeric(v)
}

.ferx_vpc_list <- function(x) {
  paste(format(sort(unique(x)), trim = TRUE, drop0trailing = TRUE),
        collapse = ", ")
}

# Endpoint kinds ferx_vpc() draws: through vpc::vpc() (percentiles) and
# through vpc::vpc_cat() (the proportion in each category).
.FERX_VPC_PERCENTILE <- c("gaussian", "count")
.FERX_VPC_DRAWN <- c(.FERX_VPC_PERCENTILE, "binary")

# How a kind reads in a message.
.FERX_VPC_KIND_LABEL <- c(gaussian = "continuous", binary = "binary",
                          count = "count", tte = "time-to-event",
                          rtte = "repeated time-to-event", ctmm = "Markov",
                          dtmm = "Markov")

# The fit's endpoints, a kind per CMT (names): the ones the model file
# declares, as the engine parses it (binary and count rows are both the
# sdtab's discrete rows, and only the model tells them apart, #865), plus the
# Gaussian CMTs of the sdtab that the engine leaves implicit. Read from
# fit$model_path, the file the simulation runs.
.ferx_vpc_kinds <- function(fit, sdtab, blocks) {
  e <- ferx_rust_model_endpoints(fit$model_path)
  kinds <- stats::setNames(as.character(e$kind), e$cmt)
  if ("CMT" %in% names(sdtab)) {
    g <- setdiff(as.character(unique(sdtab$CMT[blocks$gaussian])), names(kinds))
    kinds[g] <- "gaussian"
  }
  kinds[order(as.numeric(names(kinds)))]
}

# The observation and simulation frames vpc::vpc() or vpc::vpc_cat() gets,
# with the limits vpc::vpc() draws and the endpoint's `kind`. `obs` has ID,
# TIME, DV (censored rows coded past the limit), PRED, CMT, the `stratify`
# columns and `idv`; `sim` the same keys with SIM and DV_SIM, one block of
# rows per replicate in `obs` order. Rows whose `idv` is not finite are left
# out of both.
.ferx_vpc_frames <- function(fit, n_sim, seed, cmt, stratify, lloq, uloq,
                             horizon, pred_corr = FALSE, idv = "TIME",
                             dots = list()) {
  sdtab <- fit$sdtab
  blocks <- .fitrx_sdtab_blocks(fit)
  kinds <- .ferx_vpc_kinds(fit, sdtab, blocks)
  rows <- c(blocks$gaussian, blocks$discrete)
  if (length(rows) == 0L) .ferx_vpc_refuse_none(kinds)
  obs <- sdtab[rows, , drop = FALSE]
  rownames(obs) <- NULL

  # The endpoint: from the sdtab's CMT when the fit has several endpoints or
  # a non-Gaussian one (only then does it carry one), else from the
  # simulation below. `stratify = "CMT"` with no `cmt` keeps every endpoint
  # vpc::vpc() draws, one stratum each (a binary endpoint is never one); the
  # key carries CMT, so each still matches its own rows.
  kind <- "gaussian"
  if ("CMT" %in% names(obs)) {
    strata <- names(kinds)[kinds %in% .FERX_VPC_PERCENTILE]
    if (is.null(cmt) && "CMT" %in% stratify && length(strata) > 0L) {
      obs <- obs[as.character(obs$CMT) %in% strata, , drop = FALSE]
    } else {
      cmt <- .ferx_vpc_pick_cmt(cmt, kinds)
      kind <- kinds[[as.character(cmt)]]
      obs <- obs[obs$CMT == cmt, , drop = FALSE]
      if (nrow(obs) == 0L) {
        .ferx_vpc_mismatch(sprintf(
          "the model declares a %s endpoint on CMT %s and the fit has no observations on it",
          .FERX_VPC_KIND_LABEL[[kind]], format(cmt)
        ))
      }
    }
  }
  if (identical(kind, "binary")) {
    .ferx_vpc_check_binary(cmt, pred_corr, stratify, lloq, uloq, dots)
  }
  x <- .ferx_vpc_idv_values(obs, idv)
  cens <- .ferx_vpc_censor(obs, lloq, uloq)
  obs <- cens$obs
  if ("CMT" %in% names(obs)) {
    .ferx_vpc_check_count_limit(obs$CMT, kinds, cens$lloq, cens$uloq,
                                from_cens = is.null(lloq) && is.null(uloq))
  }
  if (pred_corr && (!is.null(cens$lloq) || !is.null(cens$uloq)) &&
      .ferx_vpc_version() < .FERX_VPC_PC_LIMIT) {
    .ferx_vpc_refuse_pc_limit(cens$lloq, cens$uloq, lloq, uloq)
  }

  # The strata come from the data records before anything is simulated, so a
  # refusal costs no simulation.
  obs <- .ferx_vpc_obs_strata(obs, .ferx_fit_data_path(fit), fit$model_path,
                          stratify)
  sim <- .ferx_vpc_simulate(fit, n_sim, seed, horizon)
  sim <- sim[is.na(sim$OBSERVED), , drop = FALSE]
  if (!"CMT" %in% names(obs)) {
    sim_cmt <- unique(sim$CMT)
    if (length(sim_cmt) != 1L) {
      .ferx_vpc_mismatch(sprintf(
        "the simulation has continuous records in %d compartments (%s) where the fit has one endpoint",
        length(sim_cmt), .ferx_vpc_list(sim_cmt)
      ))
    }
    cmt <- .ferx_vpc_pick_cmt(cmt, stats::setNames("gaussian", sim_cmt))
    obs$CMT <- rep(cmt, nrow(obs))
  }
  # The key carries CMT, so the other endpoints' rows simply go unmatched.
  idx <- .ferx_vpc_match(obs, sim, n_sim)
  sim_out <- sim[idx, c("SIM", "ID", "TIME", "CMT", "DV_SIM"), drop = FALSE]
  # Each simulated row at its observation's PRED and strata.
  sim_out$PRED <- rep(obs$PRED, n_sim)
  for (s in setdiff(stratify, "CMT")) sim_out[[s]] <- rep(obs[[s]], n_sim)
  rownames(sim_out) <- NULL

  obs_out <- obs[, c("ID", "TIME", "DV", "PRED", "CMT",
                     stratify[stratify != "CMT"]), drop = FALSE]
  # The x axis: each simulated row at its observation's value, as with PRED.
  obs_out[[idv]] <- x
  sim_out[[idv]] <- rep(x, n_sim)
  # Every row is matched and censor-coded first; only then are the rows with
  # no place on the axis left out, from obs and from every replicate.
  gone <- !is.finite(x)
  if (all(gone)) {
    .ferx_vpc_stop(paste0(
      "No observation of this fit has a `", idv, "` value (all NaN), so ",
      "there is nothing to draw against it."
    ))
  }
  if (any(gone)) {
    warning(warningCondition(paste0(
      "ferx_vpc() left out ", sum(gone), " of ", length(x), " observations ",
      "with no `", idv, "` value (", idv, " is NaN",
      if (identical(idv, "TAD")) ", e.g. before a subject's first dose" else "",
      "), and their simulated rows."
    ), class = "ferx_vpc_idv_dropped", call = NULL))
    obs_out <- obs_out[!gone, , drop = FALSE]
    sim_out <- sim_out[rep(!gone, n_sim), , drop = FALSE]
    rownames(obs_out) <- NULL
    rownames(sim_out) <- NULL
  }
  list(obs = obs_out, sim = sim_out, lloq = cens$lloq, uloq = cens$uloq,
       kind = kind)
}

# "its continuous endpoint is CMT 1, its binary endpoint is CMT 3 and its
# count endpoint is CMT 4": the endpoints `kinds` (a kind per CMT, in CMT
# order) by kind.
.ferx_vpc_describe <- function(kinds) {
  parts <- vapply(unique(kinds), function(k) {
    cmts <- names(kinds)[kinds == k]
    paste0("its ", .FERX_VPC_KIND_LABEL[[k]],
           if (length(cmts) == 1L) " endpoint is CMT " else " endpoints are CMT ",
           .ferx_vpc_list(as.numeric(cmts)))
  }, character(1))
  if (length(parts) <= 1L) return(parts)
  paste0(paste(parts[-length(parts)], collapse = ", "), " and ",
         parts[[length(parts)]])
}

# What a fit's endpoints that ferx_vpc() does not draw have instead: the TTE
# VPCs; a DTMM endpoint's states from ferx_simulate(), but no VPC yet; nothing
# for a CTMM endpoint, which ferx cannot simulate (ferx-core #820).
.ferx_vpc_elsewhere <- function(kinds, which = names(kinds)) {
  k <- kinds[which]
  # One sentence for the CMTs of `kinds_in`, its singular or plural wording.
  say <- function(kinds_in, one, many) {
    cmts <- names(k)[k %in% kinds_in]
    if (length(cmts) == 0L) return(NULL)
    gsub("<cmt>", .ferx_vpc_list(as.numeric(cmts)),
         if (length(cmts) == 1L) one else many, fixed = TRUE)
  }
  c(
    say(c("tte", "rtte"),
        "CMT <cmt> is a time-to-event endpoint: use ferx_vpc_tte() or ferx_vpc_cif() for its VPC.",
        "CMT <cmt> are time-to-event endpoints: use ferx_vpc_tte() or ferx_vpc_cif() for their VPCs."),
    say("dtmm",
        paste0("CMT <cmt> is a discrete-time Markov endpoint: ferx_simulate() draws its states ",
               "(DV_SIM on CMT <cmt>), but ferx_vpc() has no VPC for it yet."),
        paste0("CMT <cmt> are discrete-time Markov endpoints: ferx_simulate() draws their states ",
               "(DV_SIM on CMT <cmt>), but ferx_vpc() has no VPC for them yet.")),
    say("ctmm",
        "CMT <cmt> is a continuous-time Markov endpoint, which ferx cannot simulate yet, so it has no VPC.",
        "CMT <cmt> are continuous-time Markov endpoints, which ferx cannot simulate yet, so they have no VPC.")
  )
}

# A fit with no continuous, binary or count observations.
.ferx_vpc_refuse_none <- function(kinds) {
  .ferx_vpc_stop(paste(c(
    "This fit has no endpoint ferx_vpc() can draw (a continuous, binary or count endpoint).",
    .ferx_vpc_elsewhere(kinds)
  ), collapse = " "))
}

# `cmt` checked against the endpoints ferx_vpc() draws among `kinds` (a kind
# per CMT); the others are named with what they have instead.
.ferx_vpc_pick_cmt <- function(cmt, kinds) {
  drawn <- kinds[kinds %in% .FERX_VPC_DRAWN]
  if (length(drawn) == 0L) .ferx_vpc_refuse_none(kinds)
  if (is.null(cmt)) {
    if (length(drawn) > 1L) {
      .ferx_vpc_stop(paste0(
        "This fit has ", length(drawn), " endpoints ferx_vpc() can draw: ",
        .ferx_vpc_describe(drawn), ". Pass `cmt =` to choose the one to show."
      ))
    }
    return(as.numeric(names(drawn)))
  }
  if (!is.numeric(cmt) || length(cmt) != 1L || !is.finite(cmt) ||
      !as.character(cmt) %in% names(drawn)) {
    shown <- if (is.atomic(cmt) && length(cmt) == 1L) format(cmt) else "this value"
    other <- if (is.numeric(cmt) && length(cmt) == 1L &&
                 as.character(cmt) %in% names(kinds)) {
      .ferx_vpc_elsewhere(kinds, as.character(cmt))
    }
    .ferx_vpc_stop(paste(c(
      paste0("`cmt = ", shown, "` is not an endpoint ferx_vpc() can draw; ",
             .ferx_vpc_describe(drawn), "."),
      other
    ), collapse = " "))
  }
  cmt
}

# vpc::vpc() applies one limit to every stratum, so under `stratify = "CMT"`
# a limit set for (or taken from) a continuous endpoint would silently
# censor a count endpoint's values past it (#868 review, finding 3). Refused
# whenever the drawn rows mix a count endpoint with another one.
.ferx_vpc_check_count_limit <- function(cmts, kinds, lloq, uloq, from_cens) {
  lim <- c(lloq = lloq, uloq = uloq)
  shown <- as.character(unique(cmts))
  counts <- intersect(names(kinds)[kinds == "count"], shown)
  if (length(lim) == 0L || length(counts) == 0L || length(shown) < 2L) {
    return(invisible())
  }
  .ferx_vpc_stop(paste0(
    "`", names(lim)[[1L]], " = ", format(lim[[1L]]), "`",
    if (from_cens) ", taken from the fit's censored observations,",
    " would apply to every ",
    "stratum of `stratify = \"CMT\"`, and vpc::vpc() would count the values ",
    "of the count endpoint (CMT ", .ferx_vpc_list(as.numeric(counts)),
    ") past it as censored. Pass `cmt =` to draw each endpoint on its own."
  ))
}

# A binary endpoint is drawn by vpc::vpc_cat(), which has no prediction
# correction or strata, and a quantification limit has no meaning on a 0/1
# outcome (vpc::vpc_cat() takes one, but it would only drop outcomes); each is
# refused before the simulation, by name, as is a `...` argument
# vpc::vpc_cat() does not take (#868 review, finding 2).
.ferx_vpc_check_binary <- function(cmt, pred_corr, stratify, lloq, uloq, dots) {
  given <- c(pred_corr = isTRUE(pred_corr), stratify = !is.null(stratify),
             lloq = !is.null(lloq), uloq = !is.null(uloq))
  bad <- c(names(given)[given],
           setdiff(names(dots), names(formals(vpc::vpc_cat))))
  if (length(bad) == 0L) return(invisible())
  a <- bad[[1L]]
  why <- if (a %in% c("lloq", "uloq")) {
    "a quantification limit does not apply to a 0/1 outcome."
  } else {
    paste0("ferx_vpc() draws it with vpc::vpc_cat(), which has no `", a,
           "` argument.")
  }
  .ferx_vpc_stop(paste0(
    "`", a, "` cannot be used here: CMT ", format(cmt),
    " is a binary endpoint, and ", why
  ))
}

# The simulation reads the data as the fit read them (`selection = "fit"`,
# #793): the records the fit's data selection removed are not simulated, so
# the engine's checks of the simulated population (W_OBS_CMT_UNREAD on a
# compartment the selection dropped) see the fit's population (#892).
# A fit whose population cannot be reproduced is refused, not re-paired: the
# VPC is evidence about the fit's population or none. Both refusals are
# worded for ferx_vpc(), which has no `selection` to fall back on: a fit that
# predates the record of its selection (checked here, before ferx_simulate()
# would name itself), and a data file changed since the fit
# (E_POPULATION_MISMATCH, checked by the engine against the fit's
# population fingerprint).
.ferx_vpc_simulate <- function(fit, n_sim, seed, horizon) {
  # For a fit that predates its selection record and is not refused here,
  # ferx_simulate() repeats this check (one more engine call, only on such
  # fits).
  .ferx_refuse_unrecorded_selection(
    fit, "ferx_vpc", "Refit the model to draw its VPC."
  )
  data <- .ferx_fit_data_path(fit)
  tryCatch(
    ferx_simulate(fit$model_path, data, n_sim = n_sim, seed = seed,
                  fit = fit, horizon = horizon, selection = "fit"),
    error = function(e) {
      if (is.null(horizon) && identical(e$code, "E_SIMULATE_HORIZON")) {
        .ferx_vpc_engine_stop(e, paste0(
          "This model's simulation needs an administrative horizon (it has a ",
          "drug-driven time-to-event endpoint): pass `horizon =`, the end of ",
          "follow-up, to ferx_vpc(). The VPC still shows the endpoint `cmt` ",
          "picks, not the time-to-event one."
        ))
      }
      if (identical(e$code, "E_POPULATION_MISMATCH")) {
        .ferx_vpc_engine_stop(e, paste0(
          "The data file ", data, " no longer holds the population the ",
          "fit was given, so ferx_vpc() cannot simulate the data the fit ",
          "was scored on. Refit the model to draw a VPC on the new data. (",
          sub("^ferx_simulate: ", "",
              strsplit(conditionMessage(e), "\n")[[1L]][[1L]]), ")"
        ))
      }
      stop(e)
    }
  )
}

# An engine refusal `e` re-raised in ferx_vpc()'s words: still a
# `ferx_engine_error` with the engine's fields, as every entry point's engine
# refusal is (?ferx_fit; #893 review 2).
.ferx_vpc_engine_stop <- function(e, msg) {
  stop(errorCondition(
    msg, code = e$code, block = e$block, line = e$line,
    suggestion = e$suggestion,
    class = c("ferx_vpc_error", "ferx_engine_error"), call = NULL
  ))
}

# Key of each row within its group: compartment, subject, time and the row's
# occurrence among rows sharing those three (in table order). The ID is the
# only text field and sits between numbers, so a key reads back one way.
# Rows sharing (CMT, ID, TIME) are exchangeable draws, so pairing them by
# occurrence is right in distribution even where a selection dropped one.
# TIME is written with `digits` significant digits: 17, exact, between two
# tables of the engine's (sdtab, simulation); 12 where one side is R's parse
# of the data file, which for a TIME of 16 or more digits can differ from the
# engine's in the last bit where R's strtod has no long double (arm64 macOS;
# x86_64 Linux parses as the engine does), #872.
.ferx_vpc_key <- function(cmt, id, time, digits = 17L) {
  k <- .ferx_record_key(cmt, id, time, digits)
  occ <- stats::ave(seq_along(k), k, FUN = seq_along)
  paste(k, occ, sep = "#")
}

# Whether every row of `d` carries `ROW`, the 1-based data-file row of its
# record (ferx-core #3591): the exact key from an engine row to its record. A
# fit or bundle from a ferx before it has none, nor does a sampled
# time-to-event row.
.ferx_has_row <- function(d) {
  "ROW" %in% names(d) && !anyNA(d$ROW)
}

# .ferx_vpc_key() without the occurrence: compartment, subject and time.
.ferx_record_key <- function(cmt, id, time, digits) {
  paste(cmt, as.character(id),
        sprintf(paste0("%.", digits, "g"), as.numeric(time)), sep = "|")
}

# For each replicate, in `obs` order, the row of `sim` that simulates each
# observation. Refuses, naming `caller`, unless every replicate matches every
# observation once. Pairs by ROW (ferx-core #3591) when both sides carry it
# (.ferx_has_row()) and every pair it makes has the same CMT, ID and TIME;
# otherwise by .ferx_vpc_key() with `digits` for the TIME. The check matters:
# the observations' ROW numbers the data file as it was fitted and the
# simulation's the file as it is now, and a fit's old bundle may hold a data
# column echoed under `[output] ROW`.
#
# Every replicate simulates the same records in the same order, so only the
# first is keyed. A replicate with the same CMT, ID, TIME (and ROW) at every
# position takes its pairing; any other is keyed on its own. Keying every row
# instead cost ~5 s at 200 x 10,000 observations, more than the simulation
# (#796).
.ferx_vpc_match <- function(obs, sim, n_sim, digits = 17L,
                            caller = "ferx_vpc()") {
  reps <- sort(unique(sim$SIM))
  if (length(reps) != n_sim) {
    .ferx_vpc_mismatch(sprintf(
      "the simulation returned %d replicates where %d were asked for",
      length(reps), n_sim
    ), caller)
  }
  n_obs <- nrow(obs)
  by_row <- .ferx_has_row(obs) && .ferx_has_row(sim)
  k_obs <- .ferx_vpc_key(obs$CMT, obs$ID, obs$TIME, digits)
  rec_obs <- .ferx_record_key(obs$CMT, obs$ID, obs$TIME, digits)
  rows <- unname(split(seq_len(nrow(sim)), factor(sim$SIM, levels = reps)))
  pair <- function(j) {
    r <- rows[[j]]
    if (by_row) {
      m <- match(obs$ROW, sim$ROW[r])
      s <- r[m]
      same <- rec_obs == .ferx_record_key(sim$CMT[s], sim$ID[s], sim$TIME[s], digits)
      # Each observation its own row: an echoed `[output] ROW` could repeat
      # (#874 review 2, N2).
      if (all(same %in% TRUE) && !anyDuplicated(m)) return(m)
    }
    m <- match(k_obs, .ferx_vpc_key(sim$CMT[r], sim$ID[r], sim$TIME[r], digits))
    if (anyNA(m)) {
      .ferx_vpc_mismatch(sprintf(
        "replicate %s matches %d of the fit's %d observations",
        format(reps[[j]]), sum(!is.na(m)), n_obs
      ), caller)
    }
    m
  }
  m1 <- pair(1L)
  first <- rows[[1L]]
  same <- lengths(rows) == length(first)
  if (any(same)) {
    pos <- unlist(rows[same], use.names = FALSE)
    ref <- rep(first, sum(same))
    eq <- (sim$CMT[pos] == sim$CMT[ref] & sim$ID[pos] == sim$ID[ref] &
             sim$TIME[pos] == sim$TIME[ref]) %in% TRUE
    if (by_row) eq <- eq & (sim$ROW[pos] == sim$ROW[ref]) %in% TRUE
    same[same] <- colSums(matrix(!eq, nrow = length(first))) == 0L
  }
  idx <- lapply(seq_along(rows), function(j) {
    rows[[j]][if (same[[j]]) m1 else pair(j)]
  })
  unlist(idx, use.names = FALSE)
}

.ferx_vpc_mismatch <- function(what, caller = "ferx_vpc()") {
  .ferx_vpc_stop(paste0(
    caller, " could not pair the simulation with the fit's observations by ",
    "(CMT, ID, TIME, occurrence): ", what, ". This is a ferx bug, not a ",
    "problem with your data; please report it at ",
    "https://github.com/FeRx-NLME/ferx-r/issues."
  ))
}

# vpc before 1.2.9 sets the simulated values past a limit to NA when it
# prediction-corrects and then takes their quantiles without na.rm, so a
# pcVPC with a limit fails inside vpc whenever a replicate crosses it.
# 1.2.9 fixed that (ronkeizer/vpc#104), so only older versions are refused.
.FERX_VPC_PC_LIMIT <- "1.2.9"

# The installed vpc version, in one place so a test can mock it.
.ferx_vpc_version <- function() utils::packageVersion("vpc")

.ferx_vpc_refuse_pc_limit <- function(lloq, uloq, lloq_given, uloq_given) {
  lim <- c(if (!is.null(lloq)) sprintf("lloq = %s", format(lloq)),
           if (!is.null(uloq)) sprintf("uloq = %s", format(uloq)))
  from <- if (is.null(lloq_given) && is.null(uloq_given)) {
    ", taken from the fit's censored observations"
  } else {
    ""
  }
  .ferx_vpc_stop(paste0(
    "vpc ", format(.ferx_vpc_version()), " cannot draw a prediction-corrected ",
    "VPC with a quantification limit (", paste(lim, collapse = ", "), from,
    "): it censors the simulated values at the limit and then fails on them. ",
    "vpc ", .FERX_VPC_PC_LIMIT, " and later handle it; with this version use ",
    "pred_corr = FALSE for a VPC of this fit."
  ))
}

# Code the censored observations past the limit and, when no limit is given,
# take it from them. vpc::vpc() takes one limit, and its quantile_cens()
# counts every censored observation past that limit (below `lloq`, above
# `uloq`). A fit censored on
# both sides, or a limit on the other side from the fit's censoring, would put
# censored observations on the wrong side of the percentiles, so both are
# refused (#796 review round 2).
.ferx_vpc_censor <- function(obs, lloq, uloq) {
  if (!is.null(lloq) && !is.null(uloq)) {
    .ferx_vpc_stop(paste0(
      "vpc::vpc() takes one quantification limit; pass `lloq =` or `uloq =` ",
      "to ferx_vpc(), not both."
    ))
  }
  if (!"CENS" %in% names(obs)) {
    return(list(obs = obs, lloq = lloq, uloq = uloq))
  }
  cens <- suppressWarnings(as.numeric(obs$CENS))
  below <- cens %in% 1
  above <- cens %in% -1
  if (any(below) && any(above)) {
    .ferx_vpc_stop(paste0(
      "This fit has observations censored on both sides (DV ",
      .ferx_vpc_list(obs$DV[below]), " with CENS = 1, DV ",
      .ferx_vpc_list(obs$DV[above]), " with CENS = -1). vpc::vpc() censors ",
      "at one limit and counts every censored observation past it, so either ",
      "limit would count the other side's censored observations on the wrong ",
      "side of the percentiles; ferx_vpc() cannot draw a VPC of this fit."
    ))
  }
  if (any(below) && !is.null(uloq)) {
    .ferx_vpc_stop(paste0(
      "The fit's censored observations are below the LLOQ (CENS = 1), and ",
      "with `uloq =` vpc::vpc() would count them above it. Pass `lloq =` ",
      "instead, or leave both NULL to take the LLOQ from them."
    ))
  }
  if (any(above) && !is.null(lloq)) {
    .ferx_vpc_stop(paste0(
      "The fit's censored observations are above the ULOQ (CENS = -1), and ",
      "with `lloq =` vpc::vpc() would count them below it. Pass `uloq =` ",
      "instead, or leave both NULL to take the ULOQ from them."
    ))
  }
  pick <- function(rows, name, flag) {
    if (!any(rows)) return(NULL)
    v <- unique(obs$DV[rows])
    if (length(v) > 1L) {
      .ferx_vpc_stop(paste0(
        "The fit's CENS = ", flag, " observations carry ", length(v),
        " different ", toupper(name), " values (", .ferx_vpc_list(v),
        "), and vpc::vpc() takes a single `", name, "`. Pass `", name,
        " =` to ferx_vpc()."
      ))
    }
    v
  }
  if (is.null(lloq) && is.null(uloq)) {
    lloq <- pick(below, "lloq", "1")
    uloq <- pick(above, "uloq", "-1")
  }
  # The refusals above leave a limit on the censored rows' side whenever
  # there are any: `lloq` for `below`, `uloq` for `above`.
  if (any(below)) obs$DV[below] <- .ferx_vpc_past(lloq, "below")
  if (any(above)) obs$DV[above] <- .ferx_vpc_past(uloq, "above")
  list(obs = obs, lloq = lloq, uloq = uloq)
}

# A DV strictly past `limit`, which vpc::vpc() counts as censored.
# Not NA: vpc >= 1.3.5 removes an observation with a missing DV instead of
# counting it, which left the observed percentiles too high (#824); every
# version turns a value past the limit into its own censored code (NA in
# 1.2.4, -Inf / Inf in 1.3.x) before binning, log_y or the plot see it.
# Offset by |limit| + 1 so it stays strictly past a limit of any magnitude
# (`lloq - 1 == lloq` from |lloq| ~ 1e16): -1 for any positive LLOQ, 1 for
# any negative ULOQ. Only an LLOQ below ~-9e307 or a ULOQ above ~9e307
# overflows, to -Inf / Inf, which every vpc version also counts as censored.
.ferx_vpc_past <- function(limit, side) {
  if (identical(side, "below")) limit - abs(limit) - 1 else limit + abs(limit) + 1
}

# `obs` with the `stratify` columns of the fit's data (none for "CMT"), each
# observation's from its own data record (.ferx_data_record_match(); CMT in
# the key only when the sdtab carries one). A simulated row takes its
# observation's values through the pairing, as it takes PRED.
.ferx_vpc_obs_strata <- function(obs, data_path, model_path, stratify) {
  cols <- setdiff(stratify, "CMT")
  if (length(cols) == 0L) return(obs)
  data <- .ferx_data_obs_rows(data_path, model_path)
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0L) {
    .ferx_vpc_stop(paste0(
      "`stratify` names ", paste0("`", missing, "`", collapse = ", "),
      ", not a column of the fit's data. Its columns are: ",
      paste(names(data), collapse = ", "), " (or \"CMT\")."
    ))
  }
  # In any case, as the record columns among them are read (#873 review, 5).
  # ROW exactly: the sdtab's own column, which the engine never reads from the
  # data, so only that spelling collides with it (ferx-core #3591).
  reserved <- cols[toupper(cols) %in% c("ID", "TIME", "DV", "DV_SIM", "SIM",
                                        "PRED", "IPRED", "OBSERVED", "DRAW") |
                     cols == "ROW"]
  if (length(reserved) > 0L) {
    .ferx_vpc_stop(paste0("`stratify` cannot use the column `", reserved[[1L]],
                          "`, which the VPC itself is built from."))
  }
  has_cmt <- "CMT" %in% names(obs)
  m <- .ferx_data_record_match(obs, data, cmt = has_cmt)
  if (anyNA(m)) {
    i <- which(is.na(m))[[1L]]
    .ferx_vpc_stop(paste0(
      "ferx_vpc() could not read `stratify` for ", sum(is.na(m)), " of the ",
      "fit's ", nrow(obs), " observations: the fit's data has no observation ",
      "record at their ID", if (has_cmt) ", CMT" else "", " and TIME (first: ID ",
      obs$ID[[i]], if (has_cmt) paste0(", CMT ", format(obs$CMT[[i]])) else "",
      ", TIME ", format(obs$TIME[[i]], digits = 15L), "). The data may have ",
      "changed since the fit. Stratify on \"CMT\", or call vpc::vpc() ",
      "directly with your own columns."
    ))
  }
  for (s in cols) obs[[s]] <- data[[s]][m]
  obs
}
