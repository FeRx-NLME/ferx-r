#' Simulate from a NLME model
#'
#' Simulates observations from a parsed model with between-subject variability
#' and residual error. When a \code{fit} is supplied, the fitted theta, omega,
#' and sigma replace the model file's initial values - which is the usual flow
#' after \code{\link{ferx_fit}} (e.g. for posterior-predictive checks or VPCs).
#'
#' @section Theta level blocks:
#' A \code{theta NAME[COL, ...]} level block has one theta per combination of
#' the columns observed in the data it is bound to. With a \code{fit}, the
#' design in \code{data} is placed on the \strong{fit's} levels, recorded in
#' \code{fit$theta_levels}: each design record reads the theta its level was
#' estimated under, whatever order or subset of the fit's levels the design
#' holds. A design level the fit never observed is refused, naming every such
#' level, because no theta was estimated for it. In particular:
#' \itemize{
#'   \item A block keyed on \code{TIME} can be simulated only at the fit's
#'     observation times. Use the fit's own data as the VPC design; a denser
#'     or different time grid has no fitted theta.
#'   \item A study the fit never saw cannot be simulated with fitted level
#'     thetas.
#'   \item A block whose columns do not include \code{TIME} is unaffected by
#'     the time grid.
#' }
#' Without a \code{fit}, the design's own levels are bound and the model's
#' initial values are used. A fit without \code{theta_levels} (one made, or a
#' \code{.fitrx} saved, before ferx recorded them) is refused on a level-block
#' model; refit it with \code{\link{ferx_fit}}.
#'
#' @section Symbolic covariate centres:
#' A \code{[covariate_model]} relation may state its centre as a statistic of
#' the data (\code{center = median}, \code{ref = mode}, \code{levels = auto}).
#' \code{\link{ferx_fit}} resolves it on the fitted data and records the
#' values in \code{fit$covariate_stats}. With a \code{fit}, the relations are
#' centred on \strong{those} values, never on the design's: a design of
#' heavier subjects has a higher median weight, and centring on it would move
#' every covariate effect the fitted theta was estimated against. Without a
#' \code{fit}, the statistics are taken from \code{data}. A fit that does not
#' record the statistics (a bundle saved before ferx recorded them) is refused
#' on such a model; refit it with \code{\link{ferx_fit}}.
#'
#' @section Which predictive distribution you get:
#' \code{ferx_simulate()} draws a \strong{fresh set of random effects for every
#' ID in \code{data}, in every replicate}, and adds residual error on top. At
#' the default \code{match = FALSE} it does not read the observed \code{DV} at
#' all (see the \code{data} argument), so each subject's draw is unconditional:
#' the \emph{prior} predictive under the estimated parameters, not a posterior
#' one.
#'
#' \code{match} is the exception, on the assignment rather than on the draw.
#' The pool of etas per replicate is the same unconditional sample with the same
#' marginal distribution, but \emph{which} member of it lands on a given
#' subject is chosen by matching against that subject's posthoc eta - computed
#' from that subject's observed \code{DV}, which is why matching requires every
#' subject to carry observations. So under \code{match} the eta paired with a
#' particular observed design \strong{is} informed by that design's data; that
#' is the point of it (it restores the design-eta association that adaptive
#' dosing puts in real-world data), and it means the per-subject draw is no
#' longer the unconditional one described above.
#'
#' What that distribution is \emph{of} follows from what one ID means in your
#' data and what level the etas were estimated at. The two are the same thing in
#' individual-level PK, where an ID is a patient - but not in a model-based
#' meta-analysis, where a row is a trial-arm summary, an ID is a study or an arm
#' and the etas are \strong{between-study} random effects. There, each replicate
#' is a set of \strong{new studies}, and \code{DV_SIM} is the predictive
#' distribution of the \emph{next trial's readout} - not of the next patient. A
#' patient-level interval needs a patient-level random effect in the model and
#' rows at patient level in the data; ferx will not manufacture one, and quoting
#' a between-study interval as a between-patient one is the error this note
#' exists to prevent.
#'
#' Within a run, pick the column that matches the question:
#' \describe{
#'   \item{\code{IPRED}}{the mean response of the newly drawn study/subject -
#'     random effects, no residual error.}
#'   \item{\code{DV_SIM}}{that study's/subject's \emph{observed} readout -
#'     random effects plus residual error. This is the column a VPC and a
#'     predictive interval are built from.}
#' }
#' Two neighbouring functions cover the other levels: \code{\link{ferx_predict}}
#' gives the typical-value curve (all etas at zero, no residual error), and
#' \code{\link{ferx_simulate_with_uncertainty}} adds \strong{parameter}
#' uncertainty (a theta/omega/sigma draw per replicate) on top of the random
#' effects, which is what a decision interval for a future trial usually wants.
#' For the individual etas conditioned on observed data, see
#' \code{fit$ebe_etas} and \code{\link{ferx_conddist}}; \code{etas = fit}
#' simulates the fitted subjects at them (next section).
#'
#' @section Simulating the fitted subjects:
#' \code{etas = fit} simulates each of the fit's subjects at its own estimated
#' random effects instead of drawing them: its eta from \code{fit$ebe_etas}
#' and, on a model with inter-occasion variability, its kappa for each
#' occasion it was fitted on, matched by the occasion label in
#' \code{fit$ebe_kappas$OCC}. On the fit's own data its \code{IPRED} is the
#' fit's \code{sdtab} \code{IPRED}, bit for bit; on a new design (a dense time
#' grid, another dose) it is each fitted individual's prediction under that
#' design. On an IOV model the design needs the occasion column (or the
#' fit's \code{iov_occasion} rule derives it), and its labels pick each
#' kappa: a row of occasion 1 reads that subject's occasion-1 kappa, and an
#' occasion the fit never saw draws its kappa. \code{DV_SIM} still
#' adds residual error. The eta are treated as known, which overstates the
#' certainty for a subject with few observations (high shrinkage); for
#' individual uncertainty see \code{\link{ferx_conddist}}.
#'
#' A data frame of etas does the same for etas you supply, at \code{fit}'s
#' parameters or, without a \code{fit}, the model file's initial values. On
#' an IOV model every kappa is then drawn unless \code{kappas} gives them.
#' \code{etas = fit} and \code{etas = fit$ebe_etas, kappas = fit$ebe_kappas}
#' give the same result.
#'
#' Every subject in \code{data} needs an eta row (and, with \code{kappas}, at
#' least one kappa row): the engine refuses a missing one, naming it, rather
#' than drawing it. \code{kappas} replaces every kappa \code{etas} carries;
#' it does not patch some of them. \code{match} cannot be combined with
#' \code{etas}, nor can a \code{[mixture]} model: matching and the class draw
#' both reassign drawn etas. On a model with nested levels \code{kappas} is
#' refused; supply the etas alone, so every kappa is drawn. With the same
#' \code{seed}, a run with \code{etas} draws a different residual stream than
#' one without.
#'
#' @param model Path to a .ferx model file
#' @param data Path to a NONMEM-format CSV, or a data.frame (see \code{\link{ferx_fit}}), (provides population structure: doses,
#'   obs times). When omitted, the data \code{fit} was fitted to (when
#'   \code{fit} is given and its data can still be found), otherwise the model
#'   file's \code{[data]} block (\code{path = ...}).
#'   The \code{DV} column may be left empty (\code{.} / \code{NA}) on the
#'   sampling rows - the DV is what the simulation produces, so an empty cell
#'   means "simulate here" (a placeholder value is not needed). Rows marked
#'   \code{MDV = 1} are excluded, as always. Kept empty-DV records are reported
#'   in the \code{simulation_warnings} attribute and re-emitted as an R warning:
#'   \code{ferx_fit()} skips those same records, so simulated rows at those
#'   times have no counterpart in a fit's \code{sdtab} (do not overlay the two,
#'   e.g. in a VPC). Under \code{selection = "fit"} those records are skipped,
#'   as the fit skipped them. Every other data-reader diagnostic the engine raises for
#'   \code{data} - a dose that never landed, a covariate with no value for some
#'   subjects, and so on - travels the same channel.
#' @param n_sim Number of simulation replicates. When omitted, the
#'   \code{[simulation]} key of \code{spec} or of its model file, else \code{1}.
#' @param seed Random seed for reproducibility. When omitted, the
#'   \code{[simulation]} key of \code{spec} or of its model file, else \code{42}. With
#'   \code{model}, that file's \code{[simulation]} block is not read.
#' @param fit Optional \code{ferx_fit} result. When provided, simulation uses
#'   \code{fit$theta}, \code{fit$omega}, and \code{fit$sigma} instead of the
#'   model file's initial values. On a \code{[mixture]} model each class runs
#'   under the fitted Omega and Sigma, with any per-class override at its
#'   fitted value from \code{fit$mixture_overrides}.
#' @param match Propensity-score matching method (default \code{FALSE}). When
#'   enabled, each replicate's drawn etas are reassigned to subjects by
#'   \strong{propensity-score matching} against the subjects' fitted (posthoc)
#'   etas - Mahalanobis matching under the model omega. This pairs each subject's
#'   observed dosing/sampling design with a similar drawn eta, correcting VPC
#'   bias from treatment adaptation in real-world data (e.g. longer dosing
#'   intervals for high-clearance patients). Accepts:
#'   \describe{
#'     \item{\code{FALSE} / \code{"none"}}{No matching (default).}
#'     \item{\code{TRUE} / \code{"optimal"}}{Global linear-assignment minimum
#'       Mahalanobis distance (\code{MatchIt(method = "optimal")}); best on
#'       average in simulation, the recommended method.}
#'     \item{\code{"nearest"}}{Greedy nearest-neighbour
#'       (\code{MatchIt(method = "nearest", distance = "mahalanobis")}).}
#'     \item{\code{"rank"}}{Pair by the rank of each eta's Mahalanobis norm.}
#'   }
#'   Requires \code{data} to be real observed data (every subject must have
#'   observations, so its posthoc eta can be computed). The posthoc etas are
#'   computed at the fitted parameters when \code{fit} is supplied, otherwise at
#'   the model file's initial values.
#'
#' @param horizon Optional administrative censoring time for time-to-event (TTE)
#'   endpoints. A finite, positive \code{horizon} is \strong{required} to simulate
#'   a drug-driven (joint PK-TTE) model: the augmented hazard ODE is integrated
#'   until the cumulative hazard reaches \code{-log U}, censoring at
#'   \code{horizon} if no event fires (ferx-core #564). Purely-Gaussian models
#'   ignore it. \code{NULL} (default) leaves it unset.
#' @param selection Which records of \code{data} are read, when \code{fit} is
#'   given. Without \code{fit}, \code{"fit"} is refused and \code{"all"},
#'   written out or not, reads only the records the model file's own
#'   \code{[data_selection]} keeps, doses included, as \code{ferx_fit()}
#'   applies it (every record, when the file has no such block). A record with an empty \code{DV} never matches an
#'   \code{ignore} condition on \code{DV}, so a design template keeps its
#'   sampling rows under \code{ignore = DV < 1}, but it fails an
#'   \code{accept} condition on \code{DV} and is removed by
#'   \code{accept = DV >= 1}. A selection that leaves nothing to simulate or
#'   predict is refused, and a subject it removes whole is named in the
#'   result's warnings (the \code{simulation_warnings} attribute, or a VPC's
#'   \code{$warnings}), unless \code{ignore_subjects} lists it. With \code{fit}:
#'   \describe{
#'     \item{\code{"all"}}{(default) every record in \code{data}, whatever
#'       data selection the fit was made with or the model file states.}
#'     \item{\code{"fit"}}{the data as \code{fit} read them: the fit's own
#'       data selection (\code{fit$reader_settings}: the model file's
#'       \code{[data_selection]} and any \code{ferx_fit(ignore =, accept =,
#'       ignore_ids =)}), applied to every record it removed, doses included,
#'       and the fit's skip of a record with an empty \code{DV}. On the fit's
#'       own model and data (its files; for the model also a file whose bytes
#'       still hash to \code{fit$model_hash}, such as the original of a fit
#'       reloaded with \code{\link{ferx_load_fit}}) the rows are the ones the
#'       fit was scored on: the
#'       continuous (Gaussian) observation rows of a simulation or prediction
#'       are \code{fit$sdtab}'s, in order, and a survival prediction or a VPC
#'       covers the fit's subjects. They are checked against
#'       \code{fit$population_fingerprint}, so a data file edited since the
#'       fit is refused with code \code{E_POPULATION_MISMATCH}. On another
#'       model file only the fit's selection is replayed, and on another data
#'       file nothing is checked. Needs \code{fit}.}
#'   }
#'   A fit made before the selection was recorded is refused under
#'   \code{"fit"} when its \code{fit$exclusions} show a clause its model file
#'   does not state. For a simulation the two are different runs, not one
#'   and a filter of it: with the same \code{seed}, removing records moves
#'   the random stream, so \code{"fit"} is not \code{"all"} with some rows
#'   dropped.
#' @param etas Optional random effects to simulate each subject at, instead of
#'   drawing them (see "Simulating the fitted subjects"): a \code{ferx_fit},
#'   whose subjects are simulated at their estimates (eta and, on an IOV model,
#'   kappa), or a data frame with an \code{ID} column and one column per eta
#'   in the model's order, such as \code{fit$ebe_etas}. \code{etas = fit}
#'   with no \code{fit} uses that fit for \code{fit} too.
#' @param kappas Optional per-occasion kappas, with \code{etas}: a data frame
#'   with \code{ID} and \code{OCC} columns and one column per kappa in the
#'   model's order, such as \code{fit$ebe_kappas}. \code{OCC} is the
#'   occasion label, as \code{fit$ebe_kappas$OCC} gives it. Replaces every
#'   kappa \code{etas} carries; an occasion without a row draws its kappa.
#' @param spec Path to a run-spec file (\code{.ferxsim}, ferx-core #948), in
#'   place of \code{model}: it names its model in \code{[model] path = ...} and
#'   holds the \code{[data]}, \code{[data_selection]}, \code{[simulation]} blocks
#'   that describe the run. An argument given here wins over the file, and is a
#'   row of the verification table (see \code{\link{ferx_spec_resolved}}).
#'   The model file's own \code{[data]} and \code{[data_selection]} apply only
#'   to a run on the model's own dataset, and not at all when the spec has its own
#'   \code{[data]} block; a rule left out is named in a warning.
#'   Refused together with \code{model}, \code{fit}, \code{etas} and
#'   \code{kappas}.
#' @return A data.frame, one row per simulated record, with these columns:
#'   \describe{
#'     \item{\code{DRAW}}{Parameter draw. Always 1 here; it is the grouping
#'       variable in \code{\link{ferx_simulate_with_uncertainty}}.}
#'     \item{\code{SIM}}{Replicate index, 1 to \code{n_sim}.}
#'     \item{\code{ID}}{Subject identifier, as a character string, exactly as
#'       the \code{ID} column of \code{data} spelled it.}
#'     \item{\code{TIME}}{Sampling time from \code{data} - or, on a TTE row,
#'       the \emph{sampled} event or censoring time (see \code{OBSERVED}).}
#'     \item{\code{CMT}}{Observation compartment: the data file's \code{CMT}
#'       for a continuous row, the \code{[event_model]} / \code{[binary_model]}
#'       compartment for an event or categorical row.}
#'     \item{\code{IPRED}}{Individual prediction - the drawn subject's mean
#'       response, random effects but no residual error.}
#'     \item{\code{DV_SIM}}{The simulated observation: \code{IPRED} plus
#'       residual error, and the column a VPC or a predictive interval is built
#'       from.}
#'     \item{\code{OBSERVED}}{Event indicator for a time-to-event row only -
#'       1 = the event fired before \code{horizon}, 0 = administratively
#'       right-censored at it - and \code{NA} on every other row. It is
#'       \strong{not} the input \code{DV}: apart from the first state of a
#'       discrete-time Markov chain (below), nothing in this frame echoes the
#'       data file's observations, since simulation is what produces that
#'       column. Compare against the observed data by joining \code{data} on
#'       \code{ROW} yourself.}
#'     \item{\code{MIXNUM}}{\strong{Only for a \code{[mixture]} model}: the
#'       1-based class the subject was simulated under, an integer. The class
#'       is drawn from the mixing probabilities once per subject and replicate,
#'       so every row of one subject in one \code{SIM} carries the same value,
#'       and a new replicate draws it again. This is NONMEM's
#'       \code{$TABLE MIXNUM} under \code{$SIMULATION}: split a VPC by class
#'       with \code{split(sim, sim$MIXNUM)}. The column is absent for any
#'       other model.}
#'     \item{\code{ROW}}{The 1-based row of \code{data} whose record this
#'       row simulates, an integer: its position among the file's data
#'       records, header excluded, counted before any \code{[data_selection]}
#'       (the row in the file, not among the records kept). \code{NA} on a
#'       time-to-event row, whose \code{TIME} is sampled. Last, and absent
#'       when no row has one: a \code{[simulation]} design, or a model whose
#'       only endpoint is time-to-event.}
#'   }
#'   Gaussian rows carry DRAW, SIM, ID, TIME, CMT, IPRED and DV_SIM, with
#'   \code{OBSERVED = NA}. For a joint PK-TTE model each subject also yields a
#'   TTE row on the event CMT, whose IPRED and DV_SIM are \code{NA}; use
#'   \code{is.na(OBSERVED)} to separate continuous rows from event rows. For a
#'   \code{[binary_model]} endpoint the categorical row on the binary CMT carries
#'   the simulated 0/1 outcome in \code{DV_SIM} (coded as the input CSV codes DV),
#'   the probability P(DV = 1) it was drawn around in \code{IPRED}, and
#'   \code{OBSERVED = NA}; select it by its CMT. A \code{[count_model]} row
#'   likewise carries the simulated count in \code{DV_SIM} and its mean (lambda)
#'   in \code{IPRED}.
#'   A discrete-time Markov endpoint (\code{[markov_model] type = dtmm}) gives
#'   one row per state record on its CMT, with the state code in \code{DV_SIM}
#'   and \code{IPRED} and \code{OBSERVED} \code{NA}. Each subject's first
#'   record keeps its state from \code{data}, as the likelihood conditions on
#'   it; every later state is drawn given the state simulated before it. A
#'   record whose transition probabilities are not a valid probability matrix
#'   has no row (the next one draws from the last simulated state), and a
#'   warning names the subject. A continuous-time Markov endpoint is refused.
#'
#'   Within each replicate (\code{SIM}), rows are grouped by subject, in the
#'   order of \code{data}. Within a subject the continuous rows come first, in
#'   the order of \code{data}, then the time-to-event, binary, count and
#'   discrete-time Markov rows, so
#'   on a model with more than one kind of endpoint the frame is \strong{not} in
#'   the row order of \code{data}. To put simulated values back into
#'   \code{data}, take one \code{SIM} at a time and match on \code{ROW},
#'   never by position: \code{data[sim1$ROW, ]} is each simulated row's
#'   record, for \code{data} the data frame passed or the file as
#'   \code{read.csv()} reads it. A key of \code{ID}, \code{CMT} and
#'   \code{TIME} is not exact: a \code{TIME} parsed in R can differ from the
#'   engine's in its last bit, and repeated times pair only by order. A
#'   time-to-event row's \code{TIME} is sampled and its \code{ROW} is
#'   \code{NA}, so it has no partner in \code{data}: match it on \code{ID}
#'   (the data file's text, so read that column as text, for example
#'   \code{read.csv(path, colClasses = c(ID = "character"))}) and \code{CMT}
#'   only.
#'
#'   The returned frame carries a \code{simulation_warnings} attribute (a
#'   character vector, empty for a clean run) listing any per-subject simulation
#'   diagnostics from ferx-core (e.g. a degenerate or pathological hazard that
#'   censored a subject with no event) together with the engine's data-reader
#'   diagnostics for \code{data} - the same ones \code{ferx_fit()} returns in
#'   \code{fit$warnings}; these are also raised as an R warning.
#'
#'   It also carries a \code{parameters} attribute: the parameters each
#'   subject was drawn with (random effects, individual parameters,
#'   \code{[derived]} / \code{[output]} values), one row per
#'   \code{(DRAW, SIM, ID)} rather than per observation. Read it with
#'   \code{\link{ferx_sim_parameters}}, which documents its columns. Each
#'   value is taken at the subject's \strong{first observation row}, as with
#'   NONMEM's \code{$TABLE ... FIRSTONLY}; the table's \code{varying}
#'   attribute names every column that changes within a subject (a
#'   time-varying covariate, a \code{TIME}-dependent parameter, IOV), so those
#'   values are known to be first-row snapshots. For steady-state exposure,
#'   for example, \code{F * dose / CL} from that table is the AUC over one
#'   dosing interval of a linear model, without integrating \code{IPRED}.
#'
#' @section Errors raised by the engine:
#' A model or dataset the engine refuses is an R error, never a \code{NULL}
#' result. Where the engine's validation pass names the finding, the error has
#' class \code{ferx_engine_error} and carries \code{code}, \code{block},
#' \code{line} and \code{suggestion} - the same condition a refused
#' \code{\link{ferx_fit}} raises, so one
#' \code{tryCatch(..., ferx_engine_error = )} handler covers every entry
#' point. Its message ends with the code in square brackets and, when there
#' is a suggestion, a \code{hint: ...} line, as a refused fit's does. A
#' failure the validation pass cannot attribute to one diagnostic is raised as
#' an ordinary error carrying the engine's message.
#'
#' @examples
#' ex <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, method = "gn", covariance = FALSE)
#' sim <- ferx_simulate(ex$model, ex$data, n_sim = 10L, seed = 1L, fit = fit)
#' head(sim)
#'
#' # Propensity-score-matched simulation for a real-world-data VPC:
#' sim_pm <- ferx_simulate(ex$model, ex$data, n_sim = 10L, seed = 1L,
#'                         fit = fit, match = "optimal")
#'
#' # Each fitted subject at its own EBEs: on the fit's data, IPRED is the
#' # sdtab IPRED.
#' at_ebe <- ferx_simulate(ex$model, ex$data, fit = fit, etas = fit)
#' all.equal(at_ebe$IPRED, fit$sdtab$IPRED)
#'
#' # The same individuals' curves on a dense grid: one 100 mg dose, sampled
#' # every hour for 4 days.
#' ids <- unique(fit$sdtab$ID)
#' grid <- do.call(rbind, lapply(ids, function(id) rbind(
#'   data.frame(ID = id, TIME = 0, DV = NA, EVID = 1, AMT = 100, CMT = 1, MDV = 1),
#'   data.frame(ID = id, TIME = 1:96, DV = NA, EVID = 0, AMT = 0, CMT = 2, MDV = 0)
#' )))
#' curves <- ferx_simulate(ex$model, grid, fit = fit, etas = fit)
#' head(curves[, c("ID", "TIME", "IPRED")])
#'
#' @family simulation
#' @export
ferx_simulate <- function(model, data = NULL, n_sim = NULL, seed = NULL, fit = NULL,
                          match = FALSE, horizon = NULL,
                          selection = c("all", "fit"), etas = NULL, kappas = NULL,
                          spec = NULL) {
  model <- .ferx_run_file(model, spec, "ferx_simulate", missing(model),
                          fit = fit, etas = etas, kappas = kappas)
  # `etas = <fit>` simulates that fit's subjects, so it is the fit too: the
  # model's initial theta would not pair with the fit's eta-hat (#836).
  if (is.null(fit) && inherits(etas, "ferx_fit")) fit <- etas
  # Another fit's eta-hat were estimated under its own parameters (and
  # occasion rule), so they do not belong with `fit`'s (#840 review r1 #1).
  # Compared on what that protects, not the bytes: a fit saved and loaded,
  # or through ferx_covariance(), is new bytes of the same estimates (r2).
  if (inherits(etas, "ferx_fit") && !.ferx_same_ebe_basis(etas, fit)) {
    stop("ferx_simulate: `etas` is another fit than `fit`; its EBEs were ",
         "estimated under its own parameters. Pass the same fit (`etas = fit`), ",
         "or, to use another fit's EBEs on purpose, `etas = other$ebe_etas, ",
         "kappas = other$ebe_kappas`.", call. = FALSE)
  }
  supplied <- .ferx_sim_etas(etas, kappas)
  selection <- .ferx_selection_arg(selection, fit, "ferx_simulate")
  # `data` as the caller passed it (NULL: the fit's own), for the fit's reading.
  in_memory <- is.data.frame(data)
  data <- .ferx_data_arg(data)
  data_override <- data
  data <- .ferx_run_data(data, model, fit, spec)
  match_method <- normalize_match_method(match)
  # A finite, positive `horizon` is required to sample drug-driven (joint PK-TTE)
  # event times (ferx-core #564); it is ignored by purely-Gaussian models.
  # `NULL` maps to the sentinel -1, which the Rust side reads as "unset".
  if (!is.null(horizon)) {
    if (length(horizon) != 1L || !is.numeric(horizon) || !is.finite(horizon) ||
        horizon <= 0) {
      stop("`horizon` must be a single finite positive number (or NULL).",
           call. = FALSE)
    }
  }
  horizon_arg <- if (is.null(horizon)) -1 else as.numeric(horizon)

  # A run spec's own options stand where an argument is left out; without one the
  # `[simulation]` block is not read, as before.
  run_args <- if (!is.null(spec)) .ferx_run_args("ferx_simulate", data, n_sim, seed)
  if (is.null(n_sim)) n_sim <- 1L
  if (is.null(seed)) seed <- 42L

  # A refusal is an R error, classed like a refused `ferx_fit()` (#385).
  res <- .ferx_sim_etas_spelling(if (is.null(fit)) {
    .ferx_engine_call(
      ferx_rust_simulate(
        model_path = normalizePath(model),
        data_path = if (is.null(data)) "" else normalizePath(data),
        n_sim = as.integer(n_sim),
        seed = as.integer(seed),
        match_method = match_method,
        horizon = horizon_arg,
        etas = supplied,
        run_args = run_args
      ),
      model, data
    )
  } else {
    fit_pieces <- validate_fit_for_params(fit)
    fit_reading <- .ferx_fit_reading(
      fit, selection, "ferx_simulate", "Refit, or use selection = \"all\".",
      model_path = model, data_path = data, model = model, data = data_override
    )
    .ferx_engine_call(
      ferx_rust_simulate_from_fit(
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
        iov_occasion = fit_pieces$iov_occasion,
        n_sim = as.integer(n_sim),
        seed = as.integer(seed),
        match_method = match_method,
        horizon = horizon_arg,
        etas = supplied
      ),
      model, data
    )
  })

  if (!is.null(spec)) {
    # `horizon` and `match` have no key in a run spec, and `model =` does not read a
    # model file's `[simulation]`, so no text repeats such a run.
    record <- attributes(res)[c("verification", "resolved_spec")]
    text <- record$resolved_spec
    res <- .ferx_run_record(res, record,
                            in_memory || !is.null(horizon) || match_method != "none" ||
                              (!is.null(text) && !.ferx_is_spec_text(text)))
  }

  # Surface per-subject simulation diagnostics from ferx-core (#762/#763): a
  # degenerate or pathological hazard that would otherwise censor a subject with
  # no signal is attached by the Rust glue as a `simulation_warnings` attribute.
  .ferx_surface_sim_warnings(res, selection = selection)
}

# Whether two fits carry the same EBEs under the same estimates and occasion
# rule (#840 review r2): what `etas = <fit>` with another `fit` would mix.
.ferx_same_ebe_basis <- function(a, b) {
  fields <- c("theta", "omega", "sigma", "omega_iov", "iov_occasion",
              "ebe_etas", "ebe_kappas")
  all(vapply(fields, function(k) identical(a[[k]], b[[k]]), logical(1)))
}

# `etas =` / `kappas =` packed for the glue (#836): NULL when neither is given,
# the drawn path. A fit sends its bytes, which the engine reads as its eta-hat
# and labelled kappa-hat (a fit's bytes are the fit, #712); a data frame is a
# table. `kappas` replaces every kappa `etas` carries, so the engine refuses one
# that leaves out a simulated subject: it does not patch.
.ferx_sim_etas <- function(etas, kappas) {
  who <- "ferx_simulate"
  if (is.null(etas)) {
    if (!is.null(kappas)) {
      stop(who, ": `kappas` needs `etas`: give each subject's eta too ",
           "(e.g. `etas = fit`).", call. = FALSE)
    }
    return(NULL)
  }
  bundle <- NULL
  table <- .ferx_supplied_table(NULL, who)
  if (inherits(etas, "ferx_fit")) {
    bundle <- .ferx_fit_bundle(etas, who)
  } else if (is.data.frame(etas)) {
    table <- .ferx_supplied_table(etas, who)
  } else {
    stop(who, ": `etas` must be a ferx_fit (its subjects at their EBEs) or a ",
         "data frame with an ID column and one column per eta (e.g. ",
         "`fit$ebe_etas`).", call. = FALSE)
  }
  k <- .ferx_supplied_table(kappas, who, "kappas", c("ID", "OCC"), "fit$ebe_kappas")
  occ <- integer(0)
  if (!is.null(kappas)) {
    if (length(k$ids) == 0L) {
      stop(who, ": `kappas` has no rows; leave it NULL to use the kappas ",
           "`etas` carries.", call. = FALSE)
    }
    bad <- !is.numeric(k$occ) | is.na(k$occ)
    bad <- bad | (!bad & (k$occ < 0 | k$occ != round(k$occ) |
                          k$occ > .Machine$integer.max))
    if (any(bad)) {
      stop(who, ": `kappas$OCC` must be a whole, non-negative occasion label; ",
           sum(bad), " row(s) are not. An NA label is an occasion a fit saved ",
           "before ferx-core #3424 did not record: refit, or drop those rows ",
           "so those occasions draw their kappa.", call. = FALSE)
    }
    occ <- as.integer(k$occ)
  }
  list(bundle = bundle, eta_ids = table$ids, eta_names = table$names,
       eta_flat = table$flat, kappa_ids = k$ids, kappa_occ = occ,
       kappa_names = k$names, kappa_flat = k$flat)
}

# The engine's E_SUPPLIED_ETAS refusals name its Rust API; here they are this
# function's arguments (#836).
.ferx_sim_etas_spelling <- function(call) {
  .ferx_engine_spelling(
    call, "E_SUPPLIED_ETAS",
    c("`SimulateOptions::match_method`", "`match_method` unset",
      "call `simulate_with_options_diag` to match", "`simulate_at_etas_diag`",
      "`SuppliedEtas::with_kappas`"),
    c("`match`", "`match = FALSE`",
      "call `ferx_simulate()` without `etas` to match", "`ferx_simulate(etas = )`",
      "`kappas =`")
  )
}

# Emit the diagnostics attached by the Rust glue as a `simulation_warnings`
# character-vector attribute - ferx-core's per-subject simulation diagnostics
# (#762/#763) plus every data-reader diagnostic the engine raised for the dataset
# (#283) - as a single R warning, so they are not silently lost; return `res`
# unchanged (the attribute is left in place for programmatic access).
#
# `selection` is the caller's, for a step whose "all" read keeps an empty-DV
# record as a design point (simulate / predict): under "fit" the fit's skip
# drops it, and core's `W_MISSING_DV` advice is a fit's, so the warning says
# how to simulate those records instead (#797 review 1).
.ferx_surface_sim_warnings <- function(res, fn = "ferx_simulate",
                                       selection = "all") {
  w <- attr(res, "simulation_warnings", exact = TRUE)
  if (length(w) > 0L) {
    hint <- if (identical(selection, "fit") &&
                any(startsWith(w, "W_MISSING_DV"))) {
      paste0(
        "\n  Under selection = \"fit\" the records with an empty DV are ",
        "skipped, as the fit skipped them; pass selection = \"all\" to ",
        "simulate or predict at them."
      )
    } else {
      ""
    }
    warning(
      fn, " produced ", length(w), " diagnostic",
      if (length(w) > 1L) "s" else "", ":\n  ",
      paste(w, collapse = "\n  "), hint,
      call. = FALSE
    )
  }
  res
}

# Internal: normalize the user-facing `match` argument to the string token the
# Rust side expects ("none" | "optimal" | "nearest" | "rank"). Accepts a logical
# (FALSE -> "none", TRUE -> "optimal" for backward compatibility) or one of the
# method strings (case-insensitive).
normalize_match_method <- function(match) {
  if (length(match) != 1L || is.na(match)) {
    stop("`match` must be a single value: FALSE/TRUE or one of ",
         "\"none\", \"optimal\", \"nearest\", \"rank\".", call. = FALSE)
  }
  if (is.logical(match)) {
    return(if (isTRUE(match)) "optimal" else "none")
  }
  method <- tolower(as.character(match))
  valid <- c("none", "optimal", "nearest", "rank")
  if (!method %in% valid) {
    stop("`match` must be FALSE/TRUE or one of ",
         paste0("\"", valid, "\"", collapse = ", "), ".", call. = FALSE)
  }
  method
}
