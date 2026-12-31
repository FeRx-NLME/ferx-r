#' Fit a nonlinear mixed effects model
#'
#' Fits a NLME model using FOCE or FOCEI estimation with a Rust backend.
#'
#' @param model Path to a \code{.ferx} model file, or a \code{\link{ferx_model}} object.
#' @param data Path to a NONMEM-format CSV file. When omitted, it defaults to
#'   the dataset declared in the model file's \code{[data]} block
#'   (\code{path = ...}); passing \code{data} here overrides that. Required
#'   columns: ID, TIME,
#'   DV, EVID, AMT, CMT. Optional columns recognised by the engine: RATE
#'   (infusion rate; `RATE = -1` infuses `AMT` at a modeled rate given by a
#'   per-subject parameter `R{n}`, and `RATE = -2` over a modeled duration given
#'   by `D{n}`, on dose compartment `n`),
#'   MDV (missing-DV flag), II (dosing interval, required when
#'   SS > 0), SS (steady-state flag: 1 = pre-dose at steady state, 2 = add SS
#'   concentration to current state), CENS (LOQ censoring flag for M3 method:
#'   \code{1} below LLOQ, \code{-1} above ULOQ), OCC (occasion index for IOV),
#'   and any covariate columns referenced in the model. See the steady-state
#'   section below for SS/II details.
#'
#'   \code{data} may also be a data.frame with the same columns - one you
#'   built or edited in R, a \code{\link{ferx_mbma_data}} table, or a
#'   \code{ferx_data} from \code{\link{ferx_apply_selection}} (fitted with its
#'   selection rules). It is written to a CSV in the session's temporary
#'   directory and fitted from there, exactly as a file: every number is
#'   written to full precision, so the fit equals the fit of the CSV the frame
#'   was read from; a missing value is written as \code{.}; a factor as its
#'   labels; a logical as 1/0; a date-time in UTC; text, such as a subject ID
#'   \code{"007"}, verbatim (outside the ID column the engine reads the text
#'   \code{NA} as missing, as in any CSV). Every column is kept; duplicate
#'   column names are refused. A \code{ferx_data} whose rows were changed
#'   after selection (subset, edited) is fitted as the rows it now holds, with
#'   a warning. The fit stores the written
#'   text as \code{fit$data_source}, so \code{\link{ferx_sir}},
#'   \code{\link{ferx_covariance}}, \code{\link{ferx_calc_npde}},
#'   \code{\link{ferx_contrast_vpc}} and \code{\link{ferx_save_fit}} (which then always bundles
#'   the data) keep working after the temporary file is gone. Every other
#'   function that takes \code{data} accepts a data.frame the same way.
#' @param method Estimation method(s). \code{NULL} (the default) uses whatever
#'   the model file's \code{[fit_options] method} specifies, falling back to
#'   \code{"focei"} if the model file sets none (the engine warns when it
#'   defaults). Pass a value here to override the model file: either a single
#'   string or a character
#'   vector of methods to run in sequence. Each stage is seeded with the
#'   previous stage's converged parameters, and only the final stage produces
#'   the reported covariance/diagnostics. Supported methods: \code{"foce"},
#'   \code{"focei"},
#'   \code{"laplace"} (alias \code{"laplacian"}; the Laplace approximation with the
#'   \emph{exact} Hessian - NONMEM \code{$EST METHOD=1 LAPLACIAN INTER}. This is not the
#'   same estimator as \code{"focei"}, which builds its Gaussian from the
#'   Gauss-Newton Hessian and reports a different OFV. At the default
#'   \code{n_agq = 1} it is a single node; \code{settings = list(n_agq = N)} with
#'   \code{N > 1} turns it into adaptive Gauss-Hermite quadrature - the exact
#'   conditional likelihood evaluated on a Gauss-Hermite grid around each subject's
#'   empirical-Bayes mode, which makes no Gaussian-residual assumption and so
#'   handles non-Gaussian endpoints (time-to-event, categorical). Cost is
#'   \code{n_agq^n_eta} per subject per iteration, so higher node counts suit
#'   models with few random effects; \code{n_agq} is capped at 21, and a fit whose
#'   tensor grid would exceed 100000 nodes is rejected at check time. Odd values
#'   are conventional. Supports IOV at any occasion count. There is
#'   no separate \code{"agq"} method - adaptive quadrature is this method with
#'   \code{n_agq > 1}; \code{"focei"} likewise accepts \code{n_agq > 1} for the
#'   Gauss-Newton-anchored quadrature),
#'   \code{"saem"}, \code{"gn"} (Gauss-Newton / BHHH),
#'   \code{"gn_hybrid"} (Gauss-Newton followed by a FOCEI polish step),
#'   \code{"imp"} (also accepted as \code{"importance_sampling"} or
#'   \code{"importance-sampling"}; the NONMEM \code{METHOD=IMP}
#'   importance-sampling Monte-Carlo EM estimator), or \code{"impmap"} (also
#'   accepted as \code{"importance_sampling_map"}; Importance Sampling assisted
#'   by Mode A Posteriori, the NONMEM \code{METHOD=IMPMAP} Monte-Carlo EM
#'   estimator).
#'   \code{"imp"} is an estimator by default (it updates parameters) and may run
#'   standalone (\code{method = "imp"}), lead, or sit mid-chain. Set
#'   \code{settings = list(imp_eval_only = TRUE)} (NONMEM \code{EONLY=1}) to make
#'   it instead *evaluate* the marginal \code{-2 log L} at the fixed input
#'   parameters; in that mode it must be the *last* entry of the chain, e.g.
#'   \code{c("focei", "imp")}. Plain \code{"imp"} re-centers its proposal from
#'   the previous iteration's samples and so is fragile on rich data; prefer
#'   \code{"impmap"} or warm-start with \code{c("focei", "imp")} there.
#'   \code{"impmap"} is a full estimator: it may run standalone
#'   (\code{method = "impmap"}) or as a chain stage (\code{c("focei", "impmap")}),
#'   requires a mu-referenced parameterization, and does not yet support IOV.
#'   Example chain: \code{c("saem", "focei")}.
#'   \code{"bayes"} (also accepted as \code{"bayesian"} or \code{"mcmc"}) runs
#'   full MCMC Bayesian estimation (Gibbs-within-HMC, NONMEM \code{METHOD=BAYES}
#'   parity): it returns posterior means with credible intervals and
#'   convergence diagnostics on \code{$bayes} rather than a point estimate, and
#'   runs standalone. Supports BSV and zero-mean inter-occasion variability
#'   (per-occasion \code{kappa}); the IOV variance posterior appears as
#'   \code{OMEGA_IOV(...)} in \code{$bayes}.
#'   SAEM fully supports inter-occasion variability (IOV / kappa) models.
#'   \code{"vi"} runs variational inference: it maximises an evidence lower
#'   bound jointly over the population parameters and a per-subject posterior,
#'   with no inner loop, and reports its result on \code{fit$vi}. Its objective
#'   is a bound, not a likelihood, so \code{fit$ofv} is \code{NaN} unless
#'   \code{vi_final_ofv} asks for one. For a deterministic \code{-2 log L} at
#'   the VI estimate, finish with an evaluate-only stage:
#'   \code{method = c("vi", "laplace")} with
#'   \code{settings = list(agq_eval_only = TRUE)}, or
#'   \code{method = c("vi", "imp")} with
#'   \code{settings = list(imp_eval_only = TRUE)}. It is tuned by the
#'   \code{vi_*} settings (see \code{settings} below). Does not support IOV or
#'   non-Gaussian endpoints.
#'   The tokens and their aliases are the engine's own, as a model file's
#'   \code{[fit_options] method} line reads them (case-insensitive); an unknown
#'   token is an error, and an evaluate-only stage (\code{agq_eval_only},
#'   \code{imp_eval_only}) must come last in a chain.
#' @param covariance Logical, or \code{NULL} (the default). Whether to compute
#'   the covariance step for standard errors. \code{NULL} uses the model file's
#'   \code{[fit_options] covariance} (engine default \code{TRUE} when unset); a
#'   logical overrides the model file. Previously defaulted to \code{TRUE} and
#'   silently overrode a model file that set \code{covariance = false} (#558).
#'   In ferx-core #956+, \code{method = "bayes"} is the exception, in both
#'   directions: it reports posterior credible intervals instead of Hessian
#'   standard errors and runs no covariance step whatever this argument says.
#'   The five covariance-step \code{settings} keys -- \code{covariance_method},
#'   \code{covariance_fallback}, \code{analytic_cov_hessian},
#'   \code{fd_hessian_step} and \code{cov_inner_tol} -- are inert there, and
#'   the engine warns for each one passed that it configures a step this fit does
#'   not run.
#' @param verbose Logical, or \code{NULL} (the default). Print progress during
#'   estimation. \code{NULL} uses the model file's \code{[fit_options] verbose}
#'   (engine default \code{TRUE} when unset); a logical overrides it.
#' @param bloq_method Handling of observations outside quantification limits.
#'   \code{NULL} (default) keeps whatever the model file specified;
#'   \code{"m3"} enables Beal's M3 likelihood (requires a \code{CENS} column
#'   in the data, with \code{DV} carrying the limit value: LLOQ on
#'   \code{CENS=1} rows and ULOQ on \code{CENS=-1} rows); \code{"drop"}
#'   disables M3 and treats censored rows as ordinary observations -- it does
#'   \emph{not} remove them. Each censored row is fitted at the limit value in
#'   \code{DV} as though it had been measured there, which biases the fit. To
#'   genuinely exclude them, use \code{ignore = "CENS == 1"}.
#' @param threads Number of worker threads for the per-subject parallel loops
#'   in the Rust backend (inner EBE search, SAEM, SIR). \code{NULL} (default)
#'   uses the model file's \code{[fit_options] threads}; when the file does not
#'   set it, the engine's default: a positive \code{RAYON_NUM_THREADS}
#'   environment variable used as given (read once per R session), else
#'   available cores minus one, but at least 2 when there are two or more
#'   cores (1 on a single core), capped at 8 -- most fits gain
#'   little from spreading across every core, and not all cores are equal on
#'   asymmetric platforms (e.g. Apple Silicon E-cores). \code{0} asks for the
#'   engine default by name and overrides a count pinned in the file. A
#'   positive integer pins the count and overrides the file. Either explicit
#'   value warns when it differs from the file's, and a count above the
#'   available CPUs warns that the workers time-share the cores.
#'   The setting is per-call,
#'   so successive fits in the same R session can use different values.
#' @param mu_referencing Logical, or \code{NULL} (the default). When \code{TRUE},
#'   automatically
#'   detects mu-referencing from the model structure for faster and more
#'   accurate convergence. \code{NULL} uses the model file's
#'   \code{[fit_options] mu_referencing} (engine default \code{TRUE} when unset).
#'   Applies to all estimation methods. Set to
#'   \code{FALSE} to disable for comparison purposes. Detection works
#'   automatically for standard parameterizations such as
#'   \code{PARAM = THETA * exp(ETA)}; unusual parameterizations fall back
#'   silently to zero-centred ETA initialisation with no error. No changes
#'   to the \code{.ferx} model file are needed. Check \code{fit$warnings}
#'   to see which ETAs were detected.
#' @param gradient Inner-loop (per-subject EBE) gradient method.
#'   One of \code{"auto"} or \code{"fd"}, or \code{NULL} (the default) to use the
#'   model file's \code{[fit_options] gradient} (engine default \code{"auto"}
#'   when unset). \code{"ad"} is \strong{no longer supported}: the Enzyme
#'   automatic-differentiation path was retired in favour of the engine's
#'   analytic sensitivities, so a model file (or call) carrying
#'   \code{gradient = ad} now fails validation with \code{E_AD_RETIRED} rather
#'   than being tolerated.
#'
#'   The inner optimizer is BFGS; what differs is how the gradient of the
#'   individual NLL w.r.t. ETA is computed:
#'   \itemize{
#'     \item \code{"fd"}: central finite differences, \code{2 * n_eta}
#'       forward evaluations per gradient call. Always available.
#'     \item \code{"auto"} (default): let the engine choose the best
#'       available gradient path for the model. This is the right choice
#'       for almost all uses.
#'   }
#'
#'   \strong{When to set \code{"fd"} explicitly.} Mainly for validation
#'   or for reproducibility against a known finite-difference baseline.
#'   One exception (ferx-core #3721): when \code{"nlopt_lbfgs"},
#'   \code{"slsqp"} or \code{"mma"} stops in a FOCE / FOCEI fit without IOV
#'   or a \code{[mixture]}, the engine verifies the stop with a re-run on the
#'   exact gradient where the model has one, which can move the estimates;
#'   the fit warns when it did. For a fit on finite differences only, also
#'   set \code{settings = list(reconverge_gradient_interval = 1L)} or use
#'   \code{optimizer = "bobyqa"}. See
#'   \href{https://ferx-nlme.org/ferx-core/estimation/optimizers.html#fixed-ebe-stop-verified}{A stop on the fixed-EBE gradient is verified}.
#'
#'   Set \code{FERX_TIME_GRADIENTS=1} in the environment to print
#'   per-gradient-call timings at the end of a fit, which is the easiest
#'   way to check which method is faster on your specific model/data.
#' @param sir Logical, or \code{NULL} (the default); run Sampling Importance
#'   Resampling after the fit to
#'   produce non-parametric parameter uncertainty intervals. Requires
#'   \code{covariance = TRUE}. \code{NULL} uses the model file's
#'   \code{[fit_options] sir} (engine default \code{FALSE} when unset). Tuning
#'   knobs (\code{sir_samples},
#'   \code{sir_resamples}, \code{sir_seed}) still flow through
#'   \code{settings}.
#' @param optimizer_trace Logical. If \code{TRUE}, write a per-iteration CSV
#'   trace to a temporary file, store its path in \code{fit$trace_path}, and
#'   read it into \code{fit$trace} as a data frame. Pass the result to
#'   \code{\link{ferx_trace}} or \code{\link{plot.ferx_fit}} to inspect
#'   optimizer progress. Default \code{FALSE}.
#' @param scale_params Logical. If \code{TRUE}, apply a per-coordinate scaling
#'   layer on top of the existing log/Cholesky parameterization, dividing each
#'   transformed coordinate by \code{|x0[i]|} (when \code{|x0[i]| > 0.1},
#'   otherwise by \code{1.0}) so the outer optimizer works in a
#'   near-unit-magnitude space. Default \code{FALSE}.
#'
#'   \strong{Why it defaults to \code{FALSE}.} The scaling is \emph{not}
#'   trajectory-transparent. Although it leaves the OFV value unchanged at any
#'   fixed point, it rescales the gradient the optimizer sees, and that
#'   gradient feeds the SLSQP overshoot cap, the quasi-Newton Hessian estimate,
#'   and the xtol/ftol termination - all of which act in the scaled coordinate
#'   system. On the NLopt optimizers this scaling is switched off for every
#'   coordinate when any theta is identity-packed (negative lower bound), so
#'   in practice it runs on log/Cholesky-packed coordinates, and for those,
#'   dividing by \code{|log value|} is counterproductive: a
#'   coordinate like \code{log(V) = log(20) ~ 3} gets scale 3, so the
#'   optimizer's unit step becomes a 3-unit move in log space - an
#'   \code{e^3 ~ 20x} multiplicative jump in V. That large step both overshoots
#'   and, through the uniform gradient cap, starves the step in every other
#'   dimension (notably OMEGA), so the fit can halt well short of the minimum.
#'   See ferx-core issue #99. The \code{FALSE} default reproduces the
#'   well-tested pre-scaling-layer behaviour.
#'
#'   \strong{When to set \code{TRUE}.} Left as an opt-in for experimentation -
#'   e.g. to A/B the scaled vs unscaled trajectory on a specific model. When
#'   enabled it applies to all outer optimizers: NLopt FOCE/FOCEI (BOBYQA,
#'   SLSQP, L-BFGS, MMA), the hand-rolled BFGS, Gauss-Newton / BHHH, and the
#'   SAEM M-step.
#' @param inits_from_nca Derive NCA-based starting values from the data before
#'   the optimizer runs, overriding the model file's defaults. Either a logical
#'   (\code{FALSE}, the default, disables it; \code{TRUE} is an alias for
#'   \code{"nca_sweep"}) or one of \code{"nca"}, \code{"nca_sweep"},
#'   \code{"nca_ebe"} to pick a strategy explicitly. Most useful with
#'   \code{settings = list(optimizer = "trust_region")} or \code{method = "gn"},
#'   where bad starting values can stall the optimizer. See
#'   \code{\link{ferx_inits_from_nca}} to inspect the values without fitting.
#' @param fd_hessian_step Positive finite numeric. Relative step size for the
#'   finite-difference Hessian used in the covariance step. \code{NULL} (the
#'   default) leaves it to the engine: \code{0.01}, or \code{3e-3} for the
#'   structural stencil of a fit with a \code{profile}d theta level block,
#'   whose profile objective's finite-difference Hessian needs the smaller
#'   step (ferx-core #2414). A value passed here is used as written, on a
#'   profiled fit too, \code{0.01} included.
#'   The actual perturbation for parameter \emph{i} is
#'   \code{fd_hessian_step * (1 + |x_hat[i]|)}.
#'   Increase (e.g. \code{0.1}) when the fit warns about ill-conditioned Hessian
#'   entries; decrease (e.g. \code{1e-3}) on smooth OFV surfaces where FD noise
#'   is the primary concern. Has no effect when \code{covariance = FALSE}, nor
#'   when the exact analytic R-matrix serves the fit -- which is now the default
#'   for in-scope models, so on those this argument is inert. See
#'   \code{settings = list(analytic_cov_hessian = ...)} below for the scope and
#'   for how to force finite differences back on.
#' @param settings Optional named list of fine-grained options forwarded to the
#'   Rust \code{FitOptions}. Use this to tune knobs that do not have a
#'   dedicated \code{ferx_fit()} argument. Keys are validated: values that
#'   duplicate a dedicated argument (\code{method}, \code{covariance},
#'   \code{verbose}, \code{bloq_method}, \code{bloq}, \code{threads},
#'   \code{mu_referencing}, \code{sir}, \code{gradient},
#'   \code{gradient_method}) are rejected -- pass them via the dedicated
#'   argument. Unknown keys and malformed values also raise an error.
#'
#'   Four keys are accepted both here and as a dedicated argument:
#'   \code{optimizer_trace}, \code{scale_params}, \code{inits_from_nca} and
#'   \code{fd_hessian_step}. When the dedicated argument is passed it wins,
#'   and the \code{settings} entry is dropped; otherwise the \code{settings}
#'   value is used. The data-selection keys \code{ignore}, \code{accept} and
#'   \code{ignore_subjects} are what the \code{ignore}, \code{accept} and
#'   \code{ignore_ids} arguments send to the engine; pass those arguments,
#'   which take a vector of conditions.
#'
#'   Every other key the engine accepts is listed below, with two deliberate
#'   exceptions: \code{frem_predictions} and \code{frem_sigma} are structural
#'   maps written into the generated model file by
#'   \code{\link{ferx_model_to_frem}} and cannot sensibly be hand-authored.
#'   A test compares this list with the engine's own, so a key the engine
#'   gains without documentation here fails the package's checks.
#'
#'   \strong{Precedence}: dedicated \code{ferx_fit()} arguments win over
#'   \code{settings}, which in turn win over the model file's
#'   \code{[fit_options]} block. A \code{warning()} is issued whenever a
#'   call-time value overrides a different value from \code{[fit_options]}.
#'   Inspect \code{fit$model_file_settings} and \code{fit$call_settings} to
#'   audit the full picture.
#'
#'   \strong{Shared options (FOCE / FOCEI / Laplace / GN / GN-hybrid / SAEM /
#'   IMP / IMPMAP / Bayes)}
#'
#'   The engine accepts the two inner-loop keys for every method that runs an
#'   inner EBE solve, which includes \code{"laplace"}, \code{"imp"},
#'   \code{"impmap"} and \code{"bayes"} as well as the five above.
#'   \describe{
#'     \item{\code{inner_maxiter}}{Per-subject EBE iteration cap (default 200).}
#'     \item{\code{inner_restarts}}{(default 1) Guarded multi-start count for the
#'       inner (per-subject EBE) optimizer, to escape a multimodal individual
#'       objective -- saturable protein binding is the classic case. A subject
#'       re-solves its EBE from this many Omega-scaled alternate seeds and keeps
#'       the lowest-objective mode; an alternate seed that reconverges to the same
#'       mode is not accepted, so unimodal subjects are bit-identical to
#'       \code{inner_restarts = 0}. The covariance step reconverges with the same
#'       setting. FOCE / FOCEI / Laplace / GN / GN-hybrid.}
#'     \item{\code{inner_screen}}{(default 100) Size of the quasi-random screen
#'       inside that multi-start; \code{0} turns the screen off. On the same
#'       cold solves \code{inner_restarts} gates (so \code{inner_restarts = 0}
#'       disables it too), each subject scores this many Sobol points drawn
#'       from \eqn{N(0, 4\Omega)} on its individual objective, descends from
#'       up to 3 of the 32 lowest, lowest first, each more than 0.5 from those
#'       before it in the \eqn{\Omega^{-1}} metric (ferx-core #2863), and keeps a result only when it is lower than the mode
#'       it already has and clearly distinct from it. It reaches modes that lie
#'       off every axis, such as the flip-flop twin of a one-compartment oral
#'       subject, which the per-coordinate restarts cannot. The points depend
#'       on the subject's ID only, so results do not change with the thread
#'       count or the row order. The IOV inner solve runs no screen.}
#'     \item{\code{inner_twin_seed}}{(default \code{TRUE}) Seed that multi-start
#'       with the subject's flip-flop twin. On a closed-form \code{one_cpt_oral}
#'       model, swapping \code{ka} and \code{k = CL/V}, with \code{V} becoming
#'       \code{V * k / ka}, gives the same concentration curve, so each cold
#'       solve also descends once from the incumbent mode's twin, and keeps the
#'       result under the screen's acceptance rule. Runs on the solves \code{inner_restarts}
#'       gates, before the screen, so \code{inner_restarts = 0} disables it
#'       too. Applies only where \code{V} and \code{KA} each carry a log-normal
#'       random effect of their own and every dose goes into the depot; any
#'       other model or subject solves exactly as with \code{FALSE}.}
#'     \item{\code{inner_kick}}{\code{"auto"} (default), \code{TRUE} or
#'       \code{FALSE}. Kick the inner (EBE) solves: restart each from a small
#'       kick of each coordinate and keep a lower mode, which reaches the second
#'       local minimum a clipped prediction (\code{max}, \code{min}, \code{if})
#'       can put a kink away, out of reach of \code{inner_restarts} and
#'       \code{inner_screen}. \code{"auto"} kicks only on a model whose
#'       prediction has a kink (an \code{if}, \code{min}, \code{max},
#'       \code{clamp}, \code{abs}, \code{floor}, \code{ceil} or \code{round}
#'       reading a random effect or a state, in \code{[individual_parameters]}
#'       or a \code{[scaling]} readout), on the analytic inner gradient, and not
#'       in the ODE tolerance re-score; any other model solves exactly as with
#'       \code{FALSE} (ferx-core #3219). The solves of IMP and IMPMAP, of
#'       AGQ's finite-difference salvage and of the start search never read
#'       it (ferx-core #3395). Under every value, an ODE model
#'       with such a kink, on the analytic inner gradient, also runs the stall
#'       escape, which checks a stall at a large gradient against the gradients
#'       around it and leaves a kink's valley floor along it. \code{TRUE} kicks
#'       every solve that reads it, on any model and gradient route, and runs
#'       the escape on every model on the analytic inner gradient, 2-20x slower
#'       on fast ODE models without a kink (ferx-core #3159, #3210).
#'       \code{FALSE} never kicks, the default before ferx-core #3219: set it to
#'       reproduce an earlier fit of a kink-flagged model.
#'       \code{fit$scoring_settings} records the value as \code{"auto"},
#'       \code{"true"} or \code{"false"}.}
#'     \item{\code{inner_optimizer}}{\code{"auto"} (default), \code{"bfgs"},
#'       \code{"lbfgs"} or \code{"nelder_mead"}. Inner-loop algorithm.
#'       \code{"auto"} uses dense BFGS, switching to limited-memory L-BFGS above
#'       32 random effects; an explicit value pins one algorithm with no
#'       switching. All gradient-based variants converge to the same EBE, so this
#'       trades per-step cost against memory rather than accuracy.}
#'     \item{\code{cov_inner_tol}}{Inner EBE-reconvergence tolerance used
#'       \emph{only} by the covariance step, decoupled from \code{inner_tol}
#'       (default: whatever \code{inner_tol} is; for LTBS models
#'       \code{min(inner_tol, 1e-8)}). The covariance R-matrix is a
#'       second-difference of the reconverged objective and so is more sensitive to
#'       EBE precision than the fit itself -- on a flat surface an EBE converged
#'       only to \code{inner_tol} can visibly perturb the standard errors. Worth
#'       reaching for on heavily-censored M3 + IOV models (try \code{1e-11}).
#'       In ferx-core #956+, this value is required to be positive and finite:
#'       \code{0}, negative values, and non-finite values are rejected outright rather
#'       than reaching the EBE convergence test as a target no subject can meet and
#'       quietly burning the whole \code{inner_maxiter} budget on every
#'       covariance-step reconvergence. The pinned engine contains that change, so
#'       this rejection is what a build of this package does today.
#'       Inert under \code{method = "bayes"}, which runs no covariance step -- see
#'       \code{covariance}.}
#'     \item{\code{parameter_scaling}}{\code{"auto"} (default), \code{"none"},
#'       \code{"abs"} or \code{"rescale2"}. Parameter-scaling strategy for the
#'       outer optimizer; supersedes \code{scale_params} when not \code{"none"}.
#'       \code{"auto"} applies \code{"abs"} to the gradient-based optimizers
#'       (\code{nlopt_lbfgs}, \code{slsqp}) and leaves \code{bobyqa},
#'       \code{mma} and \code{trust_region} unscaled: per-coordinate scaling
#'       distorts BOBYQA's trust-region model. \code{"auto"} uses
#'       \code{"rescale2"} for no optimizer. \code{"abs"} divides each packed
#'       coordinate by its \code{|packed value|} (1 near zero); on the NLopt
#'       optimizers it is switched off for every coordinate when any theta is
#'       identity-packed (negative lower bound), since a near-zero covariate
#'       effect beside O(1) log-packed coordinates hurts the quasi-Newton
#'       Hessian estimate. \code{"rescale2"} is the nlmixr2-style normalisation
#'       -- each packed coordinate divided by its bound half-range -- and is
#'       opt-in only: ferx-core measured it as the wrong preconditioner for the
#'       gradient-based optimizers (it drove L-BFGS into a bound on warfarin
#'       FOCEI, OFV -286 to -243), so prefer the default. \code{"none"}
#'       disables this scaling for every optimizer, leaving only
#'       \code{scale_params} (and the IOV + \code{slsqp} auto-scaling). Under
#'       \code{"auto"} and \code{"abs"} only, an identity-packed theta started
#'       near zero (\code{|theta0| < 0.1}) whose minimizer the pre-fit probes
#'       predict within ten times its own size is divided by its initial
#'       magnitude (ferx-core #2159). That probe is the one difference between
#'       \code{"abs"} and \code{parameter_scaling = "none"} with
#'       \code{scale_params = TRUE}, which otherwise build the same scale
#'       vector.}
#'     \item{\code{ebe_warm_start}}{(default \code{FALSE}) When an inner EBE
#'       solve fails its BFGS step and falls back to Nelder-Mead, warm-start the
#'       simplex from the BFGS partial eta-hat rather than cold-starting from
#'       \code{eta = 0}. Substantially fewer prediction walks on fallback-heavy
#'       fits (~1.7x on a 2-cpt unidentifiable-V2 benchmark). Opt-in because it
#'       moves the fallback subjects' EBEs, which perturbs the outer optimizer's
#'       trajectory -- harmless for the derivative-free default, but it can derail
#'       a gradient-based outer optimizer into a worse basin. Validate OFV and
#'       estimates on your own model before enabling.}
#'     \item{\code{checkpoint}, \code{checkpoint_interval_secs}}{(default
#'       \code{TRUE} and 300 seconds). Periodically save a
#'       resume point so an interrupted run restarts from where it stopped.
#'       Restart is coarse: the population estimates at the last save become the
#'       new starting point, so a resumed run may need a few extra iterations to
#'       re-converge. A change to the model or data invalidates the checkpoint via
#'       a hash check and the run starts fresh; a run shorter than the interval
#'       leaves nothing behind.}
#'     \item{\code{iov_column}}{Name of the occasion column in the dataset (e.g.
#'       \code{"OCC"}) for inter-occasion variability.}
#'     \item{\code{iov_occasion}}{Derive the occasion partition from the model
#'       instead of a data column: \code{"column"} (default, use
#'       \code{iov_column}), \code{"dose"} to start a new occasion at each
#'       administration, or \code{"time(24, 48)"} for time-window breakpoints.
#'       \code{"dose"} and \code{"time(...)"} override \code{iov_column} (with a
#'       warning). Supported by FOCE, FOCEI, Laplace and SAEM -- not IMP/IMPMAP.}
#'     \item{\code{npde_nsim}}{(default 0, i.e. disabled) Monte-Carlo replicates
#'       per subject for the simulation-based NPDE/NPD diagnostics computed after
#'       the fit, along with the \code{EPRED} and \code{PWRES}/\code{EWRES}
#'       columns from the same simulation (see \code{\link{ferx_calc_npde}});
#'       with 0 none of these columns are produced. A typical value is
#'       1000, and cost scales linearly. See also \code{\link{ferx_calc_npde}}
#'       to add them post hoc.}
#'     \item{\code{npde_seed}}{RNG seed for the NPDE/NPD simulation. Unset, a
#'       built-in default is used, so the diagnostic is reproducible either way;
#'       the seed actually used is reported on the fit.}
#'     \item{\code{npde_match}}{Propensity-score matching of the NPDE/NPD
#'       reference distribution: \code{"optimal"}, \code{"nearest"} or
#'       \code{"rank"} (unset: none). As \code{match} in
#'       \code{\link{ferx_calc_npde}} and \code{\link{ferx_simulate}}: for
#'       adaptively-dosed (TDM) data, whose design depends on the subjects'
#'       etas. Needs \code{npde_nsim > 0}.}
#'     \item{\code{max_unconverged_frac}}{(default \code{0.1}) Fraction of
#'       subjects whose inner EBE solve may fail to converge before the outer
#'       optimizer rejects the parameter step it is trying (the objective is
#'       returned as infinite there). \code{1} disables the guard.}
#'     \item{\code{min_obs_for_convergence_check}}{(default \code{2}) A subject
#'       with fewer observations than this is left out of the
#'       \code{max_unconverged_frac} count. It is still fitted normally.}
#'     \item{\code{report_final_gradient}}{(default \code{TRUE}) After a
#'       derivative-free outer optimizer (BOBYQA) finishes, compute a gradient
#'       at the estimates, so that \code{converged = TRUE} can be checked
#'       against it: the exact one when the model can use the analytic outer
#'       gradient, else a central finite difference
#'       (\code{fit$final_gradient_source} says which). Reporting only: it
#'       never steers the fit. It costs one gradient, which for the finite
#'       difference is \code{2 x} the number of free parameters in objective
#'       evaluations; set \code{FALSE} to skip it on a model whose every
#'       evaluation is slow.}
#'     \item{\code{inner_tol}}{Gradient-norm convergence tolerance for the inner
#'       (per-subject EBE) loop (default \code{1e-5}). A looser tolerance leaves
#'       residual noise in each subject's EBE solution, which propagates into the
#'       marginal objective the outer optimizer sees; the engine moved from
#'       \code{1e-4} to \code{1e-5} to reach NONMEM's minimum, at roughly 1.5x
#'       the per-fit cost. Note this changes the converged point, so it is not a
#'       pure cost knob. Tighter is not uniformly better -- at \code{1e-6} some
#'       ill-conditioned fits over-converge the inner Hessian and the outer
#'       optimizer can land in a worse basin.}
#'     \item{\code{fd_hessian_step}}{Also available as the dedicated
#'       \code{fd_hessian_step} argument above.}
#'     \item{\code{analytic_cov_hessian}}{\code{TRUE} (default) or
#'       \code{FALSE}. When \code{TRUE}, the covariance step uses the
#'       \strong{exact analytic R-matrix} for every subject it serves instead
#'       of differencing the objective: the second derivative of the profile
#'       objective along the mode's tangent, from the same recorder as the
#'       exact outer gradient. That removes both the \code{fd_hessian_step}
#'       tuning knob and the \code{eps/h^2} differencing noise, and avoids the
#'       roughly \code{2 * n_free^2} objective evaluations (each re-solving
#'       every subject's inner loop) of the stencil. It covers the subjects the
#'       exact outer gradient covers, for every objective: \code{"foce"}
#'       (including its frozen-variance EBE), \code{"focei"},
#'       \code{"laplace"} and AGQ (\code{n_agq > 1}) under either anchor, on
#'       closed-form and ODE models, with or without IOV, at any number of
#'       random effects (ferx-core #2786 removed the earlier width limits).
#'       Its scope is the exact gradient's, TTE, binary and CTMM endpoints
#'       included. A mixture under Laplace or AGQ and \code{gradient = "fd"}
#'       keep the finite-difference stencil for the whole fit. A subject outside the scope does not: the in-scope
#'       subjects keep their exact terms, only the declining subjects' own
#'       terms are differenced into the same information sum, and the fit
#'       says so with a \code{W_COV_ANALYTIC_SALVAGE} note; when at least half
#'       the population declines, the whole-population stencil is used instead.
#'       Set \code{FALSE} to force finite differences for an in-scope model,
#'       e.g. to reproduce standard errors from an earlier run.}
#'     \item{\code{covariance_method}}{Covariance estimator, mirroring NONMEM
#'       \code{$COV MATRIX=}: \code{"r"} (inverse Hessian, the default),
#'       \code{"s"} (score cross-product), or \code{"rsr"} (the Huber-White
#'       sandwich, robust to model misspecification). \code{"s"} and \code{"rsr"} are
#'       supported for FOCEI, FOCE and IOV fits alike. Each subject's score is
#'       the exact total derivative of its objective with the EBEs re-estimated
#'       (ferx-core #2974), so at a common point \code{"s"} reproduces NONMEM
#'       \code{$COV MATRIX=S}. Note ferx defaults
#'       to \code{"r"} while NONMEM's \code{$COVARIANCE} default is
#'       \code{"rsr"} -- set \code{"rsr"} when reconciling against a NONMEM run
#'       that used the default \code{$COV}. No effect when
#'       \code{covariance = FALSE}.}
#'     \item{\code{covariance_fallback}}{\code{"none"} (default) or \code{"sir"}.
#'       When the covariance Hessian is not positive definite -- the analytic
#'       R-matrix and the finite-difference stencil alike, so this is not
#'       FD-specific despite the name of \code{fd_hessian_step} -- \code{"sir"}
#'       runs SIR with an absolute-eigenvalue-rectified proposal instead of
#'       leaving the covariance step failed; \code{covariance_status} is then
#'       \code{"sir_fallback"} and SIR-based credible intervals are reported.}
#'   }
#'
#'   \strong{ODE models: solver method and tolerance}
#'   \describe{
#'     \item{\code{ode_method}}{How the \code{[odes]} block is solved:
#'       \code{"auto"} (default), \code{"linear"}, \code{"rk45"},
#'       \code{"vern7"}, \code{"rosenbrock23"}, \code{"rodas4"} or
#'       \code{"rodas5p"}. \code{"auto"} solves a \emph{linear} system (one
#'       whose right-hand side is affine in the states, reads no model time and
#'       has no absorption forcing) exactly by the matrix exponential, with no
#'       step size and no tolerance, and probes every other system for
#'       stiffness, starting \code{"rk45"} unless it is stability-limited;
#'       see
#'       \href{https://ferx-nlme.org/ferx-core/model-file/ode-models.html#letting-ferx-pick-the-stepper-ode_method--auto}{Letting ferx pick the stepper}
#'       for how it decides.
#'       \code{"linear"} asks for the exact path outright; a model that cannot
#'       take it is refused with the reason (\code{E_ODE_METHOD_LINEAR} when
#'       set through \code{settings}, a parse error from the model file).
#'       Naming an integrator integrates even a linear system, so
#'       \code{"rk45"} reproduces fits made before the exact path existed.
#'       \code{fit$ode_linear_exact} says which route a fit took. The rest of
#'       this entry is for choosing a named method in place of
#'       \code{"auto"}. There are two independent reasons a fit's step size
#'       is small, and they want opposite fixes, so diagnose before switching.
#'       If steps stay tiny
#'       whatever \code{ode_reltol} you ask for, the model is
#'       \emph{stability}-limited (stiff -- fast reversible binding / TMDD,
#'       Michaelis-Menten with \code{KM} far below observed concentrations, long
#'       transit chains, QSP cascades): use one of the linearly implicit
#'       Rosenbrock methods, \code{"rosenbrock23"} at crude tolerances,
#'       \code{"rodas4"} at a typical \code{1e-6}--\code{1e-8}, or
#'       \code{"rodas5p"} at \code{1e-9} and tighter. If instead nearly every
#'       step is accepted and it is tightening \code{ode_reltol} that drives the
#'       step count up, the fit is \emph{accuracy}-limited and a stiff method
#'       buys nothing -- \code{"vern7"} (higher order) is the lever, worth about
#'       2.3x at \code{1e-9} on ferx-core's transit benchmark but about 1.4x
#'       \emph{slower} at default tolerances. A stiff step is not free: it costs
#'       \code{n + 1} extra right-hand-side evaluations for the
#'       finite-difference Jacobian plus an \code{n x n} factorization, where
#'       \code{n} is the size of the system actually integrated (for a
#'       continuous-time Markov endpoint that is the \code{s^2} occupancy
#'       system, not the \code{[odes]} state count). Every method is a full peer
#'       -- analytic sensitivities, time-to-event and categorical endpoints,
#'       simulation and adaptive dosing all work with all of them. Can also be
#'       set in the model file's \code{[fit_options]} block.}
#'     \item{\code{ode_reltol}}{Relative tolerance for ODE models
#'       (default \code{1e-4}; ignored for analytical PK and for a linear
#'       system solved exactly, see \code{ode_method}). The default
#'       reproduces analytical closed forms in PRED to about \code{1e-4}, but
#'       the FOCE objective amplifies solver error, so an ODE-form model's OFV
#'       can differ from its analytical equivalent by several units. Set tighter
#'       (e.g. \code{1e-10}) when the ODE-form OFV must match an analytical
#'       reference; expect slower fits. Standard errors have their own
#'       sensitivity: when the covariance step falls back to the
#'       finite-difference Hessian it divides by \code{h^2} and so amplifies
#'       integration noise (SEs on ferx-core's 3-cpt IV ODE fixture were 2-7x
#'       too large at the default), and a \code{covariance_regularized}
#'       warning then names the tolerances; \code{ode_reltol = 1e-6} with
#'       \code{ode_abstol = 1e-8} is on the measured accuracy plateau. The
#'       exact analytic covariance R-matrix, which most Gaussian
#'       \code{[odes]} fits take, does not second-difference the objective and
#'       is unaffected. Also applies to the ODE twin of the closed-form transit /
#'       inverse-Gaussian absorption models (\code{one_cpt_transit},
#'       \code{two_cpt_transit}, \code{one_cpt_ig}, \code{two_cpt_ig}). Their
#'       IOV and time-varying-covariate subjects run analytic (ferx-core #1560),
#'       so the twin is only the fallback for an inverse-Gaussian subject in the
#'       flip-flop regime (an interval's elimination rate reaches the absorption
#'       rate of a dose that has arrived by then; a transit subject stays on the
#'       closed form there, ferx-core #3258), one with a steady-state dose, an infusion
#'       or a \code{TIME}-dependent parameter, and an IOV subject with 24 or
#'       more stacked random effects. Can also be set in the model file's
#'       \code{[fit_options]} block.}
#'     \item{\code{ode_abstol}}{Absolute tolerance for ODE models and the
#'       absorption ODE twin, as for \code{ode_reltol} (default \code{1e-6},
#'       or \code{1e-8} when \code{"laplace"} is one of the methods; both are
#'       scaled down for data or doses below 1).}
#'     \item{\code{ode_ofv_check}}{(default \code{TRUE}) Run the post-fit OFV
#'       settlement check on an integrated ODE model: the objective at the
#'       estimates is re-scored at tolerances a decade tighter, and
#'       \code{W_ODE_OFV_NOT_SETTLED} reports a move. \code{FALSE} skips it,
#'       which saves up to the cost of the evaluation itself on a run that only
#'       scores a model at given estimates (\code{maxiter = 0}); the fit then
#'       carries \code{W_ODE_OFV_SETTLEMENT_UNCHECKED} naming
#'       \code{ode_ofv_check = false} (ferx-core #3157).}
#'     \item{\code{ode_max_steps}}{Maximum solver steps per integration segment
#'       (default \code{10000}). Raise if a tight \code{ode_reltol} exhausts the
#'       step budget on stiff multi-compartment systems -- or switch
#'       \code{ode_method} to a stiff stepper, which is the actual fix when
#'       stiffness rather than accuracy is capping the step. The times a solve
#'       does not reach within the budget are \code{NaN}, and the fit rejects
#'       such parameter values (ferx-core #3738).}
#'     \item{\code{ode_auto_switch}}{(default \code{TRUE}) Let
#'       \code{ode_method = "auto"} change stepper inside an integration
#'       segment, not only at its start: the stiffness probe is re-read every 25
#'       accepted steps. \code{FALSE} keeps one method per segment, chosen at
#'       its start. Ignored under a named \code{ode_method}.}
#'     \item{\code{ode_stiff_abort_after}}{(default unset, i.e. off) Abort an
#'       integration segment once this many of its steps have clamped at the
#'       solver's minimum step size, a sign the segment is stability-limited.
#'       The part not integrated is \code{NaN}, so the fit rejects the
#'       parameter values it happens at (ferx-core #3738), and the fit's ODE-solver warning counts the segments
#'       cut short. Prefer \code{ode_method = "auto"} or a stiff method first.
#'       \code{0}, \code{"off"} or \code{"none"} turn it off.}
#'   }
#'
#'   \strong{FOCE / FOCEI / Laplace / GN / GN-hybrid: iteration cap}
#'   \describe{
#'     \item{\code{maxiter}}{Outer-optimizer budget (default 500). Its unit
#'       depends on the optimizer: on the NLopt optimizers
#'       (\code{"nlopt_lbfgs"}, which \code{"auto"} usually picks,
#'       \code{"slsqp"}, \code{"mma"} and \code{"bobyqa"}) it caps
#'       \emph{objective evaluations}, at \code{maxiter * (n + 1)} for
#'       \code{n} packed parameters, plus \code{40 * (n + 1)} for
#'       \code{"bobyqa"}; on \code{"trust_region"} and \code{method = "gn"}
#'       it counts iterations. \code{method = "gn_hybrid"} runs its
#'       Gauss-Newton phase on \code{maxiter} iterations and its FOCEI polish
#'       on a fixed \code{maxiter = 100}, whatever non-zero value is set (at
#'       \code{maxiter = 0} the polish does not run).
#'       \code{n_iterations} on the fit counts in the
#'       same unit: \code{maxiter = 100} on 7 packed parameters allows 800. See
#'       \href{https://ferx-nlme.org/ferx-core/model-file/fit-options.html#maxiter-budget}{What maxiter counts}.
#'       Not applicable to SAEM, which controls iterations via
#'       \code{n_exploration} and \code{n_convergence}.}
#'   }
#'
#'   \strong{FOCE / FOCEI / Laplace / GN-hybrid: outer optimizer}
#'   \describe{
#'     \item{\code{optimizer}}{Population-level optimizer. One of
#'       \code{"auto"} (default; picks \code{"nlopt_lbfgs"} when the exact
#'       analytic FOCE/FOCEI gradient is available and \code{"bobyqa"} when
#'       only finite differences are, except on two finite-difference routes
#'       where BOBYQA stops short and \code{"nlopt_lbfgs"} is used instead: a
#'       model with \code{kappa} and a residual \code{correlation} line, and
#'       the outer search of a fit with a \code{profile} level block -- the
#'       fit reports the resolved pick as \code{"auto (<resolved>)"}),
#'       \code{"bobyqa"} (derivative-free, robust),
#'       \code{"slsqp"} (sequential quadratic programming, gradient-based),
#'       \code{"lbfgs"} / \code{"nlopt_lbfgs"} (limited-memory BFGS via
#'       NLopt, gradient-based),
#'       \code{"mma"} (method of moving asymptotes, gradient-based),
#'       \code{"bfgs"} and \code{"lbfgs"} (deprecated aliases that now select
#'       \code{"nlopt_lbfgs"} -- the hand-rolled built-in BFGS is no longer
#'       reachable and is slated for removal), or
#'       \code{"trust_region"} (trust-region Newton, gradient-based).
#'       Gradient-based optimizers use the inner gradient method set by the
#'       \code{gradient} argument; \code{"bobyqa"} does not.
#'       Not accepted by pure \code{"gn"}.}
#'     \item{\code{outer_xtol}}{Relative step tolerance for the derivative-free
#'       \code{"bobyqa"} outer optimizer (NLopt \code{xtol_rel}; default
#'       \code{1e-4}). Gradient-based optimizers use their own fixed internal
#'       tolerances. Can also be set in the model file's \code{[fit_options]}.}
#'     \item{\code{outer_ftol}}{Relative objective tolerance for the derivative-free
#'       \code{"bobyqa"} outer optimizer (NLopt \code{ftol_rel}). Unset = auto:
#'       \code{1e-8} for a pure time-to-event model (its hazard objective is
#'       evaluated exactly) and \code{1e-6} otherwise. The TTE tightening lands the
#'       frailty variance on the NONMEM/nlmixr2 minimum across a near-flat
#'       omega-squared ridge (ferx-core #469); the \code{1e-6} floor elsewhere
#'       avoids grinding on noisy ODE / FD-inner objectives, where \code{1e-8} is
#'       unreachable. Set an explicit value to pin it for every model.}
#'     \item{\code{global_search}}{Logical. When \code{TRUE}, run a global
#'       search phase before local refinement (default \code{FALSE}).
#'       Not accepted by pure \code{"gn"}. This is a wider search for the
#'       parameter values of \emph{this} model, and is unrelated to
#'       \code{\link{ferx_globalsearch}}, which searches over \emph{models}.}
#'     \item{\code{global_maxeval}}{Function evaluations budget for the global
#'       search phase, read only when \code{global_search = TRUE}. The default
#'       \code{0} does not mean "no budget": it selects an automatic one of
#'       \code{30 * (n_params + 1)}, empirically enough to escape a bad basin
#'       on a 10--20 parameter PK model without dominating the local refinement
#'       that follows. Not accepted by pure \code{"gn"}.}
#'     \item{\code{stagnation_guard}}{Logical (default \code{TRUE}). Terminates
#'       the NLopt outer loop early when the OFV plateau is numerically flat.
#'       Set \code{FALSE} to let SLSQP / L-BFGS run to their own xtol/ftol or
#'       \code{maxiter}. Not accepted by pure \code{"gn"}.}
#'     \item{\code{reconverge_gradient_interval}}{Integer (default \code{0}).
#'       How often to re-solve each subject's inner EBE during the population
#'       gradient, instead of holding it fixed. \code{0} = never (cheap
#'       fixed-EBE gradient); \code{1} = every gradient evaluation; \code{N}
#'       = every \code{N}-th. Reconverging recovers the full gradient surface
#'       at roughly 5-6x the per-call cost and can help gradient-based
#'       optimizers (e.g. \code{slsqp}) past ill-conditioned non-IOV plateaus.
#'       A FOCE / FOCEI stop on the cheap gradient is verified on an unbiased
#'       one before it is reported converged (ferx-core #3718); \code{1}
#'       needs no such check, so it keeps a \code{gradient = "fd"} fit on
#'       finite differences throughout.
#'       IOV models always reconverge and ignore this setting. Not accepted by
#'       pure \code{"gn"}.}
#'   }
#'
#'   \strong{Trust-region optimizer (\code{optimizer = "trust_region"})}
#'   \describe{
#'     \item{\code{steihaug_max_iters}}{Conjugate-gradient iteration budget for
#'       the trust-region subproblem (default chosen by the engine). Only
#'       consumed when \code{optimizer = "trust_region"} is set under FOCE /
#'       FOCEI / GN-hybrid. Increase if the subproblem solver exits too early
#'       on ill-conditioned problems.}
#'     \item{\code{trust_region_hessian}}{Curvature of the trust-region
#'       quadratic model: \code{"bhhh"} (default; the BHHH approximation,
#'       whose rank is at most the number of subjects), \code{"exact"} (the
#'       exact adjoint Hessian of the objective, made positive definite), or
#'       \code{"auto"} (the exact Hessian only on iterations where BHHH is
#'       rank-deficient: fewer subjects than free parameters, or a condition
#'       number above 1e8). Iterations where the exact Hessian is out of scope
#'       or not finite keep BHHH: mixtures, covariate-NN penalties, a subject
#'       the adjoint does not cover, and every iteration when
#'       \code{analytic_cov_hessian = FALSE}, which turns off the analytic
#'       Hessian that \code{"exact"} and \code{"auto"} use. With
#'       \code{"exact"} or \code{"auto"} and \code{verbose = TRUE} the fit
#'       reports how many Hessian calls used the exact matrix. ferx-core #3638.}
#'   }
#'
#'   \strong{SAEM}
#'   \describe{
#'     \item{\code{n_exploration}}{Stochastic exploration phase iterations
#'       (default 150).}
#'     \item{\code{conddist} / \code{saem_conddist}}{(default \code{FALSE})
#'       Run a post-fit conditional-distribution pass that
#'       estimates each subject's \code{p(eta_i | y_i)} by MCMC, reporting
#'       per-subject conditional mean and SD plus distribution-based
#'       eta-shrinkage -- the shrinkage-unbiased basis for eta diagnostics. Read
#'       it with \code{\link{ferx_conddist}}. The three keys below apply only
#'       when this is \code{TRUE}.}
#'     \item{\code{conddist_nsamp}}{Retained draws per subject (default 200;
#'       production diagnostics usually want thousands).}
#'     \item{\code{conddist_burnin}}{Draws discarded before accumulation
#'       (default 20), to forget the EBE-mode warm start.}
#'     \item{\code{conddist_keep_samples}}{(default \code{FALSE}) Retain the raw
#'       draws rather than just the summaries.}
#'     \item{\code{n_convergence}}{Averaging / convergence phase iterations
#'       (default 250).}
#'     \item{\code{n_mh_steps}}{(default \code{"auto"}) Metropolis-Hastings
#'       steps per subject per iteration. \code{"auto"} sizes it from the data
#'       as 2.5 x observations per subject per random effect, clamped to
#'       \code{[6, 20]}. Also sizes the componentwise decorrelating kernel that
#'       prevents block-Omega collapse. When \code{n_leapfrog > 0} it applies to
#'       the subjects that fall back to MH. Consumed by \code{"saem"} and
#'       \code{"bayes"}; \code{"bayes"} does not apply the \code{"auto"} rule
#'       and keeps 20 unless you set a number.}
#'     \item{\code{saem_kernel}}{(default \code{"rw"}) The SAEM E-step kernel.
#'       \code{"imh"} is the f-SAEM independent Metropolis-Hastings kernel: each
#'       subject's block random-walk proposals become draws from a Laplace
#'       proposal centred on its conditional mode, with a small defensive prior
#'       component, while the componentwise sweep still runs. It declines to
#'       the random walk, with a warning, on models outside its scope and on
#'       data below \code{saem_imh_min_obs_per_eta}. When a theta carries no
#'       eta, pair it with \code{mstep_solver = "score_sa"}.
#'       \code{"hmc"} makes one Hamiltonian Monte Carlo transition per subject
#'       and iteration, over the etas and occasion effects together, on the scale
#'       of the subject's own posterior. It has no settings, and a theta without
#'       an eta moves together with the etas. It suits FREM, occasion effects and
#'       strongly correlated etas best.}
#'     \item{\code{saem_imh_proposals}}{(default 2) Independent proposals per
#'       subject per iteration under \code{saem_kernel = "imh"}; they replace
#'       the \code{n_mh_steps} block proposals. At least 1.}
#'     \item{\code{saem_imh_refresh}}{(default 5) Iterations between rebuilds
#'       of a subject's cached proposal. At least 1.}
#'     \item{\code{saem_imh_defensive}}{(default 0.05) Weight of the defensive
#'       prior component of the proposal, in \code{[0, 0.5]}. \code{0} disables
#'       it.}
#'     \item{\code{saem_imh_min_obs_per_eta}}{(default 2) Fewest mean
#'       observations per subject per random effect at which
#'       \code{saem_kernel = "imh"} runs. \code{0} disables the gate.}
#'     \item{\code{scale_adaptation} / \code{saem_scale_adaptation}}{(default
#'       \code{"robbins_monro"}) How the MH step scales are adapted.
#'       \code{"interval"} is the rule used before ferx-core 0.4.0.}
#'     \item{\code{scale_deadband} / \code{saem_scale_deadband}}{(default
#'       \code{"0.15,0.60"}) Acceptance-rate dead band for
#'       \code{scale_adaptation = "robbins_monro"}, written \code{"lo,hi"}: an
#'       iteration whose acceptance rate lies in \code{[lo, hi]} leaves the
#'       step scale alone. \code{"none"} steps the scale every iteration. A band
#'       covering all of \code{[0, 1]} is rejected, since it would freeze the
#'       scales. Ignored under \code{"interval"}.}
#'     \item{\code{mstep_solver} / \code{saem_mstep_solver}}{(default
#'       \code{"bobyqa"}) Solver for the numerical theta/sigma M-step:
#'       \code{"bobyqa"} re-maximises the frozen-eta objective each iteration;
#'       \code{"score_sa"} takes a stochastic-approximation step on its score.}
#'     \item{\code{mstep_optimizer}}{(default \code{"auto"}) Optimizer of the
#'       numerical theta/sigma M-step of \code{"saem"}, \code{"imp"} and
#'       \code{"impmap"} (ferx-core #3001). \code{"auto"} is \code{"newton"}
#'       (Fisher scoring on the exact adjoint score) where the model is in
#'       its scope (a plain Gaussian likelihood served by the adjoint, not a
#'       mixture) and \code{"bobyqa"} otherwise; \code{"bobyqa"} and
#'       \code{"lbfgs"} force those solvers. BOBYQA runs to its tolerance.
#'       What \code{"auto"} resolved to is in \code{fit$mstep_optimizer_used}.}
#'     \item{\code{mstep_draws} / \code{saem_mstep_draws}}{(default \code{1})
#'       Number of E-step draws (this iteration's and the previous ones) the
#'       \code{"bobyqa"} M-step objective is averaged over, which reduces the
#'       single-draw bias at \code{K} times the M-step cost. Ignored under
#'       \code{"score_sa"}; outside its non-IOV, non-mixture scope the fit uses
#'       \code{1} with a warning.}
#'     \item{\code{mstep_damping} / \code{saem_mstep_damping}}{A value in
#'       \code{(0, 1]} that caps the exploration-phase step of the numerical
#'       theta/sigma M-step; smaller damps harder and \code{1} is off. Unset,
#'       it is off except for a model with \code{iiv_on_ruv}, which gets
#'       \code{0.03}.}
#'     \item{\code{adapt_interval}}{How often (in iterations) the MH step
#'       scales are adapted under \code{scale_adaptation = "interval"}
#'       (default 50). Also governs the IOV scales under either rule.}
#'     \item{\code{omega_burnin}}{Initial iterations during which Omega is held
#'       fixed while the sampler warms up (default 20). Guards against Omega
#'       collapse on sparse data. Set to \code{0} to disable.}
#'     \item{\code{saem_px}}{(default \code{FALSE}) Parameter-expanded SAEM
#'       (PX-SAEM, ferx-core #3495). Once \code{omega_burnin} is over, each
#'       iteration tries to rescale every eligible eta by the factor the data
#'       choose at the current draws, just before the Omega update, so Omega
#'       moves at the data's rate instead of EM's (the step is skipped when a
#'       likelihood evaluation for it is not finite, or when the running average
#'       of the data's curvature in the scale is not positive). Helps Omega under high missing information
#'       (strong shrinkage); fit time can roughly double. An eta is eligible when
#'       it is mu-referenced, not FIX and has no free covariance in Omega; the
#'       others are left unexpanded with a warning, and IOV, mixture and FREM
#'       models ignore the setting. On the frailty RTTE anchor the 20-seed
#'       mean omega^2 lands a little above the exact MLE 0.1608 at 400 + 200
#'       iterations, and on it with \code{n_convergence = 2000}.}
#'     \item{\code{saem_step_exponent}}{(default \code{0.6}) The exponent
#'       \eqn{\alpha} of the convergence-phase step \eqn{(k - K_1)^{-\alpha}},
#'       in \code{(0.5, 1]} (ferx-core #3433). \code{1} restores the classical
#'       \eqn{1/(k - K_1)} step SAEM used before ferx-core #3433. That step
#'       keeps the noise of the state where exploration ended for longer when
#'       a variance is weakly identified.}
#'     \item{\code{seed} / \code{saem_seed}}{RNG seed for the SAEM
#'       Metropolis-Hastings sampler (default 12345). Independent of
#'       \code{multi_start_seed}.}
#'     \item{\code{n_leapfrog} / \code{saem_n_leapfrog}}{Leapfrog steps for
#'       HMC proposals (default \code{0} = Metropolis-Hastings). A positive
#'       value replaces MH with one HMC proposal per subject per iteration.}
#'     \item{\code{saem_ofv}}{(default \code{"saem"}) Which objective a SAEM
#'       fit reports as \code{ofv} (ferx-core #2973). \code{"saem"} is NONMEM's
#'       SAEM objective (SAEMOBJ), accumulated over the convergence phase at no
#'       extra cost; it is \emph{not a likelihood}, so \code{aic} and
#'       \code{bic} are \code{NA} and it must not be compared across models.
#'       \code{"imp"} is the importance-sampled -2 log L at the final estimates
#'       (NONMEM \code{IMP EONLY=1}), with its Monte-Carlo SE; \code{"agq"}
#'       is adaptive Gauss-Hermite quadrature, deterministic, for up to three
#'       random effects; \code{"focei"} (aliases \code{"foce"},
#'       \code{"laplace"}) is the FOCE/Laplace value, as before ferx-core
#'       #2973. \code{"saemobj"} is an alias of \code{"saem"}. The readout runs
#'       only when \code{"saem"} is the last stage of the chain. Where a
#'       readout does not apply the engine falls back to \code{"imp"} with a
#'       warning: \code{"saem"} on a mixture model, or when the SAEM objective
#'       is not finite or the run had no convergence-phase draw; \code{"agq"}
#'       beyond three random effects, on a mixture, with no random effects or
#'       over its IOV grid limit. If the importance-sampled readout fails too,
#'       the FOCE/Laplace value is kept, with a warning. A
#'       \code{c("saem", "imp")} chain with \code{imp_eval_only = TRUE} under
#'       \code{saem_ofv = "saem"} or \code{"imp"} reports that stage's
#'       importance-sampled value instead, as NONMEM's last \code{$EST} does;
#'       under \code{"agq"} or \code{"focei"} it keeps the FOCE/Laplace value.
#'       Which evaluator produced \code{ofv} is in \code{fit$saem_objective}.
#'       Every model search
#'       (\code{\link{ferx_modelsearch}} and the other \code{ferx_*search()}
#'       functions, \code{\link{ferx_amd}}) stops with an error on a candidate
#'       fit that reports the SAEM objective: set \code{saem_ofv = "imp"},
#'       \code{"agq"} or \code{"focei"} in the model's \code{[fit_options]}
#'       to rank SAEM candidates.}
#'     \item{\code{saem_ofv_samples}}{Importance samples per subject for
#'       \code{saem_ofv = "imp"} (default 3000).}
#'     \item{\code{saem_ofv_pilot_samples}}{Samples per proposal-fitting pilot
#'       pass for \code{saem_ofv = "imp"} (default 300; \code{0} uses
#'       full-size pilots).}
#'     \item{\code{saem_ofv_nodes}}{Quadrature nodes per random effect for
#'       \code{saem_ofv = "agq"} (default 11).}
#'   }
#'
#'   \strong{Bayes (\code{"bayes"})}
#'   \describe{
#'     \item{\code{bayes_warmup}}{Warmup (burn-in + adaptation) sweeps per chain,
#'       discarded from the posterior (default \code{1000}).}
#'     \item{\code{bayes_iters}}{Retained sampling sweeps per chain, before
#'       thinning (default \code{1000}).}
#'     \item{\code{bayes_chains}}{Number of independent chains (default
#'       \code{4}); used for split-R-hat.}
#'     \item{\code{bayes_thin}}{Keep every \code{bayes_thin}-th sampling draw
#'       (default \code{1}).}
#'     \item{\code{bayes_seed}}{Base RNG seed for the Bayes sampler. Independent
#'       of \code{seed} / \code{saem_seed}.}
#'     \item{\code{bayes_omega_prior}}{The prior on each omega block:
#'       \code{"inversewishart"} (default; conjugate Gibbs update for a
#'       Gaussian block), \code{"wishart"}, or \code{"lkj(eta)"} (LKJ(eta)
#'       correlations, inverse-gamma variances). Under the last two, and for a
#'       block with a non-Gaussian \code{density}, the block moves by a
#'       Metropolis step on its log-Cholesky factor (ferx-core #1716).}
#'   }
#'
#'   \strong{Variational inference (\code{method = vi})}
#'
#'   VI is selected with \code{method = "vi"} or in the model file
#'   (\code{[fit_options] method = vi}) and reports its result on
#'   \code{fit$vi}. Its objective is a bound, not a likelihood, so
#'   \code{fit$ofv} is \code{NaN} unless \code{vi_final_ofv} asks for one; for
#'   a deterministic \code{-2 log L} at the VI estimate, chain
#'   \code{method = c("vi", "laplace")} with \code{agq_eval_only = TRUE} and
#'   \code{n_agq = 21} (see below).
#'   \describe{
#'     \item{\code{vi_iters}}{Maximum Adam iterations (default \code{25000}).
#'       A ceiling, not a budget: the run stops once the objective has settled
#'       and an averaging window has been collected after that point.}
#'     \item{\code{vi_mc_samples}}{Monte-Carlo draws per subject per iteration
#'       (default \code{32}). It sets the noise floor the stopping rule measures
#'       against, so lowering it can stop a fit early at a biased sigma; raise
#'       it when the residual error matters.}
#'     \item{\code{vi_lr}}{Adam learning rate (default \code{0.02}).}
#'     \item{\code{vi_grad_clip}}{Global L2 gradient clip for the Adam steps
#'       (default \code{1e4}; \code{0} disables). Keeps one extreme gradient
#'       from freezing the optimizer; rarely worth changing.}
#'     \item{\code{vi_family}}{Variational family: \code{"full_rank"} (default)
#'       or \code{"mean_field"} (diagonal).}
#'     \item{\code{vi_omega_update}, \code{vi_sigma_update}}{How Omega and
#'       sigma are updated: \code{"closed_form"} (default; the exact ELBO
#'       maximiser each iteration) or \code{"adam"}.}
#'     \item{\code{vi_avg_last}}{Number of trailing iterations averaged into
#'       the reported estimate (default: the final quarter of the run).}
#'     \item{\code{vi_eta_grad}}{How the eta gradient is obtained:
#'       \code{"auto"} (default; analytic where available, finite differences
#'       otherwise), \code{"analytic"} (fail rather than fall back) or
#'       \code{"fd"}.}
#'     \item{\code{vi_kl}}{How the KL half of the ELBO is evaluated:
#'       \code{"analytic"} (default) or \code{"mc"}.}
#'     \item{\code{vi_final_ofv}}{\code{"none"} (default) or
#'       \code{"laplace"}, which evaluates a Laplace \code{-2 log L} at the VI
#'       estimate and reports it as \code{fit$ofv}.}
#'     \item{\code{vi_seed}}{Seed for the common random numbers. Unset, a fixed
#'       default is used, so runs are reproducible.}
#'   }
#'
#'   \strong{Adaptive Gauss-Hermite quadrature (\code{"laplace"} /
#'   \code{"focei"})}
#'   \describe{
#'     \item{\code{n_agq}}{Gauss-Hermite nodes per random effect (default
#'       \code{1}, at most 21). See \code{method} above.}
#'     \item{\code{agq_eval_only}}{(default \code{FALSE}) \code{"laplace"}
#'       only: \code{TRUE} evaluates \code{-2 log L} by adaptive quadrature at
#'       the incoming parameters instead of estimating, and must be the last
#'       stage of the chain -- the deterministic counterpart of
#'       \code{imp_eval_only}. It is the recommended way to finish a VI fit.}
#'   }
#'
#'   \strong{Neural-network models (\code{[covariate_nn]})}
#'
#'   Penalties added to the objective the optimizer minimises for FOCE, FOCEI,
#'   Laplace, GN and GN-hybrid. The reported \code{ofv}, AIC and BIC stay the
#'   unpenalised \code{-2 log L}.
#'   \describe{
#'     \item{\code{nn_l2}}{(default \code{0}, off) L2 weight-decay strength on
#'       the network weights (biases excluded).}
#'     \item{\code{nn_smooth}}{(default \code{0}, off) Curvature penalty on each
#'       network output along each input, which punishes wiggles and leaves
#'       monotone slopes free.}
#'   }
#'
#'   \strong{Gauss-Newton (\code{"gn"} / \code{"gn_hybrid"})}
#'   \describe{
#'     \item{\code{gn_lambda}}{Deprecated: has no effect. Gauss-Newton has
#'       used a trust region, not Levenberg-Marquardt damping, since ferx
#'       0.1.0, so there is no damping factor to set. Setting it draws a
#'       warning on every method; the key is rejected from the next minor
#'       release. Remove it from your settings.}
#'   }
#'
#'   \strong{Importance Sampling (\code{"imp"})}
#'
#'   By default \code{"imp"} is a Monte-Carlo EM estimator (NONMEM
#'   \code{METHOD=IMP}); set \code{imp_eval_only = TRUE} to evaluate the marginal
#'   \code{-2 log L} at fixed parameters instead (NONMEM \code{EONLY=1}).
#'   \describe{
#'     \item{\code{imp_eval_only}}{Logical; \code{TRUE} evaluates \code{-2 log L}
#'       at the fixed input parameters without estimating (NONMEM \code{EONLY=1};
#'       must be the terminal chain stage). \code{FALSE} (default) estimates.}
#'     \item{\code{imp_iterations}}{Number of Monte-Carlo EM iterations, ignored
#'       when \code{imp_eval_only} (default 200).}
#'     \item{\code{imp_averaging}}{Number of final iterations whose parameters are
#'       averaged into the reported estimate, ignored when \code{imp_eval_only}
#'       (default 50).}
#'     \item{\code{imp_samples}}{Importance samples drawn per subject (default
#'       1000). Halving the Monte-Carlo SE requires quadrupling this value.}
#'     \item{\code{imp_proposal_df}}{Degrees of freedom for the Student-t
#'       proposal distribution (default \code{5}); the string \code{"normal"}
#'       (or \code{"mvn"}) selects a multivariate-normal proposal.}
#'     \item{\code{imp_seed}}{RNG seed for the IS step (default chosen by the
#'       engine).}
#'     \item{\code{imp_auto}}{(default \code{TRUE}) Adaptive sample count (NONMEM
#'       \code{AUTO}). With this on, \code{imp_samples} is the \emph{starting}
#'       count and the floor. The count rises (at most doubling per iteration,
#'       capped at 10000) while the per-subject objective Monte-Carlo SE (total
#'       SE / sqrt(N), a median of the last five iterations) exceeds 0.05, but
#'       only once the objective has settled or the averaging window is about to
#'       start, so a cold start's descent cannot set it for the whole run. It
#'       halves again, down to the starting count, when the SE falls below
#'       0.025, and stops rising once extra samples no longer lower the SE.
#'       Fits that used it can land on different numbers at the same seed than
#'       before ferx-core #2687.
#'       Strongly recommended for FREM and
#'       other high-dimensional models, where a fixed count leaves a
#'       sample-count-dependent bias in the typical-value and Omega estimates.
#'       Note this makes the "quadruple the samples to halve the MC SE" rule of
#'       thumb apply only when it is \code{FALSE}.}
#'     \item{\code{imp_adapt_passes}}{(default \code{5}) Pilot passes that adapt
#'       each subject's proposal before a marginal \eqn{-2 \log L} is reported,
#'       under \code{imp_eval_only} and after an estimating \code{imp} or
#'       \code{impmap} stage (NONMEM \code{EONLY=1 NITER=5}). The MCEM
#'       iterations are not affected. Each pass costs one more
#'       \code{imp_samples} draws per subject. While it is above \code{0}, the
#'       marginal's proposal keeps at least \code{0.1} of the prior whatever
#'       \code{imp_defensive_alpha} says. \code{0} keeps the single Laplace
#'       proposal, which reads high on sparse subjects.}
#'     \item{\code{imp_adapt_samples}}{(default \code{0}) Draws per pilot pass
#'       of that adaptation. \code{0} runs every pilot at the full
#'       \code{imp_samples}, as NONMEM's \code{EONLY=1} iterations do; a
#'       smaller value (clamped to \code{2..imp_samples}) fits the proposal from
#'       fewer draws and keeps the final readout at \code{imp_samples}, so the
#'       estimate stays unbiased at a fraction of the cost. Not read by the
#'       estimating \code{imp} iterations. A SAEM \code{saem_ofv = "imp"}
#'       readout uses \code{saem_ofv_pilot_samples} instead.}
#'     \item{\code{imp_defensive_alpha} / \code{impmap_defensive_alpha}}{(default
#'       \code{0}, i.e. off for the MCEM iterations; a reported marginal keeps
#'       at least \code{0.1} while \code{imp_adapt_passes} is above \code{0})
#'       Defensive-mixture weight in
#'       \code{[0, 1)}. Each subject draws this fraction of its samples from the
#'       prior \code{N(0, Omega)} rather than the mode-centred proposal, and every
#'       sample is scored under the mixture density. That bounds the importance
#'       weights, so a weakly-identified subject cannot hijack the weighted M-step
#'       and walk theta to its bounds. Try \code{0.1}. Enabling it raises the
#'       per-subject ESS floor. It combines with \code{imp_sobol} /
#'       \code{impmap_sobol}: under Sobol the defensive fraction is stratified
#'       rather than drawn binomially.}
#'     \item{\code{imp_sobol}}{(default \code{FALSE}) Sobol quasi-random draws
#'       for the estimating \code{imp} E-step, the counterpart of
#'       \code{impmap_sobol} below. \code{imp_eval_only} stays pseudo-random.
#'       The same limits apply: under Sobol, \code{imp_proposal_df} must be at
#'       most 1000 (use \code{"normal"} beyond that), and a draw uses at most
#'       1000 quasi-random coordinates.}
#'     \item{\code{iscale_min}, \code{iscale_max}}{(default \code{0.1} and
#'       \code{10}) Bounds on the proposal scaling factor for adaptive
#'       importance sampling (NONMEM \code{ISCALE_MIN} / \code{ISCALE_MAX}): the
#'       proposal covariance is multiplied by \code{s^2} with \code{s} chosen from
#'       this interval to maximise per-subject ESS. Set both to \code{1} to
#'       disable.}
#'     \item{\code{frem_rao_blackwell}}{(default \code{TRUE}) FREM only:
#'       Rao-Blackwellise the covariate ETAs -- integrate them analytically and
#'       importance-sample only the PK ETAs. Strongly recommended, since
#'       brute-force sampling of the near-singular covariate dimensions has very
#'       poor ESS. Set \code{FALSE} only to diagnose the Rao-Blackwell path
#'       against the full-dimensional sampler.}
#'     \item{\code{imp_max_time}}{(default none) Wall-clock limit on the IMP
#'       iterations, in seconds, checked after each iteration so the last one
#'       always completes. A fit that reaches it stops there and reports the
#'       mean of the averaging iterations it reached (the last iteration's
#'       parameters when it stopped before the averaging window), still runs
#'       the post-fit work (final EBEs, covariance step,
#'       marginal) and reports \code{converged = FALSE} with a warning. In a
#'       method chain it covers the IMP stage alone.}
#'     \item{\code{imp_low_ess_threshold}}{ESS fraction below which a subject is
#'       flagged in \code{fit$importance_sampling$low_ess_subject_ids} (default
#'       \code{0.1}, i.e. \code{10\%} of \code{imp_samples}).}
#'   }
#'
#'   \strong{IMPMAP (\code{"impmap"} estimator)}
#'   \describe{
#'     \item{\code{impmap_iterations}}{Number of Monte-Carlo EM iterations
#'       (default 200).}
#'     \item{\code{impmap_samples}}{Importance samples drawn per subject per
#'       iteration (default 300).}
#'     \item{\code{impmap_proposal_df}}{Proposal degrees of freedom (default
#'       \code{4}). A finite value \code{>= 1} gives a heavier-tailed Student-t,
#'       which is the ferx default; the string \code{"normal"} (or \code{"mvn"})
#'       gives a multivariate-normal proposal, which is \emph{NONMEM's} default.
#'       ferx diverges deliberately: a Gaussian's lighter tails under-cover the
#'       posterior of weakly-identified parameters, so the importance weights blow
#'       up in the tail and bias the M-step moments.}
#'     \item{\code{impmap_averaging}}{Number of final iterations whose parameters
#'       are averaged into the reported estimate (default 50).}
#'     \item{\code{impmap_seed}}{RNG seed for the IMPMAP sampling (default chosen
#'       by the engine).}
#'     \item{\code{impmap_auto}}{(default \code{TRUE}) Adaptive sample count, as
#'       \code{imp_auto} above -- \code{impmap_samples} is the \emph{starting}
#'       count.}
#'     \item{\code{impmap_max_time}}{(default none) Wall-clock limit on the
#'       IMPMAP iterations, in seconds, as \code{imp_max_time} above.}
#'     \item{\code{impmap_mceta}}{(default 0) Additional random starting points
#'       for the per-subject MAP optimization (NONMEM \code{MCETA}). Each start
#'       draws eta from \code{N(0, Omega)} and the lowest individual NLL wins; 0
#'       means a single warm start. 3 is a good choice for high-dimensional models
#'       (e.g. FREM with 5 or more ETAs).}
#'     \item{\code{impmap_sobol}}{(default \code{FALSE}) Build each importance
#'       draw from an Owen-scrambled Sobol quasi-random point instead of
#'       pseudo-random numbers. That covers the normals, the Student-t scale and
#'       the defensive-mixture component, so it works with every proposal form
#'       and with \code{imp_defensive_alpha > 0}. It pays off with few ETAs and a
#'       fixed, small K (e.g. \code{impmap_auto = FALSE} with
#'       \code{impmap_samples} of 100-300). At default settings (adaptive K) the
#'       gain is negligible, so it stays off. Under Sobol,
#'       \code{impmap_proposal_df} must be at most 1000 (use \code{"normal"}
#'       beyond that), and a draw uses at most 1000 quasi-random coordinates.}
#'     \item{\code{impmap_low_ess_threshold}}{ESS fraction below which a subject
#'       is flagged as poorly sampled (default \code{0.1}).}
#'     \item{\code{impmap_trace}}{Logical; when \code{TRUE}, collect
#'       per-iteration parameter values into \code{fit$impmap_trace}
#'       (analogous to NONMEM \code{.ext} output). Default \code{FALSE}.}
#'   }
#'
#'   \strong{SIR (Sampling Importance Resampling)}
#'   \describe{
#'     \item{\code{sir_samples}}{Candidate draws for SIR (default 1000).}
#'     \item{\code{sir_resamples}}{Resampled draws retained for CI computation
#'       (default 250).}
#'     \item{\code{sir_seed}}{RNG seed for the SIR step (default chosen by the
#'       engine). Independent of \code{seed} / \code{saem_seed}.}
#'     \item{\code{sir_df}}{(default 5) Degrees of freedom for the SIR
#'       multivariate Student-t proposal; higher values approach a normal
#'       proposal, and \code{Inf} (or \code{"normal"}) is the
#'       multivariate-normal proposal itself.}
#'     \item{\code{sir_keep_samples}}{(default \code{FALSE}) Retain the resampled
#'       parameter vectors, which \code{\link{ferx_simulate_with_uncertainty}}
#'       and \code{\link{ferx_simulate_adaptive}} draw from with
#'       \code{method = "sir"}, and \code{\link{ferx_sir_samples}} returns as
#'       a data frame.}
#'     \item{\code{sir_keep_diagnostics}}{(default \code{TRUE}) Retain SIR's
#'       per-draw record (each proposal draw, its delta-OFV, log-weight and
#'       outcome, and which draws were resampled) in the fit's bytes. It
#'       changes no result, only what is kept.}
#'     \item{\code{sir_scale}}{(default \code{"packed"}) The scale SIR's
#'       target is flat on: \code{"packed"} (the optimizer's scale, log-sd for
#'       a variance) or \code{"natural"} (the reported scale, the PsN SIR
#'       convention). Under \code{"packed"} a variance the data cannot bound
#'       away from zero gets a SIR lower limit that tracks the parameter box;
#'       \code{"natural"} removes that, at the cost of a heavy upper tail for a
#'       variance informed by few groups. Refused with \code{prior(...)}. See
#'       \code{\link{ferx_sir}}. A SIR run with effective sample size below
#'       100 adds a \code{SIR:} warning to \code{fit$warnings}.}
#'   }
#'
#'   \strong{Multi-start optimization}
#'   \describe{
#'     \item{\code{n_starts}}{Number of optimizer starts (default \code{1},
#'       i.e. single start). When \code{> 1}, starts 2..n are initialized from
#'       log-space perturbations of the model's initial values; the best OFV
#'       wins.}
#'     \item{\code{start_sigma}}{Perturbation spread in log-space (default
#'       \code{0.3}, approx. \code{30\%} CV). Log-packed thetas are multiplied by
#'       \code{exp(N(0, start_sigma))}; identity-packed thetas are shifted by
#'       \code{start_sigma * N(0,1)}.}
#'     \item{\code{multi_start_seed}}{RNG seed for the start-point perturbation
#'       (default \code{42}). Independent of \code{seed} / \code{saem_seed}.}
#'   }
#' @param ignore Character vector of filter expressions that exclude a record
#'   when the expression evaluates to true (NONMEM \code{$DATA IGNORE=}
#'   equivalent). Expressions use standard comparison operators
#'   (\code{==}, \code{!=}, \code{<}, \code{<=}, \code{>}, \code{>=}) on
#'   column names. Use \code{&&} within one expression for AND; for OR use
#'   multiple elements. These conditions are merged with any
#'   \code{[data_selection] ignore} rules in the model file.
#'   Example: \code{ignore = c("DV < 0.001", "EVID != 0 && MDV == 1")}.
#' @param accept Character vector of filter expressions. A record is kept
#'   only when all conditions pass; excluded if any fail (NONMEM
#'   \code{$DATA ACCEPT=} equivalent). Merged with model-file \code{accept}
#'   rules.
#' @param ignore_ids Numeric or character vector of subject IDs to exclude
#'   entirely. Sugar for \code{ignore = "ID == <id>"} applied per-subject.
#'   Merged with \code{[data_selection] ignore_subjects} from the model file.
#'
#' @param output Optional path to a \code{.fitrx} file. When non-\code{NULL},
#'   \code{\link{ferx_save_fit}} is invoked on the result so the fit is
#'   persisted to disk in a portable, cross-language bundle (zip of JSON +
#'   CSV) before the function returns. Equivalent to calling
#'   \code{ferx_save_fit(fit, output)} after the fit. See the format
#'   reference in the ferx-core docs for the on-disk schema.
#' @param include_data Logical. Only meaningful with \code{output}. When
#'   \code{TRUE}, embeds the input \code{data} CSV verbatim inside the
#'   \code{.fitrx} bundle so the file is self-contained. Default
#'   \code{FALSE}.
#'
#' @return A named list. Where to find commonly-needed quantities:
#'
#'   | What you want | Accessor | Shape | When present |
#'   |---|---|---|---|
#'   | Residuals, PRED, IPRED, diagnostics | `fit$sdtab` | one row per observation | always |
#'   | Covariates echoed per observation (via `[output]`) | `fit$sdtab` | one row per observation, LOCF | declared in `[output]` |
#'   | Raw covariate values for all dataset records | `fit$covtab` | one row per dataset record (doses + obs) | model has `[covariates]` block |
#'   | ETA / EBE values per subject | `fit$ebe_etas` | one row per subject | model declares etas |
#'   | Subject IDs, verbatim | `fit$subject_ids` | one entry per subject | always |
#'   | OFV contribution and observation counts per subject | `fit$subject_summary` | one row per subject | always |
#'   | Individual PK parameters per subject | `fit$individual_estimates` | one row per subject | always |
#'
#'   Full slot descriptions:
#'   \item{converged}{Logical; did the optimizer converge. Its stop must
#'     also be a stationary point for FOCE, FOCEI, Laplace / AGQ and
#'     Gauss-Newton fits (ferx-core #2785). See \code{status} for whether the
#'     fit can be used as it stands.}
#'   \item{status}{The engine's verdict on whether the fit can be used as it
#'     stands (ferx-core #2799): \code{"converged"},
#'     \code{"converged_with_issues"} or \code{"not_converged"}. It reads
#'     \code{converged} together with the evaluation budget, the critical
#'     warnings, the covariance step and \code{held_at_bound}, and never
#'     changes \code{converged}. Recomputed by \code{ferx_covariance()} and
#'     on \code{ferx_load_fit()}, so a bundle written before it existed has
#'     one too. \code{print()} shows it on its \code{STATUS} line. One fact
#'     comes from R rather than the engine: R's own critical
#'     \code{condition_number} warning (condition number above 1000), which
#'     ferx-core computes the number for but does not raise. It is added to
#'     \code{status_reasons} and turns \code{"converged"} into
#'     \code{"converged_with_issues"}.}
#'   \item{status_label}{\code{status} as the console spells it:
#'     \code{"CONVERGED"}, \code{"CONVERGED WITH ISSUES"},
#'     \code{"NOT CONVERGED"}.}
#'   \item{status_reasons}{Character vector of what qualifies \code{status},
#'     in the engine's fixed order: \code{"evaluation_only"} (the run scored
#'     the given values, e.g. \code{maxiter = 0}), \code{"budget_spent"} (the
#'     optimizer ran out of evaluations), each critical warning's category
#'     (e.g. \code{"parameter_at_runaway_guard"}),
#'     \code{"covariance_failed"}, and \code{"collapsed_at_guard: ETA_KA"}
#'     for a collapse the covariance step ran on but did not hold. Listed for a
#'     not-converged fit too; \code{character(0)} when there are none.}
#'   \item{eval_budget_spent}{Logical; the outer optimizer spent its
#'     evaluation budget. \code{FALSE} on a bundle written before it existed.}
#'   \item{evaluation_only}{Logical; no stage estimated - the run scored the
#'     given values by request (\code{maxiter = 0}, or a standalone
#'     \code{imp_eval_only} / \code{agq_eval_only} chain). \code{FALSE} on a
#'     bundle written before it existed.}
#'   \item{method}{Estimation method used}
#'   \item{interaction}{Logical; the interaction flag the fitted objective
#'     ran under. `TRUE` for FOCEI and `FALSE` for FOCE; SAEM, VI and
#'     Gauss-Newton inherit it from the options they ran under.
#'     [ferx_covariance()] and [ferx_sir()] hand it back to the engine.}
#'   \item{n_iterations}{Outer-optimizer steps run, in the unit
#'     \code{maxiter} counts: objective evaluations on the NLopt optimizers,
#'     iterations on \code{"trust_region"} and Gauss-Newton (see
#'     \code{maxiter} under \code{settings} above).}
#'   \item{ofv}{Objective function value (-2 log-likelihood). The
#'     \emph{penalized} objective when the model declares a \code{prior(...)}
#'     on any parameter, i.e. \code{ofv_data + ofv_prior}. After an
#'     estimating \code{"imp"} or \code{"impmap"} stage it is a final Laplace
#'     objective (AIC and BIC follow it); after a trailing
#'     \code{imp_eval_only} stage it is the previous estimator's objective,
#'     except after \code{"saem"} (below, and the \code{saem_ofv} setting).
#'     Compare NONMEM \code{METHOD=IMP} objectives with the
#'     importance-sampling marginal,
#'     \code{importance_sampling$minus2_log_likelihood}, not with \code{ofv}.
#'     After a \code{"saem"} stage it is NONMEM's SAEM objective by default,
#'     which is not a likelihood, or the likelihood the \code{saem_ofv}
#'     setting asks for; after \code{c("saem", "imp")} with
#'     \code{imp_eval_only = TRUE} (under \code{saem_ofv = "saem"} or
#'     \code{"imp"}) it is the importance-sampled -2 log L.
#'     \code{saem_objective} says which.
#'     \code{NaN} after a \code{method = "vi"} fit under the default
#'     \code{vi_final_ofv = "none"} (\code{aic} and \code{bic} are then
#'     \code{NA}): VI reports a bound, \code{vi$neg_two_elbo}, not an
#'     objective value.}
#'   \item{ofv_data}{The data half of \code{ofv} - the -2 log-likelihood the
#'     AIC and BIC are computed from, and the value to compare against an
#'     unpriored fit of the same model. Equal to \code{ofv} when no prior is
#'     declared. For a SAEM fit it is the data half of whichever objective
#'     \code{saem_objective} names, so under the SAEM objective it is not a
#'     likelihood either.}
#'   \item{ofv_prior}{The prior half of \code{ofv}: the penalty summed over
#'     the priored coordinates. Exactly 0 when no prior is declared.}
#'   \item{prior_summary}{Per-parameter prior report, or \code{NULL} when the
#'     model declares no prior. One row per priored parameter with columns
#'     \code{name}, \code{prior_value}, \code{estimate},
#'     \code{shift_in_prior_sds} (signed, in prior SDs),
#'     \code{penalty} (this parameter's contribution to \code{ofv_prior}),
#'     \code{family} (\code{"lognormal"} or \code{"normal"}, decided by the
#'     parameter's declared lower bound), and the implied 95% prior interval
#'     \code{prior_lower_95} / \code{prior_upper_95}. When this is non-NULL the
#'     standard errors in \code{se_theta} and friends are the curvature of the
#'     \emph{penalized} objective - MAP / penalized-ML SEs, not posterior SDs.}
#'   \item{aic}{Akaike Information Criterion. \code{NA} when the reported
#'     \code{ofv} is not a likelihood or not finite: a SAEM fit that reports
#'     the SAEM objective (\code{saem_objective$kind == "saem"}, the default
#'     \code{saem_ofv = "saem"} unless the engine fell back to \code{"imp"}),
#'     or a VI fit with no OFV.}
#'   \item{bic}{Bayesian Information Criterion. \code{NA} where \code{aic}
#'     is.}
#'   \item{saem_objective}{What a SAEM fit's \code{ofv} is (ferx-core
#'     #2973), or \code{NULL} when the SAEM readout did not set it: every
#'     other method, SAEM under \code{saem_ofv = "focei"}, a SAEM stage that
#'     is not the last one (a later stage reports \code{ofv}), and a readout
#'     that failed and kept the FOCE/Laplace value with a warning. A list
#'     with \code{kind} (the evaluator that produced \code{ofv}, spelled as
#'     its \code{saem_ofv} value: \code{"saem"}, \code{"imp"} or
#'     \code{"agq"}; \code{"imp"} also after a fallback or a
#'     \code{c("saem", "imp")} eval-only chain), \code{is_likelihood}
#'     (\code{kind != "saem"}; whether AIC and BIC exist),
#'     \code{mc_standard_error} and \code{n_samples} (\code{"imp"} only),
#'     \code{n_nodes} (\code{"agq"} only; \code{NA} otherwise) and
#'     \code{foce_ofv}, the FOCE/Laplace objective at the same estimates - the
#'     value SAEM fits reported before, comparable with a FOCE/FOCEI fit.}
#'   \item{theta}{Named numeric vector of fixed effect estimates. A free level
#'     of a \code{theta NAME[COL, ...]} level block is named
#'     \code{NAME[COL=value,...]}, e.g. \code{PLACEBO[STUDY=1,TIME=4]}.}
#'   \item{theta_levels}{Data frame with one row per level of each
#'     \code{theta NAME[COL, ...]} level block, as the block was bound to the
#'     fitted data (after \code{[data_selection]} and \code{ignore}), with
#'     columns \code{block}, \code{index} (1-based level position within the
#'     block), \code{label} (\code{COL=value,...}), \code{group} (contrast
#'     group, 0-based), \code{contrast} (the resolved convention:
#'     \code{"sum_to_zero"}, \code{"sum_to_zero_within"}, \code{"ref"} or
#'     \code{"none"}), \code{profiled} (\code{TRUE} on every level of a
#'     block declared \code{profile}: its levels were solved for at every
#'     outer step rather than searched by the optimizer, see
#'     \code{profiled_blocks}), \code{theta_name} (the level's name in
#'     \code{theta}, \code{NA} for a level the contrast derives from the
#'     others) and \code{value} (the level's fitted value, derived levels
#'     included: minus the sum of its group's free levels under
#'     \code{sum_to_zero} / \code{sum_to_zero_within}, 0 for a \code{ref}
#'     reference level. Computed by ferx-core exactly as the model applies
#'     it, so no contrast arithmetic is needed in R. \code{NA} on a fit
#'     loaded from a bundle saved before ferx recorded it), \code{se} (the
#'     level's standard error: a free level's \code{se_theta} entry, a
#'     derived level's delta-method standard error of the negated sum; 0
#'     for every level of a \code{FIX} block; \code{NA} for a \code{ref}
#'     reference level, for a derived level whose variance comes out
#'     negative or not finite, and for every level of a fit without a
#'     covariance matrix) and \code{sir_lo} / \code{sir_hi}
#'     (the level's 95 percent SIR interval over the kept draws; \code{NA} unless
#'     SIR ran with \code{sir_keep_samples = TRUE}). \code{ferx_covariance}
#'     and \code{ferx_sir} refresh \code{se} and the interval. Zero rows for a
#'     model with no level block. \code{NULL} on a fit loaded by \code{\link{ferx_load_fit}}
#'     from a bundle that does not record the bindings (one written by
#'     ferx-core, or saved before ferx recorded them): unknown, not empty, so
#'     test it with \code{NROW(fit$theta_levels) > 0}.
#'     \code{\link{ferx_simulate}} and the other functions that
#'     take a \code{fit} use it to place a design on the fit's levels; see
#'     the "Theta level blocks" section there.}
#'   \item{profiled_blocks}{Character vector naming the level blocks
#'     declared \code{theta NAME[COL, ...](...) profile}, in declaration
#'     order; \code{character(0)} for a fit without one. A profiled block's
#'     levels are solved exactly inside the FOCE / FOCEI objective at every
#'     outer evaluation, so the optimizer searches only the structural
#'     parameters; the OFV, the levels and their standard errors are those of
#'     the unprofiled fit, and the structural standard errors account for the
#'     levels. All three \code{covariance_method}s run on a profiled fit
#'     (ferx-core #2108), and \code{\link{ferx_covariance}} repeats any of
#'     them bit for bit. A profiled block may declare bounds,
#'     \code{theta NAME[COL](init, lower, upper) profile} (ferx-core #2112):
#'     the levels are then the exact minimiser over that box.}
#'   \item{profiled_levels_at_bound}{Character vector of the theta names of
#'     the profiled levels that ended exactly on their block's declared bound
#'     (ferx-core #2112); \code{character(0)} when none did. The fit reports
#'     them in a \code{BoundaryEstimate} warning, and the covariance step holds
#'     each at its bound as it holds a FIX theta: \code{print()} shows its SE
#'     as \code{N/A}, \code{fit$estimates} and \code{fit$theta_levels} give
#'     it an \code{NA} \code{se}, and every other standard error is computed
#'     with it held. \code{fit$se_theta} keeps the engine's \code{0} for it,
#'     as for a FIX theta. Survives \code{ferx_save_fit()} /
#'     \code{ferx_load_fit()}. Deprecated in favour of \code{held_at_bound},
#'     which lists the same levels (reason \code{"profiled_bound"}).}
#'   \item{held_at_bound}{Data frame of every parameter the covariance step
#'     reports no standard error for (ferx-core #2797), one row each, with
#'     columns \code{parameter} (its name in the estimates), \code{kind}
#'     (\code{"theta"}, \code{"omega"}, \code{"sigma"} or \code{"kappa"}),
#'     \code{index} (1-based, within its family) and \code{reason}:
#'     \code{"profiled_bound"} for a profiled level on its declared bound,
#'     \code{"collapsed_at_guard"} for a variance or sigma collapsed onto the
#'     floor of its log packing, or a theta with no declared lower bound on
#'     the internal \code{1e-10} floor, and \code{"unknown"} for a reason a
#'     later ferx added. \code{print()}, \code{fit$estimates} and
#'     \code{ferx_runlog()} show each one's SE as \code{N/A} / \code{NA}.
#'     When the step's \code{R} matrix is clean, a collapsed parameter is held
#'     like a FIX one: its \code{fit$se_*} entry is the engine's \code{0},
#'     \code{cov_fixed} marks it, and every other SE is conditional on it at
#'     its estimate. A fifth column, \code{class}, is the 1-based class of a
#'     \code{[mixture]} per-class override (\code{omega(k)} / \code{sigma(k)},
#'     ferx-core #2809) and \code{NA} for a base parameter: such a row is
#'     labelled \code{<base> (class <k>)}, as in \code{cov_matrix} and
#'     \code{cov_fixed}, its \code{kind} and \code{index} name the base
#'     parameter it overrides, and the base keeps its own SE. Zero rows when
#'     nothing is held.}
#'   \item{covariate_stats}{Data frame of the statistics a
#'     \code{[covariate_model]} relation stated symbolically
#'     (\code{center = median}, \code{ref = mode}, \code{levels = auto}) was
#'     resolved against: one row per covariate a relation reads, summarised
#'     over the fitted data (after \code{[data_selection]} and \code{ignore}).
#'     Each subject contributes each distinct value it takes: one value for a
#'     subject-static covariate, every value it moves through for a
#'     time-varying one. Columns \code{covariate}, \code{median},
#'     \code{mean}, \code{min}, \code{max}, \code{mode} (the most frequent
#'     value, ties to the smallest, so on a continuous covariate whose values
#'     are all distinct it equals \code{min}) and the list column
#'     \code{levels} (the distinct values, ascending). Zero rows
#'     when no relation states a statistic symbolically. \code{NULL} on a fit
#'     loaded from a bundle that does not record them. The functions that
#'     take a \code{fit} centre the relations on these values, not on the
#'     design's, so the fitted theta keeps the meaning it was estimated with.}
#'   \item{omega}{Between-subject variability covariance matrix. Row and column
#'     names are the declared ETA names (e.g. \code{"ETA_CL"}); fallback is
#'     \code{"OMEGA(1,1)"} when names are absent.}
#'   \item{sigma}{Residual error parameter estimates on the
#'     \emph{standard-deviation} scale. For a proportional component
#'     \code{CV\% = sigma * 100}; for an additive component the value is in
#'     observation units. Variance is \code{sigma^2} for either type. Named
#'     by \code{sigma_names}, as \code{theta} is by its names.}
#'   \item{sigma_names}{Names of the sigma parameters as declared in the
#'     \code{[parameters]} block of the \code{.ferx} file. Parallel to
#'     \code{sigma}.}
#'   \item{sigma_types}{Per-component error type label, parallel to
#'     \code{sigma}: \code{"proportional"} or \code{"additive"}. Combined
#'     error models report \code{c("proportional", "additive")} in that order.
#'     Named like \code{sigma}.}
#'   \item{sigma_log_scale}{Logical, parallel to \code{sigma}: \code{TRUE} for
#'     an SD on the log scale under log-transform-both-sides (an additive
#'     sigma, or the proportional sigma of \code{log_combined}), whose \code{CV\%} is
#'     \code{sqrt(exp(sigma^2) - 1) * 100}. Empty when unknown (an older fit),
#'     read as the natural scale.}
#'   \item{sigma_magnitude}{Logical, parallel to \code{sigma}: \code{TRUE} for
#'     a sigma scaled per observation (by a \code{weight =}, a magnitude
#'     expression or a \code{power(...)} exponent), whose residual SD is
#'     \code{sigma * m_i}, so its SIGMA row prints no \code{CV\%}. Empty when
#'     unknown (an older fit).}
#'   \item{theta_lower}{Each theta's declared lower bound, parallel to
#'     \code{theta}; \code{-Inf} when unbounded, empty when unknown.}
#'   \item{se_theta}{Standard errors for theta (NULL if covariance step failed)}
#'   \item{se_omega}{Standard errors for omega elements. For diagonal omega,
#'     a vector of length n_eta (one per variance). For block omega, a vector
#'     of length n_eta*(n_eta+1)/2 (full lower triangle, column-major) including
#'     off-diagonal covariance SEs. Named like the rows of \code{cov_matrix}:
#'     the eta name for a variance, \code{"ETA_V ~ ETA_CL"} for a block
#'     covariance, \code{"OMEGA(i,j)"} for an unnamed eta.}
#'   \item{se_sigma}{Standard errors for sigma (on the SD scale, like
#'     \code{sigma} itself). Named like \code{sigma}. To compare with a tool
#'     that estimates the residual error as a variance (NONMEM's
#'     \code{$SIGMA}), use the delta method: \code{SE(sigma^2) = 2 * sigma *
#'     SE(sigma)}, so the RSE on the variance is twice the RSE on the SD.}
#'   \item{theta_fixed, omega_fixed, sigma_fixed}{Logical FIX flags, one per
#'     theta, per eta (the omega diagonal; every eta of a fixed block is
#'     \code{TRUE}) and per sigma. \code{TRUE} also marks a theta the engine
#'     held at its initial value because it had no effect on the objective
#'     (see the \code{flat_parameter} warning), even without \code{FIX} in
#'     the model. The bundle holds them, so a reloaded fit carries the same
#'     flags.}
#'   \item{sdtab}{Data frame with ID (character: the subject's ID text
#'     verbatim, as in the data and \code{subject_ids}; every \code{ID} column
#'     ferx returns is), ROW (the record's 1-based row in the data file,
#'     header excluded, counted before any \code{[data_selection]}: the key
#'     that joins a row back to its data record; after \code{ID} in a fit
#'     made here, after the predictions in one loaded from a bundle ferx-core wrote, and
#'     absent from a fit loaded from a bundle written before it - unless that
#'     model named a data column \code{ROW} in \code{[output]}, whose values
#'     it then holds), TIME, DV, PRED, IPRED, CWRES, IWRES,
#'     EBE_OFV, N_OBS; OCC if any subject carries an occasion column; CENS
#'     if any rows are LOQ-censored; CMT if any observation has
#'     \code{CMT != 1} - a dataset with more than one endpoint, or a single
#'     endpoint observed on another compartment, such as the bundled oral
#'     examples' \code{CMT = 2}.  TAFD (time after
#'     first dose) and TAD (time after last dose, SS-aware) are included
#'     automatically.  Columns declared in \code{[derived]} (per-row
#'     expressions, aggregates, integrals) and \code{[output]} (individual
#'     PK parameters or covariates echoed by name) appear at the end of the
#'     data frame in declaration order.
#'     On a model with a time-to-event endpoint, every TTE record adds a
#'     row after the Gaussian and discrete rows, with \code{COXSNELL},
#'     \code{MARTINGALE}, \code{DEVIANCE} and \code{PIT} residuals at the
#'     subject's EBE (\code{DV} is the event indicator, \code{PRED},
#'     \code{IPRED} and the Gaussian residuals are \code{NaN}); those four
#'     columns are \code{NaN} on every other row, and absent without a TTE
#'     endpoint. \code{ferx_save_fit()} keeps the TTE rows.
#'     sdtab carries no ETA columns: it is per-observation, and an EBE is one
#'     value per subject. Naming an eta in \code{[output]} therefore does not
#'     add a column - the fit warns that the declaration was ignored. Use
#'     \code{fit$ebe_etas} for the per-subject EBEs, and
#'     \code{fit$individual_estimates} for individual PK parameter values.}
#'   \item{covtab}{Data frame echoing the declared covariate columns, present
#'     only when the model has a \code{[covariates]} block. Columns: \code{ID},
#'     \code{TIME}, \code{EVID}, then one column per declared covariate (in
#'     declaration order). Unlike \code{sdtab} (observation rows only), it has
#'     one row per input dataset record, including dose and other-event rows;
#'     missing covariate values are \code{NA}. \code{NULL} when no
#'     \code{[covariates]} block is declared.}
#'   \item{covariate_types}{Named character vector mapping each declared
#'     covariate to its type, \code{"continuous"} or \code{"categorical"} (the
#'     type from the \code{[covariates]} block). Parallel to the covariate
#'     columns of \code{covtab}. \code{NULL} when no \code{[covariates]} block
#'     is declared.}
#'   \item{ebe_etas}{Data frame with one row per subject containing the BSV
#'     empirical Bayes estimates: \code{ID} plus one column per eta named
#'     after the model's eta declarations (e.g. \code{ETA_CL}, \code{ETA_V}).
#'     \code{NULL} when the model declares no etas.}
#'   \item{subject_ids}{Character vector of every subject's ID, verbatim from
#'     the data and in fit order (the rows of \code{ebe_etas}). Present on a
#'     fit without random effects too, so \code{ferx_sir()} and
#'     \code{ferx_covariance()} can match such a fit to its data subject by
#'     subject.}
#'   \item{subject_summary}{Data frame with one row per subject, in fit order
#'     (the entries of \code{subject_ids}): \code{ID}; \code{ofv_contribution},
#'     the subject's contribution to the OFV; \code{n_obs}, its continuous
#'     (Gaussian) observations; \code{n_obs_discrete}, its discrete
#'     (binary) observation records; and \code{n_obs_tte}, its time-to-event
#'     records. \code{sdtab} holds each subject's \code{n_obs} rows in
#'     subject order, then each subject's \code{n_obs_discrete} rows in
#'     subject order, then each subject's \code{n_obs_tte} rows.
#'     The bundle holds all of these rows, so a reloaded fit has the same
#'     counts.}
#'   \item{individual_estimates}{Data frame with one row per subject containing
#'     each subject's individual parameter values: \code{ID} plus one column
#'     per parameter declared in the \code{[individual_parameters]} block
#'     (e.g. \code{CL}, \code{V}, \code{KA}); a parameter itself named
#'     \code{ID} is the column \code{ID.1}, so \code{ID} is always the
#'     subject. Computed by evaluating the
#'     individual-parameter expressions at the subject's EBE eta with kappa
#'     fixed at zero, so the result reflects each subject's typical value
#'     under the model's covariate effects. For inter-occasion variation see
#'     \code{ebe_kappas}. On a \code{[mixture]} model each row is evaluated in
#'     that subject's own fitted class (the \code{MIXEST} column of
#'     \code{sdtab}), so a class-2 subject carries the class-2 typical values.
#'     The table is one row per subject and therefore has no row time: a
#'     parameter that reads the \code{TIME} built-in is evaluated at
#'     \code{TIME = 0}, unlike the per-row \code{sdtab} echo of the same
#'     parameter.}
#'   \item{warnings}{Character vector of warnings}
#'   \item{warnings_structured}{Data frame with columns \code{severity}
#'     (\code{"critical"}, \code{"warning"}, or \code{"info"}),
#'     \code{category} (a fixed vocabulary such as \code{"convergence"},
#'     \code{"covariance_step"}, \code{"dw_autocorrelation"}),
#'     \code{message}, and \code{source_method} (the estimation stage that
#'     emitted the warning, e.g. \code{"FOCEI"}; empty string when not
#'     applicable). Severity/category are assigned by the engine for its
#'     own warnings and by the R diagnostics layer for the condition-number
#'     and ETA-normality checks. Inspect with \code{\link{ferx_get_warnings}}.}
#'   \item{warning_details}{List of the engine warnings that carry a
#'     structured \code{details} payload (ferx-core #2268), one named list per
#'     warning with \code{severity}, \code{category}, \code{message},
#'     \code{source_method} (when set) and \code{details} - for example the
#'     full \code{unusable_subjects} list of \code{W_NONFINITE_OBJECTIVE},
#'     whose message names at most ten. \code{\link{ferx_save_fit}} keeps
#'     it, in the \code{.fitrx} slot ferx-core writes, and
#'     \code{\link{ferx_get_warnings}(as_df = TRUE)} shows each payload beside
#'     its warning. \code{NULL} when no warning carries one.}
#'   \item{sir_ess}{SIR effective sample size (NULL if SIR not run)}
#'   \item{sir_ci_theta, sir_ci_omega, sir_ci_sigma}{SIR \code{95\%} CI matrices
#'     with columns \code{lower} and \code{upper} (NULL if SIR not run)}
#'   \item{sir_ci_kappa}{SIR \code{95\%} CI matrix for the IOV kappa
#'     variances, one row per kappa named by \code{kappa_names}, columns
#'     \code{lower} and \code{upper} (NULL if SIR not run or the model has
#'     no IOV)}
#'   \item{sir_resamples, sir_resamples_n, sir_resamples_dim}{The kept SIR
#'     draws (with \code{sir_keep_samples = TRUE}), flat and row-major on the
#'     packed scale, their count and their width; NULL when none were kept.
#'     \code{\link{ferx_sir_samples}} returns them labelled, on the packed or
#'     the reported scale.}
#'   \item{sir_resamples_columns}{Data frame describing each column of
#'     \code{sir_resamples} as the engine does (ferx-core #1863):
#'     \code{name} (the engine's coordinate name, e.g. \code{ETA_V~ETA_CL}),
#'     \code{block} (\code{"theta"}, \code{"omega"}, \code{"sigma"},
#'     \code{"kappa"}, \code{"mixture"} or \code{"sigma_offdiag"}) and
#'     \code{packing} (\code{"log"}, \code{"identity"},
#'     \code{"log_chol_diag"}, \code{"chol_offdiag"} or \code{"fisher_z"}).
#'     NULL when no draws were kept, or for a bundle written before the
#'     engine recorded it.}
#'   \item{importance_sampling}{Importance-sampling marginal log-likelihood
#'     diagnostics, populated when the method chain ends with an
#'     \code{"imp"} or \code{"impmap"} stage, or when a SAEM fit's
#'     \code{ofv} is the importance-sampled readout
#'     (\code{saem_objective$kind == "imp"}; its sample count is then
#'     \code{saem_ofv_samples}, or the \code{imp} stage's \code{imp_samples}
#'     after a \code{c("saem", "imp")} eval-only chain); \code{NULL}
#'     otherwise. A list
#'     with \code{minus2_log_likelihood} (the IS estimate of \eqn{-2 \log L},
#'     comparable across models in the same nesting family, and the number
#'     to compare with a NONMEM \code{METHOD=IMP} objective; see \code{ofv}),
#'     \code{mc_standard_error} (Monte-Carlo SE; scales as
#'     \eqn{1/\sqrt{imp\_samples}}), \code{n_samples},
#'     \code{proposal_df}, \code{ess_min} and \code{ess_median}
#'     (per-subject effective sample size as a fraction of
#'     \code{imp_samples}), \code{adapt_passes} (pilot passes that adapted
#'     the proposal, see \code{imp_adapt_passes}), \code{kappa_treatment}
#'     (\code{"not_applicable"}, \code{"fixed_at_mode"} for partial-marginal
#'     IOV fits, or \code{"marginalized"}), and parallel vectors
#'     \code{low_ess_subject_ids} / \code{low_ess_subject_frac} flagging
#'     subjects whose ESS fraction fell below \code{imp_low_ess_threshold}.}
#'   \item{trace_path}{Path to the optimizer trace CSV, or \code{NULL} when
#'     \code{optimizer_trace = FALSE}. Pass to \code{\link{ferx_trace}}
#'     or \code{\link{plot.ferx_fit}}.}
#'   \item{trace}{The optimizer trace as a data frame (same columns as
#'     \code{\link{ferx_trace}}), or \code{NULL} when
#'     \code{optimizer_trace = FALSE}. Survives \code{\link{ferx_save_fit}} /
#'     \code{\link{ferx_load_fit}}, unlike \code{trace_path}.}
#'   \item{ebe_convergence_warnings}{Number of outer iterations in which too
#'     many EBEs were unconverged (step was rejected by the guard).}
#'   \item{max_unconverged_subjects}{Worst-case number of unconverged subjects
#'     in a single outer iteration.}
#'   \item{total_ebe_fallbacks}{Total Nelder-Mead fallback invocations across
#'     all subjects and iterations.}
#'   \item{covariance_status}{String: \code{"computed"}, \code{"failed"},
#'     \code{"not_requested"}, or \code{"sir_fallback"} (the finite-difference
#'     Hessian was not positive definite and \code{covariance_fallback = "sir"}
#'     produced SIR-based intervals).}
#'   \item{covariance_method}{The estimator that produced \code{cov_matrix}
#'     and the standard errors: \code{"r"}, \code{"s"} or \code{"rsr"}, the
#'     \code{[fit_options]} token (ferx-core #1382). Not always the one asked
#'     for: on finite differences a defaulted \code{"r"} above the engine's
#'     size limit runs as \code{"s"}. \code{NA} when the step produced no
#'     matrix. \code{\link{ferx_covariance}} replays the fit's request and
#'     refreshes this field; \code{\link{ferx_save_fit}} keeps it.}
#'   \item{bic_inputs}{Named list of the free-parameter tally by Delattre
#'     class - \code{n_obs}, \code{theta_random}, \code{theta_fixed},
#'     \code{omega}, \code{kappa}, \code{sigma}, \code{sigma_random} - which
#'     \code{\link{ferx_bic}} turns into the mixed / IIV / random BIC variants.
#'     The five counts sum to \code{n_parameters}.}
#'   \item{left_init}{The outer optimizer's own verdict on whether it left the
#'     initial estimates: \code{TRUE}, \code{FALSE}, or \code{NA} when the
#'     method recorded none.}
#'   \item{stationary_start}{\code{TRUE} when a fit that did not leave its
#'     start was restarted from a perturbation of it and converged back to the
#'     same objective: a warm start at an optimum (a bootstrap replicate, a
#'     refit from earlier estimates), not a stall. \code{FALSE} otherwise,
#'     including for SAEM, IMP, Bayes and VI, which run no such restart
#'     (ferx-core #2506).}
#'   \item{stalled_at_init}{\code{TRUE} when no free parameter moved more than
#'     1\% of its initial value, \code{NA} when the fit carries nothing to
#'     judge by. Prefers \code{left_init} to comparing estimates, and is
#'     \code{FALSE} when \code{stationary_start} is \code{TRUE}.}
#'   \item{estimate_near_boundary}{\code{TRUE} when a theta is pinned to a
#'     declared bound - the predicate \code{\link{ferx_bootstrap}} applies as
#'     \code{skip_estimate_near_boundary}.}
#'   \item{max_abs_correlation}{Largest absolute off-diagonal of
#'     \code{cor_matrix}, the natural theta / OMEGA / SIGMA scale, held
#'     coordinates left out (ferx-core #3605).
#'     \code{NA} without a covariance matrix carrying two or more free
#'     parameters, and when \code{cor_matrix} is \code{NULL}. See
#'     \code{\link{check_strictness}}.}
#'   \item{residual_correlations}{Data frame of the fitted \code{block_sigma}
#'     residual correlations, or \code{NULL} when the model declares none.
#'     Columns \code{sigma_i} / \code{sigma_j} (1-based indices into
#'     \code{sigma}), \code{name} (the \code{EPS_A ~ EPS_B} label used in the
#'     covariance matrix), \code{rho}, \code{fixed}, and \code{se}
#'     (\code{NA} without a covariance step). A plain \code{block_sigma}
#'     estimates \code{rho}; a \code{block_sigma ... FIX} holds it at the
#'     declared value, with \code{fixed = TRUE} and \code{se = NA}, since a
#'     held parameter has no standard error, as in \code{estimates}.}
#'   \item{omega_is_diagonal}{\code{TRUE} when the OMEGA block the fit was
#'     estimated under is diagonal, \code{FALSE} for a \code{block_omega}
#'     model, \code{NA} when the engine recorded no layout. Says how the
#'     covariance matrix packs its OMEGA entries, so a reader can undo the
#'     Cholesky parameterisation before reading correlations off it.}
#'   \item{kappa_is_diagonal}{The same flag for the IOV (KAPPA) block;
#'     \code{NA} when the model declares no IOV.}
#'   \item{shrinkage_eta}{Numeric vector of ETA shrinkage per random effect
#'     (\code{1 - SD(eta_hat_k) / sqrt(omega_kk)}). \code{NA} when
#'     \code{omega_kk = 0} or fewer than 2 subjects. Named like the rows of
#'     \code{omega}.}
#'   \item{shrinkage_eps}{EPS shrinkage: \code{1 - SD(IWRES)}. \code{NA} when
#'     fewer than 2 valid residuals.}
#'   \item{dw_statistic}{Pooled Durbin-Watson statistic for IWRES over pairs
#'     of consecutive rows of one subject, taken within each series: a
#'     subject's rows are split at parallel occasions (study arms, level
#'     cells) and, under a \code{correlation ... by} line, at each residual
#'     block, but not at occasions that follow one another in time.
#'     Occasions come from an IOV column, an \code{iov_occasion} rule, or a
#'     nested model's innermost level cell; parallel ones restart the clock,
#'     while sequential ones (dosing intervals, study periods) stay one
#'     series, so a design with one observation per occasion has a
#'     statistic (ferx-core #2829). The denominator is
#'     pair-normalised, so independent residuals give 2 however short the
#'     series (ferx-core #2798); values from earlier versions of ferx are
#'     not comparable. 2.0 = no autocorrelation; < 1.5 = positive autocorrelation
#'     (possible missing dynamics); > 2.5 = negative autocorrelation (possible
#'     over-parameterisation). \code{NA} when no such pair has two valid IWRES
#'     values.}
#'   \item{iwres_lag1_r}{Pooled lag-1 Pearson correlation of IWRES over the
#'     same pairs as \code{dw_statistic}. Positive values indicate
#'     under-fitting, negative values indicate over-fitting. \code{NA} when
#'     insufficient observations.}
#'   \item{wall_time_secs}{Total wall-clock time for the fit in seconds.}
#'   \item{covariance_wall_time_secs}{Wall-clock seconds spent in the
#'     covariance step. On a fresh fit it is part of \code{wall_time_secs}.
#'     \code{0} when the step did not run, or when the fit was loaded from a
#'     \code{.fitrx} bundle written before the field existed. On a fit with a
#'     \code{profile}d theta level block it includes the re-solve of the
#'     levels at the estimates, also when that re-solve fails the step.
#'     \code{\link{ferx_covariance}} replaces it with its own step's time and
#'     leaves \code{wall_time_secs} alone, so after that call it can exceed
#'     \code{wall_time_secs}.}
#'   \item{model_name}{Model name declared in the \code{.ferx} file by a
#'     top-level \code{model <name>} line (outside any \code{[block]}, e.g.
#'     \code{model warfarin_pk}); the name is a single word. There is no
#'     \code{[model]} block - the engine reads the bare line. Falls back to
#'     the model file's basename (without extension) when the file declares
#'     no name, which is what every bundled example does.}
#'   \item{data_name}{Dataset name, derived as the basename of the \code{data}
#'     path with its extension stripped.}
#'   \item{gradient}{The inner-loop gradient method as requested by the
#'     caller (usually \code{"auto"} or \code{"fd"}). The
#'     \emph{resolved} method may differ - see \code{gradient_used} and the
#'     \code{gradient} argument.}
#'   \item{gradient_used}{The inner-loop gradient method the engine actually
#'     used: \code{"analytic"}, \code{"fd"}, or \code{"N/A"} (derivative-free /
#'     sampling step). When the compiled derivative plans of some subjects
#'     failed (\code{W_PLAN_FD_FALLBACK}) and only those fell back to finite
#'     differences, the engine's mixed label naming both counts (for example
#'     \code{"analytic x38, FD x2"}, with a multiplication sign) is passed
#'     through unchanged. When \code{gradient = "auto"} this records which
#'     branch resolved at fit time. \code{NA} on older engine binaries that
#'     did not populate this field.}
#'   \item{gradient_method_inner}{Engine label for the inner-loop gradient
#'     method. Prefer \code{gradient_used} for display.}
#'   \item{gradient_method_outer}{Engine label for the population-level
#'     optimizer's gradient method.}
#'   \item{ferx_version}{ferx-core library version string.}
#'   \item{bundle}{The fit's \code{.fitrx} bundle as a raw vector, as ferx-core
#'   serialized it. These bytes are the fit: \code{\link{ferx_save_fit}} writes
#'   them, and \code{\link{ferx_covariance}}, \code{\link{ferx_sir}} and
#'   \code{\link{ferx_calc_npde}} read them and return a new fit with new ones,
#'   so a change made to the list by hand reaches none of these.
#'   \code{ferx_load_fit()} sets it to the file's bytes. Roughly doubles the size
#'   of a fit saved with \code{saveRDS()}.}
#'   \item{model_text}{Verbatim content of the \code{.ferx} model file as a
#'     character string. \code{NULL} for in-memory fits that were never
#'     associated with a file, or for fits produced by older engine versions.
#'     Used by \code{\link{ferx_runlog}}.}
#'   \item{theta_init}{Numeric vector of initial theta values as supplied to
#'     the optimizer, parallel to \code{theta} and \code{theta_names}.
#'     Empty for in-memory fits and older \code{.fitrx} bundles.}
#'   \item{omega_init}{Initial omega variance matrix, same layout as
#'     \code{omega}. A zero matrix for in-memory fits and older bundles.}
#'   \item{omega_init_dim}{Number of rows/columns of \code{omega_init}.}
#'   \item{sigma_init}{Numeric vector of initial sigma values, parallel to
#'     \code{sigma} and \code{sigma_names}.}
#'   \item{obs_time_range}{Length-2 numeric vector \code{c(min_time, max_time)}
#'     across all observation records, or \code{NULL} when there are no
#'     observations. Used by \code{\link{ferx_runlog}} for the data-summary
#'     header.}
#'   \item{final_gradient}{Numeric vector containing the gradient of the
#'     objective function at the best-OFV parameter point (packed space:
#'     log-theta, Cholesky-omega, log-sigma). For a gradient-based NLopt
#'     optimizer, trust-region or Gauss-Newton it is the optimizer's own
#'     gradient. For a derivative-free NLopt run (BOBYQA, which
#'     \code{optimizer = "auto"} picks for ODE models) it is computed after
#'     the fit at the reported estimates, so \code{converged} can be checked
#'     there too (ferx-core #1380): the exact gradient when the model can use
#'     the analytic outer gradient, otherwise a central finite difference.
#'     \code{final_gradient_source} says which. That costs one extra gradient;
#'     \code{report_final_gradient = false} in \code{[fit_options]} turns it
#'     off. \code{NULL} for the built-in BFGS and for SAEM. Use
#'     \code{\link{ferx_runlog}} to interpret with a convergence threshold.}
#'   \item{final_gradient_source}{Character scalar saying where
#'     \code{final_gradient} came from: \code{"optimizer"} (the optimizer's own
#'     gradient, evaluated during the fit), \code{"analytic"} (the exact
#'     gradient, computed after a derivative-free fit) or
#'     \code{"finite_difference"} (a central difference, computed after a
#'     derivative-free fit the analytic gradient does not cover). \code{NULL}
#'     exactly when \code{final_gradient} is \code{NULL} (ferx-core #997).}
#'   \item{optimizer_label}{Human-readable label for the outer optimizer used
#'     (e.g. \code{"LBFGS"}, \code{"BOBYQA"}). Mirrors the \code{optimizer}
#'     enum value from ferx-core. Used by \code{\link{ferx_runlog}}.}
#'   \item{n_starts}{Integer. Number of multi-start runs attempted. 1 for
#'     single-start fits.}
#'   \item{multi_start_seed}{Numeric scalar (or \code{NULL}) giving the random
#'     seed used for multi-start parameter perturbation.}
#'   \item{saem_seed}{Numeric scalar (or \code{NULL}) giving the SAEM
#'     stochastic seed. \code{NULL} for non-SAEM methods.}
#'   \item{sir_seed_used}{Numeric scalar giving the seed SIR resampled with:
#'     \code{sir_seed}, or the built-in default 12345 when \code{sir_seed} was
#'     unset. \code{NA} when SIR did not run, even if a \code{sir_seed} was
#'     given. \code{\link{ferx_sir}} sets it to the seed of its own run.}
#'   \item{iov_occasion}{Character string giving the IOV occasion rule the fit
#'     derived its occasions with, in the spelling
#'     \code{settings = list(iov_occasion = ...)} takes: \code{"column"},
#'     \code{"dose"} or \code{"time(24, 48)"}. Every fit records one;
#'     \code{"column"} (occasions from \code{iov_column}, or none) is the
#'     default, also for a model without IOV. \code{NULL} only on a fit
#'     loaded from a \code{.fitrx} bundle saved before ferx-core recorded the
#'     rule. \code{\link{ferx_sir}} and \code{\link{ferx_covariance}} derive
#'     the occasions with it, and \code{\link{ferx_save_fit}} keeps it.}
#'   \item{reader_settings, population_fingerprint}{Character strings holding
#'     the engine's JSON record of how the fit read its data (the model
#'     file's \code{[data_selection]} with \code{ignore}, \code{accept},
#'     \code{ignore_ids} and \code{settings = list(iov_column = ...)}
#'     merged in) and a fingerprint of the population it read (about 270
#'     bytes per subject). Opaque: compared by the engine, not meant to be
#'     read; \code{exclusions} is the readable record of what was dropped.
#'     \code{\link{ferx_covariance}}, \code{\link{ferx_sir}} and
#'     \code{\link{ferx_calc_npde}} re-read the fit's own rows with them,
#'     and \code{\link{ferx_save_fit}} keeps both. \code{NULL} on a fit made
#'     before they were recorded; \code{reader_settings} is also \code{NULL}
#'     on a search's final fit, which carries the fingerprint alone.}
#'   \item{scoring_settings}{Named list of the inner-loop and ODE settings
#'     the stage that produced the estimates scored the objective under:
#'     \code{inner_maxiter}, \code{inner_tol} (as the stage ran it, after the
#'     tightening ferx applies for LTBS and quadrature), \code{inner_restarts},
#'     \code{inner_screen}, \code{inner_twin_seed}, \code{inner_kick}, \code{mu_referencing}, \code{n_agq}, \code{inner_optimizer},
#'     \code{ebe_warm_start}, \code{ode_reltol}, \code{ode_abstol},
#'     \code{ode_max_steps}, \code{ode_method}, \code{ode_stiff_abort_after}
#'     (\code{NA} when off), \code{ode_auto_switch},
#'     \code{gradient_method} (the gradient route the fit took, \code{"auto"}
#'     or \code{"fd"}), and \code{nn_l2_lambda} / \code{nn_smooth_lambda}
#'     (the \code{[covariate_nn]} penalty strengths the objective carried,
#'     ferx-core#1352; a recorded one is kept by \code{ferx_covariance()}
#'     whatever its arguments, \code{NA} when unrecorded), with the values
#'     \code{[fit_options]} spells.
#'     \code{\link{ferx_covariance}} scores under them, and
#'     \code{\link{ferx_save_fit}} keeps them. \code{NULL} when the engine
#'     recorded none, and on a fit saved before they were recorded; a record
#'     saved before \code{gradient_method} was recorded reads it as
#'     \code{"auto"}, one before \code{inner_restarts} was recorded as
#'     the default, \code{1}, and one saved before \code{inner_screen} was
#'     recorded reads it as \code{0}, the screen that fit did not run (and
#'     one before \code{inner_twin_seed} was recorded as \code{FALSE}, and
#'     one before \code{inner_kick} was recorded as \code{"false"}, the
#'     kicks that fit did not run, not today's default \code{"auto"}). A
#'     record that names a setting this ferx does not know (one written by a
#'     newer ferx-core) is refused by name; set it to \code{NULL} to use the
#'     fit as one that records none.}
#'   \item{sir_settings}{Named list of the settings the fit's SIR ran under:
#'     \code{samples}, \code{resamples}, \code{seed} (resolved: 12345 when
#'     \code{sir_seed} was unset), \code{df}, \code{scale},
#'     \code{keep_samples}, \code{keep_diagnostics}, and \code{scoring},
#'     the inner-loop and ODE
#'     settings each draw was scored with, shaped as
#'     \code{scoring_settings}. \code{\link{ferx_sir}} repeats this SIR by
#'     default and records its own run here; \code{\link{ferx_save_fit}}
#'     keeps it. \code{NULL} when SIR did not run.}
#'   \item{packed_estimate}{Numeric vector: the optimizer's estimate on its
#'     packed scale (FOCE, FOCEI, Laplace and Gauss-Newton fits; \code{NULL}
#'     otherwise). \code{\link{ferx_covariance}} starts from it, which makes
#'     its result \code{identical()} to the inline covariance step. Ignored
#'     once it no longer unpacks to the fit's estimates.
#'     \code{\link{ferx_save_fit}} keeps it bit for bit; \code{NULL} on a fit
#'     loaded from a bundle saved before it was recorded.}
#'   \item{mixture_overrides}{Numeric vector: a \code{[mixture]} fit's fitted
#'     per-class overrides, one class variance per \code{omega(k)} override
#'     and then one class sigma per \code{sigma(k)} override, in declaration
#'     order (every estimator, SAEM included); \code{NULL} for a model without
#'     overrides. Named \code{<base> (class <k>)}, as
#'     \code{mixture_override_params} labels each one.
#'     \code{\link{ferx_sir}} and \code{\link{ferx_covariance}}
#'     rebuild the per-class matrices from it. \code{\link{ferx_save_fit}}
#'     keeps it bit for bit;
#'     \code{NULL} on a fit loaded from a bundle saved before it was
#'     recorded.}
#'   \item{se_mixture_overrides}{Numeric vector: the standard errors of
#'     \code{mixture_overrides}, parallel to it, named like it and on its
#'     scales (a class variance, a class sigma; ferx-core #2833). The engine's
#'     \code{0} for an override that is \code{FIX} or held at a bound (see
#'     \code{held_at_bound}); \code{fit$estimates} and \code{print()} show
#'     those as \code{NA} / \code{---} / \code{N/A}. \code{NULL} without an
#'     override or a covariance matrix, and on a fit loaded from a bundle
#'     saved before it was recorded. \code{\link{ferx_covariance}} on such a
#'     fit fills it, unnamed: the bundle still names no override (see
#'     \code{mixture_override_params}).}
#'   \item{mixture_override_params}{Data frame naming each entry of
#'     \code{mixture_overrides}, one row each and in its order (ferx-core
#'     #2833): \code{parameter} (\code{<base> (class <k>)}, the label
#'     \code{cov_matrix} and \code{held_at_bound} use), \code{kind}
#'     (\code{"omega"} or \code{"sigma"}), \code{index} (1-based, of the base
#'     parameter it overrides within its family), \code{class} (1-based) and
#'     \code{fixed} (\code{TRUE} for a \code{FIX} override, or a sigma
#'     override SAEM held at its initial value). Zero rows for a model
#'     without overrides and on a fit loaded from a bundle saved before it
#'     was recorded, whose overrides then have no rows in
#'     \code{fit$estimates} or \code{print()}, also after
#'     \code{\link{ferx_covariance}} or \code{\link{ferx_sir}}; refit to get
#'     them.}
#'   \item{starts}{Data frame with one row per start of a multi-start fit
#'     (\code{n_starts > 1}), in start order (ferx-core #2867); zero rows for
#'     a single-start fit. Columns: \code{start} (the engine's index;
#'     \code{0} is the model file's own initial values, as the
#'     \code{Multi-start:} line \code{print()} shows numbers the starts),
#'     \code{ofv}, \code{penalized} (\code{TRUE} when the start was ranked on
#'     \code{objective}, its OFV plus an active \code{nn_l2} /
#'     \code{nn_smooth} penalty), \code{objective}, \code{converged},
#'     \code{status} (\code{"converged"}, \code{"converged_with_issues"} or
#'     \code{"not_converged"}), \code{status_reasons} (list column),
#'     \code{n_iterations}, \code{wall_time_secs} (this start alone; the
#'     starts run in parallel, so these do not add up to the fit's),
#'     \code{theta} (list column, the start's final theta named as
#'     \code{theta}), \code{selected} (\code{TRUE} on the start the fit
#'     returned), \code{error} and \code{error_code} (a start that failed
#'     before it returned a result; its \code{ofv}, \code{status} and
#'     \code{theta} are then empty). Kept by \code{\link{ferx_save_fit}}.}
#'   \item{imp_seed}{Numeric scalar (or \code{NULL}) giving the importance
#'     sampling seed. \code{NULL} when IS was not run.}
#'   \item{bloq_method_label}{Character string describing the LOQ-censoring
#'     handling method used (\code{"m3"}, \code{"drop"}, etc.).}
#'   \item{outer_maxiter}{Integer. The \code{maxiter} budget passed to the
#'     outer optimizer: objective evaluations on the NLopt optimizers,
#'     iterations on \code{"trust_region"} and Gauss-Newton (see
#'     \code{maxiter} under \code{settings} above).}
#'   \item{outer_gtol}{Numeric. Gradient tolerance passed to the outer
#'     optimizer. \code{NA} for derivative-free optimizers.}
#'   \item{inits_from_nca}{Character string giving the NCA initialisation
#'     method used (\code{"nca"}, \code{"nca_sweep"}, or \code{"nca_ebe"}),
#'     or \code{NULL} when model-file initial values were used directly.}
#'   \item{covariate_names}{Character vector of non-standard column names
#'     present in the dataset (beyond \code{ID}, \code{TIME}, \code{DV},
#'     \code{EVID}, \code{AMT}, \code{CMT}, \code{RATE}, \code{MDV},
#'     \code{II}, \code{SS}, \code{CENS}, \code{OCC}). Empty when no
#'     covariates are present. Contains only non-standard covariate columns;
#'     see \code{input_columns} for the complete ordered column list.}
#'   \item{input_columns}{Character vector of all column headers from the
#'     data CSV in file order, analogous to NONMEM \code{$INPUT}. Includes
#'     both standard columns (\code{ID}, \code{TIME}, \code{DV}, etc.) and
#'     any covariate columns. Empty for in-memory fits that never read a file
#'     and absent after a \code{\link{ferx_save_fit}}/\code{\link{ferx_load_fit}}
#'     round-trip on older bundles. Use this field (not \code{covariate_names})
#'     when you need the complete ordered column list.}
#'   \item{cov_matrix}{Full parameter covariance matrix as a named numeric
#'     matrix (params ? params). Row/column names use declared variable names
#'     (\code{"TVCL"}, \code{"ETA_CL"}, \code{"EPS_PROP"}); fallback is
#'     \code{"OMEGA(1,1)"} / \code{"SIGMA(1)"}. Rows follow the engine's
#'     packing order: thetas, omega, sigma, then the IOV kappas
#'     (\code{"KAPPA_CL"}), the \code{[mixture]} per-class overrides
#'     (\code{"ETA_CL (class 2)"}) and the \code{block_sigma} correlations.
#'     Every variance is the bare name, in a block omega or block kappa too
#'     (\code{"ETA_CL"}); a covariance is named \code{"ROW ~ COL"}
#'     (\code{"ETA_V ~ ETA_CL"}), the spelling of the \code{block_sigma}
#'     correlations (\code{"ADD_ERR ~ PROP_ERR"}). \code{NULL} when covariance
#'     step was not run or failed. See \code{cor_matrix} for the derived
#'     correlation matrix.}
#'   \item{cov_fixed}{Logical vector, one entry per row of
#'     \code{cov_matrix} and named like them: \code{TRUE} for a coordinate the
#'     engine held rather than estimated - a parameter declared \code{FIX}, a
#'     theta the engine held because it had no effect on the objective (see
#'     \code{theta_fixed}), a structural-zero covariance of a mixed block
#'     omega, or a parameter collapsed onto the internal guard that the
#'     covariance step held (see \code{held_at_bound}). Such a row and
#'     column of \code{cov_matrix} are all zero; one that is not is reported
#'     with a warning. \code{NULL} when
#'     \code{cov_matrix} is \code{NULL}, and on a fit reloaded from a bundle
#'     written before this field existed.}
#'   \item{cor_matrix}{Correlation matrix of the estimates, same dimnames as
#'     \code{cov_matrix}, computed by the engine on the natural scale
#'     (ferx-core #3605): a block omega or block kappa is read as its
#'     variances and covariances, as NONMEM's \code{.cor} file reports them,
#'     not as the packed Cholesky factor \code{cov_matrix} holds it in. Its
#'     largest absolute off-diagonal is \code{max_abs_correlation}. A
#'     correlation close to \eqn{\pm 1} between two parameters
#'     flags a structural identifiability problem in the model. The row and
#'     column of a held coordinate (see \code{cov_fixed}) are
#'     \code{NA}: it has no variance to correlate. A non-positive variance on
#'     an estimated parameter gives \code{NA} too, with a warning naming it.
#'     \code{NULL} when \code{cov_matrix} is \code{NULL}, and when the engine
#'     cannot put a block omega or kappa on the natural scale: the fit does
#'     not record the block layout (a bundle from an older engine), the
#'     block is not positive definite, or it does not fit the covariance
#'     matrix. \code{max_abs_correlation} is then \code{NA}.}
#'   \item{estimates}{Tidy data frame of all estimated parameters (theta,
#'     omega diagonal, sigma, - for IOV models - kappa diagonal, and - for a
#'     \code{[mixture]} model with \code{omega(k)} / \code{sigma(k)}
#'     overrides - one row per override), with
#'     columns \code{param}, \code{transform}, \code{estimate}, \code{fixed},
#'     \code{se}, \code{rse_pct}, \code{lower_95}, \code{upper_95},
#'     \code{estimate_natural}, \code{lower_95_natural},
#'     \code{upper_95_natural}, \code{init_as_sd}, \code{weight},
#'     \code{scale}, \code{level}, \code{class}. An override row comes last,
#'     is named \code{<base> (class <k>)} (\code{"ETA_CL (class 2)"}) and
#'     carries its 1-based class in \code{class}, which is \code{NA} on
#'     every other row; an omega override reports the class variance on its
#'     base ETA's \code{scale}, a sigma override the class sigma under its
#'     base's \code{transform}, and its \code{se} is \code{NA} when it is
#'     \code{FIX} or held at a bound (see \code{held_at_bound}), while the
#'     base parameter keeps its own (ferx-core #2833). \code{fixed} is \code{TRUE} for a parameter the fit held
#'     (from \code{theta_fixed} / \code{omega_fixed} / \code{sigma_fixed} /
#'     \code{kappa_fixed}); its \code{se}, \code{rse_pct} and intervals are
#'     \code{NA}, since a held parameter has no standard error, and
#'     \code{print()} labels it \code{NAME [FIX]} with its SE as \code{---}, as
#'     ferx-core's console does. A fit without those flags
#'     (saved before they existed) has \code{fixed = FALSE} throughout.
#'     \code{scale} is the scale an omega or kappa row's random
#'     effect enters on (see \code{eta_param_types} and
#'     \code{kappa_param_types}), \code{NA} on theta and sigma rows and on an
#'     omega or kappa row with no recorded scale, on a live fit and a loaded
#'     one alike. \code{transform} stays
#'     \code{"variance"} on those rows. SE-derived columns, the natural-scale
#'     intervals among them, are \code{NA} when not applicable or when the
#'     covariance step was not run or failed; \code{estimate_natural} needs no
#'     standard error and is reported for every \code{"log"},
#'     \code{"logit"} and \code{"logit_probability"} theta, held or free.
#'     \code{lower_95}/\code{upper_95} are always
#'     the symmetric Wald interval on the scale \code{estimate} is reported on,
#'     \code{estimate +/- 1.96 * se}. Omega and kappa rows (and their
#'     \code{[mixture]} class overrides) report a variance, so this is the
#'     symmetric interval the tools used around NONMEM put on an
#'     \code{$OMEGA} variance. Sigma rows (and sigma overrides) report an SD
#'     (see \code{sigma}), so their interval is symmetric on the SD, not on
#'     NONMEM's \code{$SIGMA} variance (see \code{se_sigma} to convert).
#'     Neither is bounded below: \code{lower_95} is negative whenever
#'     \code{se > estimate / 1.96}, that is \code{rse_pct} above about 51
#'     percent (\eqn{100 / 1.96}), although a
#'     variance or an SD cannot be. A negative bound is not an error; it says
#'     the parameter is poorly determined by the data. For an omega or kappa
#'     it is not a test of whether the ETA or KAPPA is needed: compare the fit
#'     with one without it (a likelihood-ratio test). The variance then sits
#'     on its boundary of 0, so the plain chi-squared(1) cut-off of 3.84 is
#'     conservative (the boundary cut-off at 5 percent is 2.71), and dropping
#'     an ETA from a block also drops its covariances. Whether these rows move
#'     to a log-scale interval is open in ferx-core #3239.
#'     For \code{"log"} and \code{"logit"} thetas the natural-scale columns
#'     back-transform that estimate and interval. A
#'     \code{"logit_probability"} theta is reported already on \eqn{(0, 1)}, so
#'     \code{estimate_natural} equals \code{estimate}; its natural-scale
#'     interval is instead formed on the logit scale - the standard error is
#'     carried there by the delta method, \eqn{se / (p (1 - p))} - and brought
#'     back through \code{inv_logit}, so it is asymmetric and always inside
#'     \eqn{(0, 1)}, unlike \code{lower_95}/\code{upper_95}, which on a
#'     probability need not be. It is the same interval the identical model
#'     declared on a \code{"logit"} theta reports.
#'     \code{weight} carries the sample-size
#'     weight expression of a weighted kappa row (see \code{kappa_weights})
#'     and is \code{NA} on every other row; on such a row \code{estimate} is
#'     the \emph{unweighted} variance, so the between-occasion SD at a weight
#'     \code{W} is \code{sqrt(estimate / W)}, not \code{sqrt(estimate)}.
#'     \code{level} is the level a kappa row is drawn at on a model with
#'     nested levels (see \code{kappa_levels}; \code{print()} shows it as
#'     \code{K_ST at STUDY}) and \code{NA} on every other row and model, so
#'     \code{param} stays the bare declared name. \code{cor_matrix} and
#'     \code{sir_ci_kappa} are likewise labelled by the bare name.
#'     Row names are the parameter names, so \code{fit$estimates["TVCL", ]}
#'     works; a name declared in more than one block is qualified by that block
#'     (\code{"CL.theta"} / \code{"CL.omega"}), so no bare name silently
#'     addresses one of a colliding pair. Use \code{\link{ferx_coef}} /
#'     \code{\link{ferx_se}} to have an unknown or ambiguous name error rather
#'     than return \code{NA}. A parameter declared \code{FIX} carries
#'     \code{NA} in \code{se} and \code{rse_pct}, with \code{fixed = TRUE}.}
#'   \item{eta_cov}{Data frame of Pearson correlations between each ETA and
#'     each constant-per-subject numeric covariate in the dataset, with
#'     columns \code{eta}, \code{covariate}, \code{r}, \code{p_val},
#'     \code{flag}, sorted by descending \code{|r|}. \code{NULL} when the
#'     model declares no etas, the dataset has no usable numeric covariates,
#'     or the data file can no longer be read from \code{data_path}.}
#'   \item{data_source}{For a fit whose \code{data} was a data.frame: the
#'     text of the CSV the engine read (the file at \code{data_path}, in the
#'     session's temporary directory). The steps that re-read the data write
#'     it back when that file is gone. Also set on such a fit after a
#'     \code{\link{ferx_save_fit}} / \code{\link{ferx_load_fit}} round trip.
#'     \code{NULL} for a fit of a CSV path, bundled data or not.}
#'   \item{eigenvalues}{Numeric vector of eigenvalues of the correlation matrix
#'     of estimated (non-fixed) parameters, sorted descending. Computed by the
#'     Rust backend. \code{NULL} when the covariance step was not run, failed,
#'     or fewer than two free parameters exist.}
#'   \item{condition_number}{Ratio of the largest to smallest eigenvalue of the
#'     correlation matrix of estimated parameters. Values above 1000 are flagged
#'     as potentially ill-conditioned and also appear in \code{warnings}.
#'     \code{Inf} when the smallest eigenvalue is non-positive. \code{NULL}
#'     when \code{eigenvalues} is \code{NULL}.}
#'   \item{eta_normality}{Data frame with Shapiro-Wilk normality test for
#'     each ETA: columns \code{eta}, \code{W}, \code{p_val}, \code{flag}.
#'     A \code{[!]} flag appears when \code{p < 0.05}. \code{NULL} only
#'     when \code{ebe_etas} is missing or has no eta columns. When an ETA
#'     has fewer than 3 finite values (e.g. tiny populations or fixed
#'     etas), its row is still returned but \code{W} and \code{p_val} are
#'     \code{NA}.}
#'   \item{omega_iov}{IOV variance matrix for kappa parameters (\code{NULL} if no IOV).}
#'   \item{kappa_names}{Names of kappa (IOV) parameters (\code{NULL} if no IOV).}
#'   \item{kappa_fixed}{Logical FIX flag per kappa, parallel to
#'     \code{kappa_names}; empty when the model has no IOV.}
#'   \item{se_kappa}{Standard errors of the kappa variances, one per kappa
#'     named by \code{kappa_names} - the diagonal only, for a
#'     \code{block_kappa} too (off-diagonal kappa SEs are not reported).
#'     \code{NULL} if covariance step not run or no IOV.}
#'   \item{model_structure}{Named list returned by the Rust engine, derived
#'     from the parsed \code{CompiledModel} so it reflects exactly what
#'     ferx-core ran. Fields: \code{theta_names} (character vector of
#'     population parameter names), \code{model_type} (short label such as
#'     \code{"1-cpt oral"}, \code{"ODE"}, or \code{"compartment-free"};
#'     \code{"none (<endpoints>)"}, e.g. \code{"none (binary_model)"}, for an
#'     endpoint-only model with no structural model; or
#'     \code{NULL} when the structural form is not one of the known
#'     analytical PK families), \code{iiv}
#'     (eta names, from the \code{omega} and \code{block_omega} declarations
#'     alike), \code{iov} (kappa names, likewise), \code{iov_weights}
#'     (sample-size weight expressions, one entry per name in \code{iov} and
#'     present only when some kappa declares
#'     \code{weight = }), \code{residual} (error type string; absent for an
#'     endpoint-only model, which has no residual error). Use
#'     \code{\link{ferx_model_inspect}} to view this before or after
#'     fitting.}
#'   \item{shrinkage_kappa}{Named numeric vector of pooled shrinkage values for
#'     kappa EBEs (one entry per kappa parameter), over the occasions an
#'     observation informs. \code{NULL} when the model has no IOV.}
#'   \item{shrinkage_kappa_by_occ}{Data frame with column \code{occ} (1-based
#'     occasion index) and one numeric column per kappa parameter giving the
#'     shrinkage at each occasion. Use this for per-occasion IOV diagnostics.
#'     A cell is \code{NaN} when no observation informs that occasion (for
#'     example one only \code{EVID=2} rows carry); \code{print()} leaves it
#'     out. \code{NULL} when the model has no IOV.}
#'   \item{ebe_kappas}{Data frame with columns \code{ID}, \code{OCC}, and one
#'     column per kappa parameter containing per-subject per-occasion kappa
#'     EBEs. \code{ID} carries the original subject identifier (matching
#'     \code{sdtab}); \code{OCC} is the engine's label for the occasion each
#'     kappa belongs to: the occasion column's value, or the label an
#'     \code{iov_occasion} rule derives. A subject's observation occasions
#'     come first, then any occasion with no observations (a dose-only one).
#'     A fit saved before ferx-core #3424 recorded no labels: \code{OCC}
#'     then takes the observation-occasion labels from the fit's data and is
#'     \code{NA} for any other occasion, or on every row when the bundle
#'     holds no data. \code{NULL} when no IOV. On a model with nested levels each
#'     row is one cell (an arm of a study), carrying every kappa that cell
#'     reads, so a study kappa repeats on each of its arms; see
#'     \code{ebe_kappas_by_level} for each estimate once.}
#'   \item{kappa_levels}{Named character vector, parallel to
#'     \code{kappa_names}: the level each kappa is drawn at on a model with
#'     nested levels (\code{kappa K_ST ~ 0.04 at STUDY} gives \code{"STUDY"}).
#'     \code{print()} labels the kappa rows and their shrinkage
#'     \code{K_ST at STUDY}, and \code{shrinkage_kappa} is then pooled over the
#'     groups of the kappa's own level. \code{NULL} on every other model, a
#'     single \code{level} included.}
#'   \item{ebe_kappas_by_level}{Named list, one data frame per level of a
#'     model with nested levels, outermost first: columns \code{ID} (the
#'     subject), \code{GROUP} (1-based, the subject's groups of that level in
#'     the order their first record appears), the data columns that label the
#'     group (\code{STUDY}, \code{ARM}: under nesting by key a group is named by
#'     its whole label path) and one column per kappa at that level, each
#'     group's estimate once. The \code{sdtab} carries one column per kappa
#'     with the estimate of the row's own group. \code{NULL} on every other
#'     model.}
#'   \item{vi}{The variational-inference result of a \code{method = vi} fit,
#'     \code{NULL} for every other method. A list: \code{neg_two_elbo}
#'     (-2 x ELBO, a bound rather than an OFV) and its halves
#'     \code{data_term} and \code{kl_term}; \code{n_iterations},
#'     \code{converged}, \code{family}, \code{n_mc_samples}, \code{kl} and
#'     \code{n_kl_fallback_subjects}; \code{elbo_trace} and
#'     \code{objective_trace} (the objective the optimizer minimized, equal to
#'     \code{elbo_trace} unless covariate-NN regularization is active);
#'     \code{eta_means}, a data frame of each subject's posterior means
#'     (\code{ID} plus one column per eta); \code{eta_covs}, a list of
#'     per-subject posterior covariance matrices named by subject, with the
#'     eta names as dimnames; \code{kappa_means}, a list named by subject of
#'     occasion-by-kappa matrices of the IOV posterior means (no rows without
#'     IOV); \code{n_fd_subjects}; \code{elbo_tightness_ratio}; and
#'     \code{superseded_by}, the later estimating stage that moved the
#'     estimates after VI, or \code{NA}. \code{elbo_tightness_ratio} measures
#'     how loose the bound is (1 is ideal, single digits are unremarkable);
#'     above 25 the engine reports the fit unconverged in a bad basin.
#'     Unless \code{superseded_by} is set, \code{ebe_etas}, the sdtab ETA
#'     columns and \code{shrinkage_eta} are computed from the posterior means
#'     \code{eta_means}, not from conditional modes (a trailing
#'     \code{agq_eval_only} / \code{imp_eval_only} readout keeps them).
#'     \code{print()} and \code{summary()} show a VI block with
#'     \code{neg_two_elbo}, convergence, the family and the tightness ratio,
#'     and say why \code{ofv} is \code{NaN}; \code{ferx_bic()} gives
#'     \code{NA} for such a fit. \code{ferx_save_fit()} /
#'     \code{ferx_load_fit()} carry it in the bundle's \code{vi} section, the
#'     layout ferx-core itself uses.}
#'   \item{omega_param_corr}{Parameter-level correlation matrix for block omega.
#'     The formula for each pair is chosen from the two ETAs' reported types
#'     (\code{eta_param_types}, the \code{scale} of the OMEGA rows of
#'     \code{estimates}): log-normal x log-normal uses
#'     the bivariate log-normal formula; log-normal (i) x additive (j) uses
#'     \code{omega_ij / sqrt(omega_jj * (exp(omega_ii) - 1))}; additive x
#'     additive is the eta-level correlation; any pair with a logit,
#'     logit_probability, custom or unknown type is the eta-level correlation,
#'     with a warning. See "Parameter-level correlation in output" in
#'     ferx-core's \code{docs/model-file/parameters.qmd}.
#'     \code{NULL} when omega is diagonal (no off-diagonal elements to report).
#'     Its dimnames are those of \code{omega}.}
#'   \item{omega_iov_param_corr}{Same as \code{omega_param_corr} but for the
#'     IOV kappa block, with the dimnames of \code{omega_iov}, the types
#'     taken from \code{kappa_param_types}. \code{NULL}
#'     when kappa is diagonal or absent.}
#'   \item{eta_names}{Character vector of ETA parameter names as declared in the
#'     model file (e.g. \code{"ETA_CL"}, \code{"ETA_V"}). Used to label OMEGA
#'     rows in \code{fit$estimates} and \code{print.ferx_fit()}.}
#'   \item{eta_log_transformed}{Logical vector of length \code{n_eta}; \code{TRUE}
#'     only when the eta is a single-theta log mu-reference
#'     (\code{THETA * exp(ETA)}). A log-normal eta whose typical value is
#'     covariate-scaled or a log-theta, sits in a conditional, or shares its
#'     \code{exp} with another random effect is \code{FALSE}; the eta's type
#'     is \code{eta_param_types} (the \code{scale} of its OMEGA row in
#'     \code{estimates}). \code{NULL} when the
#'     engine does not supply the information.}
#'   \item{call_settings}{Named list of the effective settings passed to Rust,
#'     with values typed back to their natural R types (logical, numeric, or
#'     character). Includes merged defaults such as \code{optimizer_trace} and
#'     \code{scale_params}. Empty list when no settings were supplied.}
#'   \item{model_file_settings}{Named list of raw \code{key = value} pairs from
#'     the model file's \code{[fit_options]} block, as character strings
#'     (before Rust type coercion). Empty list when no \code{[fit_options]}
#'     block is present. Use this alongside \code{call_settings} to audit which
#'     values the model file requested and which were overridden at the R call
#'     site. A \code{warning()} is issued automatically for each key that
#'     appears in both sources with a different value.}
#'   \item{uses_ode_solver}{Logical; \code{TRUE} when the model has an
#'     \code{[odes]} block, \code{FALSE} for an analytical model.}
#'   \item{ode_linear_exact}{Logical; \code{TRUE} when the \code{[odes]}
#'     system was linear and solved exactly by the matrix exponential at the
#'     final estimates instead of integrated (\code{ode_method = "auto"} on a
#'     linear model, or \code{ode_method = "linear"}), with no segment falling
#'     back to integration. \code{FALSE} for an analytical model, a nonlinear
#'     system, or a linear one fitted with a named integrator such as
#'     \code{"rk45"}. \code{print()} and \code{summary()} report it.}
#'   \item{uses_sde}{Logical; \code{TRUE} when the model file contained a
#'     \code{[diffusion]} block and the fit used the Extended Kalman Filter
#'     (EKF) likelihood. \code{FALSE} for standard ODE/analytical models.
#'     When \code{TRUE}, one or more \code{DIFF_*} entries appear in
#'     \code{theta} and \code{theta_names} - these are diffusion
#'     \emph{variances} (not standard deviations) for the named state
#'     compartments.}
#'   \item{omega_init_as_sd}{Logical vector, one entry per BSV eta. \code{TRUE}
#'     when the corresponding \code{omega} line in the model file was annotated
#'     with \code{(sd)}, meaning the initial value was specified as a standard
#'     deviation rather than a variance. \code{print.ferx_fit()} appends
#'     \code{[initial specified as SD]} to those rows.}
#'   \item{sigma_init_as_sd}{Logical vector, one entry per sigma component.
#'     Same semantics as \code{omega_init_as_sd} for residual-error parameters.}
#'   \item{kappa_init_as_sd}{Logical vector, one entry per IOV kappa parameter.
#'     Same semantics as \code{omega_init_as_sd} for inter-occasion variability.}
#'   \item{kappa_weights}{Named character vector, one entry per IOV kappa,
#'     holding the sample-size weight expression written as
#'     \code{kappa K ~ <var> weight = <expr>} - the between-treatment-arm
#'     variability (BTAV) form of every longitudinal MBMA, in which
#'     \code{kappa_ik ~ N(0, Omega_IOV / W_ik)}. \code{NA} for a kappa that
#'     carries no weight, and \code{NULL} for a model where no kappa does.
#'     The estimate in \code{omega_iov} stays the \emph{unweighted} variance
#'     (the quantity a published analysis reports); the arm's effective
#'     standard deviation is \code{sqrt(omega_iov[i, i] / W)}.}
#'   \item{kappa_weight_typical}{Named numeric vector parallel to
#'     \code{kappa_weights}: the median weight over this dataset's
#'     subject-occasions, i.e. the arm size the reported effective SD refers
#'     to. \code{NA} where the kappa carries no weight, \code{NULL} when
#'     \code{kappa_weights} is.}
#'   \item{eta_param_types}{Character vector parallel to \code{eta_names}: the
#'     scale each ETA enters its parameter on, \code{"log_normal"},
#'     \code{"additive"}, \code{"logit"}, \code{"logit_probability"} or
#'     \code{"custom"}. Each ETA takes the engine's classification of its own
#'     statements, matched by name. An ETA classified differently in two
#'     statements is \code{"custom"}, and one no statement classifies is
#'     \code{NA}: its scale is unknown. \code{print()} shows a
#'     \code{CV\%} for log-normal, an SD for additive and logit, and neither
#'     for custom. Empty when the engine classified no ETA at all, and for a
#'     fit loaded from a \code{.fitrx} saved before ferx-core #1643. An
#'     unknown ETA (\code{NA}, or every ETA of an empty vector or a fit with
#'     the field removed) prints the log-normal \code{CV\%} with no scale
#'     tag, and its \code{estimates$scale} is \code{NA}, on a live fit and a
#'     loaded one alike. \code{print()} and the \code{estimates} table
#'     (rebuilt by \code{ferx_covariance()}, for one) refuse a vector of any
#'     other length than \code{nrow(omega)} with a
#'     \code{ferx_fit_field_error}.}
#'   \item{eta_linked_theta}{Character vector parallel to \code{eta_names}: the
#'     typical-value theta each ETA is attached to, or \code{""} when there is
#'     none or its statements disagree.}
#'   \item{kappa_param_types}{Named character vector parallel to
#'     \code{kappa_names}: the scale each IOV kappa enters its parameter on,
#'     with the values of \code{eta_param_types} except
#'     \code{"logit_probability"}. \code{print()} shows a \code{CV\%} for a log-normal
#'     kappa, an SD for an additive or logit one (\code{at weight 1} for a
#'     kappa listed in \code{kappa_weights}), and neither for a custom one.
#'     Empty for a fit loaded from a \code{.fitrx} saved before ferx-core
#'     #1643; such a fit prints the log-normal \code{CV\%} for every kappa, as before.
#'     \code{print()} and the \code{estimates} table refuse a vector of any
#'     other length than \code{nrow(omega_iov)} with a
#'     \code{ferx_fit_field_error}.
#'     \code{NULL} when the model has no IOV.}
#'   \item{saem_n_subjects_hmc}{Integer count of subjects whose SAEM E-step
#'     proposals were generated by HMC (\code{n_leapfrog > 0}). HMC uses the
#'     engine's analytic eta gradient, so it needs no autodiff build. Subjects
#'     the analytic gradient does not cover (e.g. time-varying covariates,
#'     oral infusion or LTBS) fall back to MH and are not counted.
#'     \code{NA_integer_} when the method is not SAEM, when
#'     \code{n_leapfrog = 0} (MH only), or when the model never uses HMC: ODE
#'     models, models without an analytical PK path, and IOV, mixture and
#'     IIV-on-residual-error models.}
#'   \item{mstep_optimizer_used}{The numerical theta/sigma M-step optimizer a
#'     SAEM, IMP or IMPMAP fit ran (\code{"newton"}, \code{"bobyqa"} or
#'     \code{"lbfgs"}): what \code{mstep_optimizer = "auto"} resolved to.
#'     \code{NULL} for other methods and where no numerical solve runs
#'     (\code{mstep_solver = "score_sa"}, or a closed-form M-step).}
#'   \item{saem_mu_ref_m_step_evals_saved}{Number of OFV evaluations saved by
#'     mu-referencing in the SAEM M-step. Only populated for SAEM fits with
#'     \code{mu_referencing = TRUE}; \code{NULL} otherwise. A diagnostic for
#'     understanding SAEM efficiency.}
#'   \item{covariance_n_evals_estimated}{Estimated number of OFV calls required
#'     for the covariance step, computed before the step runs on large models.
#'     \code{NULL} when the model is small (exact count used instead) or when
#'     \code{covariance = FALSE}.}
#'   \item{n_threads_used}{Integer. Width of the worker pool the engine ran
#'     the fit on: the \code{threads} argument, else the model file's
#'     \code{[fit_options] threads}, else the engine default. It is not reduced
#'     when there are fewer subjects than threads; the engine adds a note to
#'     \code{warnings} instead.}
#'   \item{nlopt_missing_algorithms}{Character vector of NLopt algorithm names
#'     that are not available in the current build (empty on most platforms).
#'     Informational; the engine falls back automatically.}
#'   \item{neural_networks}{Named list of sub-lists, one per \code{[covariate_nn]}
#'     block declared in the model file. Empty list when the \code{nn} cargo
#'     feature is off or no NN blocks are present. Each sub-list contains:
#'     \code{name} (block name), \code{shape} (integer vector of layer widths),
#'     \code{hidden_activation}, \code{output_activation}, \code{n_weights}
#'     (total weight + bias count), \code{weights_offset} (0-based start index
#'     into \code{fit$theta}), \code{input_names}, \code{output_names}, and
#'     \code{weights} (numeric vector of trained values).}
#'   \item{exclusions}{Named list summarising records excluded by
#'     \code{[data_selection]} rules (model file and/or \code{ignore}/
#'     \code{accept}/\code{ignore_ids} arguments). Fields:
#'     \code{n_records_total}, \code{n_obs_excluded}, \code{n_dose_excluded},
#'     \code{n_other_excluded}, \code{excluded_subject_ids} (character),
#'     \code{fired_ignore} (character), \code{fired_accept} (character).
#'     \code{NULL} when no data-selection rules were active.}
#'
#' @section Process noise (SDE / diffusion):
#'
#' A \code{[diffusion]} block adds continuous within-subject process noise to
#' ODE states, fitted with an Extended Kalman Filter (EKF). It buys one extra
#' parameter per state: how much unexplained variance accumulates along the
#' trajectory. A large \code{DIFF_<STATE>} relative to sigma says the ODE
#' structure is missing a mechanism.
#'
#' It is \strong{not} a remedy for residual (IWRES) autocorrelation. ferx
#' implements the covariance half of the filter only: the state covariance is
#' propagated and shrunk at each observation, while the state mean stays the
#' deterministic ODE solution and is never corrected by the observed values. A
#' diffusion term therefore re-weights the fit rather than following a
#' subject's drift. Fit the missing compartment, not the noise.
#'
#' Add a \code{[diffusion]} block to the \code{.ferx} model file to enable SDE
#' mode. Each line declares the diffusion variance for one ODE state:
#' \preformatted{
#' [diffusion]
#'   central ~ 0.5   # initial estimate for DIFF_CENTRAL (variance units)
#' }
#'
#' \strong{Key points:}
#' \itemize{
#'   \item The declared value and the fitted estimate are \emph{variances}, not
#'         standard deviations. A value of 0.5 means \eqn{\sigma^2 = 0.5}, not
#'         \eqn{\sigma = 0.5}.
#'   \item Each diffusion parameter appears in \code{fit$theta} as
#'         \code{DIFF_<STATE>} (e.g. \code{DIFF_CENTRAL}). Standard errors and
#'         \code{fit$estimates} treat them as regular thetas.
#'   \item The EKF takes the exact tangent of the \code{[odes]} right-hand
#'         side, so SDE fits get exact gradients like ODE fits (ferx-core
#'         #2786); before, it finite-differenced the state Jacobian.
#'   \item \code{sdtab} \code{IWRES} is scaled by the residual error alone, so
#'         it reads over-dispersed on a \code{[diffusion]} fit; the process
#'         variance the objective adds never reaches it.
#'   \item SAEM is not supported with SDE models; a hard error is raised.
#'   \item \code{fit$uses_sde} is \code{TRUE} whenever a \code{[diffusion]}
#'         block was present.
#' }
#'
#' @section Unit conversion and scaling (\code{[scaling]} block):
#'
#' Add an optional \code{[scaling]} block to the \code{.ferx} model file to
#' convert model predictions before comparing them to the observations in DV.
#' This is useful when the model is parameterised in one unit (e.g. amounts in
#' mg) but DV is recorded in another (e.g. concentrations in ng/mL).
#'
#' The engine divides each prediction by the scale factor before computing
#' residuals, so the fitted sigma is on the DV scale.
#'
#' \strong{Form A -- scalar divisor:}
#' \preformatted{
#' [scaling]
#'   obs_scale = 1000   # divide every predicted value by 1000
#' }
#'
#' \strong{Form B -- expression divisor:}
#' \preformatted{
#' [scaling]
#'   obs_scale = V      # divide by the individual volume (theta/eta expression)
#' }
#' Expressions may reference thetas, etas, and \code{[individual_parameters]}
#' variables. Differentiated \strong{exactly} on the default
#' \code{gradient = auto} -- both the outer and inner loops serve an expression
#' scale analytically via the eta-quotient rule (ferx-core #486). Do not set
#' \code{gradient = fd} for it.
#'
#' \strong{Per-CMT scaling (Form A or B per compartment):}
#' \preformatted{
#' [scaling]
#'   obs_scale[CMT=1] = 1000   # CMT 1 in ng/mL, dose in ug
#'   obs_scale[CMT=2] = 1      # CMT 2 already in correct units
#' }
#'
#' \strong{Form C -- ODE readout expression:}
#'
#' For ODE models, \code{y = <expr>} defines the observation as a function of
#' ODE state variables, thetas, etas, and individual parameters. This replaces
#' the \code{obs_cmt=} argument in \code{[structural_model]} and is required
#' when the observation is not a raw compartment amount:
#' \preformatted{
#' [structural_model]
#'   ode(states = [depot, central], ...)   # no obs_cmt= here
#'
#' [scaling]
#'   y = central / V   # observation = central compartment / volume
#' }
#' Per-CMT Form C: \code{y[CMT=1] = central / V1}, \code{y[CMT=2] = central2 / V2}.
#'
#' \strong{Constraints:}
#' \itemize{
#'   \item \code{[scaling]} is not yet supported on SDE (\code{[diffusion]}) models.
#'   \item A \emph{uniform} Form B or Form C scale is differentiated exactly
#'         under the default \code{gradient = auto}, and so is a per-CMT
#'         Form C readout (\code{y[CMT=N]}, ferx-core #439). Per-CMT scaling
#'         (\code{obs_scale[CMT=N]}) falls back to finite differences
#'         \strong{silently} -- there is no error and no warning, so check
#'         \code{fit$gradient_used} if it matters.
#' }
#'
#' @section Parameter declaration syntax (\code{[parameters]} block):
#'
#' \strong{Theta (fixed effects):}
#' \preformatted{
#'   theta CL(0.134, 0.001, 10.0)          # (initial, lower, upper)
#'   theta CL(0.1, 0.001)                  # lower bound only (upper defaults to 1e9)
#'   theta CL(0.134, 0.001, 10.0) FIX      # fixed: bare FIX after the closing paren
#'   theta CL(0.134, 0.001, 10.0, FIX)     # fixed: bare FIX inside the argument list
#' }
#'
#' \strong{Omega (inter-individual variability):}
#' \preformatted{
#'   omega ETA_CL ~ 0.07           # variance parameterisation (default)
#'   omega ETA_CL ~ 0.07 FIX       # fixed omega
#'   omega ETA_CL ~ 0.26 (sd)      # initial value given on the SD scale
#'   omega ETA_CL ~ 0.26 (sd) FIX  # both; FIX may also precede the tag
#' }
#'
#' The same forms apply to \code{sigma} and \code{kappa} (IOV) declarations.
#'
#' \strong{\code{FIX} is a bare keyword, never parenthesised.} Earlier versions
#' of this page showed \code{(FIX)}, and a \code{FIX} placed before the
#' \code{~} or before a theta's argument list. None of it is grammar. Measured
#' against the engine as it stood before ferx-core #1377 and after it, not one
#' of those spellings was an error: each did something silent and wrong.
#'
#' \itemize{
#'   \item \code{theta CL(0.134, 0.001, 10.0) (FIX)}, \code{omega ETA_CL ~
#'     0.07 (FIX)}, and the same shape on \code{sigma} and \code{kappa},
#'     parsed with the \code{(FIX)} thrown away - so the parameter the user
#'     meant to hold fixed was estimated instead.
#'   \item \code{theta CL (FIX) (0.134, 0.001, 10.0)} and \code{omega ETA_CL
#'     (FIX) ~ 0.07} were worse still: the line matched no form at all, so it
#'     was ignored outright and \strong{no parameter was declared}. The model
#'     still parsed, so every reference to that name silently resolved to
#'     something other than the parameter the user wrote.
#' }
#'
#' Up to ferx-core 0.3.x a declaration was matched as a \emph{prefix} of its
#' line, and a line matching no form at all was dropped without a diagnostic -
#' the file reported VALID either way. From 0.4.0 a \code{[parameters]} line
#' must be consumed end to end by exactly one declaration form, so all six
#' spellings are now reported as \code{E_PARSE} with the offending line quoted
#' (ferx-core #1377).
#'
#' \strong{Unused-parameter warning:} the parser emits a \code{warning}
#' severity message in two cases: a parameter declared in \code{[parameters]}
#' but never referenced in \code{[individual_parameters]} or
#' \code{[error_model]}, and a variable computed in
#' \code{[individual_parameters]} but never used (not mapped into the
#' structural model and not referenced by any other block). Both arrive under
#' category \code{"general"} - ferx-core has no dedicated code for them - and
#' \code{ferx_get_warnings()} attaches the unused-parameter guidance by
#' message. This usually indicates a commented-out expression or a typo in
#' the parameter name. A THETA that is used but has no effect on the objective
#' is a different warning (category \code{"flat_parameter"}): it is frozen at
#' its initial value rather than estimated. Inspect
#' \code{ferx_get_warnings(fit)} or check \code{ferx_model_validate()} before
#' fitting.
#'
#' @section Steady-state dosing (\code{SS} and \code{II} columns):
#'
#' Mark a dosing row as a steady-state dose by setting \code{SS = 1} (or
#' \code{SS = 2}) in the NONMEM CSV and providing the dosing interval
#' \code{II} (in the same time units as TIME).
#'
#' \itemize{
#'   \item \strong{\code{SS = 1}}: the subject is assumed to be at steady
#'         state before this dose. The engine computes the steady-state
#'         initial conditions analytically (for 1/2/3-cpt models) or via
#'         pulse expansion (for ODE models) and uses them as the starting
#'         compartment state.
#'   \item \strong{\code{SS = 2}}: the steady-state concentration is added
#'         to the current compartment state (superposition).
#'   \item \strong{\code{II}}: dosing interval (required when \code{SS > 0}).
#'         Must match the units of TIME. Rows with \code{SS = 0} or missing
#'         \code{SS} ignore \code{II}.
#' }
#'
#' No changes to the \code{.ferx} model file are needed. Steady-state
#' handling is purely data-driven and works for all PK model families
#' (1-cpt, 2-cpt, 3-cpt oral/IV/infusion, ODE-based).
#'
#' @section Specifying model and data:
#'
#' There are two equivalent ways to supply the model and data:
#'
#' \strong{1. Path strings (classic style):}
#' \preformatted{
#' ferx_fit("pk.ferx", "data.csv")
#' ferx_fit(model = "pk.ferx", data = "data.csv")
#' }
#'
#' \strong{2. \code{ferx_model} object (pipe style):}
#' \preformatted{
#' "data.csv" |> ferx_model("pk.ferx") |> ferx_fit()
#' }
#'
#' Both dispatch to the same Rust backend. The \code{ferx_model} form is
#' convenient when combined with \code{\link{ferx_model_set_section}} to modify
#' model options in the same chain (see Examples). The data path stored in the
#' \code{ferx_model} object can always be overridden by supplying \code{data}
#' explicitly to \code{ferx_fit()}.
#'
#' \strong{3. Data declared in the model file:} a \code{.ferx} file may carry a
#' \code{[data]} block with \code{path = <csv>} (resolved relative to the model
#' file's directory). When \code{data} is omitted, \code{ferx_fit()} falls back
#' to that path, so \code{ferx_fit("pk.ferx")} fits against the declared dataset.
#' An explicit \code{data} argument always wins.
#'
#' @section Controlling estimation:
#'
#' \strong{Estimation method} - pass a single method or a vector to chain
#' methods in sequence (each stage seeds the next with its converged
#' parameters):
#' \preformatted{
#' ferx_fit(m, d, method = "focei")
#' ferx_fit(m, d, method = c("saem", "focei"))  # SAEM warm-start, FOCEI polish
#' }
#'
#' \strong{Standard errors} - the covariance step is on by default:
#' \preformatted{
#' ferx_fit(m, d, covariance = TRUE)   # default: produces SE / %RSE
#' ferx_fit(m, d, covariance = FALSE)  # skip for speed during development
#'
#' # Tune the FD step for the Hessian (default 0.01):
#' ferx_fit(m, d, fd_hessian_step = 0.1)    # increase when Hessian is ill-conditioned
#' ferx_fit(m, d, fd_hessian_step = 1e-3)   # decrease for very smooth surfaces
#' }
#'
#' \strong{Parallelism} - cap the Rust thread pool:
#' \preformatted{
#' ferx_fit(m, d, threads = parallel::detectCores(logical = FALSE))
#' }
#'
#' \strong{LOQ censoring}:
#' \preformatted{
#' ferx_fit(m, d, bloq_method = "m3")    # M3 likelihood (CENS: 1=LLOQ, -1=ULOQ)
#' ferx_fit(m, d, bloq_method = "drop")  # disable M3; use rows as observed
#' }
#'
#' \strong{Gradient method} for the inner EBE loop:
#' \preformatted{
#' ferx_fit(m, d, gradient = "auto")  # default: engine-selected
#' ferx_fit(m, d, gradient = "fd")    # force finite differences
#' }
#'
#' \strong{Optimizer trace} - write a per-iteration CSV for convergence
#' diagnostics:
#' \preformatted{
#' fit <- ferx_fit(m, d, optimizer_trace = TRUE)
#' plot(fit)
#' }
#'
#' @section Fine-tuning with \code{settings}:
#'
#' The \code{settings} argument forwards a named list of low-level options to
#' the Rust backend without requiring a new wrapper release. Arguments with
#' dedicated parameters (e.g. \code{method}, \code{covariance}) cannot be
#' duplicated in \code{settings} - pass them via the named argument.
#'
#' For the complete settings reference - including which options apply to which
#' method, valid combinations, and a convergence troubleshooting guide - see
#' \href{https://ferx-nlme.org/model-dsl/fit-options.html}{ferx-nlme.org/model-dsl/fit-options}.
#'
#' \strong{Outer optimizer selection:}
#' \preformatted{
#' ferx_fit(m, d, settings = list(optimizer = "auto"))        # default
#' ferx_fit(m, d, settings = list(optimizer = "bobyqa"))      # derivative-free
#' ferx_fit(m, d, settings = list(optimizer = "slsqp"))       # gradient-based
#' ferx_fit(m, d, settings = list(optimizer = "lbfgs"))
#' ferx_fit(m, d, settings = list(optimizer = "bfgs"))
#' ferx_fit(m, d, settings = list(optimizer = "trust_region"))
#' ferx_fit(m, d, settings = list(optimizer = "mma"))
#' }
#'
#' \strong{Iteration cap and inner loop:}
#' \preformatted{
#' ferx_fit(m, d, settings = list(
#'   maxiter       = 500L,
#'   inner_maxiter = 100L,
#'   inner_tol     = 1e-6
#' ))
#' }
#'
#' \strong{SAEM tuning:}
#' \preformatted{
#' ferx_fit(m, d, method = "saem", settings = list(
#'   n_exploration = 200,
#'   n_convergence = 400,
#'   n_mh_steps    = 3,
#'   omega_burnin  = 20L,
#'   seed          = 42L
#' ))
#'
#' # HMC proposals:
#' ferx_fit(m, d, method = "saem", settings = list(n_leapfrog = 3L))
#' }
#'
#' \strong{SIR uncertainty (requires \code{sir = TRUE, covariance = TRUE}):}
#' \preformatted{
#' ferx_fit(m, d, sir = TRUE, settings = list(
#'   sir_samples   = 2000L,
#'   sir_resamples = 500L,
#'   sir_seed      = 1L
#' ))
#' }
#'
#' \strong{Global search before local refinement:}
#' \preformatted{
#' ferx_fit(m, d, settings = list(
#'   global_search  = TRUE,
#'   global_maxeval = 1000L
#' ))
#' }
#'
#' \strong{Trust-region CG budget:}
#' \preformatted{
#' ferx_fit(m, d, settings = list(
#'   optimizer          = "trust_region",
#'   steihaug_max_iters = 100L
#' ))
#' }
#'
#' \strong{Convergence tolerance for difficult subjects:}
#'
#' \code{max_unconverged_frac} (numeric in \[0, 1\], default \code{0.1}) is the
#' fraction of subjects allowed to have unconverged EBEs before the outer
#' optimizer \emph{rejects the trial step} (scoring it as \code{Inf}). It is an
#' in-loop guard on the search, not a post-hoc relaxation of the converged flag,
#' and it never raises an error; set it to \code{1.0} to disable the guard
#' entirely. \code{min_obs_for_convergence_check} (non-negative integer) is the
#' minimum number of observations a subject must have before its inner-loop
#' convergence counts toward that fraction; sparser subjects are excluded.
#' \preformatted{
#' ferx_fit(m, d, settings = list(
#'   max_unconverged_frac          = 0.1,
#'   min_obs_for_convergence_check = 2L
#' ))
#' }
#'
#' \strong{Stagnation guard (NLopt-based optimizers):}
#'
#' NLopt-based outer optimizers (BOBYQA, SLSQP, L-BFGS, MMA) short-circuit by
#' default once recent evaluations show no OFV improvement above 1e-3 over a
#' rolling window, letting them terminate quickly instead of burning through
#' \code{maxiter} at full inner-loop cost. Set \code{stagnation_guard = FALSE}
#' to disable this and let the optimizer run to its natural termination
#' criterion - useful when debugging or for problems with genuinely
#' slow-but-real OFV improvements.
#' \preformatted{
#' ferx_fit(m, d, settings = list(stagnation_guard = FALSE))
#' }
#'
#' \strong{Multi-start optimization:}
#'
#' Runs \code{n_starts} independent fits from perturbed initial values in
#' parallel (via rayon) and returns the converged result with the lowest OFV.
#' Default \code{n_starts = 1} disables multi-start (single run, no overhead).
#' Useful for models prone to local minima: Michaelis-Menten elimination,
#' full-block omega, or many covariate parameters.
#'
#' The starts are not free. They run on the same thread pool as the
#' per-subject loops inside each fit, and a single fit already spreads its
#' subjects over that pool, so the starts compete for the same workers: wall
#' time grows with \code{n_starts} unless a single fit leaves part of that
#' pool idle. Where one fit takes well under a second (a few hundred rows,
#' e.g. an arm-level MBMA), eight starts cost next to nothing either way. See
#' \url{https://ferx-nlme.org/ferx-core/examples/multistart.html#when-to-use-multi-start}
#' for when multi-start is worth it and how many starts to use.
#'
#' Start 0 always uses the exact initial values from the model file.
#' Starts 1..n apply a log-space perturbation of size \code{start_sigma}
#' (default 0.3) to each theta.
#'
#' \preformatted{
#' # 8 starts sharing one thread pool (wall time grows with n_starts)
#' ferx_fit(m, d, settings = list(n_starts = 8L))
#'
#' # Wider perturbation for ridge-shaped surfaces (e.g. Michaelis-Menten):
#' ferx_fit(m, d, settings = list(n_starts = 8L, start_sigma = 0.5))
#'
#' # Pin the perturbation RNG seed for reproducibility (independent of the SAEM seed):
#' ferx_fit(m, d, settings = list(n_starts = 8L, multi_start_seed = 123L))
#' }
#'
#' @section Post-fit outputs and pipe extensions:
#'
#' \code{ferx_fit()} returns a \code{ferx_fit} object. All of the following
#' work both as standalone calls and as the tail of a \code{|>} pipe:
#'
#' \preformatted{
#' fit |> print()              # full parameter table
#' fit |> summary()            # compact diagnostic summary
#' fit |> ferx_model_inspect() # model structure auto-derived by the engine
#' fit |> plot()               # convergence trace (needs optimizer_trace = TRUE)
#' }
#'
#' Diagnostics data frame (PRED, IPRED, CWRES, ETAs, ...) lives in
#' \code{fit$sdtab}; tidy estimates, correlations, and ETA-covariate
#' correlations are plain fields (no accessor call needed):
#' \preformatted{
#' fit$sdtab
#' fit$ebe_etas
#' fit$individual_estimates
#' fit$estimates    # tidy data frame: theta / omega / sigma + SE / %RSE
#' fit$cor_matrix   # parameter correlation matrix (needs covariance = TRUE)
#' fit$eta_cov      # ETA-covariate correlation table
#' }
#'
#' @section Errors raised by the engine:
#'
#' When the engine refuses the model or the data, \code{ferx_fit()} raises a
#' condition of class \code{ferx_engine_error}. It carries the same stable
#' identifier \code{\link{ferx_model_validate}} reports for the same file, so
#' a script can branch on the code instead of matching the message text:
#'
#' \preformatted{
#' res <- tryCatch(ferx_fit(model, data), ferx_engine_error = function(e) e)
#' res$code        # e.g. "E_UNKNOWN_BLOCK"
#' res$block       # owning [block], or NA
#' res$line        # 1-based source line, or NA
#' res$suggestion  # actionable hint, or NA
#' }
#'
#' The code is also appended to the message in square brackets, and the
#' suggestion, when there is one, follows on the next line as
#' \code{hint: ...} - the same way for every entry point that raises a
#' \code{ferx_engine_error}. A failure the
#' engine's validation pass cannot attribute to one diagnostic is raised as an
#' ordinary error with the engine's message unchanged. That pass reads the
#' model file and the data only, so when the call changes what the fit runs
#' (\code{settings}, \code{ignore}, \code{accept}, \code{ignore_ids}, or an
#' argument that overrides \code{[fit_options]}) it labels only a model that
#' does not parse; other failures keep no code rather than one that may not
#' apply to this fit.
#'
#' A fit interrupted with Ctrl-C raises a condition of class
#' \code{ferx_cancelled}, and a panic in the engine one of class
#' \code{ferx_panic}. Both are errors with no \code{code}: neither is a
#' problem with the model or the data.
#'
#' @examples
#' ex <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data, method = "gn", covariance = FALSE)
#' fit$theta
#' fit$ofv
#'
#' \dontrun{
#' ex <- ferx_example("warfarin")
#'
#' # -- Classic style (path strings) ------------------------------------------
#'
#' # Minimal call: FOCEI with default optimizer, covariance step on
#' fit <- ferx_fit(ex$model, ex$data)
#'
#' # Named arguments (fully equivalent)
#' fit <- ferx_fit(model = ex$model, data = ex$data, method = "focei")
#'
#' # All common options at once
#' fit <- ferx_fit(ex$model, ex$data,
#'   method      = "focei",
#'   covariance  = TRUE,
#'   threads     = 4L,
#'   gradient    = "auto",
#'   verbose     = TRUE,
#'   scale_params = FALSE
#' )
#'
#' # SAEM warm-start, then FOCEI polish
#' fit <- ferx_fit(ex$model, ex$data, method = c("saem", "focei"))
#'
#' # Fine-tune via settings
#' fit <- ferx_fit(ex$model, ex$data,
#'   method   = "focei",
#'   settings = list(
#'     optimizer     = "slsqp",
#'     maxiter       = 500L,
#'     inner_maxiter = 100L,
#'     inner_tol     = 1e-6
#'   )
#' )
#'
#' # LOQ-censored observations (M3 method)
#' bloq <- ferx_example("warfarin_bloq")
#' fit  <- ferx_fit(bloq$model, bloq$data, method = "focei", bloq_method = "m3")
#'
#' # SIR parameter uncertainty
#' fit <- ferx_fit(ex$model, ex$data,
#'   sir      = TRUE,
#'   settings = list(sir_samples = 2000L, sir_resamples = 500L)
#' )
#'
#' # -- Pipe style (ferx_model object) -----------------------------------------
#'
#' # Basic pipe: data flows into ferx_model() which bundles the model path
#' ex$data |>
#'   ferx_model(ex$model) |>
#'   ferx_fit(method = "focei", covariance = TRUE)
#'
#' # Modify a model section, then fit
#' ex$data |>
#'   ferx_model(ex$model) |>
#'   ferx_model_set_section("fit_options", c(
#'     "  method     = focei",
#'     "  maxiter    = 500",
#'     "  covariance = true"
#'   )) |>
#'   ferx_fit()
#'
#' # Full pipeline including post-fit outputs
#' ex$data |>
#'   ferx_model(ex$model) |>
#'   ferx_model_set_section("fit_options", c("  method = focei")) |>
#'   ferx_fit(covariance = TRUE, threads = 4L,
#'            settings = list(optimizer = "slsqp")) |>
#'   summary()
#'
#' # Inspect a section, then fit
#' ferx_model_get_section(ex$model, "parameters")
#' ex$data |>
#'   ferx_model(ex$model) |>
#'   ferx_fit() |>
#'   (\(fit) fit$estimates)()
#'
#' # Override data stored in ferx_model at fit time
#' # (substitute the path to your own dataset for "other_cohort.csv")
#' m <- ferx_model(ex$data, ex$model)
#' ferx_fit(m, data = "other_cohort.csv", method = "focei")
#'
#' # -- Post-fit outputs -------------------------------------------------------
#'
#' fit <- ferx_fit(ex$model, ex$data, covariance = TRUE, optimizer_trace = TRUE)
#'
#' summary(fit)              # compact diagnostic table
#' ferx_model_inspect(fit)   # model structure auto-derived by the engine
#' plot(fit)                 # convergence plot (optimizer_trace = TRUE required)
#'
#' fit$sdtab                 # per-observation diagnostics (PRED, IPRED, CWRES, etc.)
#' fit$ebe_etas              # per-subject empirical Bayes ETAs
#' fit$individual_estimates  # per-subject individual PK parameters
#' fit$estimates             # tidy data frame with SE and %RSE
#' fit$cor_matrix            # parameter correlation matrix
#' fit$eta_cov               # ETA-covariate correlation table
#' fit$eigenvalues           # sorted eigenvalues of parameter correlation matrix
#' fit$condition_number      # > 1000 flags potential ill-conditioning
#'
#' # -- SDE model (Extended Kalman Filter) -------------------------------------
#'
#' # The [diffusion] block in the .ferx file enables SDE mode.
#' # DIFF_CENTRAL is a within-subject process-noise variance on the central
#' # compartment.  SDE models use finite differences for this step.
#' sde <- ferx_example("warfarin_sde")
#' fit_sde <- ferx_fit(sde$model, sde$data)
#' fit_sde$uses_sde                  # TRUE
#' fit_sde$theta["DIFF_CENTRAL"]     # fitted diffusion variance
#' fit_sde$estimates                 # DIFF_CENTRAL appears in theta block
#'
#' # -- Multi-start (avoid local minima) ----------------------------------------
#' ex <- ferx_example("warfarin")
#' fit_ms <- ferx_fit(ex$model, ex$data, settings = list(n_starts = 4L))
#' fit_ms$ofv
#'
#' # -- NCA-based starting values (inits_from_nca) ------------------------------
#' # `inits_from_nca` is designed to mitigate stalling and local-minimum traps
#' # in **gradient-based estimation methods**, which navigate the likelihood
#' # surface using a local Jacobian / Hessian and so are sensitive to where the
#' # starting thetas sit. In ferx those are:
#' #   - method = "gn"         (FOCE Gauss-Newton)
#' #   - method = "gn_hybrid"  (FOCE-GN with SLSQP polish)
#' #   - method = "foce" / "focei" run with settings = list(optimizer =
#' #     "trust_region") or settings = list(optimizer = "slsqp") (the
#' #     default "auto" resolves to derivative-free "bobyqa" on these
#' #     poorly-started ODE/PD fits, which tolerates poor starts the best;
#' #     switch to slsqp / trust_region for gradient-based behaviour, then
#' #     NCA-derived starts help most)
#' # For these, NCA-derived starts often turn a non-converging or stagnating
#' # fit into a clean convergence.
#' #
#' # Stochastic / sampling-based methods ("saem", "imp") explore the space
#' # globally and are far less sensitive to starting values, so `inits_from_nca`
#' # gives a smaller benefit. The better tool for them is multi-start (run
#' # several fits from perturbed starts and keep the lowest OFV) - see the
#' # Multi-start section above (`settings = list(n_starts = 4L)`), or chain
#' # SAEM into FOCEI: `method = c("saem", "focei")`.
#'
#' # TRUE = default strategy ("nca_sweep"); rescues a trust_region fit that
#' # would otherwise stall on poor defaults.
#' fit <- ferx_fit(ex$model, ex$data,
#'   settings       = list(optimizer = "trust_region"),
#'   inits_from_nca = TRUE
#' )
#'
#' # Pick a strategy explicitly. "nca_ebe" handles large between-subject
#' # variability better than "nca_sweep" but falls back to it for ODE models.
#' fit <- ferx_fit(ex$model, ex$data, method = "gn",
#'                 inits_from_nca = "nca_ebe")
#'
#' # Fastest variant: NCA arithmetic only, no grid sweep.
#' fit <- ferx_fit(ex$model, ex$data, inits_from_nca = "nca")
#'
#' # Same flag from the model file's [fit_options] (the call-time arg wins
#' # and warns on conflict). Inspect what NCA produces without fitting via
#' # `ferx_inits_from_nca()` -- see ?ferx_inits_from_nca.
#' #
#' # Combine with multi-start when even good inits aren't enough - good starts
#' # PLUS a small perturbed ensemble is often the most robust setup.
#' fit <- ferx_fit(ex$model, ex$data,
#'   method         = "gn",
#'   inits_from_nca = "nca_sweep",
#'   settings       = list(n_starts = 4L)
#' )
#'
#' # -- Deep Compartment Model (covariate neural network) -----------------------
#' # Requires ferx-r built with the `nn` cargo feature.
#' # The [covariate_nn TYPICAL_PK] block replaces analytical covariate functions
#' # with a small MLP: WT + CRCL -> multiplicative modulator on TVCL/TVV1/etc.
#' # ferx_fit() call is identical to any other model.
#' dcm <- ferx_example("warfarin_dcm")
#' fit_dcm <- ferx_fit(dcm$model, dcm$data, method = "focei")
#'
#' # NN metadata is in fit$neural_networks (one sub-list per [covariate_nn] block)
#' fit_dcm$neural_networks[[1]]$name          # "TYPICAL_PK"
#' fit_dcm$neural_networks[[1]]$shape         # e.g. c(2, 8, 8, 5)
#' fit_dcm$neural_networks[[1]]$n_weights     # total weight + bias count
#' fit_dcm$neural_networks[[1]]$input_names   # c("WT", "CRCL")
#' fit_dcm$neural_networks[[1]]$output_names  # c("CL", "V1", "Q", "V2", "KA")
#'
#' # NN weight thetas are suppressed from the THETA table in print();
#' # a NEURAL NETWORKS summary block is shown instead.
#' print(fit_dcm)
#'
#' # See inst/examples/ex_warfarin_dcm.R for a full worked example including
#' # interpretability heuristics and comparison against a no-covariate baseline.
#' }
#'
#' @param ... Reserved for future use. Unrecognised arguments raise an error.
#' @seealso
#'   \itemize{
#'     \item \href{https://ferx-nlme.org/model-dsl/fit-options.html}{Fit
#'       options reference} - full documentation of every \code{[fit_options]}
#'       key and \code{settings} knob, organised by method with a
#'       convergence-troubleshooting guide and a method x option compatibility
#'       table.
#'     \item \code{\link{ferx_fit_async}} - non-blocking version for long runs.
#'     \item \code{\link{ferx_check_init}} - 5-iteration pilot to validate
#'       starting values before a full run.
#'     \item \code{\link{ferx_inits_from_nca}} - NCA-derived starting values.
#'     \item \code{\link{ferx_get_warnings}} - structured warnings from the fit.
#'     \item \code{fit$estimates} - tidy parameter table with SE / \%RSE.
#'     \item \code{\link{plot.ferx_fit}} - convergence trace plot.
#'   }
#' @family fitting
#' @export
ferx_fit <- function(model, data = NULL,
                     method = NULL,
                     covariance = NULL,
                     verbose = NULL,
                     bloq_method = NULL,
                     threads = NULL,
                     mu_referencing = NULL,
                     sir = NULL,
                     gradient = NULL,
                     optimizer_trace = FALSE,
                     scale_params = FALSE,
                     inits_from_nca = FALSE,
                     fd_hessian_step = NULL,
                     settings = NULL,
                     output = NULL,
                     include_data = FALSE,
                     ignore = NULL,
                     accept = NULL,
                     ignore_ids = NULL,
                     ...) {
  # `ferx_fit()` is a plain function (not an S3 generic) so that IDE argument
  # completion and inline help surface every argument - an S3 generic only
  # exposes `model`, `data`, and `...`, hiding the real options from the user
  # (see issue #52). Dispatch on the `model` type is handled inline below:
  # `model` may be a path to a `.ferx` file or a `ferx_model` object produced
  # by `ferx_model()` (the pipe style, where `data` defaults to the path stored
  # in the object).
  if (inherits(model, "ferx_model")) {
    if (is.null(data)) data <- model$data
    if (is.null(data)) data <- .ferx_model_data_path(model$model)
    if (is.null(data)) {
      stop(
        "No data supplied. Pass `data`, or add a `[data]` block ",
        "(`path = ...`) to the model file."
      )
    }
    model <- model$model
  }
  # Guard against silently swallowed typos: any leftover `...` argument is an
  # unrecognised name, not a value forwarded anywhere. Use `...length()` /
  # `...names()` rather than `list(...)` so the promises are never forced -
  # forcing them could trigger side effects or surface an evaluation error
  # before this clearer "unused argument(s)" message (both base R >= 4.1.0,
  # which the package already assumes via its use of the `|>` pipe).
  if (...length() > 0L) {
    nms <- ...names()
    nms <- if (is.null(nms)) rep("", ...length()) else nms
    labels <- ifelse(nzchar(nms), nms, "<unnamed>")
    stop(
      "unused argument(s) passed to ferx_fit(): ",
      paste(labels, collapse = ", ")
    )
  }
  # ferx_data support: when data is a ferx_data object produced by
  # ferx_apply_selection(), fit the dataset it was selected from - its source
  # path, or the data.frame it was built from - and merge its stored conditions
  # with the explicit ignore/accept/ignore_ids args, so the engine applies the
  # selection and `fit$exclusions` counts it. A ferx_data that carries neither
  # (built before #419) is fitted as its retained rows. So is one whose rows
  # are no longer the ones selected: `[`, `$<-` and dplyr verbs keep the
  # attributes, so the source would bring back what the user dropped or undo
  # what they edited.
  if (inherits(data, "ferx_data")) {
    fd <- data
    rows <- .ferx_selection_rows(fd)
    selected <- attr(fd, "retained_rows")
    if (!is.null(selected) && !identical(rows, selected)) {
      warning(
        "`data` is a ferx_data whose rows changed after ferx_apply_selection() ",
        "(subset or edited); fitting the ", nrow(rows), " rows it now holds, ",
        "not the dataset they were selected from. Call ferx_apply_selection() ",
        "on the edited data to fit a source with its rules.",
        call. = FALSE
      )
      data <- rows
    } else {
      data <- attr(fd, "source_path") %||% attr(fd, "source_data") %||% rows
    }
    # A ferx_data built with `model =` carries that model's `[data_selection]`
    # clauses. The engine applies the fit model's own block anyway, so resending
    # them would only list the model's clauses as call-time settings in
    # `fit$call_settings` (#794). Only what this model does not state is sent; a
    # ferx_data built against another model keeps the clauses this one lacks.
    # `strict = FALSE`: a model the engine cannot parse reaches the fit's own
    # parse below, and its classed refusal.
    own <- .ferx_model_data_selection(model, strict = FALSE)
    ignore      <- unique(c(setdiff(attr(fd, "ignore"), own$ignore), ignore))
    accept      <- unique(c(setdiff(attr(fd, "accept"), own$accept), accept))
    ignore_ids  <- unique(c(setdiff(attr(fd, "ignore_ids"), own$ignore_ids),
                            ignore_ids))
  }
  # `gradient = NULL` (the default) defers to the model file's
  # `[fit_options] gradient`; an explicit value overrides it. The engine reads
  # "" as "keep the model-file value" (#558).
  if (is.null(gradient)) {
    gradient_arg <- ""
  } else {
    gradient_arg <- match.arg(gradient, c("auto", "ad", "fd"))
  }
  if (is.null(data)) data <- .ferx_model_data_path(model)
  if (is.null(data)) {
    stop(
      "No data supplied. Pass `data`, or add a `[data]` block ",
      "(`path = ...`) to the model file."
    )
  }
  data <- .ferx_data_arg(data)
  stopifnot(file.exists(model), file.exists(data))
  # `covariance` / `verbose` / `mu_referencing` / `sir` default to NULL, meaning
  # "use the model file's [fit_options] value" (falling back to the engine
  # default when the model file is silent). They are forwarded to the engine as
  # sentinel strings: "" keeps the model-file value, "true"/"false" override it.
  # This stops an accepted R default from silently overruling the model file -
  # the same fix as `method` (#558). Pass the argument explicitly to override.
  .flag_arg <- function(x, nm) {
    if (is.null(x)) {
      return("")
    }
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
      stop(sprintf("`%s` must be TRUE or FALSE", nm))
    }
    if (x) "true" else "false"
  }
  covariance_arg     <- .flag_arg(covariance, "covariance")
  verbose_arg        <- .flag_arg(verbose, "verbose")
  mu_referencing_arg <- .flag_arg(mu_referencing, "mu_referencing")
  sir_arg            <- .flag_arg(sir, "sir")
  # Read the model file's [fit_options] once, up front: it informs both the SIR
  # precondition below and the conflict warnings further down.
  model_file_opts <- .ferx_parse_model_fit_options(model)
  # `sir = TRUE` needs covariance estimation. Resolve the effective covariance
  # setting with the usual precedence (explicit R arg > model file > engine
  # default, which is on) and reject the request when covariance is actually
  # disabled - whether by the `covariance` argument or by the model file - rather
  # than letting the engine silently skip SIR with only a buried warning.
  cov_effective <- if (!is.null(covariance)) {
    isTRUE(covariance)
  } else if ("covariance" %in% names(model_file_opts)) {
    !identical(tolower(as.character(model_file_opts[["covariance"]])), "false")
  } else {
    TRUE
  }
  if (isTRUE(sir) && !cov_effective) {
    stop(
      "`sir = TRUE` requires covariance estimation, but covariance is disabled ",
      if (!is.null(covariance)) "via the `covariance` argument." else
        "in the model file [fit_options].",
      " Set covariance = TRUE."
    )
  }
  # `method = NULL` (the default) means "use whatever the model file's
  # [fit_options] selected, falling back to FOCEI" rather than forcing FOCEI from
  # the R side. We send an empty character vector to the engine; the Rust glue
  # then keeps the model-file method instead of overriding it (#558). A
  # user-supplied `method` always wins. The downstream `imp` / `bayes` chain
  # guards below no-op cleanly on `character(0)`.
  if (is.null(method)) {
    method <- character(0L)
  } else {
    if (!is.character(method) || length(method) == 0L) {
      stop("`method` must be a non-empty character vector")
    }
    method <- trimws(method)
  }
  # The engine's label for each stage ("IMP", "BAYES", ...), which also
  # validates the tokens: they are read by ferx-core's own method parser, the
  # one a `[fit_options] method =` line goes through, so this accepts exactly
  # the engine's methods and aliases (#506). The tokens themselves go to the
  # engine as given.
  method_labels <- .ferx_method_labels(method)
  # `imp` may appear at most once. By default it is an estimator (NONMEM
  # METHOD=IMP) and may sit anywhere in the chain; with `imp_eval_only = TRUE`
  # (NONMEM EONLY=1) it only evaluates the marginal -2 log L and must be the
  # terminal stage. The engine rejects malformed chains too, but surfacing the
  # error R-side avoids a round-trip and gives a clearer message. (`imp_eval_only`
  # set via the model file's [fit_options] rather than `settings` is enforced
  # engine-side.)
  imp_positions <- which(method_labels == "IMP")
  if (length(imp_positions) > 0L) {
    if (length(imp_positions) > 1L) {
      stop(
        "`method` may include \"imp\" at most once; got ",
        length(imp_positions), " occurrences"
      )
    }
    imp_eval_only <- isTRUE(settings[["imp_eval_only"]])
    if (imp_eval_only && imp_positions != length(method)) {
      stop(
        "`\"imp\"` with `imp_eval_only = TRUE` must be the final stage of the ",
        "method chain; got method = c(\"",
        paste(method, collapse = "\", \""), "\"). ",
        "Drop `imp_eval_only` to run it as an estimator anywhere in the chain."
      )
    }
  }
  # `bayes` is a standalone MCMC estimator - it does not warm-start from or feed
  # another stage, and chaining it would run the (expensive) sampler and then
  # silently discard its posterior (the final stage's result wins). Reject
  # chains R-side rather than waste the run.
  if (any(method_labels == "BAYES") && length(method) > 1L) {
    stop(
      "`\"bayes\"` must be the only method (it runs standalone); got ",
      "method = c(\"", paste(method, collapse = "\", \""), "\")"
    )
  }
  if (is.null(bloq_method)) {
    bloq_arg <- ""
  } else {
    bloq_arg <- match.arg(tolower(bloq_method), c("drop", "m3"))
  }
  if (is.null(threads)) {
    # -1L: not given, keep the model file's `threads` (#505). 0L stays the
    # engine default named explicitly, which overrides a pinned file value.
    threads_arg <- -1L
  } else {
    if (!is.numeric(threads) || length(threads) != 1L || !is.finite(threads) ||
      threads != as.integer(threads) || threads < 0L) {
      stop("`threads` must be NULL or a non-negative integer scalar")
    }
    threads_arg <- as.integer(threads)
  }

  if (!is.logical(optimizer_trace) || length(optimizer_trace) != 1L || is.na(optimizer_trace)) {
    stop("`optimizer_trace` must be TRUE or FALSE")
  }
  if (!is.logical(scale_params) || length(scale_params) != 1L || is.na(scale_params)) {
    stop("`scale_params` must be TRUE or FALSE")
  }
  # Merge optimizer_trace / scale_params into settings so apply_fit_option
  # handles them on the Rust side (both are in framework_keys()). As for
  # inits_from_nca below, an explicitly passed argument wins: its value is sent
  # - FALSE included, so it also overrides a model file's `[fit_options]
  # optimizer_trace = true` - and any `settings` duplicate is dropped, which
  # would otherwise fail as a duplicated name (#509). Left at its default, the
  # argument sends nothing, so a `settings` or model-file value goes through
  # (the Rust default is FALSE for both; scale_params since ferx-core #99).
  explicit_flags <- intersect(c("optimizer_trace", "scale_params"), names(match.call())[-1L])
  for (flag in explicit_flags) {
    settings[[flag]] <- NULL
    settings <- c(stats::setNames(list(get(flag)), flag), settings)
  }
  # inits_from_nca: TRUE/FALSE or one of "nca", "nca_sweep", "nca_ebe". TRUE is
  # an alias for "nca_sweep"; FALSE disables (the default). Merged into settings
  # so apply_fit_option handles it on the Rust side (it's in framework_keys()).
  # The dedicated arg always wins over a `settings` duplicate - including
  # FALSE, which strips any settings value rather than silently letting it
  # through.
  inits_from_nca_explicit <- "inits_from_nca" %in% names(match.call())[-1L]
  inits_value <- NULL
  if (is.logical(inits_from_nca)) {
    if (length(inits_from_nca) != 1L || is.na(inits_from_nca)) {
      stop("`inits_from_nca` must be TRUE/FALSE or one of \"nca\", \"nca_sweep\", \"nca_ebe\"")
    }
    if (isTRUE(inits_from_nca)) inits_value <- "nca_sweep"
  } else if (is.character(inits_from_nca) && length(inits_from_nca) == 1L && !is.na(inits_from_nca)) {
    inits_value <- match.arg(tolower(inits_from_nca), c("nca", "nca_sweep", "nca_ebe"))
  } else {
    stop("`inits_from_nca` must be TRUE/FALSE or one of \"nca\", \"nca_sweep\", \"nca_ebe\"")
  }
  if (inits_from_nca_explicit) {
    # An explicit FALSE is sent too, so it overrides a model file's
    # `[fit_options] inits_from_nca` rather than leaving it in force (#509).
    settings[["inits_from_nca"]] <- NULL
    settings <- c(list(inits_from_nca = inits_value %||% FALSE), settings)
  } else if (!is.null(inits_value)) {
    settings <- c(list(inits_from_nca = inits_value), settings)
  }
  # fd_hessian_step: dedicated arg wins over any `settings` duplicate.
  if (!is.null(fd_hessian_step)) {
    if (!is.numeric(fd_hessian_step) || length(fd_hessian_step) != 1L ||
        !is.finite(fd_hessian_step) || fd_hessian_step <= 0) {
      stop("`fd_hessian_step` must be a positive finite numeric scalar (e.g. 0.01)")
    }
    settings[["fd_hessian_step"]] <- NULL
    settings <- c(list(fd_hessian_step = fd_hessian_step), settings)
  }
  # Validate and normalise data-selection args.
  if (!is.null(ignore)) {
    if (!is.character(ignore)) stop("`ignore` must be a character vector of filter expressions")
    ignore <- as.character(ignore)
  }
  if (!is.null(accept)) {
    if (!is.character(accept)) stop("`accept` must be a character vector of filter expressions")
    accept <- as.character(accept)
  }
  if (!is.null(ignore_ids)) {
    if (!is.numeric(ignore_ids) && !is.character(ignore_ids))
      stop("`ignore_ids` must be a numeric or character vector of subject IDs")
    ignore_ids <- as.character(ignore_ids)
  }

  settings_parts <- .ferx_settings_to_strings(settings)
  # Append data-selection conditions after the helper (which enforces unique
  # names - selection keys are repeatable so we add them directly as parallel
  # vectors). Each element of `ignore` / `accept` becomes its own key entry;
  # Rust's apply_fit_option deduplicates exact-string repeats against any
  # conditions already declared in the [data_selection] model block.
  if (length(ignore) > 0L) {
    settings_parts$keys   <- c(settings_parts$keys,   rep("ignore", length(ignore)))
    settings_parts$values <- c(settings_parts$values, ignore)
  }
  if (length(accept) > 0L) {
    settings_parts$keys   <- c(settings_parts$keys,   rep("accept", length(accept)))
    settings_parts$values <- c(settings_parts$values, accept)
  }
  if (length(ignore_ids) > 0L) {
    settings_parts$keys   <- c(settings_parts$keys,   rep("ignore_subjects", length(ignore_ids)))
    settings_parts$values <- c(settings_parts$values, ignore_ids)
  }
  # Effective settings as sent to Rust, with merged defaults, for summary display.
  settings_used <- if (length(settings_parts$keys) > 0L) {
    setNames(lapply(settings_parts$values, .ferx_parse_setting_value), settings_parts$keys)
  } else {
    list()
  }

  # Read [fit_options] from the model file and detect conflicts with R call-time
  # arguments. Precedence: dedicated R args > settings list > model file. We
  # warn (not error) so the user is informed which value actually runs. Only
  # args the caller *explicitly* passed are flagged - accepting a default is
  # not an override of the model file. (`model_file_opts` was parsed above.)
  explicit_args <- names(match.call())[-1L]
  dedicated_explicit <- list(
    method         = if ("method"         %in% explicit_args) paste(method, collapse = ", "),
    covariance     = if ("covariance"     %in% explicit_args && nzchar(covariance_arg)) covariance_arg,
    bloq_method    = if ("bloq_method"    %in% explicit_args && !is.null(bloq_method)) bloq_arg,
    threads        = if ("threads"        %in% explicit_args && !is.null(threads)) as.character(threads),
    mu_referencing = if ("mu_referencing" %in% explicit_args && nzchar(mu_referencing_arg)) mu_referencing_arg,
    sir            = if ("sir"            %in% explicit_args && nzchar(sir_arg)) sir_arg,
    gradient       = if ("gradient"       %in% explicit_args && nzchar(gradient_arg)) gradient_arg,
    inits_from_nca  = if ("inits_from_nca"  %in% explicit_args) (if (is.null(inits_value)) "off" else inits_value),
    fd_hessian_step = if ("fd_hessian_step" %in% explicit_args && !is.null(fd_hessian_step))
      format(fd_hessian_step, scientific = FALSE, trim = TRUE, digits = 17)
  )
  .ferx_warn_fit_option_conflicts(model_file_opts, dedicated_explicit, settings_parts)

  fit_started_at <- Sys.time()
  # A refused fit re-raises with the engine's stable diagnostic code attached
  # (`E_UNKNOWN_BLOCK`, ...), so a caller can branch on the same identifier
  # `ferx_model_validate()` returns instead of matching prose (#367). See
  # `.ferx_engine_error()`. The re-validation reads only the model file and the
  # data, so its single-error fallback is confined when this call changes what
  # the fit runs (#521).
  fallback_stages <- .ferx_fit_fallback_stages(
    settings_parts$keys, method, covariance_arg, bloq_arg, mu_referencing_arg,
    sir_arg, gradient_arg
  )
  raw <- tryCatch(
    ferx_rust_fit(
      model_path = normalizePath(model),
      data_path = normalizePath(data),
      method = method,
      covariance = covariance_arg,
      verbose = verbose_arg,
      bloq_method = bloq_arg,
      threads = threads_arg,
      mu_referencing = mu_referencing_arg,
      sir = sir_arg,
      gradient = gradient_arg,
      settings_keys = settings_parts$keys,
      settings_values = settings_parts$values
    ),
    error = function(e) {
      stop(.ferx_engine_error(e, model, data, fallback_stages = fallback_stages))
    }
  )

  if (length(raw) == 0) {
    stop("Model fitting failed. Check model and data files.")
  }

  # The raw list becomes a `ferx_fit` in one place, shared with the search
  # tools: `ferx_covsearch()` and `ferx_allometry()` get a fitted candidate
  # back from the engine and must turn it into the same object this function
  # returns, without refitting it. See `.ferx_fit_from_raw()`.
  result <- .ferx_fit_from_raw(
    raw,
    model            = model,
    data             = data,
    gradient_arg     = gradient_arg,
    settings_used    = settings_used,
    model_file_opts  = model_file_opts,
    fit_started_at   = fit_started_at
  )

  if (!is.null(output)) {
    if (!is.character(output) || length(output) != 1L || is.na(output)) {
      stop("`output` must be a single .fitrx file path or NULL")
    }
    .ferx_relay_save(
      ferx_save_fit(result, output, include_data = isTRUE(include_data))
    )
  }

  result
}

# `ferx_fit(output =)` saves through `ferx_save_fit()`, whose warnings and
# errors name it (`ferx_save_fit: ...`, `ferx_save_fit(): ...`): a function
# the caller never called (#537). Re-signal them under `ferx_fit`'s name,
# keeping the condition's class and fields so a handler for e.g.
# `ferx_data_edited_error` still catches it. Conditions without the prefix
# pass through untouched.
.ferx_relay_save <- function(expr, as = "ferx_fit") {
  pattern <- "^ferx_save_fit(\\(\\))?: "
  rename <- function(cond) {
    cond$message <- sub(pattern, paste0(as, ": "), conditionMessage(cond))
    cond
  }
  withCallingHandlers(
    expr,
    warning = function(w) {
      if (!grepl(pattern, conditionMessage(w))) return()
      warning(rename(w))
      invokeRestart("muffleWarning")
    },
    error = function(e) {
      if (grepl(pattern, conditionMessage(e))) stop(rename(e))
    }
  )
}

# Extract legacy mu-reference detection entries from the warnings vector.
# This intentionally ignores warnings such as "not mu-referenced".
.ferx_mu_ref_detection_names <- function(warnings) {
  mu_ref_warnings <- grep(
    "^(\\[[^]]+\\]\\s*)?mu-ref:",
    warnings %||% character(0),
    value = TRUE
  )
  sub("^(\\[[^]]+\\]\\s*)?mu-ref:\\s*", "", mu_ref_warnings)
}

# Map the engine's gradient-kind label to the short tokens used by the
# `gradient` argument so requested/used can be compared at a glance.
# Returns NA_character_ when the engine field is missing or unrecognized so
# downstream display code can fall back gracefully on older binaries.
.ferx_short_gradient_label <- function(kind) {
  if (is.null(kind) || !nzchar(kind)) return(NA_character_)
  switch(kind,
    "analytic"           = "analytic",
    # The label engines before ferx-core #2949 wrote; bundles saved by them keep it.
    "analytic (Dual2)"   = "analytic",
    "finite differences" = "fd",
    # Every subject's compiled plan failed (ferx-core #2949, W_PLAN_FD_FALLBACK).
    "finite differences (compiled plan failed)" = "fd",
    "N/A"                = "N/A",
    kind
  )
}

# Compute Shapiro-Wilk normality test for each ETA, one row per ID.
# Returns a data.frame with columns: eta, W, p_val, flag.
# Converts the raw FFI sentinels (empty vec, NaN) to idiomatic R (NULL) and
# appends a warning when condition_number > 1000 (NONMEM convention).
# Inf is kept as-is: it signals a non-positive eigenvalue, which the covariance
# step already warned about (covariance_status != "computed").
# The fitted `block_sigma` residual correlations as a data frame, or NULL when
# the model declares none. Columns: sigma_i / sigma_j (1-based indices into
# `sigma`), name (the `EPS_A ~ EPS_B` label), rho, fixed, se. `se` is NA when
# the covariance step did not run, and on a FIXed entry (see below).
.ferx_residual_corr_frame <- function(result) {
  rho <- as.numeric(result$residual_correlation_rho %||% numeric())
  n <- length(rho)
  if (n == 0L) return(NULL)
  se <- as.numeric(result$se_residual_correlation %||% numeric())
  if (length(se) != n) se <- rep(NA_real_, n)
  fixed <- as.logical(result$residual_correlation_fixed %||% rep(FALSE, n))
  data.frame(
    sigma_i = as.integer(result$residual_correlation_i %||% rep(NA_integer_, n)),
    sigma_j = as.integer(result$residual_correlation_j %||% rep(NA_integer_, n)),
    name    = as.character(result$residual_correlation_names %||%
                             paste0("RHO(", seq_len(n), ")")),
    rho     = rho,
    fixed   = fixed,
    se      = .ferx_residual_corr_se(se, fixed),
    stringsAsFactors = FALSE
  )
}

# A FIXed residual correlation was not estimated, so it has no standard error:
# the engine's 0 would read as a perfectly determined rho. NA, with `fixed`
# saying why, as fit$estimates does (#451, #458). Every builder of
# fit$residual_correlations (ferx_fit(), ferx_covariance(), ferx_load_fit())
# goes through here. The bundle keeps the engine's 0.
.ferx_residual_corr_se <- function(se, fixed) {
  se[!is.na(fixed) & fixed] <- NA_real_
  se
}

.ferx_apply_cov_sentinels <- function(result) {
  result$eigenvalues <- if (length(result$cov_eigenvalues) == 0L) NULL else result$cov_eigenvalues
  result$condition_number <- if (is.nan(result$cov_condition_number)) NULL else result$cov_condition_number
  result$cov_eigenvalues <- NULL
  result$cov_condition_number <- NULL
  if (!is.null(result$condition_number) && is.finite(result$condition_number) &&
        result$condition_number > 1000) {
    # `union()`: a fit read back from a bundle already holds it.
    result$warnings <- union(
      result$warnings,
      sprintf(
        "High condition number (%.1f) -- parameter space may be ill-conditioned",
        result$condition_number
      )
    )
  }
  result
}

# `shapiro.test()` is hard-capped at 5000 observations; for larger N each
# ETA is systematically subsampled to 5000 values to keep the diagnostic
# from failing, and a single warning is emitted to flag that the result
# is approximate.
.ferx_compute_eta_normality <- function(ebe_etas) {
  if (is.null(ebe_etas) || !is.data.frame(ebe_etas)) {
    return(NULL)
  }
  # ebe_etas is purpose-built: ID + one column per BSV eta. The eta
  # declaration name is whatever the model file uses (ETA_CL, eta_CL,
  # RE_CL, ...), so a "^ETA" prefix filter would silently drop valid
  # columns from non-conventional models. Treat every non-ID column as
  # an eta.
  eta_cols <- setdiff(names(ebe_etas), "ID")
  if (length(eta_cols) == 0L) {
    return(NULL)
  }
  one_per <- ebe_etas[, eta_cols, drop = FALSE]
  sw_cap <- 5000L
  if (nrow(one_per) > sw_cap) {
    warning(
      "ETA normality: ", nrow(one_per), " subjects exceeds the ",
      sw_cap, "-sample limit of shapiro.test(); each ETA was subsampled ",
      "to ", sw_cap, " values. Shapiro-Wilk is also known to over-reject ",
      "normality at large N -- treat the result as a rough indicator and ",
      "prefer QQ-plots for diagnosis on large datasets.",
      call. = FALSE
    )
  }
  do.call(rbind, lapply(eta_cols, function(col) {
    vals <- one_per[[col]]
    vals <- vals[is.finite(vals)]
    if (length(vals) < 3L) {
      return(data.frame(
        eta = col, W = NA_real_, p_val = NA_real_, flag = "",
        stringsAsFactors = FALSE
      ))
    }
    if (length(unique(vals)) == 1L) {
      return(data.frame(
        eta = col, W = NA_real_, p_val = NA_real_, flag = "",
        stringsAsFactors = FALSE
      ))
    }
    if (length(vals) > sw_cap) {
      vals <- vals[round(seq.int(1L, length(vals), length.out = sw_cap))]
    }
    sw <- shapiro.test(vals)
    flg <- if (sw$p.value < 0.05) "[!]" else ""
    data.frame(
      eta = col, W = round(as.numeric(sw$statistic), 3),
      p_val = round(sw$p.value, 4), flag = flg, stringsAsFactors = FALSE
    )
  }))
}

# Internal: the engine's display label for each `method` token, or the
# engine's error for one it does not take. There is no method list on the R
# side, nor in the glue: a copy drifts each time the engine gains a method,
# which is how `"vi"` came to be refused (#506).
.ferx_method_labels <- function(method) {
  if (length(method) == 0L) return(character(0L))
  tryCatch(
    ferx_rust_method_token_labels(method),
    error = function(e) stop(conditionMessage(e), call. = FALSE)
  )
}

# Internal: rebuild the IMPMAP per-iteration parameter trace from the flat
# representation the Rust side returns (flat values + n_rows/n_cols/col_names)
# into a data.frame with one row per Monte-Carlo EM iteration.
.reconstruct_impmap_trace <- function(tr) {
  mat <- matrix(tr$flat, nrow = tr$n_rows, ncol = tr$n_cols, byrow = FALSE)
  df <- as.data.frame(mat)
  colnames(df) <- tr$col_names
  df
}

# Internal: was `impmap_trace = TRUE` actually requested by the caller, via
# either the `settings=` argument (already parsed into `settings_used`) or a
# `[fit_options] impmap_trace = true` line in the model file
# (`model_file_opts`, raw strings from the parser)?
.ferx_impmap_trace_requested <- function(settings_used, model_file_opts) {
  mf_val <- if ("impmap_trace" %in% names(model_file_opts)) {
    model_file_opts[["impmap_trace"]]
  } else {
    ""
  }
  isTRUE(settings_used[["impmap_trace"]]) ||
    identical(tolower(as.character(mf_val)), "true")
}

.FERX_BAYES_RHAT_THRESHOLD <- 1.01

# Styled "[!]" marker (yellow where colour is available, matching the shrinkage
# flag) when `max_rhat` exceeds the threshold; "" otherwise. Leading spaces
# separate it from the preceding text.
.ferx_bayes_rhat_flag <- function(max_rhat) {
  if (is.finite(max_rhat) && max_rhat > .FERX_BAYES_RHAT_THRESHOLD) {
    paste0("  ", .ferx_style("[!]", "yellow"))
  } else {
    ""
  }
}

# c(min, median, max) of every coefficient of a compact theta block, FIX ones
# included (ferx-core #1891), for the THETA BLOCKS lines of print.ferx_fit
# (#413): ferx-core's own `block_summary` (#1812), the one the engine's console
# report, format_summary and fit YAML print, so R cannot drift from it.
.ferx_theta_block_summary <- function(values) {
  ferx_rust_block_summary(as.numeric(values))
}

# One SIGMA row of print.ferx_fit(), newline included: a base sigma, or a
# [mixture] per-class sigma override, which reads on its base's scale. The row,
# and its CV%, is ferx-core's own format_sigma_row (ferx-core #3236): sigma * 100
# for a proportional sigma, sqrt(exp(sigma^2) - 1) * 100 for an SD on the log
# scale under log-transform-both-sides (`log_scale`), none for an additive
# sigma in observation units, and none for a sigma scaled per observation
# (`magnitude`: a `weight =`, a magnitude expression or a `power(...)` exponent,
# ferx-core #3251). FIX is `NAME [FIX]` with `SE = ---` (#563); an NA
# `se` (none computed, or held at a bound) is `N/A`. `width` pads the name: 16
# for a base sigma, 20 for an override, the pad of the OMEGA rows above it.
.ferx_sigma_row <- function(nm, s, typ, fixed, se, init_as_sd = FALSE, width = 16L,
                            log_scale = FALSE, magnitude = FALSE) {
  ferx_rust_sigma_row(nm, as.numeric(s), as.character(typ), isTRUE(log_scale),
                      isTRUE(magnitude), isTRUE(fixed), as.numeric(se),
                      isTRUE(init_as_sd), as.integer(width))
}

# -- The objective a SAEM fit reports (ferx-core #2973) ----------------------
#
# A SAEM fit's `ofv` is NONMEM's SAEM objective (SAEMOBJ) by default, which is
# not a likelihood, so `aic` and `bic` are NA. `saem_ofv = "imp"` / `"agq"`
# report a -2 log L instead, and `"focei"` the FOCE/Laplace value (with no
# `saem_objective` element). print() and summary() say which, in the same words.

# An information criterion for the console: "n/a" when the engine reports none.
.ferx_ic_str <- function(v) {
  v <- suppressWarnings(as.numeric(v %||% NA_real_))
  if (length(v) != 1L || !is.finite(v)) "n/a" else sprintf("%.4f", v)
}

# The lines under the OFV naming what it is; NULL when it is the FOCE/Laplace
# objective (every non-SAEM fit, and SAEM under `saem_ofv = "focei"`).
.ferx_saem_objective_lines <- function(fit) {
  so <- fit$saem_objective
  if (is.null(so)) return(NULL)
  num <- function(v) suppressWarnings(as.numeric(v %||% NA_real_))
  kind <- so$kind %||% NA_character_
  head <- switch(kind,
    saem = paste0(
      "OFV is the SAEM objective (NONMEM SAEMOBJ convention; not a likelihood). ",
      "No AIC/BIC: use settings = list(saem_ofv = \"imp\") for -2 log L."
    ),
    imp = {
      se <- num(so$mc_standard_error)
      k <- num(so$n_samples)
      sprintf("OFV is the importance-sampled -2 log L (MC SE %s%s).",
              if (is.finite(se)) sprintf("%.4f", se) else "n/a",
              if (is.finite(k)) sprintf(", %.0f samples/subject", k) else "")
    },
    agq = {
      n <- num(so$n_nodes)
      sprintf("OFV is the adaptive Gauss-Hermite -2 log L%s.",
              if (is.finite(n)) sprintf(" (%.0f nodes per random effect)", n) else "")
    },
    sprintf("OFV type: %s.", kind)
  )
  foce <- num(so$foce_ofv)
  c(head, if (is.finite(foce)) sprintf("FOCE/Laplace OFV at these estimates: %.4f", foce))
}

# -- The objective an IMP/IMPMAP fit reports (ferx-core #2654) ---------------
#
# After an estimating "imp" or "impmap" stage `ofv` is a final Laplace pass, not
# the importance-sampling marginal NONMEM METHOD=IMP reports. The engine labels
# it `OFV (Laplace)` in its report and `ofv_type: laplace` in its YAML, but the
# rule (`ofv_is_imp_laplace` in ferx-core src/io/output.rs) is private and the
# label never reaches the FitResult, so this mirrors it on the stage labels:
# the fit's method is IMP or IMPMAP and every stage after its last occurrence
# in the chain is IMP. A trailing `imp_eval_only` leaves `ofv` as it was, so
# `c("impmap", "imp")` keeps the label while `c("focei", "imp")` with
# `imp_eval_only = TRUE` (method FOCEI) does not; a trailing AGQ evaluation
# (method LAPLACE) replaces the objective and drops it.
.ferx_ofv_is_imp_laplace <- function(fit) {
  if (!is.null(fit$saem_objective)) return(FALSE)
  method <- fit$method
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("IMP", "IMPMAP")) return(FALSE)
  chain <- as.character(fit$method_chain %||% character())
  last <- if (method %in% chain) max(which(chain == method)) else length(chain)
  all(chain[seq_len(length(chain) - last) + last] == "IMP")
}

# The OFV row's name: "OFV (Laplace)" on an IMP/IMPMAP fit, else "OFV".
.ferx_ofv_label <- function(fit) {
  if (.ferx_ofv_is_imp_laplace(fit)) "OFV (Laplace)" else "OFV"
}

# The line under such an OFV row saying where the objective comes from; NULL on
# every other fit. Under IOV with kappa fixed at its EBE the IS value is a
# partial marginal, which NONMEM IMP does not report either (the engine's
# objective_notes() withholds its comparison advice then).
.ferx_imp_laplace_line <- function(fit) {
  if (!.ferx_ofv_is_imp_laplace(fit)) return(NULL)
  is_r <- fit$importance_sampling
  paste0(
    "OFV, AIC and BIC come from a final Laplace pass, not the IS marginal; ",
    if (is.null(is_r)) {
      "this fit carries no IS marginal."
    } else if (identical(is_r$kappa_treatment, "fixed_at_mode")) {
      "the IS marginal fixes kappa at its EBE (partial), so neither is comparable to NONMEM IMP."
    } else {
      "compare NONMEM METHOD=IMP objectives with the IS marginal (-2 log L (IS))."
    }
  )
}

#' @export
print.ferx_fit <- function(x, ...) {
  # Format the OMEGA and OMEGA_IOV rows before the first cat(): their field
  # checks (.ferx_check_row_fields()) refuse a fit they cannot read, and a
  # refusal half-way down left the header and THETA table in a capture.output()
  # or knitr chunk as a truncated report (#567). All or nothing.
  omega_rows <- .ferx_omega_rows(x)
  kappa_rows <- .ferx_kappa_rows(x)
  override_rows <- .ferx_mixture_override_rows(x)
  override_omega_rows <- if (is.null(override_rows)) {
    character()
  } else {
    .ferx_override_omega_rows(x, override_rows)
  }
  bar <- strrep("=", 60)
  cat(bar, "\n", sep = "")
  cat(" NONLINEAR MIXED EFFECTS MODEL ESTIMATION\n")
  cat(bar, "\n", sep = "")

  # Compact identification line: model and dataset on one line when both
  # present (a common case), else fall back to single-field lines.
  model_lbl <- if (!is.null(x$model_name) && nzchar(x$model_name)) x$model_name else NULL
  data_lbl  <- if (!is.null(x$data_name)  && nzchar(x$data_name))  x$data_name  else NULL
  if (!is.null(model_lbl) || !is.null(data_lbl)) {
    cat(sprintf(" Model: %-24s Dataset: %s\n",
                model_lbl %||% "(unnamed)",
                data_lbl %||% "(unnamed)"))
  }

  # Method | Gradient | Subjects | Obs - one pipe-separated line so the run's
  # shape fits in a single glance.
  sde_tag <- if (isTRUE(x$uses_sde)) " + SDE (EKF)" else ""
  method_str <- if (!is.null(x$method_chain) && length(x$method_chain) > 1) {
    paste(toupper(x$method_chain), collapse = " -> ")
  } else {
    toupper(x$method %||% "?")
  }
  method_str <- paste0(method_str, sde_tag)
  grad_str <- if (!is.null(x$gradient_used) && !is.na(x$gradient_used) &&
                    nzchar(x$gradient_used)) {
    toupper(x$gradient_used)
  } else {
    "?"
  }
  cat(sprintf(" Method: %s | Gradient: %s | Subjects: %s | Obs: %s\n",
              method_str, grad_str,
              format(x$n_subjects %||% NA),
              format(x$n_obs %||% NA)))
  # An `[odes]` model solved exactly rather than integrated (ferx-core #2021);
  # the same wording as the ferx CLI.
  if (isTRUE(x$ode_linear_exact)) {
    cat(" ODE solution: exact (linear system, matrix exponential)\n")
  }

  # STATUS line - the most important diagnostic; colour green / yellow / red
  # so the eye locks on it immediately. The verdict and its reasons are the
  # engine's (ferx-core #2799, `FitResult::status()`): the label, and the
  # reasons in its fixed order - evaluation only, budget spent, each critical
  # warning code, a failed covariance step, a collapse at the guard the step
  # did not hold. Nothing here re-derives them from `converged` or the warnings.
  st <- .ferx_fit_status(x)
  status_style <- switch(st$token,
    converged = "green",
    converged_with_issues = "yellow",
    "red"
  )
  status_tail <- character(0)
  if (length(st$reasons) > 0L) {
    status_tail <- c(status_tail, sprintf("(%s)", paste(st$reasons, collapse = ", ")))
  }
  if (!is.null(x$n_iterations)) status_tail <- c(status_tail, sprintf("%d iterations", x$n_iterations))
  if (!is.null(x$wall_time_secs)) status_tail <- c(status_tail, sprintf("%.1fs", x$wall_time_secs))
  status_tail_str <- if (length(status_tail) > 0L) paste0("   ", paste(status_tail, collapse = "   ")) else ""
  cat("\n STATUS: ", .ferx_style(st$label, status_style), status_tail_str, "\n", sep = "")

  # OFV / AIC / BIC on a single line, with the parameter-prior split under it
  # when the model declares one (the OFV above is then the penalized total).
  cat(sprintf(" %s: %.4f    AIC: %s    BIC: %s\n", .ferx_ofv_label(x), x$ofv,
              .ferx_ic_str(x$aic), .ferx_ic_str(x$bic)))
  saem_lines <- c(.ferx_saem_objective_lines(x), .ferx_imp_laplace_line(x))
  if (!is.null(saem_lines)) cat(paste0(" ", saem_lines, "\n"), sep = "")
  prior_line <- .ferx_prior_ofv_line(x)
  if (!is.null(prior_line)) cat(prior_line, "\n", sep = "")
  # A multi-start fit (ferx-core #2867): the engine's one line on whether the
  # starts agree, which otherwise sits among the info warnings.
  ms_line <- .ferx_multi_start_line(x)
  if (!is.null(ms_line)) cat(" ", ms_line, "  (fit$starts)\n", sep = "")

  # VARIATIONAL INFERENCE block (#507): the bound VI reports, how the run went,
  # and - when the OFV above is NaN - why, and how to get one.
  vi_lines <- .ferx_vi_report_lines(x)
  if (!is.null(vi_lines)) {
    cat("\n", .ferx_style("VARIATIONAL INFERENCE", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    cat(paste0(" ", vi_lines, "\n"), sep = "")
  }

  # DATA SELECTION block (only when [data_selection] rules were active).
  ex <- x$exclusions
  if (!is.null(ex)) {
    cat("\n", .ferx_style("DATA SELECTION", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    cat(sprintf(
      "  Records read: %d    Obs excl.: %d    Doses excl.: %d    Other excl.: %d\n",
      ex$n_records_total %||% 0L,
      ex$n_obs_excluded  %||% 0L,
      ex$n_dose_excluded %||% 0L,
      ex$n_other_excluded %||% 0L
    ))
    if (length(ex$excluded_subject_ids) > 0L)
      cat(sprintf("  Subjects excluded: %s\n",
                  paste(ex$excluded_subject_ids, collapse = ", ")))
    strip_pfx <- function(x) sub("^(ignore|accept): ", "", x)
    for (cond in ex$fired_ignore)
      cat(sprintf("  Fired ignore: %s\n", strip_pfx(cond)))
    for (cond in ex$fired_accept)
      cat(sprintf("  Fired accept: %s\n", strip_pfx(cond)))
  }

  if (!is.null(x$model_structure)) {
    cat("\n", .ferx_style("MODEL STRUCTURE (auto-derived)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    .ferx_print_structure(x$model_structure, x$profiled_blocks)
  }

  # THETA
  cat("\n", .ferx_style("THETA", "bold"), "\n", sep = "")
  cat(strrep("-", 60), "\n", sep = "")
  cat(sprintf("%-16s %12s %12s %10s\n", "Parameter", "Estimate", "SE", "%RSE"))
  cat(strrep("-", 52), "\n", sep = "")
  theta_names <- names(x$theta)
  if (is.null(theta_names)) theta_names <- paste0("THETA", seq_along(x$theta))
  # Logical mask of NN-weight thetas to skip - they appear in the compact
  # NEURAL NETWORKS block below (Option E). 1-based indices to match `seq_along`.
  nn_skip <- logical(length(x$theta))
  if (!is.null(x$neural_networks)) {
    for (nn in x$neural_networks) {
      if (!is.null(nn$weights_offset) && !is.null(nn$n_weights) && nn$n_weights > 0) {
        nn_skip[seq(nn$weights_offset + 1L, nn$weights_offset + nn$n_weights)] <- TRUE
      }
    }
  }
  # Large theta blocks (a level block or a counted `theta NAME[N]`) move to the
  # compact THETA BLOCKS summary below (#413). Which blocks is ferx-core's rule,
  # the one its own console report applies, not a threshold kept here.
  theta_blocks <- ferx_rust_compact_theta_blocks(as.character(theta_names))
  for (b in seq_along(theta_blocks$block)) {
    nn_skip[seq(theta_blocks$from[b], theta_blocks$to[b])] <- TRUE
  }
  for (i in seq_along(x$theta)) {
    if (nn_skip[i]) next
    est       <- x$theta[i]
    transform <- if (!is.null(x$theta_transforms) && length(x$theta_transforms) >= i) x$theta_transforms[i] else "identity"
    # A FIX theta: the engine reports SE 0, which is not a standard error
    # (#451). Keyed on the flag, never on SE == 0 - see .ferx_is_fixed().
    # Spelled as ferx-core's console and the OMEGA / KAPPA rows spell it:
    # `NAME [FIX]`, `---` for SE and %RSE (#563).
    label <- theta_names[i]
    if (.ferx_is_fixed(x$theta_fixed, i)) {
      label   <- paste(label, "[FIX]")
      se_val  <- NA_real_
      se_str  <- "---"
      rse_str <- "---"
    } else if (.ferx_se_held(x, "theta", i)) {
      # A held theta - a profiled level on its declared bound (ferx-core
      # #2112) or one collapsed onto the internal guard (#2797): estimated, so
      # no [FIX], but the engine's SE is not one. `N/A`, as ferx-core's
      # console prints it.
      se_val  <- NA_real_
      se_str  <- "N/A"
      rse_str <- "N/A"
    } else if (!is.null(x$se_theta) && length(x$se_theta) >= i) {
      se_val  <- x$se_theta[i]
      rse     <- if (abs(est) > 1e-12) abs(se_val / est) * 100 else NaN
      se_str  <- sprintf("%.6f", se_val)
      # Highlight high-uncertainty estimates (%RSE > 50) - same convention
      # used by the [!] shrinkage flag and by ferx_get_warnings() severity colours.
      rse_raw <- sprintf("%.1f", rse)
      rse_str <- if (!is.nan(rse) && rse > 50) .ferx_style(rse_raw, "yellow") else rse_raw
    } else {
      se_val  <- NA_real_
      se_str  <- "N/A"
      rse_str <- "N/A"
    }
    # `logit_probability` gets no tag: the estimate is already on (0, 1), so
    # there is no other scale to name.
    scale_tag <- switch(transform,
      log              = "  [log scale]",
      logit            = "  [logit scale]",
      ""
    )
    cat(sprintf("%-16s %12.6f %12s %10s%s\n", label, est, se_str, rse_str, scale_tag))
    # Natural-scale typical value for log/logit transforms
    if (transform == "log") {
      tv <- exp(est)
      ci_str <- if (!is.na(se_val)) {
        sprintf("95%% CI: [%.4f, %.4f]", exp(est - 1.96 * se_val), exp(est + 1.96 * se_val))
      } else ""
      cat(sprintf("  %-14s %12.4f                    %s\n", "(typical)", tv, ci_str))
    } else if (transform == "logit") {
      tv <- .ferx_inv_logit(est)
      ci_str <- if (!is.na(se_val)) {
        sprintf("95%% CI: [%.4f, %.4f]", .ferx_inv_logit(est - 1.96 * se_val), .ferx_inv_logit(est + 1.96 * se_val))
      } else ""
      cat(sprintf("  %-14s %12.4f                    %s\n", "(typical)", tv, ci_str))
    } else if (transform == "logit_probability" && !is.na(se_val)) {
      # No `(typical)` line - `est` is already the typical probability, printed
      # on the row above - but the interval is still worth showing, formed on
      # the logit scale so it stays inside (0, 1). Same interval the identical
      # model declared on a `logit` theta prints. See `.ferx_est_row()`.
      lg  <- .ferx_logit(est)
      jac <- est * (1 - est)
      if (isTRUE(!is.na(lg)) && isTRUE(jac > 1e-12)) {
        se_logit <- se_val / jac
        cat(sprintf("  %-14s %12s                    [%.4f, %.4f]\n", "(95% CI)", "",
                    .ferx_inv_logit(lg - 1.96 * se_logit),
                    .ferx_inv_logit(lg + 1.96 * se_logit)))
      }
    }
  }

  # THETA BLOCKS: one line per collapsed block, as ferx-core's report prints
  # it. Every level stays in x$theta, ferx_estimates() and x$theta_levels.
  if (length(theta_blocks$block) > 0L) {
    cat("\n", .ferx_style("THETA BLOCKS", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    for (b in seq_along(theta_blocks$block)) {
      idx <- seq(theta_blocks$from[b], theta_blocks$to[b])
      vals <- unname(x$theta[idx])
      s <- .ferx_theta_block_summary(vals)
      # A FIX coefficient is not free (ferx-core #1891): the count splits as
      # core's report does once any is fixed; min/median/max cover them all.
      n_fixed <- sum(vapply(idx, function(i) .ferx_is_fixed(x$theta_fixed, i), logical(1L)))
      count <- if (n_fixed == 0L) {
        sprintf("%d free coefficients", length(vals))
      } else {
        sprintf("%d free, %d FIX coefficients", length(vals) - n_fixed, n_fixed)
      }
      # A profiled block's levels were solved for, not searched (ferx-core
      # #1065); core's report marks the line the same way.
      profiled <- if (theta_blocks$block[b] %in% x$profiled_blocks) {
        ", profiled (not searched)"
      } else {
        ""
      }
      cat(sprintf("%s  %s%s   min %.4f  median %.4f  max %.4f\n",
                  theta_blocks$block[b], count, profiled, s[1], s[2], s[3]))
    }
    cat("  (every coefficient is in fit$theta)\n")
  }

  # NEURAL NETWORKS
  # Compact summary block when `[covariate_nn]` blocks are present (only
  # populated when ferx-r was built with `--features nn` and the model
  # declares NN blocks). The per-weight thetas (W_NN_*, B_NN_*) are still
  # in `x$theta`; this block exists so users get a readable overview
  # without scrolling past 100+ rows.
  if (!is.null(x$neural_networks) && length(x$neural_networks) > 0) {
    cat("\n", .ferx_style("NEURAL NETWORKS", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    for (nn in x$neural_networks) {
      shape_str <- paste(nn$shape, collapse = ", ")
      cat(sprintf(
        "%s  shape=[%s]  activation=%s/%s  n_weights=%d\n",
        nn$name, shape_str, nn$hidden_activation, nn$output_activation, nn$n_weights
      ))
      cat(sprintf("  inputs:  [%s]\n", paste(nn$input_names, collapse = ", ")))
      cat(sprintf("  outputs: [%s]\n", paste(nn$output_names, collapse = ", ")))
      if (length(nn$weights) > 0) {
        cat(sprintf(
          "  weights: min %.4f  max %.4f  mean %.4f  std %.4f\n",
          min(nn$weights), max(nn$weights), mean(nn$weights), stats::sd(nn$weights)
        ))
      }
    }
  }

  # OMEGA
  om <- x$omega
  if (is.null(dim(om))) om <- matrix(om, 1, 1)
  n_eta <- nrow(om)
  # A fixed-effects-only (naive-pooled) fit - ferx-core #989 - has no Omega to
  # report. Printing the header above an empty body reads as an estimation that
  # failed rather than one that was never requested; ferx-core's own console
  # output suppresses the same section. Everything below is already a no-op at
  # n_eta = 0 (the loops are over seq_len(n_eta), and om_corrs stays NULL).
  if (n_eta > 0L) {
    cat("\n", .ferx_style("OMEGA  (between-subject variability)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
  }
  # The rows - CV%/SD note, scale tag, FIX, SE - are ferx-core's console rows
  # (#543), the same formatter as the OMEGA_IOV rows below.
  cat(paste0(omega_rows, "\n"), sep = "")
  # Which pairs are reported, and each one's correlation, are ferx-core's
  # (offdiag_corrs, #547): a zero covariance - a structural zero of a
  # `block_omega` declared beside a diagonal `omega` (ferx-core #1018) - is
  # not reported. The line format is R's own label convention.
  om_corrs <- if (n_eta > 1L) .ferx_offdiag_corrs(om, x$omega_param_corr) else NULL
  if (!is.null(om_corrs) && nrow(om_corrs) > 0L) {
    cat("  --- Correlations ---\n")
    for (k in seq_len(nrow(om_corrs))) {
      i <- om_corrs$i[k]
      j <- om_corrs$j[k]
      cov_ij <- om_corrs$cov[k]
      corr_label <- if (om_corrs$param_corr[k]) "param corr" else "corr"
      se_ij <- .omega_se_at(x$se_omega, n_eta, i, j)
      # FIX spelled as on the rows above: ferx-core's `SE = ---` (#543).
      se_part <- if (.ferx_omega_is_fixed(x$omega_fixed, i, j)) {
        "  SE = ---"
      } else if (!is.na(se_ij)) {
        sprintf("  SE = %.6f", se_ij)
      } else {
        ""
      }
      has_nms <- !is.null(x$eta_names) && length(x$eta_names) >= i
      if (has_nms) {
        lbl_i <- if (nzchar(x$eta_names[i])) x$eta_names[i] else sprintf("OMEGA(%d,%d)", i, i)
        lbl_j <- if (nzchar(x$eta_names[j])) x$eta_names[j] else sprintf("OMEGA(%d,%d)", j, j)
        cat(sprintf(
          "  %s ~ %s : cov = %.6f  (%s = %.4f)%s\n",
          lbl_i, lbl_j, cov_ij, corr_label, om_corrs$corr[k], se_part
        ))
      } else {
        cat(sprintf(
          "  OMEGA(%d,%d) : cov = %.6f  (%s = %.4f)%s\n",
          i, j, cov_ij, corr_label, om_corrs$corr[k], se_part
        ))
      }
    }
  }

  # OMEGA_IOV (Inter-Occasion Variability)
  if (!is.null(x$omega_iov)) {
    cat("\n", .ferx_style("OMEGA_IOV  (inter-occasion variability)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    m_iov <- x$omega_iov
    if (is.null(dim(m_iov))) m_iov <- matrix(m_iov, 1, 1)
    n_kap <- nrow(m_iov)
    kap_names <- .ferx_kappa_labels(x$kappa_names, n_kap)
    # The rows - CV%/SD note, SE, a weighted kappa's weight line - are
    # ferx-core's console rows (#470); pooled shrinkage is in SHRINKAGE below.
    cat(paste0(kappa_rows, "\n"), sep = "")
    # block_kappa: pairs and correlations from ferx-core, as for OMEGA above.
    iov_corrs <- .ferx_offdiag_corrs(m_iov, x$omega_iov_param_corr)
    if (nrow(iov_corrs) > 0L) {
      cat("  --- Correlations ---\n")
      for (k in seq_len(nrow(iov_corrs))) {
        cat(sprintf(
          "  %s ~ %s : cov = %.6f  (%s = %.4f)\n",
          kap_names[iov_corrs$i[k]], kap_names[iov_corrs$j[k]], iov_corrs$cov[k],
          if (iov_corrs$param_corr[k]) "param corr" else "corr", iov_corrs$corr[k]
        ))
      }
    }
    if (!is.null(x$shrinkage_kappa_by_occ) &&
        is.data.frame(x$shrinkage_kappa_by_occ) &&
        nrow(x$shrinkage_kappa_by_occ) >= 1L) {
      cat("  --- Shrinkage by occasion ---\n")
      df_occ <- x$shrinkage_kappa_by_occ
      kap_cols <- setdiff(colnames(df_occ), "occ")
      # A slot no observation informs reads NaN (ferx-core#1911): it has no
      # shrinkage, so it is left out, and so is an occasion with none left.
      for (row_i in seq_len(nrow(df_occ))) {
        vals <- vapply(kap_cols, function(cn) df_occ[[cn]][row_i], numeric(1L))
        keep <- !is.na(vals)
        if (!any(keep)) next
        parts <- sprintf("%s %.1f%%", kap_cols[keep], vals[keep] * 100)
        cat(sprintf("  Occasion %d: %s\n", df_occ$occ[row_i], paste(parts, collapse = "  ")))
      }
    }
  }

  # SIGMA - sigma is on the SD scale (see ferx-core `docs/src/model-file/error-model.md`);
  # each row, CV% included, is ferx-core's (.ferx_sigma_row()).
  # An endpoint-only model has no residual error, so no section (#790).
  if (length(x$sigma) > 0L) {
    cat("\n", .ferx_style("SIGMA  (residual error)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
  }
  for (i in seq_along(x$sigma)) {
    nm  <- if (length(x$sigma_names) >= i && nzchar(x$sigma_names[i])) {
      x$sigma_names[i]
    } else {
      sprintf("SIGMA(%d)", i)
    }
    se <- if (!is.null(x$se_sigma) && length(x$se_sigma) >= i) x$se_sigma[i] else NA_real_
    # Collapsed onto the internal guard (ferx-core #2797): no SE.
    if (.ferx_se_held(x, "sigma", i)) se <- NA_real_
    cat(.ferx_sigma_row(
      nm, x$sigma[[i]],
      typ = if (length(x$sigma_types) >= i) x$sigma_types[[i]] else NA_character_,
      fixed = .ferx_is_fixed(x$sigma_fixed, i), se = se,
      init_as_sd = !is.null(x$sigma_init_as_sd) && length(x$sigma_init_as_sd) >= i &&
        isTRUE(x$sigma_init_as_sd[i]),
      log_scale = isTRUE(x$sigma_log_scale[i]),
      magnitude = isTRUE(x$sigma_magnitude[i])
    ))
  }

  # [mixture] per-class overrides (ferx-core #2833): each `omega(k)` /
  # `sigma(k)` override with its estimate and SE, in the rows of the family
  # it overrides - the engine's own OMEGA formatter for a class variance, the
  # SIGMA row above for a class sigma. Labelled `<base> (class <k>)`.
  if (!is.null(override_rows)) {
    cat("\n", .ferx_style("MIXTURE  (per-class overrides)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    # paste0() of no rows is one "\n": a sigma-only section would open blank.
    if (length(override_omega_rows) > 0L) cat(paste0(override_omega_rows, "\n"), sep = "")
    for (k in which(override_rows$kind == "sigma")) {
      i <- override_rows$index[k]
      cat(.ferx_sigma_row(
        override_rows$parameter[k], override_rows$estimate[k],
        typ = if (length(x$sigma_types) >= i) x$sigma_types[[i]] else NA_character_,
        fixed = override_rows$fixed[k], se = override_rows$se[k], width = 20L,
        log_scale = isTRUE(x$sigma_log_scale[i]),
        magnitude = isTRUE(x$sigma_magnitude[i])
      ))
    }
  }

  # SIR uncertainty
  if (!is.null(x$sir_ess)) {
    cat("\n", .ferx_style("SIR  (95% CI from sampling importance resampling)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    cat(sprintf("Effective sample size: %.1f\n", x$sir_ess))
    print_ci <- function(m) {
      if (is.null(m)) {
        return(invisible())
      }
      for (i in seq_len(nrow(m))) {
        cat(sprintf("  %s : [%.6f, %.6f]\n", rownames(m)[i], m[i, 1], m[i, 2]))
      }
    }
    print_ci(x$sir_ci_theta)
    print_ci(x$sir_ci_omega)
    print_ci(x$sir_ci_sigma)
    print_ci(x$sir_ci_kappa)
  }

  # Importance Sampling marginal log-likelihood (IMP terminal stage)
  if (!is.null(x$importance_sampling)) {
    is_r <- x$importance_sampling
    cat("\n", .ferx_style("IMPORTANCE SAMPLING  (marginal log-likelihood)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    cat(sprintf(
      "  -2 log L (IS): %.4f  (MC SE = %.4f, K = %d, df = %g)\n",
      is_r$minus2_log_likelihood,
      is_r$mc_standard_error,
      is_r$n_samples,
      is_r$proposal_df
    ))
    cat(sprintf(
      "  ESS / K: min = %.3f, median = %.3f\n",
      is_r$ess_min,
      is_r$ess_median
    ))
    if (identical(is_r$kappa_treatment, "fixed_at_mode")) {
      cat("  Note: kappa fixed at EBE (partial marginal - not fully comparable to NONMEM IMP)\n")
    }
    low_ids <- is_r$low_ess_subject_ids
    if (!is.null(low_ids) && length(low_ids) > 0L) {
      cat(sprintf(
        "  Low-ESS subjects (ESS/K below threshold): %d\n",
        length(low_ids)
      ))
    }
  }

  # BAYES posterior summary (method = "bayes", terminal stage)
  if (!is.null(x$bayes)) {
    b <- x$bayes
    cat("\n", .ferx_style("BAYES  (posterior summary)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    flag <- .ferx_bayes_rhat_flag(b$max_rhat)
    cat(sprintf(
      "  Chains: %d   Warmup: %d   Draws/chain: %d   Divergent: %d   Max R-hat: %.4f%s\n",
      as.integer(b$n_chains), as.integer(b$n_warmup),
      as.integer(b$n_draws_per_chain), as.integer(b$n_divergent),
      b$max_rhat, flag
    ))
    if (!is.null(b$param_names) && length(b$param_names) > 0L) {
      # Assemble the parallel posterior vectors into one table so the column
      # set is declared in a single place.
      tbl <- data.frame(
        param = b$param_names,
        mean = b$mean, sd = b$sd, q025 = b$q025, q975 = b$q975,
        rhat = b$rhat, ess = b$ess_bulk,
        stringsAsFactors = FALSE
      )
      cat(sprintf(
        "  %-14s %11s %10s %11s %11s %7s %8s\n",
        "Parameter", "Mean", "SD", "2.5%", "97.5%", "R-hat", "ESS"
      ))
      for (i in seq_len(nrow(tbl))) {
        cat(sprintf(
          "  %-14s %11.4g %10.4g %11.4g %11.4g %7.3f %8.0f\n",
          tbl$param[i], tbl$mean[i], tbl$sd[i],
          tbl$q025[i], tbl$q975[i], tbl$rhat[i], tbl$ess[i]
        ))
      }
    }
  }

  # SHRINKAGE - compact single-line layout: ETA_CL: 8.2%  ETA_V: 12.1%  ETA_KA: 34.7% [!]
  # The [!] flag (yellow when colour available) highlights values above 30%,
  # consistent with the %RSE highlighter in the THETA table.
  has_shrinkage <- (!is.null(x$shrinkage_eta) && any(!is.na(x$shrinkage_eta))) ||
    (!is.null(x$shrinkage_kappa) && any(!is.na(x$shrinkage_kappa))) ||
    (!is.null(x$shrinkage_eps) && !is.na(x$shrinkage_eps))
  if (has_shrinkage) {
    cat("\n", .ferx_style("SHRINKAGE", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    parts <- character(0)
    if (!is.null(x$shrinkage_eta)) {
      for (k in seq_along(x$shrinkage_eta)) {
        sh  <- x$shrinkage_eta[k]
        if (is.na(sh)) next
        lbl <- if (!is.null(x$eta_names) && length(x$eta_names) >= k && nzchar(x$eta_names[k])) x$eta_names[k] else sprintf("ETA%d", k)
        val <- sprintf("%.1f%%", sh * 100)
        flag <- if (sh * 100 > 30) paste0(" ", .ferx_style("[!]", "yellow")) else ""
        parts <- c(parts, sprintf("%s: %s%s", lbl, val, flag))
      }
    }
    # Pooled kappa shrinkage, which ferx-core's KAPPA rows (#470) do not carry.
    # Under nested levels it is pooled over the groups of the kappa's own
    # level, which the label says: `K_ST at STUDY` (ferx-core #1082).
    if (!is.null(x$shrinkage_kappa)) {
      kap_lbls <- .ferx_kappa_labels(x$kappa_names, length(x$shrinkage_kappa))
      kap_lvls <- x$kappa_levels
      for (k in seq_along(x$shrinkage_kappa)) {
        sh <- x$shrinkage_kappa[k]
        if (is.na(sh)) next
        lbl <- kap_lbls[k]
        if (length(kap_lvls) >= k && !is.na(kap_lvls[k]) && nzchar(kap_lvls[k])) {
          lbl <- paste(lbl, "at", kap_lvls[k])
        }
        flag <- if (sh * 100 > 30) paste0(" ", .ferx_style("[!]", "yellow")) else ""
        parts <- c(parts, sprintf("%s: %.1f%%%s", lbl, sh * 100, flag))
      }
    }
    if (!is.null(x$shrinkage_eps) && !is.na(x$shrinkage_eps)) {
      val <- sprintf("%.1f%%", x$shrinkage_eps * 100)
      flag <- if (x$shrinkage_eps * 100 > 30) paste0(" ", .ferx_style("[!]", "yellow")) else ""
      parts <- c(parts, sprintf("EPS: %s%s", val, flag))
    }
    if (length(parts) > 0L) cat(" ", paste(parts, collapse = "   "), "\n", sep = "")
  }

  # DIAGNOSTICS - compact: Covariance + condition number + DW on one line where possible.
  cov_status <- if (!is.null(x$covariance_status)) x$covariance_status else "unknown"
  cov_str <- switch(cov_status,
    computed      = "computed",
    failed        = .ferx_style("FAILED", "red"),
    not_requested = "not requested",
    cov_status
  )
  cond_part <- if (!is.null(x$condition_number)) {
    if (is.infinite(x$condition_number)) "Cond: Inf" else sprintf("Cond: %.1f", x$condition_number)
  } else NULL
  dw <- x$dw_statistic
  dw_part <- if (!is.null(dw) && !is.na(dw)) {
    sprintf("DW: %.2f [%s]", dw, .dw_label(dw))
  } else NULL
  iwres_part <- if (!is.null(x$iwres_lag1_r) && !is.na(x$iwres_lag1_r)) {
    sprintf("IWRES lag-1 r: %.3f", x$iwres_lag1_r)
  } else NULL
  diag_parts <- c(sprintf("Covariance: %s", cov_str), cond_part, dw_part, iwres_part)
  cat("\n", .ferx_style("DIAGNOSTICS", "bold"), "\n", sep = "")
  cat(strrep("-", 60), "\n", sep = "")
  cat(" ", paste(diag_parts, collapse = "   "), "\n", sep = "")

  # Run info - tighter; only show fields with useful content.
  cat("\n", .ferx_style("RUN INFO", "bold"), "\n", sep = "")
  cat(strrep("-", 60), "\n", sep = "")
  if (!is.null(x$gradient)) {
    cat(sprintf(" Gradient (requested): %s", x$gradient))
    if (!is.null(x$gradient_used) && !is.na(x$gradient_used)) {
      cat(sprintf("   (used: %s)", x$gradient_used))
    }
    cat("\n")
  }
  if (!is.null(x$ferx_version)) {
    cat(" ferx v", as.character(utils::packageVersion("ferx")),
        " (core v", x$ferx_version, ")\n", sep = "")
  }

  mfs <- x$model_file_settings %||% list()
  cs  <- x$call_settings %||% list()
  if (length(mfs) > 0L || length(cs) > 0L) {
    cat("\n", .ferx_style("SETTINGS  (model file / call-time override)", "bold"), "\n", sep = "")
    cat(strrep("-", 60), "\n", sep = "")
    all_keys <- union(names(mfs), names(cs))
    for (nm in all_keys) {
      mval <- mfs[[nm]]
      cval <- cs[[nm]]
      if (!is.null(mval) && !is.null(cval) &&
          !identical(tolower(as.character(mval)), tolower(as.character(cval)))) {
        cat(sprintf("  %-28s %s  [model: %s] *\n", nm, cval, mval))
      } else if (!is.null(cval)) {
        cat(sprintf("  %-28s %s\n", nm, cval))
      } else {
        cat(sprintf("  %-28s %s  [model only]\n", nm, mval))
      }
    }
    if (any(vapply(all_keys, function(nm) {
      mval <- mfs[[nm]]
      cval <- cs[[nm]]
      !is.null(mval) && !is.null(cval) &&
        !identical(tolower(as.character(mval)), tolower(as.character(cval)))
    }, logical(1L)))) {
      cat("  (* model file value overridden by call-time argument)\n")
    }
  }

  # Warning summary - a compact tally and a call-to-action rather than a wall
  # of message strings. Severity comes from the structured table
  # (.ferx_fit_warnings()); the bare count below is a fallback for an empty one.
  ws <- .ferx_fit_warnings(x)
  if (!is.null(ws) && is.data.frame(ws) && nrow(ws) > 0L) {
    n_crit <- sum(ws$severity == "critical")
    n_warn <- sum(ws$severity == "warning")
    n_info <- sum(ws$severity == "info")
    cat("\n", strrep("-", 60), "\n", sep = "")
    parts <- character(0)
    if (n_crit > 0) parts <- c(parts, .ferx_style(sprintf("%d critical", n_crit), "red"))
    if (n_warn > 0) parts <- c(parts, .ferx_style(sprintf("%d warning", n_warn), "yellow"))
    if (n_info > 0) parts <- c(parts, .ferx_style(sprintf("%d info", n_info), "dim"))
    cat(" ", paste(parts, collapse = "   "),
        "  --  call ", .ferx_style("ferx_get_warnings(fit)", "bold"),
        " for details\n", sep = "")
  } else if (length(x$warnings) > 0L) {
    cat("\n", strrep("-", 60), "\n", sep = "")
    cat(" ", length(x$warnings), " warning(s)  --  inspect fit$warnings\n", sep = "")
  }

  cat(bar, "\n", sep = "")
  invisible(x)
}

#' Summarize a ferx fit result
#'
#' Returns a compact list with the most-used diagnostic fields: model name,
#' dataset, estimation method (including the full chain when multiple methods
#' were chained), OFV/AIC/BIC, parameter estimates, standard errors, shrinkage,
#' effective settings, SIR ESS (when available), warnings, and run metadata.
#' Printing the returned object via \code{print()} or auto-printing formats
#' all fields in a human-readable layout.
#'
#' @param object A `ferx_fit` object returned by \code{\link{ferx_fit}}.
#' @param ... Ignored.
#' @return A `ferx_summary` list (invisibly). Fields include: \code{model_name},
#'   \code{data_name}, \code{method}, \code{method_chain}, \code{gradient},
#'   \code{gradient_used},
#'   \code{converged}, \code{ofv}, \code{aic}, \code{bic}, \code{n_subjects},
#'   \code{n_obs} (every observation record the engine scored, the count BIC
#'   uses, non-Gaussian records included),
#'   \code{n_parameters}, \code{n_iterations}, \code{theta},
#'   \code{se_theta}, \code{omega}, \code{se_omega}, \code{sigma},
#'   \code{se_sigma}, \code{mixture_overrides}, \code{se_mixture_overrides},
#'   \code{shrinkage_eta}, \code{shrinkage_eps},
#'   \code{covariance_status}, \code{eigenvalues}, \code{condition_number}
#'   (see \code{\link{ferx_fit}} for definitions), \code{wall_time_secs},
#'   \code{ferx_version}, \code{call_settings}, \code{model_file_settings},
#'   \code{sir_ess}, \code{importance_sampling}, \code{vi}, \code{warnings},
#'   \code{ebe_convergence_warnings}, \code{max_unconverged_subjects},
#'   \code{total_ebe_fallbacks}, \code{dw_statistic}, \code{iwres_lag1_r}.
#' @examples
#' \dontrun{
#' ex  <- ferx_example("warfarin")
#' fit <- ferx_fit(ex$model, ex$data)
#' summary(fit)
#'
#' # Chained estimation: SAEM warm-start followed by FOCEI refinement
#' fit_chain <- ferx_fit(ex$model, ex$data, method = c("saem", "focei"))
#' summary(fit_chain)
#'
#' # With custom settings (shown in the Settings block)
#' fit_custom <- ferx_fit(ex$model, ex$data,
#'   settings = list(optimizer = "slsqp", maxiter = 200L))
#' summary(fit_custom)
#' }
#' @family diagnostics
#' @export
summary.ferx_fit <- function(object, ...) {
  x <- object
  s <- list(
    model_name = x$model_name %||% NA_character_,
    data_name = x$data_name %||% NA_character_,
    gradient = x$gradient %||% NA_character_,
    gradient_used = x$gradient_used %||% NA_character_,
    method = x$method,
    method_chain = x$method_chain,
    converged = x$converged,
    ofv = x$ofv,
    # The engine's verdict (ferx-core #2799), for the Status line.
    status = .ferx_fit_status(x),
    # Parameter-prior split (ferx-core #254). Carried onto the summary object
    # so print.ferx_summary() can annotate its OFV line the same way
    # print.ferx_fit() does; both halves collapse to the unpriored values when
    # the model declares no prior.
    ofv_data = x$ofv_data,
    ofv_prior = x$ofv_prior,
    prior_summary = x$prior_summary,
    aic = x$aic,
    bic = x$bic,
    n_subjects = x$n_subjects,
    n_obs = x$n_obs,
    n_parameters = x$n_parameters,
    n_iterations = x$n_iterations,
    theta = x$theta,
    se_theta = x$se_theta,
    omega = x$omega,
    se_omega = x$se_omega,
    sigma = x$sigma,
    se_sigma = x$se_sigma,
    mixture_overrides = x$mixture_overrides,
    se_mixture_overrides = x$se_mixture_overrides,
    shrinkage_eta = x$shrinkage_eta,
    shrinkage_eps = x$shrinkage_eps,
    covariance_status = x$covariance_status,
    eigenvalues = x$eigenvalues,
    condition_number = x$condition_number,
    wall_time_secs = x$wall_time_secs,
    ferx_version = x$ferx_version,
    ebe_convergence_warnings = x$ebe_convergence_warnings,
    max_unconverged_subjects = x$max_unconverged_subjects,
    total_ebe_fallbacks = x$total_ebe_fallbacks,
    model_structure = x$model_structure,
    profiled_blocks = x$profiled_blocks %||% character(),
    call_settings = x$call_settings %||% list(),
    model_file_settings = x$model_file_settings %||% list(),
    sir_ess = x$sir_ess,
    importance_sampling = x$importance_sampling,
    # What a SAEM fit's OFV is (ferx-core #2973); NULL for a FOCE/Laplace OFV.
    saem_objective = x$saem_objective,
    bayes = x$bayes,
    # The VI result (#507), for the VI block print.ferx_summary() shows.
    vi = x$vi,
    warnings = x$warnings,
    uses_sde = isTRUE(x$uses_sde),
    ode_linear_exact = isTRUE(x$ode_linear_exact),
    dw_statistic = x$dw_statistic,
    iwres_lag1_r = x$iwres_lag1_r,
    saem_n_subjects_hmc = x$saem_n_subjects_hmc
  )
  class(s) <- "ferx_summary"
  s
}

#' @export
print.ferx_summary <- function(x, ...) {
  bar <- strrep("-", 50)
  cat(bar, "\n", sep = "")
  cat("ferx NLME Fit Summary\n")
  cat(bar, "\n", sep = "")

  cat(sprintf("Model:     %s\n", x$model_name %||% "?"))
  cat(sprintf("Dataset:   %s\n", x$data_name %||% "?"))
  cat(sprintf("Converged: %s\n", if (isTRUE(x$converged)) "YES" else "NO"))
  # The engine's verdict beside it (ferx-core #2799), as its own summary
  # prints it: the label, and the reasons in parentheses when there are any.
  st <- x$status
  if (is.list(st) && !is.null(st$label)) {
    cat(sprintf("Status:    %s%s\n", st$label,
                if (length(st$reasons) > 0L) sprintf(" (%s)", paste(st$reasons, collapse = ", ")) else ""))
  }

  sde_tag <- if (isTRUE(x$uses_sde)) " + SDE (EKF)" else ""
  if (!is.null(x$method_chain) && length(x$method_chain) > 1L) {
    cat("Method:    ", paste(toupper(x$method_chain), collapse = " -> "), sde_tag, "\n", sep = "")
  } else {
    cat(sprintf("Method:    %s%s\n", toupper(x$method %||% "?"), sde_tag))
  }
  used <- x$gradient_used
  if (is.null(used) || (length(used) == 1L && is.na(used))) {
    cat(sprintf("Gradient:  %s (requested)\n", x$gradient %||% "?"))
  } else {
    cat(sprintf("Gradient:  %s (requested) -> %s (used)\n",
                x$gradient %||% "?", used))
  }
  if (isTRUE(x$ode_linear_exact)) {
    cat("ODE:       exact (linear system, matrix exponential)\n")
  }
  cat(sprintf("ferx v%s (core v%s)\n",
              as.character(utils::packageVersion("ferx")),
              x$ferx_version %||% "?"))

  if (!is.null(x$bayes)) {
    b <- x$bayes
    cat(sprintf(
      "Bayes:     %d chains, %d draws/chain, max R-hat = %.4f%s\n",
      as.integer(b$n_chains), as.integer(b$n_draws_per_chain), b$max_rhat,
      .ferx_bayes_rhat_flag(b$max_rhat)
    ))
  }

  if (length(x$model_file_settings) > 0L || length(x$call_settings) > 0L) {
    cat("\nSettings (model file / call-time override):\n")
    all_keys <- union(names(x$model_file_settings), names(x$call_settings))
    for (nm in all_keys) {
      mval <- x$model_file_settings[[nm]]
      cval <- x$call_settings[[nm]]
      if (!is.null(mval) && !is.null(cval) &&
          !identical(tolower(as.character(mval)), tolower(as.character(cval)))) {
        cat(sprintf("  %-28s %s  [model: %s] *\n", nm, cval, mval))
      } else if (!is.null(cval)) {
        cat(sprintf("  %-28s %s\n", nm, cval))
      } else {
        cat(sprintf("  %-28s %s  [model only]\n", nm, mval))
      }
    }
    if (any(vapply(all_keys, function(nm) {
      mval <- x$model_file_settings[[nm]]
      cval <- x$call_settings[[nm]]
      !is.null(mval) && !is.null(cval) &&
        !identical(tolower(as.character(mval)), tolower(as.character(cval)))
    }, logical(1L)))) {
      cat("  (* model file value overridden by call-time argument)\n")
    }
  }

  if (!is.null(x$model_structure)) {
    ms <- x$model_structure
    iiv_str <- if (length(ms$iiv) > 0L) paste(ms$iiv, collapse = ", ") else "none"
    # Via the shared helper so a sample-size-weighted kappa (ferx-core #1031)
    # is annotated here exactly as print.ferx_fit() annotates it.
    iov_lbl <- .ferx_iov_labels(ms)
    iov_str <- if (length(iov_lbl) > 0L) paste(iov_lbl, collapse = ", ") else "none"
    res_str <- if (is.null(ms$residual)) "" else paste0("  |  Residual: ", ms$residual)
    cat(sprintf("\nStructure: %s  |  IIV: %s  |  IOV: %s%s\n",
                .ferx_format_structural(ms, x$profiled_blocks), iiv_str, iov_str,
                res_str))
  }

  cat(sprintf("\n%s: %.4f  AIC: %s  BIC: %s\n", .ferx_ofv_label(x), x$ofv,
              .ferx_ic_str(x$aic), .ferx_ic_str(x$bic)))
  saem_lines <- c(.ferx_saem_objective_lines(x), .ferx_imp_laplace_line(x))
  if (!is.null(saem_lines)) cat(paste0(saem_lines, "\n"), sep = "")
  prior_line <- .ferx_prior_ofv_line(x)
  if (!is.null(prior_line)) cat(prior_line, "\n", sep = "")
  vi_lines <- .ferx_vi_report_lines(x)
  if (!is.null(vi_lines)) {
    cat("Variational inference:\n")
    cat(paste0("  ", vi_lines, "\n"), sep = "")
  }
  cat(sprintf(
    "Subjects: %d  Obs: %d  Params: %s  Iter: %d\n",
    x$n_subjects, x$n_obs,
    if (is.null(x$n_parameters) || is.na(x$n_parameters)) "?" else format(x$n_parameters),
    x$n_iterations
  ))

  if (!is.null(x$shrinkage_eta) && any(!is.na(x$shrinkage_eta))) {
    sh_lbls <- if (!is.null(x$eta_names) && length(x$eta_names) == length(x$shrinkage_eta)) x$eta_names else sprintf("ETA%d", seq_along(x$shrinkage_eta))
    sh_str <- paste(sprintf("%s=%.1f%%", sh_lbls, x$shrinkage_eta * 100), collapse = "  ")
    cat("Shrinkage:", sh_str, "\n")
  }
  if (!is.null(x$shrinkage_eps) && !is.na(x$shrinkage_eps)) {
    cat(sprintf("EPS shrinkage: %.1f%%\n", x$shrinkage_eps * 100))
  }

  if (!is.null(x$dw_statistic) && !is.na(x$dw_statistic)) {
    cat(sprintf("DW: %.2f [%s]\n", x$dw_statistic, .dw_label(x$dw_statistic)))
    if (!is.null(x$iwres_lag1_r) && !is.na(x$iwres_lag1_r)) {
      cat(sprintf("lag-1 r: %.3f\n", x$iwres_lag1_r))
    }
  }

  if (!is.null(x$sir_ess)) {
    cat(sprintf("SIR ESS:   %.1f\n", x$sir_ess))
  }
  if (!is.null(x$importance_sampling)) {
    cat(sprintf(
      "IS -2logL: %.4f  (MC SE %.4f, ESS/K min %.2f)\n",
      x$importance_sampling$minus2_log_likelihood,
      x$importance_sampling$mc_standard_error,
      x$importance_sampling$ess_min
    ))
  }

  cov_str <- switch(x$covariance_status %||% "unknown",
    computed = "computed",
    failed = "FAILED",
    not_requested = "not requested",
    x$covariance_status
  )
  cond_str <- if (!is.null(x$condition_number)) {
    if (is.infinite(x$condition_number)) "  Cond: Inf" else sprintf("  Cond: %.1f", x$condition_number)
  } else ""
  wall <- if (!is.null(x$wall_time_secs)) sprintf("%.1fs", x$wall_time_secs) else "?"
  cat(sprintf("Covariance: %s%s  |  Wall time: %s\n", cov_str, cond_str, wall))

  warn_msgs <- x$warnings
  if (!is.null(x$ebe_convergence_warnings) && x$ebe_convergence_warnings > 0L) {
    warn_msgs <- c(warn_msgs, sprintf(
      "%d EBE convergence warning(s) (max unconverged subjects: %s)",
      x$ebe_convergence_warnings,
      x$max_unconverged_subjects %||% "?"
    ))
  }
  if (!is.null(x$total_ebe_fallbacks) && x$total_ebe_fallbacks > 0L) {
    warn_msgs <- c(warn_msgs, sprintf("%d EBE fallback(s)", x$total_ebe_fallbacks))
  }
  if (length(warn_msgs) > 0L) {
    cat("\nWarnings:\n")
    for (w in warn_msgs) cat("  *", w, "\n")
  }

  cat(bar, "\n", sep = "")
  invisible(x)
}

# Which failures of a `ferx_fit()` call the single-error fallback in
# `.ferx_engine_error()` may label (#521). That fallback re-validates the model
# file and the data and nothing else: a `settings` entry (`iov_occasion`,
# `iov_column`, ...), `ignore =` / `accept =` / `ignore_ids =`, or a dedicated
# argument that overrides `[fit_options]` (`method`, `covariance`, ...) is
# invisible to it, so its one finding can be false for the fit that ran -
# warfarin_iov with no occasion column fails validation with E_IOV_MISSING_OCC
# and fits with `settings = list(iov_occasion = "dose")`. With no such
# override, `NULL`: any failure may be labelled, as before. With one, only a
# failure to parse the model, which reads the file alone. A text match still
# applies to every failure, since the engine raising a finding's own message
# is that finding whatever the settings. `verbose` and `threads` change
# nothing a check looks at, so they do not count.
.ferx_fit_fallback_stages <- function(settings_keys, method, covariance_arg,
                                      bloq_arg, mu_referencing_arg, sir_arg,
                                      gradient_arg) {
  overridden <- length(settings_keys) > 0L || length(method) > 0L ||
    any(nzchar(c(covariance_arg, bloq_arg, mu_referencing_arg, sir_arg,
                 gradient_arg)))
  if (overridden) "^Error parsing model: " else NULL
}

# Emit a warning() for each model file [fit_options] key that disagrees with
# an explicit R call-time value. `dedicated_explicit` is a named list keyed by
# R argument name; entries are NULL for args the user did not pass explicitly
# (those silently defer to the model file). `settings_parts` is the output of
# .ferx_settings_to_strings(): every key in it was supplied by the caller.
.ferx_warn_fit_option_conflicts <- function(model_file_opts,
                                            dedicated_explicit,
                                            settings_parts) {
  if (length(model_file_opts) == 0L) return(invisible(NULL))

  warn <- function(key, model_val, call_val) {
    call_str  <- as.character(call_val)
    model_str <- as.character(model_val)
    # Compare what the engine makes of each value, not the text, so spellings
    # it treats as one (`threads` auto / 0, `gradient` ad / autodiff,
    # `bloq_method` drop / none, 1e5 / 100000) do not conflict (#505, #515).
    # NA - a value the engine refuses - falls back to the text; the fit itself
    # reports the bad value.
    same <- ferx_rust_fit_option_same(key, model_str, call_str)
    if (is.na(same)) same <- identical(tolower(model_str), tolower(call_str))
    if (!same) {
      warning(
        "Model file [fit_options] sets `", key, " = ", model_str,
        "` but ferx_fit() argument overrides it with `", call_str, "`.",
        " The call-time value will be used.",
        call. = FALSE
      )
    }
  }

  # Aliases the model file may use for each dedicated R argument.
  key_aliases <- list(
    method         = "method",
    covariance     = "covariance",
    bloq_method    = c("bloq_method", "bloq"),
    threads        = "threads",
    mu_referencing = "mu_referencing",
    sir            = "sir",
    gradient       = c("gradient", "gradient_method"),
    inits_from_nca = "inits_from_nca"
  )
  mf_names <- names(model_file_opts)
  for (arg in names(dedicated_explicit)) {
    call_val <- dedicated_explicit[[arg]]
    if (is.null(call_val)) next
    for (alias in key_aliases[[arg]]) {
      if (alias %in% mf_names) warn(alias, model_file_opts[[alias]], call_val)
    }
  }

  # Settings list keys are always explicit by construction.
  for (i in seq_along(settings_parts$keys)) {
    mkey <- tolower(settings_parts$keys[[i]])
    if (mkey %in% mf_names) {
      warn(mkey, model_file_opts[[mkey]], settings_parts$values[[i]])
    }
  }
  invisible(NULL)
}

# Reverse of the stringify step in .ferx_settings_to_strings: parse a single
# string value back to its natural R type for human-readable summary display.
.ferx_parse_setting_value <- function(v) {
  if (v == "true") return(TRUE)
  if (v == "false") return(FALSE)
  if (v == "null") return(NA)
  num <- suppressWarnings(as.numeric(v))
  if (!is.na(num)) return(num)
  v
}

# Convert a named-list of settings into two parallel character vectors for the
# Rust FFI. Each value is stringified in a Rust-parser-friendly form (logicals
# ? "true"/"false", numerics with full precision, NULL/NA ? "null"). Strict
# validation happens in Rust (apply_fit_option); here we only enforce shape.
.ferx_settings_to_strings <- function(settings) {
  if (is.null(settings)) {
    return(list(keys = character(0), values = character(0)))
  }
  if (!is.list(settings)) {
    stop("`settings` must be NULL or a named list")
  }
  if (length(settings) == 0L) {
    return(list(keys = character(0), values = character(0)))
  }
  nms <- names(settings)
  if (is.null(nms) || any(!nzchar(nms)) || anyDuplicated(nms) != 0L) {
    stop("`settings` must be a uniquely-named list (all entries must have a non-empty name)")
  }
  stringify <- function(key, v) {
    if (is.null(v) || (length(v) == 1L && is.na(v))) {
      return("null")
    }
    if (length(v) != 1L) {
      stop(sprintf("`settings$%s` must be a length-1 scalar", key))
    }
    if (is.logical(v)) {
      return(if (isTRUE(v)) "true" else "false")
    }
    if (is.numeric(v)) {
      # `sir_df = Inf` is the multivariate-normal proposal, `normal` in
      # `[fit_options]` (ferx-core #1819), as `ferx_sir(sir_df = Inf)` takes it.
      if (identical(key, "sir_df") && identical(v, Inf)) {
        return("normal")
      }
      if (!is.finite(v)) {
        stop(sprintf("`settings$%s` must be a finite number", key))
      }
      return(format(v, scientific = FALSE, trim = TRUE, digits = 17))
    }
    if (is.character(v)) {
      return(v)
    }
    stop(sprintf("`settings$%s` has unsupported type `%s`", key, class(v)[1L]))
  }
  values <- vapply(
    seq_along(settings),
    function(i) stringify(nms[i], settings[[i]]),
    character(1L)
  )
  list(keys = nms, values = values)
}

# Parse the [fit_options] block of a .ferx file into a named character vector.
# Keys are lower-cased; values are the raw trimmed strings from the file
# (before Rust type coercion). Returns an empty character(0) when the section
# is absent or empty. Uses .ferx_extract_blocks() so comments are stripped.
.ferx_parse_model_fit_options <- function(path) {
  blocks <- .ferx_extract_blocks(path)
  lines  <- blocks[["fit_options"]] %||% character(0)
  if (length(lines) == 0L) return(setNames(character(0), character(0)))
  parts <- lapply(strsplit(lines, "=", fixed = TRUE), function(x) {
    if (length(x) < 2L) return(NULL)
    list(key = tolower(trimws(x[[1L]])),
         val = trimws(paste(x[-1L], collapse = "=")))
  })
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0L) return(setNames(character(0), character(0)))
  keys <- vapply(parts, `[[`, character(1L), "key")
  vals <- vapply(parts, `[[`, character(1L), "val")
  setNames(vals, keys)
}
