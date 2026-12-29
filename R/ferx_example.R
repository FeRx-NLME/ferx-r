#' Get paths to example model and data files
#'
#' Returns file paths to bundled example models and datasets.
#' Called without arguments, lists available example names.
#'
#' @param name Name of the example (e.g. "warfarin"). If NULL, returns
#'   a character vector of available example names.
#'
#' @details
#' Available bundled examples:
#' \describe{
#'   \item{warfarin}{One-compartment oral PK (standard warfarin dataset).
#'     Ships a \code{.ferxsearch} \emph{structural} search space as
#'     \code{$search}: first-order absorption, no peripheral compartment and
#'     no lag time is one end of every axis the space names, so
#'     \code{\link{ferx_modelsearch}} decides them rather than confirming
#'     them}
#'   \item{warfarin_bloq}{One-compartment oral with BLOQ observations (M3 method)}
#'   \item{warfarin_iov}{One-compartment oral with inter-occasion variability
#'     (kappa). Ships a \code{.ferxsearch} \emph{inter-occasion} search space
#'     as \code{$search}: the model reads its occasions from \code{OCC} and
#'     carries one kappa, so \code{\link{ferx_iovsearch}} decides which of the
#'     others earn one}
#'   \item{warfarin_block_omega}{One-compartment oral with correlated random
#'     effects. Ships a \code{.ferxsearch} \emph{variability} search space as
#'     \code{$search}: the model already blocks ETA_CL with ETA_V and keeps
#'     ETA_KA diagonal, so \code{\link{ferx_iivsearch}} tests those decisions
#'     rather than confirming them}
#'   \item{warfarin_amd}{One-compartment oral, sharing \code{warfarin}'s
#'     dataset - the plainest model the data supports, kept plain so the
#'     pipeline has something to decide. Ships a \code{.ferxsearch} carrying a
#'     structural \emph{and} a variability space plus an \code{[amd]} section,
#'     so \code{\link{ferx_amd}} runs the whole sequence over it; the
#'     occasion, allometry and covariate steps are skipped, and the step table
#'     says why}
#'   \item{warfarin_saem}{One-compartment oral estimated with SAEM}
#'   \item{warfarin_additive_eta}{One-compartment oral with additive ETA on lag time}
#'   \item{warfarin_logit_f}{One-compartment oral with logit-normal bioavailability.
#'     Its data are an IV/oral crossover, so F is identifiable; F applies to
#'     the oral dose only (\code{ORAL = 1} on its dose record). The data come
#'     from the seeded generator \code{logit_f/simulate_datasets.R}}
#'   \item{warfarin_if}{Two-compartment oral with conditional if/else covariate (WT)}
#'   \item{one_cpt_iv}{One-compartment IV (analytical \code{one_cpt_iv})}
#'   \item{one_cpt_iv_pooled}{One-compartment IV with \emph{no random effects} --
#'     a fixed-effects-only (naive-pooled) fit (ferx-core #989). Every subject
#'     shares one CL and one V, and \code{sigma} alone carries the spread. With
#'     \code{n_eta = 0} there is no inner empirical-Bayes problem and no
#'     \code{log|Omega|} term, so FOCE/FOCEI collapse to plain maximum
#'     likelihood; \code{PRED} equals \code{IPRED} and \code{CWRES} equals
#'     \code{IWRES}. An \code{[error_model]} and its \code{sigma} are still
#'     required -- only Omega is optional. Anchored against a NONMEM 7.6.0 run
#'     of the same model written as \code{$OMEGA 0 FIX}}
#'   \item{two_cpt_iv}{Two-compartment IV bolus}
#'   \item{two_cpt_oral_cov}{Two-compartment oral with continuous covariates
#'     (WT, CRCL). Ships a \code{.ferxsearch} covariate search space as
#'     \code{$search} - see \code{\link{ferx_search_config}}}
#'   \item{two_cpt_oral_base}{The same model with \emph{no} covariate effect on
#'     any parameter, sharing \code{two_cpt_oral_cov}'s dataset. This is the
#'     model a search starts from: \code{\link{ferx_covsearch}} decides the WT
#'     and CRCL relations rather than being asked about ones the base already
#'     carries, and \code{\link{ferx_allometry}} can scale it without counting
#'     body size twice. Ships its own \code{.ferxsearch} as \code{$search}}
#'   \item{two_cpt_oral_global}{A \emph{one}-compartment, covariate-free model
#'     on the same dataset - under-specified on both axes at once, which is
#'     what \code{\link{ferx_globalsearch}} decides together rather than one
#'     at a time. Ships a \code{.ferxsearch} laying the structural and
#'     covariate statements out as one grid as \code{$search}}
#'   \item{three_cpt_iv}{Three-compartment IV bolus}
#'   \item{three_cpt_oral}{Three-compartment oral (analytical \code{three_cpt_oral})}
#'   \item{one_cpt_iv_ode, warfarin_ode, two_cpt_iv_ode, two_cpt_oral_cov_ode,
#'     three_cpt_iv_ode, three_cpt_oral_ode}{ODE-form transcriptions of the
#'     standard analytical models (\code{one_cpt_iv}, \code{warfarin} =
#'     one-cpt oral, \code{two_cpt_iv}, \code{two_cpt_oral_cov},
#'     \code{three_cpt_iv}, \code{three_cpt_oral}). Each shares its analytical
#'     counterpart's dataset and parameters; states are amounts and the
#'     observed concentration is read out with \code{[scaling] obs_scale = V}
#'     (or \code{V1}). Each system is linear, so the default
#'     \code{ode_method = "auto"} solves it exactly and its predictions match
#'     the closed form to rounding; \code{test-ode-analytical-equivalence.R}
#'     checks that and, with \code{ode_method = "rk45"}, the integrated path.}
#'   \item{mm_oral}{One-compartment oral with Michaelis-Menten elimination (ODE)}
#'   \item{warfarin_sde}{One-compartment oral as ODE with SDE process noise
#'     (\code{[diffusion]} block, EKF likelihood; \code{DIFF_CENTRAL} in theta)}
#'   \item{mm_multistart}{One-compartment oral with Michaelis-Menten elimination (ODE);
#'     starting values intentionally far from truth to demonstrate multi-start
#'     (\code{n_starts}, \code{start_sigma}, \code{multi_start_seed} in \code{settings})}
#'   \item{bioavailability}{One-compartment oral with logit-normal bioavailability F
#'     (analytical; THETA_F specified directly on the (0,1) scale). Its data are
#'     an IV/oral crossover, so F is identifiable; F applies to the oral dose
#'     only (\code{ORAL = 1} on its dose record). The data come from the
#'     seeded generator \code{logit_f/simulate_datasets.R}}
#'   \item{bioavailability_ode}{ODE equivalent of \code{bioavailability} - same model
#'     and data via explicit depot/central ODEs. The system is linear, so the
#'     default \code{ode_method = "auto"} solves it exactly rather than
#'     integrating it; name an integrator (\code{ode_method = "rk45"}) to
#'     compare the integrated path with the analytical one}
#'   \item{warfarin_dcm}{Two-compartment oral with a Deep Compartment Model
#'     covariate model: a small neural network (\code{[covariate_nn TYPICAL_PK]})
#'     reads WT + CRCL and outputs a multiplicative modulator on the baseline
#'     TVCL/TVV1/TVQ/TVV2/TVKA thetas (i.e. \code{CL = TVCL * TYPICAL_PK.CL *
#'     exp(ETA_CL)}), with lognormal IIV on top. Requires ferx-r built with the
#'     \code{nn} cargo feature.}
#'   \item{warfarin_scaled}{One-compartment oral (warfarin) demonstrating the
#'     \code{[scaling]} block (Form A). The dataset records AMT in micrograms
#'     (100 mg = 100,000 ug) while DV is in mg/L; \code{obs_scale = 1000}
#'     divides model predictions by 1000 so residuals are on the mg/L scale.
#'     Estimates should match the standard \code{warfarin} example.}
#'   \item{warfarin_iov_saem}{One-compartment oral (warfarin) with
#'     inter-occasion variability estimated by SAEM. Identical model to
#'     \code{warfarin_iov} but uses \code{method = saem}; demonstrates that
#'     SAEM fully supports IOV kappa parameters.}
#'   \item{warfarin_ltbs}{One-compartment oral (warfarin) with
#'     log-transform-both-sides (LTBS) residual error written as
#'     \code{log(DV) ~ additive(SIGMA_LOG)}. The engine log-transforms
#'     observations and predictions and fits additive (normal) error on
#'     the log scale; the residual is reported as
#'     \code{"additive (log-transformed)"}.}
#'   \item{warfarin_ss}{One-compartment oral (warfarin) demonstrating
#'     steady-state dosing. The dose row in the dataset has \code{SS = 1}
#'     and \code{II = 24} (once-daily interval). The engine resolves
#'     steady-state initial conditions automatically; no model changes are
#'     needed.}
#'   \item{transit_2cpt}{Two-compartment ODE model with 3-transit-compartment
#'     absorption, allometric scaling on CL/V1/V2 (reference WT = 70 kg).
#'     Transit compartments provide the absorption delay without a hard lag time.}
#'   \item{igd_inverse_gaussian}{One-compartment ODE model with Freijer & Post
#'     inverse-Gaussian absorption via the built-in \code{igd(mat, cv2)} input
#'     rate fed straight into central (the entire absorption delay in one term,
#'     no first-order \code{ka}). Paired with the NONMEM igd anchor dataset.}
#'   \item{biphasic_igd_absorption}{One-compartment ODE model with \emph{biphasic}
#'     inverse-Gaussian (Freijer & Post) absorption: two \code{igd(...)} pathways
#'     (a fast and a slow one) feeding central, split by a declared pathway fraction
#'     (\code{FR1*igd(...) + FR2*igd(...)}, \code{FR2 = 1 - FR1}). Demonstrates the
#'     shared input-rate fraction multiplier (ferx-core #388). Shares the NONMEM
#'     absorption anchor dataset (syntax demo, mildly mis-specified).}
#'   \item{weibull_absorption}{One-compartment ODE model with Weibull absorption
#'     via the built-in \code{weibull(td, beta)} input rate fed straight into
#'     central (the entire absorption delay in one term, no first-order
#'     \code{ka}); the shape \code{beta} selects the profile. Shares the NONMEM
#'     absorption anchor dataset.}
#'   \item{zero_order_absorption}{One-compartment ODE model with zero-order
#'     (constant-rate) absorption via the built-in \code{zero_order(dur)} input
#'     rate -- a modeled-duration infusion (NONMEM \code{RATE=-2}/\code{D1}) fed
#'     straight into central. Shares the NONMEM absorption anchor dataset.}
#'   \item{ss_absorption}{One-compartment ODE model demonstrating \emph{steady-state
#'     dosing} (\code{SS=1}, \code{II}) into a built-in absorption compartment
#'     (\code{first_order(ka)} forcing central) -- ferx-core #719 (gap 1). The
#'     engine equilibrates the periodic dosing \emph{through} the absorption
#'     kernel, so no explicit run-in of dose records is needed; this combination
#'     was previously rejected at parse time. Anchored to NONMEM 7.6.0 (ADVAN2
#'     TRANS2): the dataset's \code{DV} is the NONMEM population prediction and
#'     \code{\link{ferx_predict}} reproduces it to < 1e-4.}
#'   \item{infusion_absorption}{One-compartment ODE model demonstrating an
#'     \emph{infusion} (\code{RATE>0}) into a built-in absorption compartment
#'     (\code{first_order(ka)} forcing central) -- ferx-core #719 (gap 2). The
#'     infusion becomes the zero-order source feeding the kernel (a convolution
#'     of the infusion window with the absorption density), not a plain injection;
#'     this combination was previously rejected at parse time. Anchored to NONMEM
#'     7.6.0 (ADVAN2 TRANS2): the dataset's \code{DV} is the NONMEM population
#'     prediction and \code{\link{ferx_predict}} reproduces it to < 1e-4.}
#'   \item{parallel_absorption}{One-compartment ODE model with \emph{parallel}
#'     (dual first-order) absorption: two \code{first_order(ka)} pathways (a fast
#'     and a slow one) feeding central, split by a declared pathway fraction
#'     (\code{FR1*first_order(...) + FR2*first_order(...)}, \code{FR2 = 1 - FR1}).
#'     \code{first_order(ka)} exposes the classic first-order (Bateman) absorption
#'     as a composable input rate (ferx-core #505). Shares the NONMEM absorption
#'     anchor dataset (syntax demo, mildly mis-specified).}
#'   \item{mixed_absorption}{One-compartment ODE model with \emph{mixed}
#'     (zero-order + first-order) absorption: a \code{zero_order(dur)} input plus a
#'     \code{first_order(ka)} input feeding central, split by a declared pathway
#'     fraction (\code{FZO1*first_order(...) + FZO*zero_order(...)},
#'     \code{FZO1 = 1 - FZO}) (ferx-core #505). Shares the NONMEM absorption anchor
#'     dataset (syntax demo, mildly mis-specified).}
#'   \item{per_route_lag_absorption}{One-compartment ODE model with
#'     immediate-release + delayed-release absorption via the optional per-route
#'     \code{lag=} argument: two \code{first_order(ka)} pathways feeding central,
#'     split by a declared fraction, where the delayed-release pathway carries its
#'     own onset lag (\code{FR1*first_order(ka=KA1) + FR2*first_order(ka=KA2, lag=LAG2)}).
#'     \code{lag=} is a universal optional input-rate argument, additive on top of any
#'     compartment lagtime, so parallel / mixed routes can switch on at different times
#'     (ferx-core #856). Shares the NONMEM absorption anchor dataset (syntax demo,
#'     mildly mis-specified).}
#'   \item{sequential_absorption}{Sequential (zero-order then first-order)
#'     absorption: \code{zero_order(dur)} fills a depot, which empties to central
#'     by first-order \code{ka} (no dedicated keyword -- a composition). Paired
#'     with its own simulated dataset (\code{sequential_absorption/simulate_dataset.R}),
#'     dosing the depot (CMT 1) and observing central (CMT 2).}
#'   \item{transit_savic}{One-compartment oral ODE model with Savic
#'     transit-compartment absorption via the built-in \code{transit(n, mtt)}
#'     input rate. The number of transit compartments \code{n} is a single
#'     continuous (estimable) parameter, in contrast to \code{transit_2cpt}'s
#'     hand-coded chain of fixed integer compartments. Paired with the ferx-core
#'     transit anchor dataset (correct-specification parameter recovery).}
#'   \item{one_cpt_transit}{One-compartment model with Savic transit-compartment
#'     absorption as a fast \emph{analytic} closed form -- \code{pk
#'     one_cpt_transit(cl, v, n, mtt)} (ferx-core #611). The Gamma(N+1, KTR)
#'     absorption time feeds central directly (no first-order \code{ka}, no ODE
#'     solve), with exact FOCE/FOCEI sensitivities and a continuous, estimable
#'     \code{N}; the closed-form counterpart to \code{transit_savic}'s ODE
#'     \code{transit()} input rate. With \code{N = 0} it reduces to first-order
#'     oral. Shares the transit anchor dataset; because that data adds a
#'     first-order \code{ka} this \code{ka}-free fit is mildly mis-specified
#'     (syntax / workflow demo). Ships a \code{.ferxsearch}
#'     \emph{residual-error} search as \code{$search}: that mis-specification
#'     is what \code{\link{ferx_ruvsearch}} has something to find in the
#'     absorption-phase residuals}
#'   \item{two_cpt_transit}{Two-compartment analytic Savic transit-compartment
#'     absorption -- \code{pk two_cpt_transit(cl, v1, q, v2, n, mtt)} (ferx-core
#'     #634). The same Gamma(N+1, KTR) transit closed form as
#'     \code{one_cpt_transit}, superposed bi-exponentially onto a two-compartment
#'     disposition, with exact FOCE/FOCEI sensitivities and a continuous,
#'     estimable \code{N} (no ODE solve); the analytic counterpart to
#'     \code{transit_2cpt}'s hand-coded ODE transit chain. With \code{N = 0} it
#'     reduces to 2-cpt first-order oral. Paired with a 2-cpt transit-truth
#'     dataset simulated from the model - a genuine parameter-recovery example, in
#'     contrast to \code{one_cpt_transit}'s transit+\code{ka}-simulated anchor.}
#'   \item{one_cpt_transit_iov}{Analytic Savic transit-compartment absorption
#'     (\code{pk one_cpt_transit}) carrying \emph{inter-occasion variability}
#'     (IOV) on clearance -- a \code{kappa KAPPA_CL} random effect with
#'     \code{iov_column = OCC}. The analytic absorption closed forms
#'     originally rejected IOV; ferx-core #719 rerouted an IOV subject to the
#'     model's exact \code{transit()} ODE twin, and since ferx-core #1560 it
#'     stays analytic, on an exact event-driven walk that carries each dose's
#'     drug across the occasion boundary with closed-form predictions and
#'     FOCE/FOCEI gradients -- so no switch to a hand-written ODE model is
#'     needed. Paired with an 8-subject subset of the ferx-core transit+IOV
#'     NONMEM anchor dataset (three doses per subject, 48 h apart, near-complete
#'     washout) simulated from the model, so the fit recovers the
#'     data-generating parameters; the fit, standard errors included, takes
#'     well under a second.}
#'   \item{one_cpt_ig}{One-compartment oral model with inverse-Gaussian
#'     (Freijer & Post) absorption as an \emph{analytic} closed form -- \code{pk
#'     one_cpt_ig(cl, v, mat, cv2)} (ferx-core #790). The exponential-tilting
#'     closed form of the same IG absorption-time density that
#'     \code{igd_inverse_gaussian} reaches through the ODE \code{igd()}, with
#'     exact FOCE/FOCEI sensitivities independent of any ODE-solver tolerance and
#'     a uniform pk-line interface. Paired with an in-domain IG-truth dataset
#'     (NONMEM \code{$DES} anchored) - a genuine parameter-recovery example, in
#'     contrast to \code{igd_inverse_gaussian}'s transit-simulated data.}
#'   \item{two_cpt_ig}{Two-compartment oral model with analytic inverse-Gaussian
#'     absorption -- \code{pk two_cpt_ig(cl, v1, q, v2, mat, cv2)} (ferx-core
#'     #790). The same IG closed form as \code{one_cpt_ig} convolved onto a
#'     two-compartment disposition. Paired with a 2-cpt IG-truth dataset
#'     simulated from the model.}
#'   \item{tte_exponential}{Standalone time-to-event (TTE) model with an
#'     exponential hazard via the \code{[event_model]} block. Event times on
#'     CMT 2 follow \code{Exp(LAMBDA)} with \code{LAMBDA = TVLAMBDA *
#'     exp(ETA_LAMBDA)}; DV codes the censoring status (0 = right-censored,
#'     1 = exact event). Paired with the ferx-core TTE anchor dataset
#'     (administrative censoring at t = 30 h; recovers TVLAMBDA = 0.05).}
#'   \item{tte_weibull}{Standalone TTE model with a Weibull hazard via the
#'     \code{[event_model]} block, written in the compact TTE-only form (no
#'     \code{[structural_model]} / \code{[error_model]} / \code{[individual_parameters]}
#'     blocks). Event times on CMT 2 follow \code{Weibull(scale, shape)} with
#'     \code{scale = TVSCALE * exp(ETA_SCALE)} and \code{shape = TVSHAPE}. Paired
#'     with the ferx-core TTE anchor dataset (censoring at t = 60 h; recovers
#'     TVSCALE = 20, TVSHAPE = 1.5). The compact TTE-only syntax requires a recent
#'     ferx-r; older builds need placeholder PK blocks (cf. \code{tte_exponential}).}
#'   \item{tte_gompertz}{Standalone TTE model with a Gompertz hazard
#'     (\code{h(t) = alpha * exp(gamma * t)}) via the \code{[event_model]} block,
#'     compact TTE-only form. BSV is on the growth rate \code{gamma} (not the
#'     intercept \code{alpha}, which is collinear with it). Paired with the
#'     ferx-core TTE anchor dataset (recovers TVALPHA = 0.002, TVGAMMA = 0.05).}
#'   \item{tte_competing_risks}{Competing-risks TTE with two cause-specific
#'     exponential hazards on separate compartments (CMT 2 / CMT 3) linked by a
#'     shared frailty \code{ETA_F}, via two named \code{[event_model]} blocks. The
#'     observed event is whichever cause occurs first.
#'     \code{ferx_predict_survival()} reports per-cause cumulative incidence
#'     (\code{cif}) alongside all-cause survival (\code{survival_all}). Recovers
#'     the cause-specific rates TVLAMBDA_A = 0.10, TVLAMBDA_B = 0.06.}
#'   \item{pktte_joint}{Joint PK-TTE: a time-to-event endpoint whose hazard
#'     depends on the drug concentration, fit jointly with the PK. The
#'     \code{[event_model]} block's \code{hazard = H0 * exp(BETA * (central / V))}
#'     references the ODE PK state; ferx appends it as a cumulative-hazard ODE
#'     state (\code{d/dt(__chz) = hazard}) and estimates PK + TTE together by
#'     FOCEI, sharing the CL random effect (ferx-core #564). Oral dose on CMT 1,
#'     PK observed on CMT 2, event on CMT 3. \code{ferx_fit()},
#'     \code{ferx_predict_survival()} and \code{ferx_simulate()} are supported;
#'     simulating the event needs a finite \code{horizon} (administrative
#'     censoring time), e.g. \code{ferx_simulate(..., horizon = 24)}.}
#'   \item{binary_logistic}{Binary / logistic endpoint (\code{[binary_model]},
#'     ferx-core #760). A fixed-effects (\code{n_eta = 0}) logistic regression: the
#'     0/1 outcome DV on CMT 3 is Bernoulli with
#'     \code{logit P(DV = 1) = TH0 + THX * X + THT * TIME} - the exact analogue of
#'     base-R \code{glm(DV ~ X + TIME, family = binomial)} (reference intercept
#'     -0.775, X 0.870, TIME 0.827). \code{ferx_simulate()} draws a fresh 0/1
#'     outcome per record and returns it in \code{DV_SIM} on CMT 3 (ferx-r #271).}
#'   \item{ctmm_2state}{Continuous-time Markov model (\code{[markov_model]},
#'     \code{type = ctmm}): two states (awake = 0, asleep = 1) observed as the
#'     integer DV on CMT 5 at irregular times. The two log transition intensities
#'     are fixed effects (no random effects); each pair of consecutive
#'     observations is scored with \code{P(dt) = expm(Q dt)}. Mirrors ferx-core
#'     \code{examples/ctmm_2state.ferx}: 60 subjects simulated with
#'     \code{q01 = 0.5}, \code{q10 = 0.3}; ferx-core reports
#'     OFV 606.98, matching NONMEM 7.5.1.}
#'   \item{dtmm_2state}{Discrete-time Markov model (\code{[markov_model]},
#'     \code{type = dtmm}): each record's state (awake = 0, asleep = 1, CMT 5)
#'     depends on the subject's previous observed state; the transition
#'     probabilities are inverse logits, each with its own random effect, and
#'     DOSE shifts the awake-to-asleep one. A step is a record, whatever its
#'     spacing. Mirrors ferx-core
#'     \code{examples/dtmm_2state.ferx} with its NONMEM-anchor data (60
#'     subjects x 16 records; NONMEM 7.5.1 LAPLACE reaches OFV 1049.403). The
#'     PDV column is for NONMEM; ferx ignores it.}
#'   \item{rtte_exponential}{Repeated time-to-event (\code{[event_model]},
#'     \code{type = rtte}): several events per subject on CMT 2 with a constant
#'     hazard \code{TVLAMBDA * exp(ETA_LAMBDA)} (a shared frailty), clock
#'     forward; censoring at t = 20. Simulated with \code{TVLAMBDA = 0.15},
#'     omega 0.09. The model file estimates with SAEM; on this dataset (about
#'     3 events per subject) FOCEI reaches NONMEM's LAPLACE estimates.
#'     Mirrors ferx-core \code{examples/rtte_exponential.ferx}.}
#'   \item{rtte_weibull_reset}{Repeated time-to-event with a Weibull gap
#'     distribution and \code{clock = reset} (gap time / renewal): the hazard
#'     clock restarts at each event. Simulated with \code{TVSCALE = 5},
#'     \code{TVSHAPE = 1.5}, omega 0.09, censoring at t = 30. Mirrors ferx-core
#'     \code{examples/rtte_weibull_reset.ferx}.}
#'   \item{count_poisson}{Poisson count endpoint (\code{[count_model]},
#'     \code{type = poisson}, ferx-core #2877) with a random intercept: log mean
#'     \code{log(BASE) + BETA * (WT / 70 - 1) + GAM * TRT + ETA_C}, estimated by
#'     Laplace. 60 subjects x 6 records, simulated with \code{BASE = 4},
#'     \code{BETA = 0.8}, \code{GAM = -0.5}, omega 0.25 by the seeded base-R
#'     generator \code{count/simulate_dataset.R} (the data of ferx-core's NONMEM
#'     anchor \code{count_pois}).}
#'   \item{count_negbin}{Negative-binomial count endpoint
#'     (\code{type = negbin}): the \code{count_poisson} model plus a dispersion
#'     \code{r} (variance \code{lambda + lambda^2 / r}), on data simulated with
#'     \code{r = 3} by the same generator (ferx-core anchor \code{count_nb}).}
#'   \item{two_cpt_oral_cov_ode_template}{Two-compartment oral PK with covariates
#'     written with \code{ode_template two_cpt_oral(...)} in
#'     \code{[structural_model]}: ferx generates the standard disposition ODE
#'     (states, micro-constant RHS, and \code{obs_scale = V1}) instead of you
#'     hand-writing it. Identical predictions to the analytical
#'     \code{two_cpt_oral_cov} and the hand-ODE \code{two_cpt_oral_cov_ode}
#'     forms. Re-declaring a \code{d/dt(X)} in \code{[odes]} overrides only that
#'     compartment -- the standard way to attach a built-in absorption input
#'     such as \code{transit(...)}. (Requires ferx-core with
#'     FeRx-NLME/ferx-core#363.)}
#'   \item{warfarin_ode_lagtime}{One-compartment oral (warfarin) as an ODE model
#'     demonstrating the \code{LAGTIME} keyword in \code{[individual_parameters]}.
#'     Assigning to the reserved name \code{LAGTIME} delays every dose into
#'     compartment 1 (all of this example's doses) for that subject by the
#'     individual lag time; no change to the ODE equations is
#'     needed. IIV on \code{LAGTIME} is log-normal; individual lag times are
#'     recovered in \code{fit$individual_estimates}. Contrast with the
#'     \code{lagtime=} argument used in analytical PK solvers
#'     (\code{warfarin_additive_eta}).}
#'   \item{emax_pkpd}{Simultaneous PK/PD: oral 1-compartment PK plus an
#'     effect-compartment Emax PD readout, fit jointly with a SEPARATE
#'     residual error model per endpoint via a per-CMT \code{[error_model]}
#'     block (\code{CMT=2: DV ~ proportional(...)} for plasma,
#'     \code{CMT=3: DV ~ additive(...)} for the PD effect). Demonstrates
#'     multi-endpoint fitting. Both per-CMT readouts are differentiated
#'     analytically, so the default \code{gradient = auto} applies.}
#'   \item{emax_timecourse}{Compartment-free Emax response-time model -- the
#'     NONMEM \code{$PRED} equivalent. The assignments in
#'     \code{[structural_model]} calculate \code{y} directly for each
#'     observation, with no \code{pk}, \code{ode}, compartments, doses, or
#'     integration. Paired with a fully synthetic 30-subject dataset generated
#'     from a fixed seed and anchored against the equivalent NONMEM model.}
#'   \item{mbma_canakinumab}{Case Study 2 of Bracis et al. (CPT
#'     Pharmacometrics Syst Pharmacol 2026;15:e70158,
#'     doi:10.1002/psp4.70158): 9 rheumatoid-arthritis studies, 15 arms,
#'     longitudinal ACR20 responder proportions for placebo, abatacept,
#'     adalimumab and canakinumab. An Emax time course on the logit of the
#'     responder proportion, between-study variability and between-arm
#'     variability weighted by arm size (\code{kappa ... weight = NARM}) on
#'     logit(Emax), a drug effect on Emax per drug, an adalimumab effect on
#'     T50, and a residual weighted by \code{1 / sqrt(NARM)} with sigma
#'     estimated. The fit reproduces NONMEM's FOCE-I optimum of the
#'     published model.
#'     \strong{The data are licensed \href{https://creativecommons.org/licenses/by-nc-nd/4.0/}{CC BY-NC-ND 4.0}, not MIT}: ferx ships them
#'     by the authors' written permission, and no commercial use of the data
#'     is granted. See \code{system.file("COPYRIGHTS", package = "ferx")} and
#'     \code{mbma_canakinumab/README.md} in the examples folder. The Docker
#'     images leave this example out, since the permission does not cover
#'     them; install ferx from GitHub to use it.}
#'   \item{mbma_naproxen}{The published naproxen-vs-placebo MBMA case study
#'     of Boucher and Bennetts (CPT Pharmacometrics Syst Pharmacol
#'     2018;7(5):288-297, doi:10.1002/psp4.12299): 18 osteoarthritis trials,
#'     36 arms, longitudinal WOMAC pain. A compartment-free Emax time course
#'     on the arm mean, between-study variability on E0 and Emax, covariate
#'     effects of a flare trial design and of naproxen, and each arm weighted
#'     by its reported standard error (DV and the prediction both divided by
#'     \code{WPSE}, sigma fixed to 1). The fit reproduces the published
#'     estimates, among them the naproxen effect on Emax (0.79).
#'     \strong{The data are licensed \href{https://creativecommons.org/licenses/by-nc/4.0/}{CC BY-NC 4.0}, not MIT}: ferx ships them
#'     by the authors' written permission, and no commercial use of the data
#'     is granted. See \code{system.file("COPYRIGHTS", package = "ferx")} and
#'     \code{mbma_naproxen/README.md} in the examples folder. The Docker
#'     images leave this example out, since the permission covers the R
#'     package only; install ferx from GitHub to use it.}
#'   \item{mbma_placebo}{Compartment-free model-based meta-analysis (MBMA) of
#'     arm-level summary data: 6 synthetic studies with a placebo arm and 2-3
#'     dose arms each, observed at 4 visits. A study-by-visit placebo level
#'     block \code{PLACEBO[STUDY, TIME]} (\code{contrast = sum_to_zero_within},
#'     so \code{TVE0} is each study's mean placebo level over its visits), an
#'     Emax dose-response over time, between-study variability on the baseline,
#'     between-arm variability weighted by arm size (\code{weight = NARM}), and
#'     inverse-variance weighting (\code{weight = SE}, sigma fixed to 1). The
#'     data come from a seeded base-R generator,
#'     \code{mbma_placebo/simulate_dataset.R}, shaped with
#'     \code{\link{ferx_mbma_data}}. The fitted levels cover only the
#'     (study, visit) cells in the data, so simulate on that grid.}
#'   \item{nested_levels}{Compartment-free Emax model on arm-level means with
#'     three nested levels of random effects: 12 sponsors (the subject,
#'     \code{ID}), 2 studies per sponsor and 2 arms per study, 5 visits per
#'     arm. \code{level STUDY by STUDY in ID} and
#'     \code{level ARM by ARM in STUDY} declare the levels (the labels are
#'     local, nested by key), \code{kappa K_ST ... at STUDY} and
#'     \code{kappa K_ARM ... at ARM weight = NARM} put a kappa at each, the
#'     arm one scaled by arm size. The data are synthetic: ferx-core's NONMEM
#'     anchor \code{nested_levels_3} (MIT). FOCEI from the model's initial
#'     estimates reaches NONMEM 7.6.0's optimum, OFV 107.04357.}
#'   \item{warfarin_derived}{One-compartment oral (warfarin) with a
#'     \code{[derived]} block demonstrating per-row expressions (KE, T_HALF),
#'     aggregates (CMAX, TMAX, CMAX_D1), numeric integration (AUC_0_72,
#'     AUC_TAU, AUC_DV_72), and an \code{[output]} block echoing CL, V, KA.
#'     Uses TAFD and TAD as built-in context variables.}
#'   \item{warfarin_derived_pkpd}{One-compartment oral (warfarin) with PD
#'     effect and time-above-MEC derived quantities. Demonstrates TAD-gated
#'     Cmax and \code{integral(1.0, IPRED > MEC, window=24)} for time above
#'     minimum effective concentration.}
#'   \item{two_cpt_oral_derived}{Two-compartment oral PK with micro-rate
#'     constants and day-specific Cmax computed in \code{[derived]}.
#'     Demonstrates \code{integral(IPRED, from=0, to=168)} and periodic AUC.}
#'   \item{warfarin_addl}{One-compartment oral (warfarin) with ADDL-column
#'     dosing. A single EVID=1 row with ADDL=6, II=24 is expanded to seven
#'     daily doses at read time; TAD resets at each expanded dose automatically.
#'     Demonstrates daily trough accumulation over seven doses and CMIN_TAU
#'     using \code{TAD < 1e-10} for floating-point-safe trough detection.}
#'   \item{warfarin_ode_time}{One-compartment oral (warfarin) as an ODE model
#'     demonstrating \code{TIME}, \code{T}, \code{TAFD}, and \code{TAD} inside
#'     \code{[odes]} RHS expressions; accumulator compartments for AUC and
#'     time-above-threshold.}
#'   \item{warfarin_data_selection}{One-compartment oral (warfarin) demonstrating
#'     the \code{[data_selection]} block. Observations below a surrogate LLOQ
#'     (\code{DV < 1.0} mg/L) are excluded at read time without modifying the
#'     CSV, equivalent to NONMEM \code{$DATA IGNORE=}. Exclusion counts are reported
#'     in \code{fit$exclusions} and echoed by \code{print.ferx_fit()} and
#'     \code{ferx_runlog()}.}
#'   \item{adaptive_tdm}{State-reactive (adaptive / feedback) dosing: a
#'     vancomycin-style TDM trough titration. The dose is decided at run time --
#'     the model's \code{[adaptive_dosing]} block titrates the next q12h dose to
#'     drive the measured (assay-noised) pre-dose trough into a 10-20 mg/L window.
#'     Run with \code{\link{ferx_simulate_adaptive}} (not \code{ferx_fit}); here
#'     the base subjects are dose-free, so the controller supplies every dose (see
#'     \code{adaptive_vanco_loading} for a pre-scheduled loading dose). Returns the
#'     concentration trajectories, the realized dose ledger, and the per-decision
#'     log (ferx-core epic #391).}
#'   \item{adaptive_vanco_loading}{State-reactive dosing with a \strong{pre-scheduled
#'     loading dose}: a vancomycin AUC/trough titration where the data carries a
#'     1500 mg loading dose (an \code{EVID = 1} row) and the
#'     \code{[adaptive_dosing]} controller augments it, titrating the q24h
#'     maintenance dose to a 10-15 mg/L window. Demonstrates that base subjects
#'     need not be dose-free. Note the loading dose is a base dose, so it is absent
#'     from the returned dose ledger and from \code{metrics$CUM_DOSE} (which counts
#'     controller doses only). Run with \code{\link{ferx_simulate_adaptive}}
#'     (ferx-core #702 / #929).}
#' }
#' Call \code{ferx_example()} with no arguments to list all available names.
#'
#' Each example has a matching end-to-end R script installed with the package.
#' List all scripts with:
#' \preformatted{
#' list.files(system.file("examples", package = "ferx"), pattern = "\\.R$")
#' }
#' Open any script directly in RStudio with \code{file.show()} or
#' \code{file.edit()}, for example:
#' \preformatted{
#' file.edit(system.file("examples", "ex1_warfarin.R",     package = "ferx"))
#' file.edit(system.file("examples", "ex_warfarin_dcm.R",  package = "ferx"))
#' }
#'
#' @return If \code{name} is NULL, a character vector of available examples.
#'   Otherwise, a list with components:
#'   \item{model}{Path to the .ferx model file}
#'   \item{data}{Path to the NONMEM-format CSV data file}
#'   \item{search}{Path to the example's \code{.ferxsearch} search
#'     configuration, for the examples that ship one. Absent otherwise, so
#'     \code{ex$search} is \code{NULL} for an example with no search space.}
#'
#' @examples
#' ferx_example()                        # list all available example names
#' ex <- ferx_example("warfarin")
#' ex$model
#' ex$data
#'
#' # List all bundled example scripts:
#' list.files(system.file("examples", package = "ferx"), pattern = "\\.R$")
#'
#' \dontrun{
#' # Open a script in RStudio to read or run it:
#' file.edit(system.file("examples", "ex1_warfarin.R", package = "ferx"))
#'
#' # Deep Compartment Model (requires nn cargo feature):
#' dcm <- ferx_example("warfarin_dcm")
#' fit <- ferx_fit(dcm$model, dcm$data, method = "focei")
#' fit$neural_networks[[1]]$shape   # NN layer dimensions
#' file.edit(system.file("examples", "ex_warfarin_dcm.R", package = "ferx"))
#' }
#'
#' @family utilities
#' @export
ferx_example <- function(name = NULL) {
  models_dir <- system.file("examples", "models", package = "ferx")
  if (models_dir == "") {
    stop("Example files not found. Is ferx installed?")
  }

  # Some example model files share a dataset with an existing example.
  # Maps example name -> data file name (without .csv extension).
  .data_aliases <- list(
    warfarin_derived        = "warfarin",
    warfarin_derived_pkpd   = "warfarin",
    warfarin_ode_time       = "warfarin",

    warfarin_data_selection = "warfarin",

    # The AMD starting model: the same dataset as `warfarin`, so the pipeline's
    # decisions are comparable with the model that made them by hand.
    warfarin_amd            = "warfarin",

    two_cpt_oral_derived    = "two_cpt_oral_cov",

    # The covariate-free base of two_cpt_oral_cov: same dataset, so a search
    # that adds WT / CRCL relations is comparable with the model that has them.
    two_cpt_oral_base       = "two_cpt_oral_cov",

    # The global search's starting model: one compartment and no covariates on
    # the same dataset, so the grid it searches is comparable with the model
    # the stepwise tools reach one axis at a time.
    two_cpt_oral_global     = "two_cpt_oral_cov",

    # ODE-form siblings of the standard analytical models share their
    # analytical counterpart's dataset, so the two can be verified to give
    # identical predictions (test-ode-analytical-equivalence.R).
    warfarin_ode            = "warfarin",
    one_cpt_iv_ode          = "one_cpt_iv",
    two_cpt_iv_ode          = "two_cpt_iv",
    two_cpt_oral_cov_ode    = "two_cpt_oral_cov",
    three_cpt_iv_ode        = "three_cpt_iv",
    three_cpt_oral_ode      = "three_cpt_oral",

    # `ode_template`-generated disposition; shares the analytical dataset so it
    # can be verified identical to both the analytical and hand-ODE forms.
    two_cpt_oral_cov_ode_template = "two_cpt_oral_cov",

    # Built-in inverse-Gaussian absorption (igd); paired with the ferx-core
    # NONMEM igd anchor dataset.
    igd_inverse_gaussian = "igd_oral",

    # Built-in biphasic IG via the shared pathway-fraction multiplier
    # (FR1*igd + FR2*igd, ferx-core #388); shares the absorption anchor dataset.
    biphasic_igd_absorption = "igd_oral",

    # Built-in Weibull absorption (weibull); shares the same ferx-core NONMEM
    # absorption anchor dataset.
    weibull_absorption = "igd_oral",

    # Built-in zero-order absorption (zero_order); shares the same ferx-core
    # NONMEM absorption anchor dataset (sequential_absorption has its own data).
    zero_order_absorption = "igd_oral",

    # Parallel (dual first-order) and mixed (zero-order + first-order) absorption
    # via first_order() composition (ferx-core #505); share the absorption anchor
    # dataset (syntax demo, mildly mis-specified).
    parallel_absorption = "igd_oral",
    mixed_absorption    = "igd_oral",

    # Per-route absorption lag (IR + delayed-release via per-route lag=); shares the
    # absorption anchor dataset (syntax demo, mildly mis-specified) (ferx-core #856).
    per_route_lag_absorption = "igd_oral",

    # Built-in Savic transit-compartment absorption (transit()); paired with the
    # ferx-core transit anchor dataset.
    transit_savic = "transit_oral",

    # Analytic Savic transit absorption fed straight into central (no first-order
    # ka), the fast closed-form `pk one_cpt_transit` (ferx-core #611). Shares the
    # transit anchor dataset; mildly mis-specified vs the transit+ka generator.
    one_cpt_transit = "transit_oral"
  )

  available <- tools::file_path_sans_ext(list.files(models_dir, pattern = "\\.ferx$"))

  if (is.null(name)) {
    return(available)
  }

  if (!name %in% available) {
    stop(
      "Example '", name, "' not found. Available examples: ",
      paste(available, collapse = ", ")
    )
  }

  data_name <- .data_aliases[[name]] %||% name
  out <- list(
    model = system.file("examples", "models", paste0(name,      ".ferx"), package = "ferx"),
    data  = system.file("examples", "data",   paste0(data_name, ".csv"),  package = "ferx")
  )
  # A `.ferxsearch` search space is optional and per example; `system.file()`
  # returns "" when there is none, which stays out of the returned list rather
  # than becoming an empty path a caller would pass to ferx_search_config().
  search <- system.file("examples", "search", paste0(name, ".ferxsearch"),
                        package = "ferx")
  if (nzchar(search)) out$search <- search
  out
}
