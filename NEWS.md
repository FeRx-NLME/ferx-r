# ferx 0.5.0

## Known issues

- The [CHANGELOG](https://github.com/FeRx-NLME/ferx-core/blob/51e9e3027342793a1e146798cddee372f7e2fcaa/CHANGELOG.md)
  of ferx-core lists the known issues of the engine, at the top of its 0.5.0 section.

## Breaking changes

- **ferx now builds against ferx-core 0.5.0** (the
  [`release-0.5.0`](https://github.com/FeRx-NLME/ferx-core/tree/release-0.5.0)
  branch, commit `51e9e302`). Read the engine's changes before upgrading: its
  [CHANGELOG](https://github.com/FeRx-NLME/ferx-core/blob/51e9e3027342793a1e146798cddee372f7e2fcaa/CHANGELOG.md)
  lists the known issues and the results that can change at the top of its
  0.5.0 section. Engine changes reach
  every `ferx_fit()`, `ferx_model_validate()`, `ferx_predict()` and
  `ferx_simulate()` call without an entry of their own below, which describes
  the changes that reach R through the package's own code. Random-effect
  distributions and copulas, joint PK-RTTE models and parameter-expanded SAEM
  (the `saem_px` setting of `method = "saem"`) are labelled experimental in
  this release.

- **A bare bioavailability or lag time applies only to doses into compartment 1**
  ([ferx-core #3620](https://github.com/FeRx-NLME/ferx-core/issues/3620)), as
  in NONMEM, on `pk`, `ode_template` and `[odes]` models alike. A bare `f=` /
  `lagtime=` (or an ODE model's `F` / `LAGTIME`) used to scale and delay doses
  into every compartment; a dose into compartment n now takes `F{n}` /
  `ALAG{n}` when the model declares one, else F = 1 and no lag. **A model with
  a bare F or lag and doses outside CMT 1 - an oral F with an IV dose into
  central, say - predicts and fits differently**: refit it, and declare
  `F2` / `ALAG2` (and so on) where those doses should keep a bioavailability
  or lag. `pk` models refuse `f=F2` and point to that form; a bare F or lag
  that reaches no dose warns `W_BARE_DOSE_ATTR_NOT_CMT1`. The
  `F = ORAL * F_ORAL + (1 - ORAL)` workaround still gives the same fit as
  `f = F_ORAL`, which is now all it takes.

- `ferx_vpc()` refuses a fit whose population it cannot re-read, where it used to pair the
  replicates with the fit's observations by key: a fit whose data file changed since the fit
  (`E_POPULATION_MISMATCH`, for a fit that recorded its population fingerprint), and a fit made
  before ferx recorded its data selection and read with a selection its model file does not
  state (unless its population fingerprint shows that selection removed nothing more). Refit to
  draw the VPC (#892).

- **`[output] ROW` no longer echoes a data column called `ROW`** (#874,
  ferx-core #3591): `ROW` is the engine's own sdtab column, the data-file row,
  and a fit naming it in `[output]` warns. To keep a data column of that name,
  rename it in `[data]` (`SRCROW = ROW`) and name `SRCROW` in `[output]`.
  `ferx_vpc(stratify = "ROW")` is refused, as the other columns a VPC pairs
  on are.

- **A ferx built before this version cannot load a new `.fitrx` whose binary
  or time-to-event entry carries `ROW`** (#874, ferx-core #3591): its reader
  takes those entries' columns by position and refuses the extra one. Update
  ferx to load such a bundle. Bundles written before this version load here,
  without `ROW`.

- **`inner_kick` defaults to `"auto"`, and `fit$scoring_settings$inner_kick`
  is a token** (ferx-core #3219, via #856): a model whose prediction has a kink
  (an `if`, `min`, `max`, `clamp`, `abs`, `floor`, `ceil` or `round` reading a
  random effect or a state) now kicks its inner (EBE) solves by default where
  the inner gradient is analytic, so its fit can converge where it did not and
  its OFV can move (FOCE +0.47 at `maxiter = 0` on core's clipped fixture).
  Every other model, a flagged model on the finite-difference route, and the
  solves of IMP, IMPMAP and the start search fit bit for bit
  as before. `settings = list(inner_kick = FALSE)` reproduces an earlier fit.
  The record holds `"auto"`, `"true"` or `"false"` instead of `TRUE`/`FALSE`;
  a record without the key, or with an old logical, reads as the fit ran.

- **Behaviour changes with ferx-core `2819226..e4456e48`** (#856):

  - A model whose every omega is `~ 0 FIX`, with a method chain of `foce`,
    `focei` or `laplace` in its file, fits as the fixed-effects model it is:
    the placeholder etas are removed instead of staying inner-problem
    dimensions at variance `1e-8`, as NONMEM ignores `$OMEGA 0 FIX`, so its
    OFV loses that floor's residue and the fit is about 2-3x faster.
    `fit$omega` and the EBE tables then have no rows. Fitted with `method = "saem"`, `"imp"`, `"impmap"` or
    `"bayes"` it is now refused, naming the placeholders, where it ran with
    them at `1e-8`. A file whose own chain names one of those (or `gn`,
    `gn_hybrid`, `vi`), and a `[mixture]` model, keep them
    ([ferx-core #3381](https://github.com/FeRx-NLME/ferx-core/issues/3381)).
  - `ferx_covariance()` and `ferx_sir()` on an `[odes]` fit integrate at the
    fit's recorded `ode_abstol` over the model file's own, so standard errors
    and SIR intervals can move where the two differ (a model file's
    `ode_abstol` overridden through `ferx_fit(settings =)`)
    ([ferx-core #3565](https://github.com/FeRx-NLME/ferx-core/issues/3565)).

- **The default `ode_abstol` now follows the scale of the data** (ferx-core #2960,
  via #853): when neither the model file nor `ferx_fit(settings =)` sets it, an
  `[odes]` fit integrates at `1e-6 * min(1, s)`, where `s` is the smallest of each
  continuous endpoint's largest `|DV|` and the smallest dose. Estimates of a
  small-unit fit (concentrations or doses below 1) change and no longer depend on
  the concentration unit; fits with data and doses at or above 1 are unchanged, and
  an explicit `ode_abstol` is used as written. `fit$scoring_settings$ode_abstol`
  holds the value used.

- **Column names that differ only in case now follow one rule, and some reads
  that worked are refused** (#851), with ferx-core `0081e525..4acde317`
  ([ferx-core #3511](https://github.com/FeRx-NLME/ferx-core/issues/3511)). A
  name you write reads the header spelt as written, otherwise the single header
  it is the all-upper- or all-lower-case spelling of:

  - A `[data]` remap source (`WT = Bw`) reads `Bw` over headers `bW,Bw`; before,
    it renamed `bW`, the wrong column. `WT = BW` over `Bw` and `bW` is refused
    with `E_DATA_AMBIGUOUS_COLUMN`. `WT = Bw` over a lone `BW` is now not
    found: write `BW` or `bw`. A fit saved with such a map still loads, but
    the steps that re-read its data (`ferx_covariance()`, `ferx_sir()`) refuse
    it: fix the spelling in `[data]` and refit
    ([ferx-core #3530](https://github.com/FeRx-NLME/ferx-core/issues/3530)).
  - Two headers that spell one record column in different cases (`TIME` and
    `time`, also after the `[data]` renames) are refused with
    `E_DATA_AMBIGUOUS_RECORD_COLUMN`; before, the first one was read. A single
    header of any casing still reads. `iov_column = OCC` over `OCC` and `occ`
    reads `OCC` and keeps `occ` as a covariate; `iov_column = Occ` over a lone
    `OCC` is now not found
    ([ferx-core #3529](https://github.com/FeRx-NLME/ferx-core/issues/3529)).
  - A model whose `theta`, `omega` or `sigma` names differ only in case
    (`TVCL` and `tvcl`) no longer parses (`E_PARAMETERS_CASE_TWINS`).
    `ferx_model_to_frem()` refuses a fit with such names, or covariates that
    would generate the same names (`WT` with `wt`), with `E_FREM_CASE_TWINS`,
    and a covariate two columns match only by case with
    `E_FREM_AMBIGUOUS_COLUMN`
    ([ferx-core #3533](https://github.com/FeRx-NLME/ferx-core/issues/3533)).
  - `ferx_bootstrap(stratify_on = )` and a `[data]`-mapped `ID` read by the same
    rule: over headers `GRP,grp`, `stratify_on = "grp"` stratifies on `grp`
    (it used `GRP`); `stratify_on = "Grp"` over a lone `GRP` is now not found,
    and a name two headers match only by case is refused with
    `E_BOOTSTRAP_AMBIGUOUS_COLUMN`
    ([ferx-core #3532](https://github.com/FeRx-NLME/ferx-core/issues/3532)).
  - Adaptive dosing without `[iov]`: a decision between data records, or
    before the first one, evaluates `[individual_parameters]` that read `TIME`
    at the decision's own `TIME`, as with `[iov]`. The readout, monitors and a
    dose's `F` there change for such models and now match `ferx_predict()`
    ([ferx-core #3482](https://github.com/FeRx-NLME/ferx-core/issues/3482)).

- **SAEM and SDE fits give new numbers, and a mixed-case selection column reads
  only its own spelling** (#847), with ferx-core `37d3bbb..0081e525`:

  - The SAEM convergence step is now `(k - K1)^-0.6`, not `1/(k - K1)`, so
    every SAEM fit's numbers move. The classical step kept the noise of the
    state where exploration ended for longer when a variance is weakly
    identified. The new `settings` key `saem_step_exponent` (in `(0.5, 1]`,
    default `0.6`) sets the exponent; `saem_step_exponent = 1` restores the
    old step
    ([ferx-core #3433](https://github.com/FeRx-NLME/ferx-core/issues/3433)).
  - A `[diffusion]` (SDE) fit is now a state-space likelihood: the extended
    Kalman filter corrects its mean with each observation, so SDE objective
    values change, and an SDE fit's `IPRED` is the filter's prediction.
    `kappa`, `bloq_method = "m3"` and FREM are refused with `[diffusion]`
    (`E_SDE_INCOMPATIBLE`), and a time-varying covariate the model reads
    warns `W_SDE_TV_COVARIATE`, since the filter reads each subject's
    baseline values
    ([ferx-core #1285](https://github.com/FeRx-NLME/ferx-core/issues/1285)).
  - A `[data_selection]` condition on a mixed-case column such as `Bw` now
    reads only a `Bw` header, in `ferx_fit()` and in
    `ferx_apply_selection()`; `W_FILTER_COLUMN_ABSENT` names it as written
    when there is none. `BW` still reads a `bw` column and `bw` a `BW` one
    ([ferx-core #3493](https://github.com/FeRx-NLME/ferx-core/issues/3493)).

- **`ferx_simulate_adaptive()` draws each subject's eta from a stream keyed by
  its `ID`** (#842, [ferx-core #947](https://github.com/FeRx-NLME/ferx-core/issues/947)):
  a subject's drawn eta no longer depends on the subjects before it, so it is
  the same in any subset or ordering of `data`, across `n_reps`, and whether or
  not other subjects have supplied `etas`. Seeded runs with drawn etas give
  different (equally valid) numbers than before, once. A drawn eta is no
  longer the one `ferx_simulate()` draws at the same seed; compare the two at
  supplied etas.

- **Names and subject IDs that used to read as 0, a random column or a shared
  draw are now refused** (#842), with ferx-core `6e293d6f..3d00be04`:

  - A `[derived]` read of an unknown, misspelt or wrong-case name (`FOO`,
    `Ipred`), of a record column (`AMT`) or of a column `[covariates]` leaves
    undeclared fails with `E_DERIVED_UNKNOWN_NAME`, naming the name meant where
    one is close; before, it read 0 with no warning. A header the `[data]`
    block renames is read under its new name. `CMT` is now readable per row,
    so `if (CMT == 2) IPRED else 0` no longer gives 0 everywhere
    ([ferx-core #3445](https://github.com/FeRx-NLME/ferx-core/issues/3445),
    [#3452](https://github.com/FeRx-NLME/ferx-core/issues/3452)).
  - A `[derived]` or `[output]` name that two columns match only by case,
    neither as written (`Wt` against `WT` and `wT`), fails with
    `E_DERIVED_AMBIGUOUS_NAME` or the new `E_OUTPUT_AMBIGUOUS_COLUMN`. An
    `[output]` name now matches as written, in all upper case or in all lower
    case, as `[derived]` does: a mixed-case name with no exact match (`Wt`
    against a `WT` column) fails with `E_OUTPUT_UNKNOWN_COLUMN` instead of
    being echoed. `ferx_simulate()` and the adaptive simulators refuse such a
    name too; before, they wrote a `NaN` column or ignored it
    ([ferx-core #3474](https://github.com/FeRx-NLME/ferx-core/issues/3474),
    [#3476](https://github.com/FeRx-NLME/ferx-core/issues/3476)).
  - A name starting with `__cmt_` (any case) for a `[derived]` column, ODE
    state, individual parameter, theta or eta is refused at parse, and a
    hand-written `__cmt_<i>` in `[derived]` is refused unless `compartments[i]`
    would produce it: the prefix is reserved for `compartments[i]`
    ([ferx-core #3462](https://github.com/FeRx-NLME/ferx-core/issues/3462),
    [#3465](https://github.com/FeRx-NLME/ferx-core/issues/3465)).
  - A subject ID that names two subjects (IDs `1, 2, 1` are three subjects)
    fails with `E_DUPLICATE_SUBJECT_ID` where the ID is a key: in
    `ferx_simulate_adaptive()`, in `ferx_simulate()` on a `[mixture]` model,
    and with supplied `etas`. Those subjects used to get identical draws.
    `ferx_fit()` and `ferx_simulate()` otherwise still accept such data
    ([ferx-core #3469](https://github.com/FeRx-NLME/ferx-core/issues/3469)).

- **`.fitrx` bundles saved by an earlier ferx no longer load** (#820): the
  ferx-core pin moves past ferx-core #3369, whose covariate table gains a
  `USED` column (`1` for a record the fit used, `0` for one `[data_selection]`
  or `ignore =` removed) and moves the bundle's `format_version` to `"3"`.
  `ferx_load_fit()` refuses an older bundle with a version error: refit the
  model. `USED` is now a reserved `[covariates]` name. Model-file parse errors
  now name the file read, and `ferx_update_model()` keeps a rewritten
  declaration's own end-of-line comment through the engine (ferx-core #1807,
  #3229).

- **Every `ID` column ferx returns is now character: the subject's ID text,
  verbatim** (#786). `fit$sdtab$ID` and the `ID` of `ferx_calc_npde()`'s
  time-to-event scores used to be the engine's number for the subject - the ID
  read as a number, else its position - so `"S1"` came back as `1`, `"001"` as
  `1`, subjects `1` and `1.0` were merged, and joining `ferx_simulate(fit = )`
  (whose `ID` was already text) onto `fit$sdtab` failed. They now hold what
  `fit$subject_ids` holds, as every other `ID` column already did, on fresh and
  reloaded fits alike; a numeric-ID fit's other columns are unchanged.
  `sdtab$ID == 1`, `%in%`, `split()`, `tapply()` and ggplot grouping keep
  working; `sort(unique(sdtab$ID))` now orders as text (`"10"` before `"2"`),
  arithmetic on IDs fails, and a `dplyr` join with numeric-ID data stops with a
  type error. Convert the data's key once: `mutate(ID = as.character(ID))`.
  `ferx_calc_npde(fit, data = <data frame>)` compares IDs as text too, so a
  frame read with plain `read.csv()` turns `"001"` into `1` and is refused,
  naming the first mismatched pair; read it with
  `colClasses = c(ID = "character")` or pass the file path.

- **Results and output that change with ferx-core `a8f5f056..13e6c8bf`** (#777):

  - **An `omega NAME ~ 0 FIX` placeholder eta is removed from the model**, as
    NONMEM holds `$OMEGA 0 FIX`
    ([ferx-core #3150](https://github.com/FeRx-NLME/ferx-core/issues/3150)).
    It used to stay a full dimension of every subject's inner problem at a
    variance of `1e-8`, slowing the fit and moving the OFV by about 3e-6. Now
    the fit is the model written without it, bit for bit, and the new
    `W_ZERO_FIX_ETA_DROPPED` note names what was removed. The removed eta has
    no row in `fit$omega`, `fit$eta_names`, the EBEs, the shrinkage tables or
    the `sdtab`. An omega or a table of etas supplied for the declared shape is
    refused (`E_SUPPLIED_ETAS` for etas). Seeded `saem`, `imp`, `impmap`,
    `bayes` and `vi` fits, and seeded simulations, draw a different stream on
    such a model, since the stream follows the eta count. An all-zero
    `block_omega ... FIX` goes the same way. A placeholder read by
    `iiv_on_ruv`, a `[mixture]` override, an endpoint block or FREM stays, and
    none is removed when that would leave no eta at all. A placeholder that
    stays now carries the `1e-8` variance floor on its own diagonal only, no
    longer on every eta's variance, so such fits (an `iiv_on_ruv` placeholder,
    say) can move.
  - **A Kaplan-Meier VPC curve is undefined past its last time also where it
    has reached 0**
    ([ferx-core #2930](https://github.com/FeRx-NLME/ferx-core/issues/2930)).
    `band$obs` and the band are now `NA` there, in `ferx_vpc_tte()` and
    `ferx_vpc_rtte()`; they were 0, which held the band's lower edge at 0 late
    in the curve. A late band point is `NA` where too few replicates are still
    followed up, and elsewhere it can rise.
  - **Endpoint rows and missing-`DV` rows are records of the PK model**, as in
    NONMEM
    ([ferx-core #2368](https://github.com/FeRx-NLME/ferx-core/issues/2368)): a
    time-to-event, count or discrete-state row, and an observation row skipped
    for its missing `DV` (`W_MISSING_DV`), now govern the interval ending at
    them with their covariates and occasion, can govern an `ADDL`-implied dose,
    and a leading missing-`DV` row starts the integration clock. Joint models
    whose covariates change at such a row fit differently. Under nested levels
    such a row with a blank level cell is refused (`E_LEVEL_MISSING_LABEL`). A
    saved fit's population fingerprint goes stale.
  - **SDE (`[diffusion]`) models score each row's own residual variance in the
    Kalman filter**
    ([ferx-core #3126](https://github.com/FeRx-NLME/ferx-core/issues/3126)): a
    custom magnitude, `weight =`, a `power(...)` exponent, `block_sigma` and
    `iiv_on_ruv` now reach the filter, where it used the bare `sigma` for every
    row, so such fits score a different (correct) likelihood. `block_sigma`
    with `[diffusion]` takes finite-difference gradients for now, so
    `optimizer = "auto"` picks BOBYQA there unless the model has more than 64
    free parameters.
  - **Per-subject OFV contributions sum to the OFV under Laplace and adaptive
    quadrature**
    ([ferx-core #3149](https://github.com/FeRx-NLME/ferx-core/issues/3149)):
    under `method = "laplace"`, `focei` with `n_agq > 1` and `agq_eval_only`,
    the `sdtab` column `EBE_OFV` is now the subject's own quadrature term; it
    was the post-hoc FOCEI score.
  - **`[derived]` compartment reads on a closed-form transit / IG model are
    `NaN`** for a subject its ODE equivalent serves (a steady-state or infusion
    dose, a `TIME`-reading parameter, flip-flop kinetics), with the new
    `W_DERIVED_CMT_TWIN_ANALYTICAL` warning; they reported the equivalent's
    states under the wrong names
    ([ferx-core #1580](https://github.com/FeRx-NLME/ferx-core/issues/1580)).
  - **A steady-state warning only when the estimates have no steady state**
    ([ferx-core #1522](https://github.com/FeRx-NLME/ferx-core/issues/1522)):
    "Steady-state (SS=1) equilibration did not converge" now comes from the pass
    at the reported estimates, not from trial points of the search, the
    covariance step or SIR; a multi-start fit reports the winning start's.
  - **Fits that move to a better or verified optimum**: L-BFGS and SLSQP scale
    their first leg consistently, so a one-state turnover model no longer
    collapses onto its guard while reporting converged, and every default
    L-BFGS fit with a capped first gradient takes a slightly different path
    ([ferx-core #3153](https://github.com/FeRx-NLME/ferx-core/issues/3153)); a
    restart that reached the optimum with a small step is verified by a
    perturbed restart and reported converged
    ([ferx-core #2707](https://github.com/FeRx-NLME/ferx-core/issues/2707)); a
    `[mixture]` fit's L-BFGS stop is verified at a tight inner tolerance and is
    no longer reported converged when that fails
    ([ferx-core #2745](https://github.com/FeRx-NLME/ferx-core/issues/2745)); the
    inner screen descends from spread-out starts among its 32 lowest points
    ([ferx-core #2863](https://github.com/FeRx-NLME/ferx-core/issues/2863)); a
    finite-difference EBE gradient on an adaptively integrated ODE model uses a
    step the integrator can resolve
    ([ferx-core #2868](https://github.com/FeRx-NLME/ferx-core/issues/2868),
    [#3145](https://github.com/FeRx-NLME/ferx-core/issues/3145)); and a subject
    whose first record is `EVID=3` or `EVID=4` multi-starts as with `EVID=1`
    ([ferx-core #2081](https://github.com/FeRx-NLME/ferx-core/issues/2081)).
  - **Adaptive `round_to` no longer moves a dose that is already on the grid**
    at very fine grids
    ([ferx-core #2927](https://github.com/FeRx-NLME/ferx-core/issues/2927)); a
    tie reached by a decrease of more than about 95% at a non-integer
    percentage can round down, and the `W_ADAPTIVE_STEP_ABSORBED` threshold for
    a tiny `increase N%` moves accordingly.

- **Adaptive dosing scores its outcome metrics on the latent monitor value, and
  `PCT_TIME_IN_WINDOW` is renamed `PCT_READINGS_IN_WINDOW`** (#761, ferx-core
  [#946](https://github.com/FeRx-NLME/ferx-core/issues/946), ferx-core pin
  moved to `a8f5f056`). In `ferx_simulate_adaptive()`, `metrics$SIGNAL_MIN`,
  `SIGNAL_MAX`, `SIGNAL_MEAN` and the window metric are now computed from the
  noise-free monitor value, like `AUC_TARGET_ATTAINMENT`, not from the
  assay-noised reading the controller titrated on: assay error is not part of
  the patient's outcome. Results change for monitors with assay error
  (`with_assay_error = true`); latent `observe` monitors are unchanged. The
  window metric counts decision readings inside `target_window`, never elapsed
  time, so it is now `metrics$PCT_READINGS_IN_WINDOW`; `PCT_TIME_IN_WINDOW` is
  kept with the same values for this release only and will be removed. The
  `doses` and `decisions` tables gain a `LATENT` column next to `SIGNAL`: the
  noise-free value each reading was drawn from (equal to `SIGNAL` without assay
  error).

- **A SAEM fit's `ofv` is now NONMEM's SAEM objective, and its `aic` / `bic`
  are `NA`** (#757, ferx-core
  [#2973](https://github.com/FeRx-NLME/ferx-core/issues/2973), ferx-core pin
  moved to `9c64c1e0`). The SAEM objective (SAEMOBJ) is what NONMEM prints for
  `$EST METHOD=SAEM`. It is not a likelihood, so it must not be compared across
  models or with a FOCE/FOCEI fit. SAEM OFVs from earlier versions were
  FOCE/Laplace values. `settings = list(saem_ofv = "imp")` reports the
  importance-sampled -2 log L instead (with its Monte-Carlo SE), `"agq"` an
  adaptive-quadrature one, and `"focei"` the previous value. A
  `c("saem", "imp")` chain with `imp_eval_only = TRUE` reports that stage's
  importance-sampled value too (under `saem_ofv = "saem"` or `"imp"`), and a
  mixture model falls back to it with a warning. The new `fit$saem_objective`
  says which one `ofv` is and keeps the FOCE/Laplace value as `foce_ofv`. `print()`, `summary()` and `ferx_runlog()`
  name the objective and show AIC/BIC as `n/a` (`NA` in the run log), and
  `ferx_bic()` returns `NA` with a warning for a SAEM-objective fit. A VI fit
  with no OFV now has `NA` instead of `NaN` for `aic` and `bic`.

  **Every model search stops on a SAEM-objective candidate.** `ferx_modelsearch()`,
  `ferx_covsearch()`, `ferx_iivsearch()`, `ferx_iovsearch()`, `ferx_ruvsearch()`,
  `ferx_globalsearch()` and `ferx_amd()` end with an error naming the
  candidate. Add `saem_ofv = imp` (or `agq` / `focei`) to the model's
  `[fit_options]` to search a SAEM model.

  Other engine changes in this pin that reach R:

  - `fit$gradient_method_outer` / `_inner` read `"analytic"` where they read
    `"analytic (Dual2)"` (ferx-core #2949). Bundles saved earlier keep the old
    label. Gauss-Newton fits (`"gn"`, `"gn_hybrid"`) report `"analytic"` where
    they reported `"finite differences"` (ferx-core #2786).
  - `ferx_load_fit()` reads a `null` number in a bundle's `fit.json` as `NaN`
    in its place, the spelling ferx-core writes a non-finite value in, where it
    used to refuse the bundle (ferx-core #2786).
  - `covariance_method = "s"` and `"rsr"` standard errors move on every
    FOCE/FOCEI fit with random effects: the score is now each subject's exact
    total derivative, and `"s"` reproduces NONMEM's `MATRIX=S` (ferx-core
    #2974).
  - A variance the default optimizer drove far below its initial value is
    re-inflated before the fit reports convergence, so some FOCE/FOCEI
    estimates and OFVs move, and a fit that stops there now reports
    `converged = FALSE` (ferx-core #3005).
  - Gauss-Newton (`"gn"`, `"gn_hybrid"`) and `optimizer = "trust_region"`
    build their BHHH matrix from each subject's total derivative: iterates
    change, FOCE estimates can move slightly, and more such fits converge
    (ferx-core #2974).
  - An `[odes]` `if` whose switching time moves with a parameter keeps exact
    gradients and covariance instead of falling back to finite differences
    with a warning; predictions move by about the solver tolerance (ferx-core
    #2649).
  - SDE models: objective values move (a stable Crank-Nicolson covariance
    step), and IOV + `[diffusion]` estimates move (ferx-core #2786).
  - Closed-form oral PK is exact where `KA` meets a disposition rate: the
    two- and three-compartment propagators dropped the depot's contribution
    there, and `[derived]` peripheral amounts read 0 (ferx-core #2786).
  - `SS=1` infusions longer than their interval are at steady state on every
    engine. The closed-form, ODE and SDE paths reported up to 98% too little
    drug for them before (ferx-core #2786).
  - `SS=1` dosing into a lagged absorption input or a `zero_order()` window
    is supported; `E_ABSORPTION_SS_LAG` and `E_ABSORPTION_SS_ZERO_ORDER` are
    retired (ferx-core #2786).
  - Count endpoints (`[count_model]`, Poisson / negative binomial) can be
    fitted and simulated from a model file (ferx-core #2877).
  - Fits take about half the instructions (ferx-core #2786). A subject whose
    compiled derivative plan fails takes finite differences alone, with a
    `W_PLAN_FD_FALLBACK` warning.

- **`ferx_vpc_tte()` reads the observed data on `[0, horizon]` only** (#754,
  [ferx-core #2950](https://github.com/FeRx-NLME/ferx-core/issues/2950)): with
  a `horizon` below the data's follow-up, a record after it is a censoring at
  the horizon. The curve and its band up to the horizon do not change, but
  `$observed` now ends at the horizon instead of running past the band, and
  the observed value (`$band$obs`) at a `grid` time past the horizon is `NA`.
  With `horizon = NULL` nothing changes. On a repeated-events endpoint,
  `ferx_vpc_tte()` used to refuse with `E_VPC_TTE_INPUT`; it now returns the
  RTTE VPC.

- **Results and output that change with ferx-core `a959f4b6..4f3ce9b4`** (#753):

  - **Adaptive dosing: every decision is a record**
    ([ferx-core #2895](https://github.com/FeRx-NLME/ferx-core/issues/2895)).
    The interval that ends at a decision now runs under that decision's
    parameters, whether the controller doses or holds: the kappa of its own
    occasion under IOV, `TIME` at the decision, and a covariate row chosen by
    the new `[adaptive_dosing]` key `decision_covariates = locf | nocb`
    (default `locf`, the row the controller reads). Before, such an interval
    ran under the next *data* record. Trajectories, decisions and metrics of
    `ferx_simulate_adaptive()` move on layouts with no data record at some
    decision (by up to 2e-2 in core's fixtures); a layout with a data record on
    every decision, including every bundled example, does not change.
  - **Durbin-Watson values move under a `correlation ... by` line whose blocks
    follow one another in time**, such as `by OCC` over visits
    ([ferx-core #2858](https://github.com/FeRx-NLME/ferx-core/issues/2858)):
    `fit$dw_statistic` and `fit$iwres_lag1_r` now treat those blocks as one
    series, as occasions already were. No estimate or OFV changes.
  - **`method = "gn"` no longer reports `converged = TRUE` when its trust
    radius has collapsed**
    ([ferx-core #2738](https://github.com/FeRx-NLME/ferx-core/issues/2738)); the
    collapse warning now reads "... trust radius collapsed without
    convergence" and is critical.
  - **An `[error_model]` magnitude reads `[individual_parameters]` names**
    ([ferx-core #2915](https://github.com/FeRx-NLME/ferx-core/issues/2915)): a
    name assigned once without a random effect (`ISPK = 1`, then
    `DV ~ additive(S * ISPK)`) is substituted. A theta that
    `[individual_parameters]` reassigns under its own name
    (`CL = CL * exp(ETA_CL)`) now means the assigned value in the error model
    too, where it used to read the raw theta silently, so such a model's fit
    changes.
  - **`[output] MIXNUM` on a `[mixture]` model tables the class**
    ([ferx-core #2784](https://github.com/FeRx-NLME/ferx-core/issues/2784)):
    the simulated class, else the fitted `MIXEST`, as NONMEM's `$TABLE MIXNUM`
    does, where it used to echo a data column of that name. A data column
    named `MIXNUM` now draws `W_OUTPUT_MIXNUM_IS_CLASS`, and `MIXNUM` /
    `MIXEST` are refused as `[derived]` names.
  - **A leftover `[initial_values]` block is a warning, not an error**
    ([ferx-core #2913](https://github.com/FeRx-NLME/ferx-core/issues/2913)): the
    model parses with `W_DEPRECATED_BLOCK` and the block is ignored, as its
    contents always were. `E_DEPRECATED_BLOCK` no longer exists, and
    `ferx_model_validate()` reports such a model as valid.
  - **The multi-start info line is new**
    ([ferx-core #2867](https://github.com/FeRx-NLME/ferx-core/issues/2867)):
    every multi-start fit carries one `Multi-start: ...` line saying whether
    the starts agree. It replaces `Multi-start: best result from start k/n`,
    which was printed only when start 0 lost.
  - **`W_TTE_DEGENERATE_HAZARD` is reported once per subject and CMT**
    ([ferx-core #1648](https://github.com/FeRx-NLME/ferx-core/issues/1648)),
    with the number of replicates (or uncertainty draws) affected and which
    ones, instead of once per replicate. No simulated row changes.
  - **Finite-difference steps change** on a theta declared at
    `0 < |theta| < 1` with an O(1) effect (such as a covariate exponent near
    0), on `[covariate_nn]` weights and on a small sigma under M3 censoring
    ([ferx-core #2406](https://github.com/FeRx-NLME/ferx-core/issues/2406)).
    Gradients and FD standard errors on those coordinates are more accurate,
    so fits that reach them can stop at slightly different values.

- **Results and output that change with ferx-core `1caa2923..a959f4b6`** (#741):

  - **Durbin-Watson values move on models with occasions that run in time.**
    `fit$dw_statistic` and `fit$iwres_lag1_r` split a subject's residual
    series at its occasions only when they are parallel (study arms, level
    cells, which restart the clock). Occasions that follow one another in time
    (dosing intervals, study periods) are one series again, whether an IOV
    column or an `iov_occasion` rule declares them. Since ferx-core #2798
    every occasion ended a series, so a design with one observation per
    occasion, such as sparse TDM, had no statistic (`NA`) and no warning; it
    has both again (the bundled `warfarin_iov` at its initial estimates: 0.13
    to 0.42). On a compartment-free model the warning names the IOV column
    only when the statistic was split there
    ([ferx-core #2829](https://github.com/FeRx-NLME/ferx-core/issues/2829)).
  - **A variance the optimizer stopped just above its internal lower guard is
    resumed from the guard** when the objective is lower there, instead of
    being reported `converged = TRUE` at a point that is not a minimum. It
    applies after every outer optimizer; derivative-free BOBYQA, which every
    `[mixture]` fit runs, is where it was seen (a class-2 override stopping
    0.159 OFV above the optimum). The resumed fit carries an
    `optimizer_health` warning naming the variance; one that ends no lower,
    or stops short of a guard again, is `converged = FALSE`
    ([ferx-core #2832](https://github.com/FeRx-NLME/ferx-core/issues/2832)).
  - **`fit$n_iterations` counts the probe evaluation** a fit spends when it
    stops with a theta on the internal lower floor, also when the probe finds
    no lower objective and no restart follows. No estimate changes
    ([ferx-core #2850](https://github.com/FeRx-NLME/ferx-core/issues/2850)).

- **Results and output that change with ferx-core `3cd15863..7c63c7a5`** (#737):

  - **The `STATUS` line of `print()` is the engine's verdict.** It reads
    `CONVERGED`, `CONVERGED WITH ISSUES` or `NOT CONVERGED`, followed by the
    reasons in a fixed order (`evaluation_only`, `budget_spent`, each critical
    warning's category, `covariance_failed`, `collapsed_at_guard: ETA_KA`).
    R's own critical `condition_number` flag (condition number above 1000),
    which ferx-core does not raise, is counted as one of those reasons.
    Before, it showed `converged` and the categories of every critical
    warning. A fit whose covariance step failed, or that collapsed a variance
    onto the guard without the step holding it, now prints
    `CONVERGED WITH ISSUES` where it printed `CONVERGED`. `fit$converged` is
    unchanged, apart from the stationarity check below
    ([ferx-core #2799](https://github.com/FeRx-NLME/ferx-core/issues/2799)).
  - **A parameter collapsed onto ferx's internal lower guard no longer gets a
    standard error.** A variance or sigma at the floor of its log packing, or a
    theta with no declared lower bound on the internal `1e-10` floor, shows SE
    `N/A` in `print()` and `ferx_runlog()` and `NA` in `fit$estimates`. When
    the covariance step's `R` is clean, the step holds it like a `FIX`
    parameter (`fit$cov_fixed` marks it, its `fit$se_*` entry is `0`), and the
    other standard errors are conditional on it. They move by about 1e-5
    relative on ferx-core's reference fixture
    ([ferx-core #2797](https://github.com/FeRx-NLME/ferx-core/issues/2797)).
  - **`converged = TRUE` now also requires a stationary point** for FOCE,
    FOCEI, Laplace / AGQ and Gauss-Newton fits. When the Newton decrement at the
    estimate is above 1 OFV unit, the fit reports `converged = FALSE` with a
    `W_NON_STATIONARY_OPTIMUM` warning (category `convergence`) naming the
    coordinates with the largest Newton steps, whatever the optimizer's own
    stop said. This check runs only when the fit has an unfloored covariance
    `R` matrix
    ([ferx-core #2785](https://github.com/FeRx-NLME/ferx-core/issues/2785)).
  - **Durbin-Watson values move on every model.** `fit$dw_statistic` and
    `fit$iwres_lag1_r` now pair only consecutive rows of one subject that share
    an occasion (an IOV column, or a nested model's innermost level cell) and,
    under a `correlation ... by` line, a residual block. The Durbin-Watson
    denominator is pair-normalised, so independent residuals give 2 however
    short the series. The classic form read about `2 * pairs / rows` (1.70 on
    the naproxen MBMA). Values from earlier versions are not comparable; the
    1.5 / 2.5 thresholds are unchanged
    ([ferx-core #2798](https://github.com/FeRx-NLME/ferx-core/issues/2798)).
  - **`RAYON_NUM_THREADS` now sets the worker count of a fit called without
    `threads`**, as given (no "minus one", no cap at 8), when the model file
    pins no `threads` either. An environment that sets `RAYON_NUM_THREADS=1`,
    such as many CI runners, now fits on one worker. An explicit `threads`
    still wins. A value that is not a positive integer (`0` included) is
    ignored with a warning
    ([ferx-core #2800](https://github.com/FeRx-NLME/ferx-core/issues/2800)).
  - `method = "gn"` estimates change on models with a parameter on its bound:
    such a parameter whose gradient points out of the box is held for the
    iteration instead of collapsing the trust region. `one_cpt_transit`
    under GN went from OFV 1513.94 (trust radius collapsed) to 1492.17
    ([ferx-core #2777](https://github.com/FeRx-NLME/ferx-core/issues/2777)).
  - A standalone `imp_eval_only` / `agq_eval_only` evaluation reports
    `covariance_status = "not_requested"` instead of `"failed"`, since it runs
    no covariance step. The multi-start "k of n starts failed" note is now an
    `info` warning, so it no longer makes a healthy returned fit look failed
    ([ferx-core #2799](https://github.com/FeRx-NLME/ferx-core/issues/2799)).

- **Results and parsing that change with ferx-core `48546b91..3cd15863`** (#719):

  - A subscripted read of a data-driven theta level block (`theta P[STUDY]`
    read as `P[STUDY]`, `P[TIME]`, `P[STUDY + 0]` or `P[2]`) is now a parse
    error naming the bare spelling `P`. It used to index the block by the
    number it evaluated to: the same as the bare read when that column held
    exactly 1..N, and otherwise a range error, a dead-level refusal, or (for
    `TIME` and a computed index) a fit at the divergence sentinel. Drop the
    subscript; the counted form `theta P[N]` read as `P[COLUMN]` is unchanged
    ([ferx-core #2744](https://github.com/FeRx-NLME/ferx-core/issues/2744)).
  - `ferx_simulate_adaptive()` refuses a residual-error magnitude expression
    (`proportional(PROP * WT)`, `weight =`, `power(...)`) with
    `E_ADAPTIVE_UNSUPPORTED`, also on a run whose monitors are all `Ipred`.
    Such a run read no residual error and was correct, but now errors; drop
    the magnitude from the model it simulates
    ([ferx-core #2741](https://github.com/FeRx-NLME/ferx-core/issues/2741)).
  - `method = "imp"` and `"impmap"` estimates change on any model with a sigma
    or a non-mu-referenced theta: the weighted M-step no longer leaves them at
    their start values. A parameter it still cannot move is named by
    `W_MCEM_MSTEP_FROZEN`, a failed solve gives `W_MCEM_MSTEP_FAILED`, and
    either reports `converged = FALSE`
    ([ferx-core #2718](https://github.com/FeRx-NLME/ferx-core/issues/2718)).
  - `method = "gn"` (and `trust_region`) on Gaussian FOCEI models now steps
    along the exact gradient, so it reaches the FOCEI optimum where it used to
    stop above it (`warfarin_bloq` by 10.6 OFV). Each iteration costs more
    ([ferx-core #2740](https://github.com/FeRx-NLME/ferx-core/issues/2740)).
  - `inner_restarts` now acts on subjects with occasions in a `kappa` model, so
    a subject in a worse EBE mode can move and the OFV can change. Cold solves
    of kappa models cost more; `inner_restarts = 0` restores the old behaviour
    ([ferx-core #2730](https://github.com/FeRx-NLME/ferx-core/issues/2730)).

- **`imp_auto` / `impmap_auto` fits can land on different numbers at the same
  seed** (#715, [ferx-core #2687](https://github.com/FeRx-NLME/ferx-core/issues/2687)):
  the importance-sample count now rises only once the objective has settled or
  the averaging window is about to start, each rise is sized to the
  Monte-Carlo SE instead of always doubling, and the count halves again, down
  to the starting value, when the SE falls below half the target. A cold
  start's descent can no longer set it for the whole run. Set `imp_auto =
  FALSE` (or `impmap_auto = FALSE`) to keep a fixed count.

- **Fits are read-only** (#713). Assigning to a field of a fit
  (`fit$theta <- ...`, `fit[["sdtab"]] <- ...`, `fit["omega"] <- ...`, also
  `fit$x <- NULL`) is an error of class `ferx_fit_read_only_error`: the list is
  a view of the fit's `.fitrx` bytes (`fit$bundle`), and an edit never reached
  them. A changed fit comes from `ferx_covariance()`, `ferx_sir()`,
  `ferx_calc_npde()` or a new `ferx_fit()`. `fit$model_path` and
  `fit$data_path`, which say where the files are now, may still be set.
  `ferx_save_fit()` refuses, with a `ferx_fit_edited_error` naming the fields,
  a fit whose fields were changed around the guards (`unclass()`, edit,
  reclass) or that carries no record of them (one built by hand, or kept in an
  `.rds` by an earlier development version; reload or refit it).

- **`ferx_save_fit()` writes the bytes ferx-core made, and old fits are not
  supported** (#712, [ferx-core #2693](https://github.com/FeRx-NLME/ferx-core/issues/2693)):
  R's own `.fitrx` writer is gone, so a bundle saved from R is the one the
  ferx-core command line writes and reads (`ferx summary run1.fitrx`). A fit's
  bytes (`fit$bundle`) are the fit: a change made to its list by hand is not
  saved and does not reach `ferx_covariance()`, `ferx_sir()` or
  `ferx_calc_npde()`. A fit with no bytes, such as one from an `.rds` written by
  an older ferx, is refused by all four with an error of class
  `ferx_no_bundle_error` saying to refit, and old `.fitrx` bundles still fail
  with a version error. There is no fallback or migration.

- **`.fitrx` bundles are now format version 2, read by ferx-core's loader**
  (#711, [ferx-core #2693](https://github.com/FeRx-NLME/ferx-core/issues/2693)):
  `ferx_load_fit()` builds the list with the converter `ferx_fit()` uses, so a
  loaded fit has the fields a fresh one has. A bundle written by an older ferx
  fails with a version error, and a fit from an older `.rds`, which carries no
  bundle, is refused by `ferx_save_fit()`: refit the model. There is no
  migration.

- **`ferx_simulate_adaptive()`: `$decisions$OUTCOME` can be `"not_due"`, and
  `$metrics$N_HOLDS` no longer counts those points** (#692,
  [ferx-core #945](https://github.com/FeRx-NLME/ferx-core/issues/945),
  [#2563](https://github.com/FeRx-NLME/ferx-core/pull/2563)). A model whose
  `[adaptive_dosing]` block declares a dosing interval logs each review-grid
  point at which no dose is due as `"not_due"` and counts it in the new
  `$metrics$N_NOT_DUE`; `N_HOLDS` counts only consulted decisions that gave no
  dose. Code that assumed `OUTCOME` is one of `"dosed"` / `"hold"` / `"stop"`
  needs the fourth value. Models without `intervals` are unchanged.

- **A level block that scales the residual error as an `iiv_on_ruv` random
  effect does is now refused when binding** (#687,
  [ferx-core #1879](https://github.com/FeRx-NLME/ferx-core/issues/1879),
  [#2529](https://github.com/FeRx-NLME/ferx-core/pull/2529)), with a message
  naming the random effect. The check used to look only at the predictions,
  which that random effect never moves, so the model bound and the fit drove
  its omega to zero. A block on the prediction, or on only the additive part
  of a combined error, still binds; a nested `[STUDY, OCC]` residual block
  with `iiv_on_ruv` under `auto` now binds `sum_to_zero_within`.

- **Engine changes from ferx-core `b259dd10..3f87757e` that can refuse a model
  or change a fit's choices** (#681):

  - **A level block now refuses a combination of random effects it absorbs**
    ([ferx-core #1878](https://github.com/FeRx-NLME/ferx-core/issues/1878),
    [#2362](https://github.com/FeRx-NLME/ferx-core/pull/2362)). The span
    certificate measured each random effect alone, so a model such as
    `E0 = TVE0 + PLACEBO + ETA_E0 + (ETA_E0 - ETA_X)^2 * OCC`, where moving
    both random effects together shifts the prediction only by a constant the
    level takes up, was bound. The check is now joint over a subject's etas
    and an occasion's kappas, and the refusal names the partners
    (`` `ETA_E0`, moved together with `ETA_X` ``). A model that bound before
    can be refused now.
  - **`optimizer = "auto"` picks `nlopt_lbfgs` for time-to-event, binary and
    CTMM models** (`fit$optimizer_label` reads `"auto (nlopt_lbfgs)"`
    there), so their estimates can move
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482)).

- `progress = TRUE` outside an interactive session (e.g. under `Rscript`) now
  means `progress = "lines"`: the bootstrap prints a line per replicate on
  stdout instead of a progress bar, and a search's per-step summary moves from
  stderr to stdout, joined by a line per candidate. Pass `progress = "bar"` for
  the previous output. The default, `progress = interactive()`, still prints
  nothing in a script (#677).

- **Every model with a `theta NAME[COLS]` level block gets one rank check
  when it is bound, and an aliased model is refused** (#669;
  [ferx-core #1991](https://github.com/FeRx-NLME/ferx-core/issues/1991),
  [#2421](https://github.com/FeRx-NLME/ferx-core/issues/2421),
  [#2375](https://github.com/FeRx-NLME/ferx-core/pull/2375),
  [#2448](https://github.com/FeRx-NLME/ferx-core/pull/2448)). Before, only a
  block that rescued a random effect was checked, so `TVE0 + PLACEBO` under
  `contrast = none` bound with a flat direction. The refusal names a minimal
  set of aliased thetas and blocks, and a contrast that keeps the rank when
  there is one; a block aliased with another theta (`TVB * D2` under
  `contrast = ref`) is refused for that reason rather than with the
  random-effect refusal. A free theta that moves nothing the likelihood reads
  is refused as not identified; a profiled fit used to freeze it with a
  `flat_parameter` warning. Models that bound aliased before, including thetas
  outside every block that duplicate each other in a model with a block, and a
  free theta next to a block with a level at every observation, now fail to
  fit with `E_THETA_LEVEL_BINDING`. Two related changes: `contrast = auto`
  now moves a block that absorbs
  nothing to the first contrast under which the model keeps its rank, so an
  `auto` block's contrast, level labels and estimates can change; and the
  check that a level block does not absorb a random effect now also runs on
  models with a hazard, a categorical or Markov endpoint, a `[mixture]`
  (every class) or a diffusion term, where an absorbed random effect used to
  bind and is now refused.

- **`ferx_simulate()` refuses more `[mixture]` inputs** (#669;
  [ferx-core #2163](https://github.com/FeRx-NLME/ferx-core/issues/2163)), now
  that it simulates each class: propensity-score matching is refused with
  `E_PROPENSITY_INPUT`; parameters without per-class Omega/Sigma, or with
  per-class blocks of the wrong count or shape, with `E_PARAM_SHAPE`; a
  residual magnitude that reads `MIXNUM` and vanishes in one class with
  `E_RUV_MAGNITUDE_NONPOSITIVE`, naming the class; and the transit /
  inverse-Gaussian flip-flop refusal is checked in every class.

- **`ferx_covariance(fit)` replays the fit's own `covariance_method`** (#659): the
  argument now defaults to `NULL`, the method the fit asked for
  (`fit$call_settings`, then the model file's `[fit_options]`, then `"r"`), instead
  of `"r"`. A fit made with `covariance_method = "rsr"` or `"s"` used to be replayed
  as `"r"` unless the caller repeated it; on `mbma_placebo` the replayed standard
  errors sat 17-19% from the fit's. Pass `covariance_method = "r"` for the old
  behaviour; passed explicitly, `"r"` is now held to on large fits as it is in
  `ferx_fit()`, where a defaulted `"r"` on finite differences is routed onto `"s"`.
  The estimator a covariance step ran is recorded as `fit$covariance_method` (`NA`
  without a matrix), refreshed by `ferx_covariance()` and kept by `ferx_save_fit()` /
  `ferx_load_fit()`. A replay that runs another estimator than the recorded one
  warns, and a fit saved before this release, which records none, gets a message
  when neither its call settings nor its model file name a method and the replay
  falls back to `"r"`. `ferx_sir()` is unaffected: it takes the
  fit's covariance matrix as its proposal and re-derives no covariance step.

- **ferx now builds against ferx-core `d66c0c51`**, up from `5bd862b8`
  (#655). These engine changes reach R:

  - **A `[mixture]` fit records its fitted per-class overrides**
    ([ferx-core #1765](https://github.com/FeRx-NLME/ferx-core/issues/1765),
    [#2361](https://github.com/FeRx-NLME/ferx-core/pull/2361)). The new
    `fit$mixture_overrides` holds one class variance per `omega(k)` override and
    one class sigma per `sigma(k)` override, for every estimator, SAEM
    included. `ferx_save_fit()` / `ferx_load_fit()` keep it bit for bit, and
    `ferx_sir()` and `ferx_covariance()` read it ahead of
    `fit$packed_estimate`, so they now work on an SAEM mixture fit (which has
    no packed estimate), where they refused before. A fit that carries
    neither is refused with `E_FIT_INPUT_MISSING`.
    `ferx_simulate_with_uncertainty()` now simulates a mixture fit with
    overrides too (#671).
    An SAEM fit with an `omega(k)` override also now
    uses that override as the class's prior during the iterations and in the
    final OFV, EBEs and covariance step; it used the base Omega. Estimates of
    such fits change.
  - **IOV fits warm-start every inner solve at the previous mode, kappa included,
    and the inner BFGS converges from a start next to the mode**
    ([ferx-core #2261](https://github.com/FeRx-NLME/ferx-core/issues/2261),
    [#2271](https://github.com/FeRx-NLME/ferx-core/pull/2271),
    [#2374](https://github.com/FeRx-NLME/ferx-core/pull/2374);
    [#2270](https://github.com/FeRx-NLME/ferx-core/issues/2270),
    [#2280](https://github.com/FeRx-NLME/ferx-core/pull/2280)). FOCE/FOCEI,
    SAEM and VI final EBEs, SIR draws, the `agq_eval_only` stage, profiled fits
    and the covariance step reach the same optimum with far fewer inner
    evaluations (warfarin: 143,927 to 18,424). Reconverged finite-difference
    gradients re-solve the EBEs at an inner tolerance of at most `1e-7`, so FD
    gradients, and IOV results generally, can move in their trailing digits.
  - **A profiled fit is reported converged only once its stop is verified**
    ([ferx-core #2285](https://github.com/FeRx-NLME/ferx-core/issues/2285),
    [#2338](https://github.com/FeRx-NLME/ferx-core/pull/2338)). For a model
    with a `profile`d level block under L-BFGS or SLSQP, a fresh leg from the
    best point must lower the OFV by no more than `1e-6`, at about 5-20 more
    objective evaluations per fit. `mbma_placebo` with its `PLACEBO` block
    profiled now ends 7.8e-9 below the unprofiled OFV (was 6.6e-7 above).
  - **A profiled fit's not-converged warnings are convergence warnings**
    ([ferx-core #2341](https://github.com/FeRx-NLME/ferx-core/issues/2341),
    [#2364](https://github.com/FeRx-NLME/ferx-core/pull/2364)). The profiled
    optimizer's "stopped without converging", leg-cap and spent-budget
    warnings, and BOBYQA's polish-leg-cap warning, are `critical` /
    `convergence` in `ferx_get_warnings()` (were `warning` / `general`), with
    the convergence guidance.
  - **A profiled fit does the housekeeping an unprofiled one does**
    ([ferx-core #2136](https://github.com/FeRx-NLME/ferx-core/issues/2136),
    [#2353](https://github.com/FeRx-NLME/ferx-core/pull/2353)):
    `optimizer_trace = TRUE` now writes a trace that `ferx_trace()` and
    `plot(fit)` read (it was empty), checkpoints are written, a structural
    theta the objective never reads is frozen with the usual warning, and
    `covariance_fallback = "sir"` gets a proposal when the Hessian is not
    positive definite.
  - **A profiled block under a global `sum_to_zero` is solved as a bordered
    constraint**
    ([ferx-core #2135](https://github.com/FeRx-NLME/ferx-core/issues/2135),
    [#2355](https://github.com/FeRx-NLME/ferx-core/pull/2355)): one profile
    evaluation on a 100-study placebo model drops from 85 s to 1.5 s.
  - **`ferx_model_validate(model, data)` reports each nested level**
    ([ferx-core #2035](https://github.com/FeRx-NLME/ferx-core/issues/2035),
    [#2349](https://github.com/FeRx-NLME/ferx-core/pull/2349)): one
    `W_LEVEL_SUMMARY` row per level gives its group count, groups per parent
    (min / median / max), how many parents hold a single group, and the kappas
    at that level. The row is informational, but the engine has no
    informational severity, so it is listed as a warning and the result reads
    "VALID (with warnings)". `ferx_fit()` does not record it.
  - **A blank level cell is refused with `E_LEVEL_MISSING_LABEL`**
    ([ferx-core #2036](https://github.com/FeRx-NLME/ferx-core/issues/2036),
    [#2351](https://github.com/FeRx-NLME/ferx-core/pull/2351)): a record with
    an empty level column used to silently join the previous record's group.
    `ferx_fit()`, `ferx_model_validate()` and the simulate functions refuse it.
  - **A covariate change on a TTE or CTMM row counts as time-varying**
    ([ferx-core #1854](https://github.com/FeRx-NLME/ferx-core/issues/1854),
    [#2314](https://github.com/FeRx-NLME/ferx-core/pull/2314)), and a
    drug-driven `[markov_model]` whose PK disposition reads a time-varying
    covariate is refused with `E_ENDPOINT_TV_COVARIATE` instead of being read
    at the baseline value. Some models accepted before are now refused.
  - **Saved fits from earlier versions keep loading, but their population
    fingerprint is no longer compared** (ferx-core #1854, #2036: fingerprint
    scheme 6). `ferx_sir()` / `ferx_covariance()` on such a fit run as before
    and add a note to the result's `warnings` that the population was not
    verified.
  - **Level-block binding fixes**: a block with some levels `FIX` is no longer
    falsely refused under `sum_to_zero`
    ([ferx-core #1992](https://github.com/FeRx-NLME/ferx-core/issues/1992),
    [#2363](https://github.com/FeRx-NLME/ferx-core/pull/2363)), and on an
    ODE model the absorption check counts a kappa's carry-over into later
    occasions, so some identified models it refused now bind
    ([ferx-core #1877](https://github.com/FeRx-NLME/ferx-core/issues/1877),
    [#2360](https://github.com/FeRx-NLME/ferx-core/pull/2360)).
  - **SIR on a `[mixture]` model is about ten times faster**
    ([ferx-core #1769](https://github.com/FeRx-NLME/ferx-core/issues/1769),
    [#2359](https://github.com/FeRx-NLME/ferx-core/pull/2359)): each draw
    warm-starts every class at its EBEs; the draw at the estimates still
    equals the fit's OFV exactly.
  - **Warning fixes**: `W_STEADY_STATE_ABSOLUTE_TIME` no longer fires on a
    joint PK-TTE model whose hazard reads time through an `[odes]`
    intermediate
    ([ferx-core #1279](https://github.com/FeRx-NLME/ferx-core/issues/1279),
    [#2345](https://github.com/FeRx-NLME/ferx-core/pull/2345)), and the
    FOCE-M3 non-interaction warning now fires when the method chain ends in an
    evaluation-only stage such as `imp_eval_only`
    ([ferx-core #1726](https://github.com/FeRx-NLME/ferx-core/issues/1726),
    [#2352](https://github.com/FeRx-NLME/ferx-core/pull/2352)).

- **ferx builds against ferx-core `59a4fe3f`, up from `0cbad3c2`**, since
  #622, #630 and #635, which moved the pin without announcing these engine
  changes (#647). ferx-core #2173, #2156 and #2217 from the same range are in
  the `5bd862b8` entry; #2038, #2164, #2225 and #2231 were announced with the
  R changes that use them. Numbers compare ferx-r at the two pins (macOS
  arm64). These engine changes reach R:

  - **A negative absorption lag at the initial estimates is a fit error**
    ([ferx-core #1189](https://github.com/FeRx-NLME/ferx-core/issues/1189)).
    A `lagtime` / `ALAG` or per-route `lag=` that is below 0 at the typical
    values makes `ferx_fit()` stop with `E_NEGATIVE_LAGTIME` on `e$code`,
    naming the subject and dose, as NONMEM does. It used to warn and fit
    anyway: warfarin with `lagtime = TVLAG` started at -0.2 fitted to OFV
    -287.63, its doses' input starting before their records. `ferx_predict()`
    and `ferx_simulate()` still serve a negative lag, with a warning.
  - **An analytic hazard that reads `TIME` is refused when the model is
    parsed**
    ([ferx-core #1919](https://github.com/FeRx-NLME/ferx-core/issues/1919)).
    A `scale`, `shape`, `alpha`, `gamma` or `loghr` in `[event_model]` that
    reads `TIME`, directly or through an `[individual_parameters]` value, was
    evaluated at `TIME = 0`, dropping the time term: `tte_weibull` with
    `scale = TVSCALE * exp(ETA_SCALE) * (1 + 0.01 * TIME)` fitted to OFV
    222.29. It is now an `E_PARSE` error naming the parameter. Write a
    time-varying hazard as an ODE-accumulated `hazard = ...` expression.
  - **A theta with a negative lower bound started close to zero is
    estimated**
    ([ferx-core #2159](https://github.com/FeRx-NLME/ferx-core/issues/2159)).
    Before the NLopt optimizers start, such a theta with |initial| < 0.1 is
    probed, and divided by its initial magnitude when the objective sees it.
    Warfarin FOCEI with `V = TVV_S / 1e-6` and `TVV_S` started at 1e-5 used
    to stop at OFV -205.97 under `optimizer = "bobyqa"`, -198.95 under
    `"slsqp"` and -269.47 under `"lbfgs"`, each with `converged = TRUE`. All
    three now reach -286.0042, the plain model's optimum. Applies under the
    default `parameter_scaling = "auto"` and under `"abs"`.
  - **Covariance-step finite differences no longer step a small such theta
    through zero**
    ([ferx-core #2147](https://github.com/FeRx-NLME/ferx-core/issues/2147)).
    A theta with a negative lower bound and a non-zero initial value below 1
    in magnitude is now stepped relative to that value, on the R-matrix
    stencil (`analytic_cov_hessian = FALSE`, and every model outside the
    analytic R-matrix) and in the per-subject scores behind
    `covariance_method = "s"` / `"rsr"`. Warfarin with
    `V = TVV_S / 1e-3` (`TVV_S` = 0.0077 at the optimum) and
    `covariance_method = "r"` reported SE(TVCL) 2.27e-6; it now reports
    0.00710, the same as with `V = TVV_S`. Standard errors move on such
    models whatever the theta's size: `pktte_joint`, whose `TVBETA` starts
    at 0.5, has SE(TVCL) 2.038 (was 1.973) at the same estimates.
  - **A random effect or theta inside `a mod b` is estimated**
    ([ferx-core #2150](https://github.com/FeRx-NLME/ferx-core/issues/2150)).
    The derivative of `mod` was taken as 0, so the inner optimizer never
    moved an eta read through it: warfarin with
    `V = TVV * exp((ETA_V + 5) mod 10 - 5)` stopped at OFV -78.23 with
    `omega(ETA_V)` 0.98. It now fits as the plain model does (-286.0042,
    0.0096). `x mod 0` is also 0 in every block, as it was in
    `[individual_parameters]`; `[derived]`, hazard, Markov and mixture-weight
    expressions returned `NaN`
    ([#2149](https://github.com/FeRx-NLME/ferx-core/issues/2149)).
  - **Bundled examples**: 64 of the 70 example fits keep their OFV to 1e-6.
    `warfarin_dcm` stops at -1185.46, where it reached -1190.33: the run no
    longer detects a trapped warm start and restarts from it, and its
    "minimised against empirical Bayes estimates" warning is gone.
    `warfarin_sde` ends at -280.51 (was -280.57), still `converged = FALSE`
    with `W_EBE_START_DEPENDENT`. `biphasic_igd_absorption`,
    `two_cpt_oral_base`, `two_cpt_oral_global` and `warfarin_logit_f` move by
    less than 0.002. `warfarin_ode_time` no longer falls back to fixed-EBE
    outer gradients for one subject. Changes in the range behind these:
    - an estimating fit's first evaluation starts from the EBEs the
      flat-theta pre-flight already found, instead of solving them cold
      again; the trajectory after it can differ at the level of optimizer
      noise ([#2076](https://github.com/FeRx-NLME/ferx-core/issues/2076));
    - the dense-BFGS inner solve (the IOV inner solve among them) bounds its
      steps after a non-descent reset, which used to send a steep start to
      the Nelder-Mead fallback
      ([#2099](https://github.com/FeRx-NLME/ferx-core/issues/2099));
    - the exact gradient takes the right value for an `else if` arm under an
      earlier eta- or theta-dependent condition
      ([#1927](https://github.com/FeRx-NLME/ferx-core/issues/1927)), and for
      an ODE infusion or `zero_order` window that ends a few ULPs before a
      covariate-changing record
      ([#1160](https://github.com/FeRx-NLME/ferx-core/issues/1160)).
  - **Predictions**: a transit or inverse-Gaussian absorption model whose
    `CL`, `V` or absorption parameter is `NaN` is served `NaN` from that
    record on, and the fit reports `W_NONFINITE_OBJECTIVE`; it was served
    0 and scored with a finite objective
    ([#2134](https://github.com/FeRx-NLME/ferx-core/issues/2134)). ODE
    compartment states (sdtab state columns, `[derived]`) read an observation
    listed before a co-timed dose at the subject's first time pre-dose, as
    IPRED does ([#2139](https://github.com/FeRx-NLME/ferx-core/issues/2139)).
  - **Covariates bind by exact case** with a `[covariates]` block: a model
    reading `wt` no longer binds a `WT` column; it stays unread and is
    reported
    ([#1946](https://github.com/FeRx-NLME/ferx-core/issues/1946)).
  - **Warnings**:
    - `method = "gn_hybrid"` reports the warnings of its FOCEI polish when the
      polish's estimates are the ones reported, such as
      `W_EBE_START_DEPENDENT` and an unconverged outer optimizer
      ([#2098](https://github.com/FeRx-NLME/ferx-core/issues/2098)).
    - A `[binary_model]` endpoint's EBE search uses the exact gradient, and
      the "N of M subjects use finite-difference inner gradients" warning
      counts the route each subject takes: `pktte_joint` now warns for its 6
      subjects, whose time-to-event term runs on finite differences
      ([#2024](https://github.com/FeRx-NLME/ferx-core/issues/2024)).
    - `fit$gradient_method_inner` and `print(fit)` read `"analytic (Dual2)"`
      for a residual `weight =` with `block_sigma` or `correlation`, where the
      search already was analytic; non-IOV subjects of such a model now
      search on another analytic kernel, and their EBEs move at round-off
      ([#2209](https://github.com/FeRx-NLME/ferx-core/issues/2209)).
    - The data reader's missing-covariate warning is `W_COVARIATE_MISSING`,
      category `data_quality`
      ([#2041](https://github.com/FeRx-NLME/ferx-core/issues/2041)).
    - A fit with `npde_nsim` counts reference replicates clamped by the
      flip-flop guard of a transit or inverse-Gaussian closed form in
      `W_SIMULATED_FLIP_FLOP`
      ([#1928](https://github.com/FeRx-NLME/ferx-core/issues/1928)).
    - The covariance step's eigenvalue-floor warning prints the
      `|min eig|/max eig` ratio only when the Hessian is indefinite
      ([#2132](https://github.com/FeRx-NLME/ferx-core/issues/2132)); the
      pre-fit cost note and `fit$covariance_n_evals_estimated` count only the
      subjects outside the analytic R-matrix
      ([#2054](https://github.com/FeRx-NLME/ferx-core/issues/2054)); and
      `covariance_method = "rsr"` above 100 free parameters warns of its cost
      as `"r"` does
      ([#2055](https://github.com/FeRx-NLME/ferx-core/issues/2055)).
  - **Faster**: linear `[odes]` solved by the matrix exponential skip
    structural zeros; results are unchanged, but a fit may take a different
    number of steps to the same optimum
    ([#2210](https://github.com/FeRx-NLME/ferx-core/issues/2210)).

- **ferx now builds against ferx-core `5bd862b8`**, up from `59a4fe3f`.
  These engine changes reach R:

  - **A `theta NAME[COL, ...]` level block fits beside kappas at nested
    levels**
    ([ferx-core #2034](https://github.com/FeRx-NLME/ferx-core/issues/2034),
    [#2325](https://github.com/FeRx-NLME/ferx-core/pull/2325)). A block whose
    levels each lie inside one study or one arm of a nested model was refused
    with `E_NESTED_LEVEL_THETA_BLOCK_UNSUPPORTED`. The binder now measures each
    kappa on the groups of its own level, so such a block binds, or is refused
    with `E_THETA_LEVEL_BINDING` naming what it absorbs, as with one level.
    The old code is no longer raised. A block keyed on `TIME`, which the old
    check let through unchecked, is now checked too, and its fit can move: on
    the bundled `nested_levels` example with `theta PL[STUDYID, TIME]` on the
    baseline, OFV -21.007 becomes -122.680.
  - **A `[STUDY, TIME]` block keeps a random effect that only one arm reads**
    ([ferx-core #2131](https://github.com/FeRx-NLME/ferx-core/issues/2131),
    [#2305](https://github.com/FeRx-NLME/ferx-core/pull/2305)). On
    `mbma_placebo`, an `ETA_EM` on the drug effect (read by the active arm
    only) was refused as absorbed together with `ETA_E0`; it now fits
    (OFV 97.0720).
  - **A profiled fit no longer stops "converged" short of its optimum**
    ([ferx-core #2285](https://github.com/FeRx-NLME/ferx-core/issues/2285),
    [#2327](https://github.com/FeRx-NLME/ferx-core/pull/2327)). With no
    `outer_ftol` set, the outer loop of a model with a `profile`d block stops
    on a relative change of `1e-8` instead of `1e-6`. `mbma_placebo` profiled
    reaches OFV 97.07003682 (was 97.07003796), 6.6e-7 above the unprofiled
    fit's 97.07003615 (was 1.8e-6).
  - **Refusals only `ferx_fit()` raised now carry `e$code`**
    ([ferx-core #1788](https://github.com/FeRx-NLME/ferx-core/issues/1788),
    [#2321](https://github.com/FeRx-NLME/ferx-core/pull/2321)):
    `E_MIXTURE_METHOD`, `E_RTTE_RECORDS`, `E_BINARY_STATE`, `E_CTMM_RECORDS`,
    `E_IIV_ON_RUV_SHARED_ETA`, `E_IIV_ON_RUV_METHOD`, `E_IOV_SINGLE_OCCASION`
    and `E_AGQ_GRID_TOO_LARGE` (the quadrature grid under IOV).
    `ferx_model_validate()` now reports the mixture-method, `iiv_on_ruv` and
    endpoint-record refusals, which it used to call valid. Every message reads
    as before. ferx-core's new `E_LTBS_UNSUPPORTED` and `E_DATA_PATH_MISSING`
    do not come up from R: a model file with LTBS on a proportional error is
    refused when it is parsed (`E_PARSE`), and `ferx_fit()` checks its file
    paths itself.
  - **`print(fit)`'s THETA BLOCKS line takes its min / median / max from
    ferx-core** (`block_summary`, public since
    [ferx-core #1812](https://github.com/FeRx-NLME/ferx-core/issues/1812)), so
    it cannot drift from the engine's console report and fit YAML. R's own
    copy of that summary is gone; the printed values are unchanged.
  - **A normal SIR proposal (`sir_df = Inf`) is saved in `.fitrx`**
    ([ferx-core #1819](https://github.com/FeRx-NLME/ferx-core/issues/1819),
    [#2309](https://github.com/FeRx-NLME/ferx-core/pull/2309)), written as
    `"df": "normal"` and read back as `Inf`, so `ferx_sir()` on the loaded fit
    repeats it. `ferx_save_fit()` used to warn and save no SIR settings.
    A model file's `[fit_options]` may spell it `sir_df = normal` (or `mvn`);
    `ferx_sir()` takes `sir_df = Inf`, and so now does
    `ferx_fit(settings = list(sir_df = Inf))`, which refused it as not a
    finite number.
  - **Regularized `[covariate_nn]` fits report standard errors of the
    penalized objective**
    ([ferx-core #1352](https://github.com/FeRx-NLME/ferx-core/issues/1352),
    [#2330](https://github.com/FeRx-NLME/ferx-core/pull/2330)). With `nn_l2` /
    `nn_smooth` set, the covariance step adds the penalty's curvature, and a
    `W_COV_NN_PENALTY` note says so. `fit$scoring_settings` gains
    `nn_l2_lambda` and `nn_smooth_lambda`; `ferx_covariance()` keeps a
    recorded strength whatever its arguments. A record saved before this
    version reads them as `NA` (unrecorded), and the model file's value
    stands.
  - **`ferx_sir()` with an explicit argument on a fit that ran no SIR scores
    the draws under the fit's own inner-loop and ODE settings**
    (`fit$scoring_settings`), as `ferx_sir(fit)` with no argument does. It
    used ferx-core's defaults there. Since ferx-core #2279 re-solves each
    draw's EBEs as the fit did, that moved the result: warfarin fitted with
    `inner_maxiter = 5`, `ferx_sir(fit, 300, 100, sir_seed = 1)` gives ESS
    119.406 (was 119.575, scored at the default 200).
  - **New warnings**: `W_DEGENERATE_CL_V` (category
    `degenerate_clearance_or_volume`, with its own `ferx_get_warnings()`
    guidance) when the final estimates put a non-positive or non-finite `CL`
    or `V` on a record of a closed-form model, which now predicts 0 there on
    both closed-form engines
    ([ferx-core #2104](https://github.com/FeRx-NLME/ferx-core/issues/2104));
    and `W_FREM_DRAWN_ETA` from `ferx_simulate()` on a FREM model simulated
    at drawn etas, whose PK then follows a drawn covariate, not the
    subject's own
    ([ferx-core #2245](https://github.com/FeRx-NLME/ferx-core/issues/2245)).
  - **`W_NONFINITE_OBJECTIVE` names the record and the part of the
    likelihood that failed**
    ([ferx-core #2038](https://github.com/FeRx-NLME/ferx-core/issues/2038),
    [#2266](https://github.com/FeRx-NLME/ferx-core/issues/2266),
    [#2267](https://github.com/FeRx-NLME/ferx-core/issues/2267)): the
    subjects whose own contribution is unusable, the `TIME`, `DV` and `IPRED`
    of the first unusable record, and which term (residual, censored M3,
    random-effect prior, curvature, a non-Gaussian endpoint) broke. A mixture
    fit's sdtab `IWRES`, `CWRES` and per-subject objective are scored under
    each subject's own class.
  - **A warning's structured `details` reach R**
    ([ferx-core #2268](https://github.com/FeRx-NLME/ferx-core/issues/2268)).
    `fit$warning_details` lists the engine warnings that carry a payload
    (`W_NONFINITE_OBJECTIVE`'s full `unusable_subjects`, the high-shrinkage
    ETAs of an `eta_shrinkage` warning, a Durbin-Watson statistic, ODE solver
    counters), and `ferx_get_warnings(as_df = TRUE)` gains a `details` list
    column beside each row; the printed summary names each payload's fields.
    `ferx_save_fit()` writes them to the `.fitrx` `warning_details` slot
    ferx-core reads, and `ferx_load_fit()` restores them from R and engine
    bundles alike, `identical()` to the fit's. `ferx_covariance()` and
    `ferx_sir()` keep them in step with the warnings they drop and add.
  - **Covariance steps and SIR intervals no longer depend on the units of a
    theta with a negative lower bound**
    ([ferx-core #2145](https://github.com/FeRx-NLME/ferx-core/issues/2145),
    [#2179](https://github.com/FeRx-NLME/ferx-core/issues/2179),
    [#2274](https://github.com/FeRx-NLME/ferx-core/issues/2274),
    [#2273](https://github.com/FeRx-NLME/ferx-core/issues/2273)): such a theta
    written in large or small units no longer makes `covariance_method = "s"`
    fail or `"r"` / `"rsr"` understate its SE, and no longer collapses SIR
    intervals. The same holds for an additive eta in a `block_omega`. The
    outer optimizer also scales such a theta by its start value, so a theta
    far from 1 no longer stalls at its initial value while the fit reports
    convergence
    ([#2146](https://github.com/FeRx-NLME/ferx-core/issues/2146),
    [#2272](https://github.com/FeRx-NLME/ferx-core/issues/2272)).
  - **Other fixes**: cold-start `method = "imp"` / `"impmap"` no longer
    collapses (warfarin reaches -286.0 against NONMEM's -285.69;
    [#1365](https://github.com/FeRx-NLME/ferx-core/issues/1365)); an
    OMEGA / KAPPA CV% of 1e6 or more prints to three significant figures in
    scientific notation (`CV% = 7.64e35`) instead of every digit
    ([#1883](https://github.com/FeRx-NLME/ferx-core/issues/1883));
    `W_DERIVED_CMT_TV_ODE` / `_ANALYTICAL` also fire for individual
    parameters that read `TIME`
    ([#1855](https://github.com/FeRx-NLME/ferx-core/issues/1855));
    `fit$gradient_method_inner` reads `"finite differences"` on a
    time-to-event model, and the FD-fallback warning fires
    ([#1861](https://github.com/FeRx-NLME/ferx-core/issues/1861)); a post-hoc
    step on a `.fitrx` of a finite-difference fit saved before ferx records
    `gradient_method` warns that it goes analytic
    ([#1862](https://github.com/FeRx-NLME/ferx-core/issues/1862)); an ODE
    FREM fit's sdtab `IPRED` / `IWRES` on `FREMTYPE > 0` rows report
    theta + eta ([#2259](https://github.com/FeRx-NLME/ferx-core/issues/2259));
    an `if` on a `[covariate_nn]` output takes the right branch in the exact
    gradient ([#2293](https://github.com/FeRx-NLME/ferx-core/issues/2293));
    SIR re-solves each draw's EBEs as the fit did, so at the estimates it
    repeats the fit's objective bit for bit
    ([#2279](https://github.com/FeRx-NLME/ferx-core/issues/2279)); a
    reassigned random effect is labelled by the branch path it takes (SD vs
    CV% row; [#1689](https://github.com/FeRx-NLME/ferx-core/issues/1689)); a
    branch-only helper named like an `[adaptive_dosing]` or `[covariate_nn]`
    word is no longer refused
    ([#1905](https://github.com/FeRx-NLME/ferx-core/issues/1905)).
  - **Faster**: parsing deep chains of `[individual_parameters]`
    intermediates, refusing a level block on large populations, the
    near-zero-theta pre-flight, and exact gradients for covariate networks and
    many-theta models
    ([#1699](https://github.com/FeRx-NLME/ferx-core/issues/1699),
    [#1962](https://github.com/FeRx-NLME/ferx-core/issues/1962),
    [#2291](https://github.com/FeRx-NLME/ferx-core/issues/2291),
    [#2293](https://github.com/FeRx-NLME/ferx-core/issues/2293),
    [#2294](https://github.com/FeRx-NLME/ferx-core/issues/2294)).
  - **Already in the previous pin, not announced until now**:
    `ferx_covariance()` on a fit with a `profile`d level block repeats the
    fit's standard errors bit for bit, live and after
    `ferx_save_fit()` / `ferx_load_fit()`
    ([#2173](https://github.com/FeRx-NLME/ferx-core/issues/2173));
    `ferx_simulate_adaptive()` on a FREM model returns covariate rows as
    `TV + ETA` ([#2156](https://github.com/FeRx-NLME/ferx-core/issues/2156));
    the flat-theta pre-flight hands an IOV subject's kappas to the first
    evaluation, which can move IOV fits at round-off
    ([#2217](https://github.com/FeRx-NLME/ferx-core/issues/2217)).

- **ferx now builds against ferx-core `0cbad3c2`**, up from `e3fb3d1e`.
  These engine changes reach R:

  - **One exact gradient for every likelihood**
    ([ferx-core #486](https://github.com/FeRx-NLME/ferx-core/issues/486),
    [#2093](https://github.com/FeRx-NLME/ferx-core/pull/2093)). FOCE, FOCEI,
    Laplace and AGQ, with or without IOV, take their outer gradient from one
    reverse-mode (adjoint) identity at the EBEs, and the covariance step
    takes an exact R-matrix. It replaces the forward sensitivity provider and
    its 24-axis cap on theta + eta + kappa: there is no limit on theta, and
    up to 48 stacked random effects per IOV subject. Routes that used finite
    differences now get the exact gradient, among them Laplace and AGQ's
    covariance step, FOCE with proportional or combined error, a residual
    `correlation` line, nested variability levels, an eta-dependent
    `obs_scale` under LTBS and many-theta ODE models. The "24-axis cap"
    warning is gone. `fit$gradient_method_outer` keeps the label
    `"analytic (Dual2)"`. Standard errors on the routes that moved off
    finite differences change slightly, because the R-matrix is no longer a
    stencil. The inner EBE search also caps a runaway first step, and a fit
    minimising against trapped warm EBEs is now caught during the run and
    restarted, not only after it. Results move: of the 70 bundled example
    fits, 48 keep their OFV to 1e-6, and the rest move to a lower one.
    Most move by less than 0.2 (macOS arm64). The large moves:
    - `per_route_lag_absorption` reaches OFV -733.35, where it stopped at
      -514.28. Both pins give each point the same OFV, so this is a lower
      optimum of the same objective.
    - `warfarin_dcm` reaches -1190.33, where it stopped at -1185.46. It
      keeps `covariance_method = "r"`, which now fails on the network
      weights' flat Hessian diagonal; it used to switch to `"s"`, which also
      failed.
    - `warfarin_sde` (finite differences, BOBYQA) finds a trap and resumes
      to -280.57, from -276.69. It now reports `converged = FALSE`: at the
      end, its warm-started EBEs score 0.42 OFV better than a cold re-solve,
      so the final check refuses to call the plateau converged. The fit says
      so in `W_EBE_START_DEPENDENT`, whose remedy is a larger
      `inner_maxiter` or `inner_restarts`.
    - `adaptive_vanco_loading`'s covariance step, a regularized matrix with
      unbounded variance inflation, now fails on the residual error's zero
      Hessian diagonal.
  - **A `kappa` model with a residual `correlation` line takes the analytic
    outer gradient and covariance step**
    ([ferx-core #2101](https://github.com/FeRx-NLME/ferx-core/issues/2101)).
    `mbma_placebo` with `correlation car1(RHO) by OCC` reaches the same OFV,
    89.4512784, from RHO = 0.01 and from 0.6. It now reports
    `gradient_method_outer = "analytic (Dual2)"` and fits in 0.3 s, where it
    took 34 s on finite differences. The two warnings about finite
    differences on this route are gone. SE(RHO) moves from 0.06438 to
    0.06454. With a residual `weight =` (as `mbma_placebo` has), the inner
    EBE search on this route still uses finite differences, and
    `gradient_method_inner` says so.
  - **A nested `level` column is no longer reported as an undeclared
    covariate**
    ([ferx-core #2166](https://github.com/FeRx-NLME/ferx-core/issues/2166),
    [#2175](https://github.com/FeRx-NLME/ferx-core/pull/2175)). With a
    `[covariates]` block, `level ARM by ARM in STUDY` no longer warns that
    `ARM` is used but not declared. A level column that a model expression
    also reads is still reported.
  - **Every "Covariance step failed" warning is classed `covariance_failed`**
    ([ferx-core #2158](https://github.com/FeRx-NLME/ferx-core/issues/2158),
    [#2176](https://github.com/FeRx-NLME/ferx-core/pull/2176)). A profiled
    fit's "the profile solve did not converge at the estimates" used to be
    filed under `convergence` in `fit$warnings_structured` and
    `ferx_get_warnings()`. ferx already gave it the covariance guidance
    rather than the advice to re-fit from new initial values, and still does
    for a fit made before this version.
  - **A constrained `theta NAME[cols]` block with no bounds written defaults
    to `(-1e9, 1e9)`**
    ([ferx-core #2174](https://github.com/FeRx-NLME/ferx-core/issues/2174),
    [#2178](https://github.com/FeRx-NLME/ferx-core/pull/2178)). Its
    coefficients are contrasts and have no sign, so `(0.0)` and `(0.0) FIX`
    used to be refused ("constrained level bounds must include 0"). Both now
    bind and fit as `(0.0, -1e9, 1e9)` does. Written bounds must now hold 0
    strictly inside them: `(0.0, 0.0, 5.0)` used to hold every coefficient to
    one sign, and is now refused, naming the side and the fix. A `FIX` block
    is exempt.
  - **`ferx_covariance()` and `ferx_sir()` check the population against the
    model's theta levels on a fit without a population fingerprint**
    ([ferx-core #1793](https://github.com/FeRx-NLME/ferx-core/issues/1793),
    [#1795](https://github.com/FeRx-NLME/ferx-core/issues/1795),
    [#1798](https://github.com/FeRx-NLME/ferx-core/issues/1798),
    [#2178](https://github.com/FeRx-NLME/ferx-core/pull/2178)). On a fit
    saved before fingerprints, or with a stale one, data never bound, partly
    bound or bound for other levels used to run on a `NaN` objective or at
    the wrong levels. They are now refused with `E_THETA_LEVELS_DATA_UNBOUND`
    or `E_THETA_LEVELS_DATA_MISMATCH` on `e$code`. Data that list a level
    column but carry it on no subject are told they were never bound.
  - **A BOBYQA fit is polished before it is called converged**
    ([ferx-core #1782](https://github.com/FeRx-NLME/ferx-core/issues/1782),
    [#2170](https://github.com/FeRx-NLME/ferx-core/pull/2170)). This applies
    to `optimizer = "bobyqa"`, and to `"auto"` when it resolves to BOBYQA. A
    stop on the relative `outer_ftol` / `outer_xtol` used to report
    `converged = TRUE`. It is now followed by up to four tighter legs from
    the best point, and the last one decides `converged`. If that budget runs
    out, the fit reports `converged = FALSE` with a warning. These fits take
    more evaluations, and their estimates can move to a lower optimum.
  - **Adaptive dosing honours `[scaling] obs_scale`**
    ([ferx-core #2129](https://github.com/FeRx-NLME/ferx-core/issues/2129),
    [#2142](https://github.com/FeRx-NLME/ferx-core/pull/2142), in the
    previous pin but not announced). This covers
    `ferx_simulate_adaptive()`'s trajectories, the signal the controller
    reads, its assay error and the `auc_target` exposure. On a model with
    `obs_scale = V` they used to come back as the bare amount, `V` times too
    high. They now use the scale `ferx_predict()` and `ferx_simulate()` use.
  - **ODE compartment states seed `init()` from the subject's first record**
    ([ferx-core #2133](https://github.com/FeRx-NLME/ferx-core/issues/2133),
    [#2141](https://github.com/FeRx-NLME/ferx-core/pull/2141), in the
    previous pin but not announced). This covers the sdtab state columns and
    `[derived]` `compartments[i]`, at the first record of any kind and at
    each EVID=3/4 reset's own row, as IPRED and NONMEM do. A subject whose
    first record is a dose or EVID=2 row with a different covariate got
    states off by the seed's covariate ratio.

- **ferx now builds against ferx-core `00e5b2cc`**, up from `f4580b77`.
  These engine changes reach R:

  - **A `profile` theta level block now fits**
    ([ferx-core #1065](https://github.com/FeRx-NLME/ferx-core/issues/1065),
    [#2130](https://github.com/FeRx-NLME/ferx-core/pull/2130)). With
    `theta PLACEBO[STUDY, TIME](0.0) profile`, FOCE and FOCEI solve the
    block's levels exactly at every outer step, so the optimizer searches
    only the structural parameters. That is what makes an unstructured
    placebo model with hundreds of levels fit. The OFV, the estimates and
    the standard errors are the unprofiled fit's: the levels stay in
    `fit$theta`, count in `n_parameters` and BIC, and get standard errors
    from the profiled `r` covariance step, in which the structural SEs
    account for the levels. On `mbma_placebo` the profiled fit matches the
    unprofiled one to 2.7e-9 in OFV and 8.6e-6 in the structural thetas, with
    standard errors within 0.7%. `fit$profiled_blocks` names the profiled
    blocks, and `fit$theta_levels` gains a `profiled` column. `print()` marks
    the block `(n coefficients, profiled)` on its Structural line and
    `profiled (not searched)` on its THETA BLOCKS line. `ferx_save_fit()` /
    `ferx_load_fit()` carry the record as ferx-core's `.fitrx` does, and
    `ferx_covariance()` repeats the profiled `covariance_method = "r"` step,
    live or reloaded (to 4e-6 relative). It has no `"s"` / `"rsr"` step on
    such a fit and refuses them with `E_PROFILE_SCOPE`, as `ferx_fit()` does
    (#597). A profiled block takes no bounds. (Both lifted again in this
    release by #658: `"s"` / `"rsr"` run on a profiled fit, and a profiled
    block may declare bounds.)
    `ferx_fit()` refuses, with `E_PROFILE_SCOPE` on `e$code`: a bounded
    block; a method other than `foce` / `focei`, or `n_agq > 1`; a TTE,
    binary or other non-Gaussian endpoint; a residual error other than
    additive, or a log-transformed (LTBS) one; censored rows scored by M3; a
    residual `correlation` line; a `[mixture]`, a `[diffusion]` block or a
    FREM covariate model; `covariance_method = "s"` / `"rsr"`;
    `trust_region` / `mma`, `global_search` and priors. A block no prediction
    reads, or one not read linearly, is `E_PROFILE_NOT_LINEAR`.
  - **`optimizer = "auto"` takes L-BFGS on a `kappa` model with a residual
    `correlation` line**
    ([ferx-core #2122](https://github.com/FeRx-NLME/ferx-core/issues/2122),
    [#2127](https://github.com/FeRx-NLME/ferx-core/pull/2127)). Its gradient
    is finite differences, so `auto` used to pick BOBYQA. BOBYQA stopped at a
    different objective for each starting value of the correlation, at times
    above the same model without the line, and reported converged. You no
    longer need the `settings = list(optimizer = "nlopt_lbfgs")` that the
    `f4580b77` entry below advises: `mbma_placebo` with `correlation car1(RHO) by OCC` now reaches
    OFV 89.45 from RHO = 0.01 and from 0.6 on the default, and
    `fit$optimizer` reads `auto (nlopt_lbfgs)`. Such a fit now warns that
    this route uses finite differences, and why. On a model also past the
    analytic path's 24-axis cap, the cap warning stays. It now says that
    removing parameters would not restore the analytic gradient, where it
    used to call the fit only slower and advise dropping parameters. An
    explicit `optimizer = "bobyqa"` is still honoured. Since ferx-core
    `0cbad3c2` (the entry above) the route has an analytic outer gradient,
    and both warnings are gone.
  - **A typical value whose ETA is transformed is no longer reported as
    having "NO associated ETA"**
    ([ferx-core #1715](https://github.com/FeRx-NLME/ferx-core/issues/1715),
    [#2057](https://github.com/FeRx-NLME/ferx-core/pull/2057)). SAEM,
    IMP/IMPMAP and `ferx_model_to_frem()` listed every estimated theta the
    closed-form mu-reference shift does not move as ETA-less, and told you to
    add an ETA. A Box-Cox `TVCL` and its shape theta, or a covariate
    coefficient sharing `CL` with `ETA_CL`, got that advice too. Such thetas
    now get their own message: the ETA is there, but not in the
    `log P = log TVP + ETA_P` form the shift needs, so cross-check against
    FOCEI or IMPMAP rather than remove the transform. A theta with no ETA in
    any statement keeps the old text. Estimates do not change.
  - **An `[odes]` `init(...)` that reads a time-varying covariate is seeded
    from the subject's first row in file order**
    ([ferx-core #2121](https://github.com/FeRx-NLME/ferx-core/issues/2121),
    [#2128](https://github.com/FeRx-NLME/ferx-core/pull/2128)), of any kind,
    as NONMEM seeds `A_0`. When an EVID=2 row and an observation shared the
    first TIME with different covariates, `ferx_predict()` and `ferx_fit()`
    read the observation's (OFV 222.41 against NONMEM's 172.84 on the
    anchor), and adaptive simulation ignored dose rows when choosing the
    seed. Results move for such data.
  - **Adaptive dosing reads the last of two co-timed rows**
    ([ferx-core #1599](https://github.com/FeRx-NLME/ferx-core/issues/1599),
    [#2118](https://github.com/FeRx-NLME/ferx-core/pull/2118)). Take a
    decision after two rows of one kind (observations, EVID=2 or dose rows)
    at the same time with different covariates. It now reads the row listed
    last, not the first, so the injected dose's F and the controller's
    covariates move for such data (2.4x on the issue's example). The
    default-on verifier now derives which row a decision reads with its own
    code.
  - **Adaptive dosing judges a finite pre-dose window at the first realized
    dose**
    ([ferx-core #1572](https://github.com/FeRx-NLME/ferx-core/issues/1572),
    [#2119](https://github.com/FeRx-NLME/ferx-core/pull/2119)). This applies
    to an `[odes]` model that reads `TAD` / `TAFD` and whose state stays
    finite. A condition that holds only for a later first dose
    (`if (TAD < -20)` with the dose at 36) is now refused, where it used to
    return numbers up to 23.5x off `ferx_predict()`. A condition on both a
    compartment and `TIME` that the run never opens now runs instead of
    being refused.

- **ferx now builds against ferx-core `f4580b77`**, up from `c46b152e`.
  These engine changes reach R:

  - **A residual `correlation` line fits next to `kappa` and on nested
    levels**
    ([ferx-core #1082](https://github.com/FeRx-NLME/ferx-core/issues/1082),
    [#2102](https://github.com/FeRx-NLME/ferx-core/pull/2102)). A
    `correlation cs|ar1|car1(RHO) by ...` line in `[error_model]` used to be
    refused on a model with `kappa` or with more than one `level`; it now
    fits by FOCE and FOCEI, and `ferx_simulate()` and `ferx_calc_npde()` draw
    from the same correlated residual. On a nested model `by` may name a
    level (`by ARM`), grouping by its groups nested by key; a spelling that a
    level and a data column would read two ways is refused with
    `E_RESIDUAL_CORRELATION_GROUPING_AMBIGUOUS`. `cs` over exactly the groups
    a kappa is drawn in estimates the kappa's own covariance and is refused
    with `E_RESIDUAL_CORRELATION_CONFOUNDED_KAPPA` (use `ar1` / `car1`, or
    drop the kappa); where the two coincide in only some subjects the fit
    runs with `W_RESIDUAL_CORRELATION_PARTLY_CONFOUNDED_KAPPA`.
    `E_NESTED_LEVEL_CORRELATION_UNSUPPORTED` is retired. With the line a
    kappa model's gradients are finite differences, and on finite
    differences `optimizer = "auto"` picks BOBYQA, which can report
    convergence well short of the optimum, at a point that depends on the
    platform and the start: `mbma_placebo` with `correlation car1(RHO) by
    OCC` stops at OFV 89.82 on macOS but 99.18 on Linux, above the
    uncorrelated fit's 97.07. Fit these models with
    `settings = list(optimizer = "nlopt_lbfgs")`, which reaches 89.45
    (RHO 0.76) from every start tried, on both platforms, in about 30 s
    against 1 s without the line
    ([ferx-core #1782](https://github.com/FeRx-NLME/ferx-core/issues/1782),
    [#2101](https://github.com/FeRx-NLME/ferx-core/issues/2101)). Until
    ferx-core `00e5b2cc` and `0cbad3c2` (entries above): the first makes
    `auto` take L-BFGS here, the second gives the route an analytic outer
    gradient.
  - **A theta level block can be declared `profile`**
    ([ferx-core #1065](https://github.com/FeRx-NLME/ferx-core/issues/1065),
    [#2103](https://github.com/FeRx-NLME/ferx-core/pull/2103)):
    `theta PLACEBO[STUDY, TIME](0.0) profile` parses and is checked, but a
    fit of a profiled block is refused with `E_PROFILE_SCOPE` (on `e$code`)
    until the profile solve lands; a prediction that does not read the block
    linearly is `E_PROFILE_NOT_LINEAR`. No fit output changes yet.
  - **SAEM / IMP covariate mu-referencing sees through `if`/`else` locals
    and `min`/`max`**
    ([ferx-core #1422](https://github.com/FeRx-NLME/ferx-core/issues/1422)):
    a covariate local assigned in every arm of an `if`/`else` (a
    Cockcroft-Gault CrCL, say) and `min(CRCLR, 120)` of such a local are
    inlined into the typical value, so a slope on them joins the eta's
    covariate group and takes the exact M-step instead of the numerical one
    with a "NO associated ETA" advisory. SAEM estimates can move on such
    models.
  - **`ferx_model_to_frem()` keeps an `iiv_on_ruv` eta out of the FREM
    covariate block**
    ([ferx-core #904](https://github.com/FeRx-NLME/ferx-core/issues/904)):
    it is emitted as its own diagonal `omega` (keeping `FIX` and a prior
    fit's value), as NONMEM/PsN FREM do, unless the base model correlates it
    with a PK eta in a `block_omega`, where it stays with no covariate
    cross-terms.

- **ferx now builds against ferx-core `c46b152e`**, up from `d53e8219`.
  These engine changes reach R:

  - **`ferx_covariance()` repeats a fit's in-fit covariance step bit for bit
    on every estimation method for a fit without `kappa`, also on a fit
    reloaded with `ferx_load_fit()`**
    ([ferx-core #1847](https://github.com/FeRx-NLME/ferx-core/issues/1847),
    [#2092](https://github.com/FeRx-NLME/ferx-core/pull/2092)). Gauss-Newton,
    SAEM, importance sampling and VI report the EBEs of their own
    warm-started solves, and `ferx_covariance()` restarted them from a cold
    solve, so their standard errors could differ from the fit's by up to
    3.5e-7 relative; they now start from the reported EBEs. A fit with
    `kappa` (IOV) does too since
    [#591](https://github.com/FeRx-NLME/ferx-r/issues/591) (under Bug
    fixes). ferx-core's own
    `.fitrx` writer now stores every CSV double (EBEs, kappas including each
    level's `ebes_kappa_<LEVEL>.csv`, predictions, conditional distribution)
    as the shortest text that reads back as the same value, as
    `ferx_save_fit()` has since #415, instead of at six decimals
    ([#1631](https://github.com/FeRx-NLME/ferx-core/issues/1631), `.fitrx`
    part). ferx-core's loader now accepts an R-written `conddist.csv`, which
    it refused as corrupt whenever an EBE was not a six-decimal number, so a
    SAEM `conddist = TRUE` bundle saved from R opens in the `ferx` CLI.
    A bundle saved before this with six-decimal values still loads; on it
    `ferx_covariance()` restarts from the cold solve as before, which repeats
    FOCE / FOCEI exactly and the warm-started engines to about 1e-7.
  - **An adaptive-dosing decision on a non-finite ODE state is an error that
    names the state**
    ([ferx-core #1578](https://github.com/FeRx-NLME/ferx-core/issues/1578)).
    `ferx_simulate_adaptive()` used to hand the controller the `NaN` state of
    a diverged run: a rule could dose on it, an `amt = 10 / C` controller
    failed as `E_ADAPTIVE_CONTROLLER_ACTION`, a `Dv` monitor's assay clamp
    turned it into `0`, and with `verify = FALSE` the run returned results.
    It now stops with "the ODE state is non-finite (`<state>`)", whether the
    value came from `[odes]` or an `init()` seed, and also when a monitor
    reads a non-finite value from a finite state. The error carries no
    `e$code`: the model and its parameters produced it, not the call. An ODE
    time-to-event search likewise names a state that went non-finite instead
    of blaming the step budget or `ode_stiff_abort_after`.
  - **`inner_restarts` acts during an estimating fit, not only on its final
    re-solve**
    ([ferx-core #2014](https://github.com/FeRx-NLME/ferx-core/issues/2014),
    [#2015](https://github.com/FeRx-NLME/ferx-core/pull/2015)). An all-zero
    EBE start now counts as cold, so the guarded inner multi-start runs on the
    pre-flight, the first evaluation of each optimizer leg and the final
    re-solve. A subject trapped in a shallower EBE mode no longer leaves the
    fit at `W_EBE_START_DEPENDENT` with `converged = FALSE`, so estimates can
    move on such fits; some models get slower (ferx-core's schnider example
    0.88 s to 1.68 s; warfarin unchanged). `global_search` probes do not
    scan. Set `inner_restarts = 0` to turn the scan off.

- **ferx now builds against ferx-core `d53e8219`**, up from `b32f20d9`.
  These engine changes reach R:

  - **Nested variability levels fit on analytic gradients, report per level
    and simulate per level**
    ([ferx-core #1082](https://github.com/FeRx-NLME/ferx-core/issues/1082),
    [#2053](https://github.com/FeRx-NLME/ferx-core/pull/2053),
    [#2078](https://github.com/FeRx-NLME/ferx-core/pull/2078)). A model with
    more than one `level` takes the exact inner and outer gradients one-level
    IOV uses (on the NONMEM-anchored three-level MBMA example a FOCEI fit
    from an off-optimum start drops from 15.2 s to 1.2 s and now reaches
    NONMEM's optimum, OFV 107.04357); a closed-form transit or
    inverse-Gaussian model with nested levels stays on finite differences
    and says so. Kappa shrinkage and the weighted kappa's typical weight are
    now pooled over the groups of each kappa's own level (24 studies, not 48
    arm cells), so `fit$shrinkage_kappa` changes on such a fit.
    `ferx_simulate()`, `ferx_simulate_with_uncertainty()` and the
    `ferx_calc_npde()` reference now simulate a nested model, drawing each
    kappa once per group of its level (one study kappa shared by the study's
    arms); NPDE on a nested fit drew an outer-level kappa once per arm before.
    Adaptive dosing on a nested model is still refused (a residual
    `correlation` line fits since ferx-core `f4580b77`, above). See the new
    fields under New features.
  - **`ferx_fit()` refusals now carry `e$code` where `ferx_check()` has one**
    ([ferx-core #1772](https://github.com/FeRx-NLME/ferx-core/issues/1772)):
    the model/data preconditions, an unbound level block
    (`E_THETA_LEVELS_UNBOUND`), a transit / inverse-Gaussian closed form it
    cannot fit (`E_TRANSIT_UNSUPPORTED`, `E_IG_UNSUPPORTED`,
    `E_TRANSIT_FLIP_FLOP`, `E_IG_FLIP_FLOP`), and a data file that cannot be
    read (`E_DATA`, `E_MISSING_COVARIATE`, `E_COVARIATE_NOT_NUMERIC`).
    `ferx_search_space()` passes the codes of its model and data read on too.
    Messages are unchanged.
  - **More refusals carry `e$code`**
    ([ferx-core #2044](https://github.com/FeRx-NLME/ferx-core/issues/2044)):
    ODE solver settings no solver can run with on `ferx_sir()` /
    `ferx_covariance()` (`E_ODE_SOLVER_OPTIONS`); a logit-scaled theta
    estimated outside (0, 1) on `ferx_sir()` and on
    `ferx_simulate_uncertainty()` with the asymptotic method
    (`E_LOGIT_THETA_OUT_OF_RANGE`, advice in `e$suggestion`); and on
    `ferx_simulate_uncertainty()` a missing covariance matrix / SIR pool
    (`E_FIT_INPUT_MISSING`) or one of the wrong size (`E_FIT_INPUT_MODEL`).
    Messages unchanged.
  - **Adaptive-dosing refusals once the driver runs carry `e$code`**
    ([ferx-core #1983](https://github.com/FeRx-NLME/ferx-core/issues/1983)):
    a controller action the driver refuses is `E_ADAPTIVE_CONTROLLER_ACTION`;
    a decision time colliding with a subject's own times
    `E_ADAPTIVE_OPTIONS`; an unreplayable base dose, a non-finite break time
    or a `TAD` read before any dose `E_ADAPTIVE_UNSUPPORTED`.
    `max_decisions`, a monitor compartment out of range, a `Dv` monitor with
    no `[error_model]` and a base regimen with an EVID=3/4 reset under a
    time-varying covariate or IOV are now refused before any subject runs,
    so those messages no longer start with `subject '...' (sim N):`.
  - **A zero `omega` / `kappa` simulates as exactly zero**
    ([ferx-core #1605](https://github.com/FeRx-NLME/ferx-core/issues/1605),
    [#2072](https://github.com/FeRx-NLME/ferx-core/pull/2072)) in
    `ferx_simulate()`, VPCs, adaptive simulation, the NPDE reference and
    simulation from a fit; the other random effects draw from their exact
    declared variance (the zero used to draw with sd 1e-4, and its 1e-8
    regularisation leaked into every other variance). Seeded simulations of
    such models change; fits do not.
  - **`ferx_predict()` and adaptive dosing warn when an `SS=1` dose on a
    nonlinear ODE model hits the steady-state cycle cap**, the note
    `ferx_simulate()` and `ferx_fit()` already gave, and report only their
    own call's note
    ([ferx-core #1652](https://github.com/FeRx-NLME/ferx-core/issues/1652),
    [#2069](https://github.com/FeRx-NLME/ferx-core/pull/2069)).
  - **`ferx_covariance()` on a fit whose own EBEs beat a cold re-solve**
    (the `W_EBE_START_DEPENDENT` warning) **now returns the fit's inline
    covariance and SEs** instead of re-solving the EBEs cold; a fit reloaded
    from `.fitrx` still differs slightly, since EBEs are stored to six
    decimals
    ([ferx-core #2026](https://github.com/FeRx-NLME/ferx-core/issues/2026),
    [#2032](https://github.com/FeRx-NLME/ferx-core/pull/2032)).
  - **`covariance_method = "s"` no longer builds, or fails on, the R matrix**
    ([ferx-core #1803](https://github.com/FeRx-NLME/ferx-core/issues/1803),
    [#2004](https://github.com/FeRx-NLME/ferx-core/pull/2004)): it skips the
    `2n^2` finite-difference objectives it used to evaluate and throw away,
    and succeeds wherever `S` is full-rank, so it no longer hands the SIR
    fallback an R-based proposal. The pre-fit cost note now counts R's route
    as `2n^2` evaluations (it quoted `n^2`).
  - **A closed-form IOV model with more than 24 theta + eta + kappa keeps the
    exact analytic gradient** (about 30x faster on a 25-axis warfarin IOV
    model, same objective); an all-subject finite-difference inner fallback
    under an analytic label is now a warning, as without IOV
    ([ferx-core #1907](https://github.com/FeRx-NLME/ferx-core/issues/1907),
    [#2016](https://github.com/FeRx-NLME/ferx-core/pull/2016)). ODE models
    past 24 theta + eta likewise keep the analytic inner (EBE) gradient
    ([ferx-core #1804](https://github.com/FeRx-NLME/ferx-core/issues/1804)).
  - **ODE fits no longer return a NaN objective when two observations share
    a `TIME` with an EVID=2 row or a lagged dose between them**; EKF fits
    with an observation each side of a co-timed dose take one Kalman update
    for the pair, so their objective moves
    ([ferx-core #2010](https://github.com/FeRx-NLME/ferx-core/issues/2010)).
  - **A subject left without an IOV occasion label is simulated at
    kappa = 0 with a `W_IOV_NO_OCCASIONS` warning**, where it used to be
    silent ([ferx-core #1955](https://github.com/FeRx-NLME/ferx-core/issues/1955)).
    ferx already derives the fit's or the model file's `iov_occasion` rule
    before simulating (#523), so results are unchanged.
  - On a compartment-free model the weighted-kappa refusal in `y = ...` and
    the `W_PER_CMT_UNMATCHED` warning name `[structural_model]` instead of
    `[scaling]`, a block such a file does not have
    ([ferx-core #1827](https://github.com/FeRx-NLME/ferx-core/issues/1827)).
  - IOV and nested-level fits rebuild each subject's occasion layout once per
    EBE search: bit-identical results, about 13-15% faster
    ([ferx-core #2037](https://github.com/FeRx-NLME/ferx-core/issues/2037)).

- **ferx now builds against ferx-core `b32f20d9`**, up from `e9156c98`
  ([#578](https://github.com/FeRx-NLME/ferx-r/issues/578)). These engine
  changes reach R:

  - **A linear `[odes]` model is solved exactly by the matrix exponential**
    instead of integrated, under the default `ode_method = "auto"`
    ([ferx-core #852](https://github.com/FeRx-NLME/ferx-core/issues/852),
    [#2021](https://github.com/FeRx-NLME/ferx-core/pull/2021)). A system
    qualifies when its right-hand side is affine in the states, reads no
    model time and has no absorption forcing. Such a model's OFV moves by
    about the old integrator error (around `1e-5`), and `ode_reltol` /
    `ode_abstol` no longer affect it. `ode_method = "rk45"` reproduces the
    old results. The new `fit$ode_linear_exact` says which route a fit took.
  - **Post-hoc `ferx_calc_npde()` applies a derived `iov_occasion = dose |
    time(...)` rule**, so an IOV model's reference distribution draws its
    kappas instead of simulating at kappa = 0. ferx passes the fit's own rule
    (`fit$iov_occasion`), falling back to the model file's
    ([ferx-core #1987](https://github.com/FeRx-NLME/ferx-core/pull/1987)).
  - **IOV `CWRES` linearizes over the occasion kappas as NONMEM does**
    ([ferx-core #1948](https://github.com/FeRx-NLME/ferx-core/issues/1948)).
  - **A fit optimized under trapped EBEs is restarted instead of reported
    converged**, and Nelder-Mead fallback EBEs are certified on stationarity
    ([ferx-core #1565](https://github.com/FeRx-NLME/ferx-core/issues/1565),
    [#1527](https://github.com/FeRx-NLME/ferx-core/issues/1527)).
  - **IMPMAP re-solves each warm-started MAP from a cold start**, and the
    opt-in Sobol draws (`impmap_sobol`, new `imp_sobol`) are Owen-scrambled,
    so seeded importance-sampling objectives change
    ([ferx-core #1629](https://github.com/FeRx-NLME/ferx-core/issues/1629),
    [#1965](https://github.com/FeRx-NLME/ferx-core/issues/1965)).
  - **Individual parameters read each record's `TIME` as written**, reset
    periods included
    ([ferx-core #1969](https://github.com/FeRx-NLME/ferx-core/issues/1969)).

- **ferx now builds against ferx-core `e9156c98`**, up from `6eb1a4d2`.
  These engine changes reach R. The first three move objectives and
  estimates on the data they describe; the fourth changes `converged`:

  - **An `EVID=2` / `MDV=1` record now starts the subject's clock, co-timed
    records apply in file order, and under IOV such a row runs under its own
    `OCC`; an occasion only such rows carry gets its own kappa.** Objectives
    change on such data, matching NONMEM, and a seeded `ferx_simulate()`
    makes one extra kappa draw per such occasion
    ([ferx-core #1809](https://github.com/FeRx-NLME/ferx-core/issues/1809),
    [#1810](https://github.com/FeRx-NLME/ferx-core/issues/1810),
    [#1876](https://github.com/FeRx-NLME/ferx-core/issues/1876)).
  - **A derived `iov_occasion = dose | time(...)` rule labels `EVID=3`/`4`
    reset rows**, so an `init(...)` re-seed at a reset runs under that
    occasion's kappa
    ([ferx-core #1944](https://github.com/FeRx-NLME/ferx-core/issues/1944)).
  - **A `TIME`-keyed level block keys its cells on the `TIME` as written**,
    with no spurious cell such as `TIME=1.9999999999999998` next to
    `TIME=2`, which changed the fit
    ([ferx-core #1959](https://github.com/FeRx-NLME/ferx-core/issues/1959),
    [#1796](https://github.com/FeRx-NLME/ferx-core/issues/1796)).
  - **A fit whose every outer trial is rejected by the EBE convergence guard
    is reported as not converged**, with a `W_NO_FEASIBLE_EVAL` warning,
    instead of converged at the midpoint of its bounds
    ([ferx-core #1617](https://github.com/FeRx-NLME/ferx-core/issues/1617)).
  - **Kappa shrinkage counts only the occasions an observation informs**; a
    per-occasion slot no observation informs is `NaN` in
    `fit$shrinkage_kappa_by_occ`, is left out of `print()`, and survives
    `ferx_save_fit()` / `ferx_load_fit()`
    ([ferx-core #1911](https://github.com/FeRx-NLME/ferx-core/issues/1911)).
  - **An evaluation-only (`maxiter = 0`) IOV mixture fit reports the MIXEST
    class's kappa estimates**, so its IPRED, residuals and kappa shrinkage
    are no longer computed at kappa = 0
    ([ferx-core #1932](https://github.com/FeRx-NLME/ferx-core/issues/1932)).
  - **The analytic log-normal fallback gradient and the NCA start values
    resolve a PK slot through its owning parameter**, so an intermediate
    declared above `CL` no longer takes its place
    ([ferx-core #1899](https://github.com/FeRx-NLME/ferx-core/issues/1899)).

- **`ferx_simulate()`, `ferx_predict()` and `ferx_predict_survival()` with
  `fit =` and no `data` use the data that fit was fitted to**, when it can
  still be found (its file, or the data a data.frame fit carries), and fall
  back to the model file's `[data]` block only otherwise. Before, they always
  read the `[data]` block, so a fit of other data - a data.frame in
  particular - simulated a different design than it was fitted to. Pass
  `data =` to keep the old choice
  ([#419](https://github.com/FeRx-NLME/ferx-r/issues/419)).

- **ferx now builds against ferx-core `6eb1a4d2`**, up from `deaa92f6`.
  These engine changes reach R:

  - **`fit$theta_levels` gains `se`, `sir_lo` and `sir_hi` per level**, with
    the delta method for derived (`sum_to_zero`) levels
    ([#528](https://github.com/FeRx-NLME/ferx-r/issues/528),
    [ferx-core #1890](https://github.com/FeRx-NLME/ferx-core/issues/1890)).
    Code that checks its `ncol()` or `names()` exactly needs updating.
  - **A FIX level block is no longer reported as free coefficients** in
    `print()`'s THETA BLOCKS section
    ([ferx-core #1891](https://github.com/FeRx-NLME/ferx-core/issues/1891)).
  - **An `[individual_parameters]` name assigned only inside an `if` with no
    `else`, and read anywhere, is now a parse error**; the fix is a default
    before the `if`, or an `else`
    ([ferx-core #1857](https://github.com/FeRx-NLME/ferx-core/issues/1857),
    narrowed by [#1902](https://github.com/FeRx-NLME/ferx-core/issues/1902)).
  - **On an analytical model, `[initial_conditions]` and a Form B
    `obs_scale` read an individual parameter no `pk(...)` role binds as its
    own value**; before they silently read `CL`, so results move for such
    models ([ferx-core #1898](https://github.com/FeRx-NLME/ferx-core/issues/1898)).
  - **An all-arm `if`/`else` individual parameter read only by an ODE
    `[event_model]` hazard now parses**
    ([ferx-core #1897](https://github.com/FeRx-NLME/ferx-core/issues/1897)).

- **ferx now builds against ferx-core `deaa92f6`**, up from `160cc9a3`.
  These engine changes reach R:

  - **OMEGA_IOV (KAPPA) rows print the exact log-normal CV%**,
    `sqrt(exp(var) - 1) * 100`, instead of the first-order `sqrt(var) * 100`
    (0.20: 44.7 becomes 47.1)
    ([ferx-core #1858](https://github.com/FeRx-NLME/ferx-core/issues/1858)).
  - **OMEGA rows have a public engine formatter**, `format_omega_rows_from`,
    which `print()` now uses (see Bug fixes, #543)
    ([ferx-core #1859](https://github.com/FeRx-NLME/ferx-core/issues/1859)).
  - **`ferx_covariance()` and `ferx_sir()` on a `gradient = "fd"` fit stay on
    finite differences with default arguments**, also after
    `ferx_load_fit()`
    ([ferx-core #1835](https://github.com/FeRx-NLME/ferx-core/issues/1835)).
    They used to build the covariance from the analytic gradient. The route
    is recorded as `fit$scoring_settings$gradient_method` (`"auto"` or
    `"fd"`), and a record saved before this reads as `"auto"`.
  - **A reloaded fit's `ferx_covariance()` repeats the inline step
    exactly**: `ferx_save_fit()` now keeps `fit$packed_estimate`, bit for
    bit, and a reloaded `[mixture]` fit with per-class overrides is scored
    instead of refused
    ([ferx-core #1815](https://github.com/FeRx-NLME/ferx-core/issues/1815)).
  - **`ferx_covariance()` and `ferx_sir()` score the LOQ method the fit
    used**, `fit$bloq_method_label`, also after `ferx_load_fit()`
    ([ferx-core #1824](https://github.com/FeRx-NLME/ferx-core/issues/1824)).
    A fit made with `ferx_fit(bloq_method = "m3")` on a model file without
    `bloq_method` was re-scored as `drop` by these steps; it is now scored
    as M3, as the fit was. `ferx_save_fit()` keeps the method, and
    `bloq_method` passed to `ferx_fit()` reaches the engine as its own
    per-call option.
  - **`ferx_sir()` / `ferx_covariance()` refuse a population that is not the
    fit's with one code, `E_POPULATION_MISMATCH`**, saying what differs and
    how the data were read; when the population is the fit's but the fit's
    per-subject rows are in another count or order, the code is
    `E_FIT_SUBJECTS_MISMATCH`
    ([ferx-core #1813](https://github.com/FeRx-NLME/ferx-core/issues/1813)).
    **`ferx_calc_npde(fit)` checks the data it re-reads against
    `fit$population_fingerprint`** the same way, so a data file edited since
    the fit is refused instead of scored. That holds with `data` left
    `NULL` or naming the fit's own file; another file is not checked
    ([ferx-core #1814](https://github.com/FeRx-NLME/ferx-core/issues/1814)).
  - **Compartment states, `[derived]` compartments, ODE hazards and CTMM
    generators read each dose's absorption, lag, `F` and rate at its own
    dose record**, as IPRED already did. With a time-varying covariate or a
    `TIME`-reading `$PK` they could be off by up to the whole dose, with no
    warning
    ([ferx-core #1575](https://github.com/FeRx-NLME/ferx-core/issues/1575)).
  - **Level blocks that absorb a random effect are refused as unidentified
    in more forms** (`E_THETA_LEVEL_BINDING`): proportional `if` branches, a
    factor distributed over a sum, a self-reassigned funnel
    (`E0 = E0 * (1 + 0.1 * OCC)`), and a read gated by a theta or a random
    effect. This includes a block whose levels each lie within one subject
    when each subject is observed once
    ([ferx-core #1834](https://github.com/FeRx-NLME/ferx-core/issues/1834),
    [#1880](https://github.com/FeRx-NLME/ferx-core/issues/1880),
    [#1836](https://github.com/FeRx-NLME/ferx-core/issues/1836),
    [#1822](https://github.com/FeRx-NLME/ferx-core/issues/1822)).
    The Omega / sigma / Omega_IOV shape checks now include squareness
    (`E_PARAM_SHAPE`)
    ([ferx-core #1833](https://github.com/FeRx-NLME/ferx-core/issues/1833)).
  - **AGQ (`n_agq > 1`) covariance factors the Hessian only at the mode**,
    which is faster and sends fewer subjects to the finite-difference
    salvage
    ([ferx-core #1844](https://github.com/FeRx-NLME/ferx-core/issues/1844)).

- **ferx now builds against ferx-core `160cc9a3`**, up from `826d3bb9`.
  These engine changes reach R:

  - **`ferx_calc_npde()` and in-fit NPDE draw `block_sigma` residuals at the
    fitted correlation**, pairing correlated rows jointly
    ([ferx-core #1733](https://github.com/FeRx-NLME/ferx-core/issues/1733)).
    They used the correlation declared in the model file, so a fit that
    estimated rho got the same NPDE/NPD as at its starting value.
  - **`ferx_simulate_with_uncertainty()` reports skipped draws as one
    `W_UNCERTAINTY_DRAWS_SKIPPED` warning** with the count and the draw
    indices, and refuses (`E_TRANSIT_FLIP_FLOP` / `E_IG_FLIP_FLOP`) when the
    fit's own estimate is in a twin-less transit or inverse-Gaussian model's
    flip-flop regime, or when every draw is skipped
    ([ferx-core #1485](https://github.com/FeRx-NLME/ferx-core/issues/1485)).
    Both used to return quietly thinned or empty results.
  - **A dataset with nothing to score is refused** with
    `E_NO_SCORED_OBSERVATIONS`, instead of fitting to OFV 0 at the initial
    estimates: every row a dose, every `DV` missing, or every observation
    removed by `[data_selection]`
    ([ferx-core #1491](https://github.com/FeRx-NLME/ferx-core/issues/1491)).
    `ferx_fit(gradient = "fd")` is applied by the engine itself now as well
    ([ferx-core #1613](https://github.com/FeRx-NLME/ferx-core/issues/1613));
    results from R are unchanged.
  - **A subject with only TTE, binary, categorical or Markov records reads
    its own level of a `theta NAME[COL]` block**, not the first level
    ([ferx-core #1797](https://github.com/FeRx-NLME/ferx-core/issues/1797)).
    A fit made before this on such data has a different population
    fingerprint, so `ferx_sir()` and `ferx_covariance()` refuse it; re-fit.
  - **In-fit SIR on Laplace / AGQ fits scores each draw at the estimation
    stage's settings**, about four times slower on warfarin, and `ferx_sir()`
    on a fit without an SIR record uses the fit's scoring settings rather
    than the defaults
    ([ferx-core #1806](https://github.com/FeRx-NLME/ferx-core/issues/1806)).
  - **Simulating from a fit whose IOV (kappa) matrix does not match the
    model is refused** with `E_PARAM_SHAPE`, instead of falling back to the
    model's initial kappa
    ([ferx-core #1789](https://github.com/FeRx-NLME/ferx-core/issues/1789)).
  - **A level block whose random effect shares an expression with a factor
    that varies within a subject** (for example `(TVE0 + PLACEBO + ETA_E0) *
    (1 + 0.1 * OCC)`) is refused as unidentified, as it already was without
    the factor
    ([ferx-core #1712](https://github.com/FeRx-NLME/ferx-core/issues/1712)).

- **A reloaded `fit$sdtab$ID` is numeric**, as on the live fit, also for a
  `.fitrx` bundle ferx-core wrote, where it used to come back as the text ID
  ([#475](https://github.com/FeRx-NLME/ferx-r/issues/475); see Bug fixes).

- **`ferx_sir(fit)` repeats the fit's own SIR** when the fit has one
  ([#472](https://github.com/FeRx-NLME/ferx-r/issues/472)). `sir_samples`,
  `sir_resamples`, `sir_seed`, `sir_keep_samples` and `sir_scale` now default
  to `NULL`, which takes the value `fit$sir_settings` records. A fit made
  with `ferx_fit(sir = TRUE, settings = list(sir_samples = 2000))` is
  re-run at 2000 draws, not 1000, with the same seed, and so is a fit
  returned by an earlier `ferx_sir()`. On a fit with no SIR record the
  defaults are unchanged (1000 / 250 / seed 12345 / `"packed"`).
  `ferx_covariance()`'s `mu_referencing` likewise defaults to `NULL`, the
  fit's recorded value.

- **`fit$theta_levels` has a seventh column, `value`** (the fitted value of
  each level; see New features). Code that checks its `ncol()` or `names()`
  exactly needs updating
  ([#430](https://github.com/FeRx-NLME/ferx-r/issues/430)).

- **ferx now builds against ferx-core `826d3bb9`**, up from `e2f9f641`.
  These engine changes reach R:

  - **TTE, binary and Markov models get correct standard errors under
    `covariance_method = "s"` / `"rsr"`, and the gradient optimizers no
    longer stall on them**
    ([ferx-core #1744](https://github.com/FeRx-NLME/ferx-core/issues/1744)).
    The score left out the non-Gaussian term: on `tte_exponential` `rsr`
    reported an SE of 0.0028 where 0.0086 is right (0 without random
    effects), and `optimizer = "lbfgs"` stayed at the initial estimates.
    Fits with the default optimizer and `covariance_method = "r"` do not
    move.
  - **`ferx_covariance()` and `ferx_sir()` are right on LTBS fits and on fits
    whose occasions come from `iov_occasion`**
    ([ferx-core #1790](https://github.com/FeRx-NLME/ferx-core/issues/1790)).
    They did not log-transform DV (standard errors hundreds of times too
    large, reported as computed), and derived no occasions (a failed
    covariance step, an SIR effective sample size of 1). A rule passed only
    through `ferx_fit(settings = list(iov_occasion = ...))` now reaches them
    too ([#512](https://github.com/FeRx-NLME/ferx-r/issues/512); see Bug
    fixes).
  - **Theta level-block and `[covariate_model]` statistics refusals carry
    their code** (`E_THETA_LEVEL_BINDING` on `parameters`,
    `E_COVARIATE_STATS_BINDING` on `covariate_model`) on every path, `fit =`
    included
    ([ferx-core #1791](https://github.com/FeRx-NLME/ferx-core/issues/1791)).
  - **`ferx_predict_survival()` and `ferx_calc_npde()` refuse a covariate the
    data lacks or an unbound theta level block**, as `ferx_predict()` does, instead of returning wrong or `NaN`
    values; a population bound on other levels than the model's is refused
    as `E_THETA_LEVELS_DATA_MISMATCH`
    ([ferx-core #1792](https://github.com/FeRx-NLME/ferx-core/issues/1792)).
  - **A mis-shaped omega, sigma or IOV omega is refused as `E_PARAM_SHAPE`**
    by fitting, simulation, NPDE, `ferx_sir()` and `ferx_covariance()`,
    instead of a panic or being ignored
    ([ferx-core #1787](https://github.com/FeRx-NLME/ferx-core/issues/1787)).
  - **`ferx_covariance()` and `ferx_sir()` use the default inner solver, not
    the one the last fit in the session happened to use**
    ([ferx-core #1801](https://github.com/FeRx-NLME/ferx-core/issues/1801)).
    `inner_optimizer` and `ebe_warm_start` now apply to their own call only;
    the engine's process-wide `set_inner_optimizer` / `set_ebe_warm_start`
    are removed.
  - **`fit$sir_seed_used` is the seed SIR resampled with**: the given
    `sir_seed`, or 12345 when it was unset (it was `NA`); `NA` when SIR did
    not run, even if a `sir_seed` was given. `ferx_sir()` now sets it to its
    own run's seed instead of keeping the input fit's
    ([ferx-core #1767](https://github.com/FeRx-NLME/ferx-core/issues/1767)).
  - **A fit records the reader settings and a fingerprint of its population**
    in the engine
    ([ferx-core #1776](https://github.com/FeRx-NLME/ferx-core/issues/1776)).
    Nothing changes in R yet: carrying them into the R fit follows in
    [#462](https://github.com/FeRx-NLME/ferx-r/issues/462).
  - **A fit records the inner-loop and ODE settings of the stage that
    produced its estimates**
    ([ferx-core #1805](https://github.com/FeRx-NLME/ferx-core/issues/1805)),
    so the engine's covariance step can repeat them. `ferx_covariance()`
    does not use the record yet; it still takes those settings from its own
    defaults ([#511](https://github.com/FeRx-NLME/ferx-r/issues/511)).

- **`settings = list(mu_referencing = ...)` is now refused** (#509), like
  every other key with a dedicated `ferx_fit()` argument: pass
  `mu_referencing =` instead. It used to be accepted, and silently lost to the
  argument when both were given.

- **`ferx_fit(method = ...)` accepts exactly the engine's tokens and aliases**
  (#506), as a model file's `[fit_options] method` line does. Prefix
  abbreviations that R's `match.arg()` used to complete (`"sa"` for `"saem"`,
  `"lap"` for `"laplace"`) and the separator-less spellings
  `"importancesampling"` / `"importancesamplingmap"` are now refused with the
  engine's "unknown estimation method" error; write the method in full.

- **ferx now builds against ferx-core `712cd47b`**, up from the `v0.4.0`
  release (`2a6076af`). These engine changes reach every fit, prediction
  and simulation entry point. The package's own code is unchanged, except
  that `ferx_calc_npde()` now passes on the engine's refusal of an unseen
  categorical level, and `ferx_sir()` takes the new `sir_scale` (both
  below):

  - **`method = "foce"` estimates and OFV change: refit your FOCE models**
    ([ferx-core #1722](https://github.com/FeRx-NLME/ferx-core/issues/1722)).
    Non-interaction FOCE now finds each subject's EBEs with the residual
    variance held at the population prediction f(eta = 0), as NONMEM
    `METHOD=1` without `INTER` does. Before, a FOCE fit with proportional or
    combined error scored that variance at the individual prediction during
    the EBE search, so its EBEs, OFV and estimates disagreed with NONMEM. On
    `warfarin_iov` with `method = "foce"` the OFV moves from 203.5575 to
    205.0903, against NONMEM 7.6.0's 205.0905, and TVCL / TVKA from
    0.3227 / 2.476 to 0.3157 / 2.640 (NONMEM 0.3154 / 2.644). FOCE
    estimates, EBEs, `CWRES`, standard errors and SIR intervals all move for
    these error models, as does anything else run with
    `interaction = false`. Additive error and FOCEI are unchanged (the
    `warfarin_iov` FOCEI fit is identical to the last digit). A FOCE fit with
    proportional or combined error now computes its covariance step by
    finite differences instead of the analytic Hessian. A saved FOCE fit
    keeps its old numbers until it is refit.
  - **SIR now warns when its effective sample size is below 100**
    ([ferx-core #1723](https://github.com/FeRx-NLME/ferx-core/issues/1723)),
    instead of returning intervals silently. The `SIR:` warning lands in
    `fit$warnings` and in `fit$warnings_structured` (category `sir`), from
    `sir = TRUE` and from `ferx_sir()`. It names the draw the intervals
    hinge on and every Omega / kappa variance the data do not bound away
    from zero, whose SIR lower limit then reflects the parameter box rather
    than the data. `warfarin_iov` fitted with FOCEI and `sir = TRUE`
    (`sir_seed = 7`) now warns at ESS 14.9 of 1000 draws and names
    `ETA_KA`. The bundled `mbma_placebo` example does not warn (ESS 342 of
    1000 with `sir_seed = 7`, 209 with the default seed). `ferx_sir()` now
    replaces the `SIR:` and `SIR failed:` lines an earlier SIR run left on
    the fit, so the warnings describe the intervals it returns; the
    `SIR requested` and `SIR fallback` lines stay. See the new `sir_scale`
    under New features.
  - **Every entry point reads the model file once**
    ([ferx-core #1743](https://github.com/FeRx-NLME/ferx-core/issues/1743),
    [#1752](https://github.com/FeRx-NLME/ferx-core/issues/1752)). A fit,
    `ferx_model_validate(model, data)` and the search tools used to parse the
    file and then read it again to bind it to the data, so an edit made
    meanwhile could bind a different version than the one parsed. A model
    file that disappeared in between was reported as `E_THETA_LEVEL_BINDING`
    on `parameters`, even for a model with no level block; now the text that
    was parsed is the text bound. The search tools (`ferx_amd()`,
    `ferx_iivsearch()`, etc.) report a base model they cannot read as
    `cannot read the model file <path>: <reason>` (it was `Failed to read
    model file`).

  - **A categorical covariate value outside its `[covariate_model]`
    relation's levels is now refused by `ferx_predict()`,
    `ferx_predict_survival()`, `ferx_calc_npde()`, `ferx_sir()` and
    `ferx_covariance()`**, with or without `fit`
    ([#1740](https://github.com/FeRx-NLME/ferx-core/issues/1740)). These
    used to score such a value as the reference level with no error: a
    design recoding a level-3 subject to 4 gave the same predictions,
    NPDE, SIR intervals and standard errors as recoding it to the reference.
    `ferx_fit()` and `ferx_simulate()` already refused it. The error says
    how to repair it: on a fit's levels (`levels = auto`, or any model
    used with `fit =`), drop or recode those rows or refit; on levels
    written out in the model, add the value to `levels = [...]`, use
    `levels = auto`, or drop or recode the rows. A missing value is still
    allowed. With or without `fit`, the error is a `ferx_engine_error` with
    code `E_COV_LEVEL_UNKNOWN` (on the from-fit paths since
    [#498](https://github.com/FeRx-NLME/ferx-r/issues/498); see New features).
    The refusal text also changed for `ferx_fit()` and `ferx_simulate()`: it
    now reads "has levels ... but `GRP` takes [4.0] in this data", not
    "declares levels ... also takes".
  - **A `[covariate_model]` statistic the data cannot bind is reported as
    `E_COVARIATE_STATS_BINDING` on block `covariate_model`**
    ([#1739](https://github.com/FeRx-NLME/ferx-core/issues/1739)), e.g. a
    `levels = auto` relation on data with one level. It used to carry
    `E_THETA_LEVEL_BINDING` on `parameters`, the code for a
    `theta NAME[COL, ...]` level block, in `ferx_model_validate()` and on
    the `ferx_engine_error` that `ferx_fit()` and `ferx_predict()` raise.
    Code that branches on `e$code` for this failure must test the new code.
  - **`ferx_model_validate()` no longer warns `W_UNUSED_PARAM` for the theta
    of a relation with a data-derived centre**
    ([#1738](https://github.com/FeRx-NLME/ferx-core/issues/1738)), such as
    `CL ~ WT power(center = median) => THETA_CL_WT(...)`, with or without
    data. A theta nothing reads still warns.
  - **Results move on datasets with mid-timeline `SS=1` records, EVID=3/4
    resets, or lagged doses**, where ferx now does what NONMEM does:
    - a mid-timeline `SS=1` record resets the system, so an earlier dose no
      longer contributes after it
      ([#1576](https://github.com/FeRx-NLME/ferx-core/issues/1576));
    - a dose row before a co-timed `SS=1` row contributes nothing, and a
      pending lagged dose is cancelled at the `SS=1` record
      ([#1588](https://github.com/FeRx-NLME/ferx-core/issues/1588));
    - an `SS=1` record stops every infusion and `zero_order` window recorded
      before it ([#1586](https://github.com/FeRx-NLME/ferx-core/issues/1586));
    - an EVID=3/4 reset cancels a lagged dose recorded before it that has not
      arrived yet ([#1587](https://github.com/FeRx-NLME/ferx-core/issues/1587));
    - on ODE models, a dose given between a lagged `SS=1` dose's record and
      its arrival is no longer erased at the arrival
      ([#1275](https://github.com/FeRx-NLME/ferx-core/issues/1275)).

    The affected records read up to 270 % off against NONMEM before. A
    dataset without these patterns gives the same results, up to ODE solver
    tolerance.
  - **A dose keeps the absorption parameters of its own dose record for its
    whole absorption**
    ([#1569](https://github.com/FeRx-NLME/ferx-core/issues/1569)). With IOV
    or a time-varying covariate on an absorption-kernel parameter (e.g. `KA`,
    `MTT`, `MAT`), `FR` or a per-route `lag=`, a dose still absorbing when
    the parameter changed used to create or destroy drug; such fits now
    move. The `E_ABSORPTION_DOMAIN` /
    `E_ABSORPTION_FRACTION` checks now look at dose records only.
  - **A diverging ODE state now returns `NaN`** at the affected times in
    every compartment, instead of freezing the other compartments at finite,
    wrong values ([#1539](https://github.com/FeRx-NLME/ferx-core/issues/1539)).
    The ODE solver warning says a state became non-finite.
    `ferx_simulate_adaptive()` with its default `verify = TRUE` now refuses
    such a run with an error, where it used to return finite, wrong rows.
  - **`ferx_simulate_adaptive()`**: a decision now reads the latest data
    record at or before it, including dose and EVID=3/4 reset rows, for its
    covariates, signals and the `F` of the dose it issues
    ([#1148](https://github.com/FeRx-NLME/ferx-core/issues/1148)). A pre-dose
    window whose `[odes]` read an unanchored `TAD` / `TAFD` through a
    comparison (`if (TAD < 5)`, `min(TAD, 24)`) is now refused with an error
    naming the window, instead of silently taking one branch
    ([#1535](https://github.com/FeRx-NLME/ferx-core/issues/1535)).
  - **Closed-form transit and inverse-Gaussian models (`one_cpt_transit`,
    `two_cpt_transit`, `one_cpt_ig`, `two_cpt_ig`) keep IOV and
    time-varying-covariate subjects analytic**, instead of running them on
    the model's ODE twin: 3-4x (transit) and 1.1-2.3x (IG) faster per subject
    at default ODE tolerances
    ([#1560](https://github.com/FeRx-NLME/ferx-core/issues/1560)). A subject
    still goes to the ODE twin in the flip-flop regime, with an SS dose, an
    infusion or a `TIME`-dependent parameter, or with 24 or more stacked IOV
    random effects. For non-IOV time-varying-covariate subjects of these
    models, a `[derived]` expression reading `compartments[i]` is now `NaN`
    (it used to read the wrong compartment), and the covariance step takes
    the finite-difference route.
  - **The unseen-level refusal now gives advice an R user can follow**
    ([#1623](https://github.com/FeRx-NLME/ferx-core/issues/1623)). A design
    level the fit never observed is still refused, but the error no longer
    names an engine function: it advises simulating only the fit's levels,
    or simulating the design without the fit's theta (from a theta vector
    for the design's own levels, such as the model's initial values), which
    `ferx_simulate()` and its siblings do when called without `fit`.
    `ferx_fit()` and the simulation functions bind a `theta NAME[COL, ...]`
    block to the data themselves (see New features), so the engine's
    unbound-block error, which names its `bind_theta_levels`
    ([#1384](https://github.com/FeRx-NLME/ferx-core/issues/1384)), is not
    one these functions raise.
  - **Results move for SAEM and IMP/IMPMAP fits in which two covariate
    mu-referenced typical values share one estimated theta**
    ([#1620](https://github.com/FeRx-NLME/ferx-core/issues/1620)), e.g.
    `THETA_WT` on both `CL` and `V1` in the bundled `two_cpt_oral_cov`
    model. Those typical values now take one joint M-step, which estimates
    the shared theta and the other thetas of both groups together. On that
    model SAEM used to put `THETA_WT` at 0.0101 (NONMEM SAEM: 0.6618) and
    IMPMAP pulled `THETA_CRCL` to 0.358 (NONMEM IMPMAP: 0.5630); both now
    land near the NONMEM values. The fit records an info note (category
    `mu_referencing`, not a warning) naming the etas and the shared theta.
    Models whose covariate mu-references share no theta give bit-identical
    results.
  - **Results move for fits in which a theta is read only through a
    gather** ([#1628](https://github.com/FeRx-NLME/ferx-core/issues/1628)):
    a counted block indexed by a column (`CL = PLACEBO[PLA_IDX]`), a
    `theta NAME[COL, ...]` level block read bare (`PLACEBO`), or an
    intermediate such as `PL = PLACEBO`. On the default gradient every
    gathered theta had a zero gradient, so the fit returned the whole block
    at its initial values while `gradient = "fd"` estimated it. Such fits now
    move the block, and on an identifiable model they land where
    `gradient = "fd"` does. For the same
    models, `fit$warnings` no longer lists every level as "declared in
    [parameters] but not referenced", and `ferx_simulate()` no longer raises
    that warning.
  - **A `theta NAME[COL, ...]` block's internal `__level_NAME` column no
    longer leaks into what a fit reports**
    ([#1644](https://github.com/FeRx-NLME/ferx-core/issues/1644)).
    `fit$covariate_names` now holds only the data's own columns, and the
    "used in model expressions but not declared in [covariates]" warning no
    longer lists `__level_NAME`; the block's own columns, such as `STUDY`,
    are still named there when undeclared. The same column no longer shows
    up as a candidate in `ferx_gam_screen()`, in the dataset
    `ferx_model_to_frem()` writes, or in the covariate-search resolver.
    Estimates do not change. A
    `.fitrx` saved before this still carries `__level_NAME` in
    `covariate_names` and loads unchanged. The engine's `predict` now
    refuses an unbound level block with the unbound-block error instead of
    reporting `__level_NAME` missing from the data; `ferx_predict()` binds
    the block (or refuses) before it reaches the engine, so this is not an
    error it raises.
  - **Results move for fits in which a `theta NAME[COL, ...]` level block is
    read directly in the prediction** rather than in
    `[individual_parameters]`, e.g. `y = central / V * SCALE[STUDY]` in
    `[scaling]` or `y = PLACEBO[STUDY] + ...` in a compartment-free model
    ([#1636](https://github.com/FeRx-NLME/ferx-core/issues/1636)). Such fits
    used to fall back to finite-difference gradients for every subject and
    could stop well short of the optimum; they now keep the analytic gradient
    and fit identically to the `[individual_parameters]` spelling. Their
    levels are no longer reported as "declared in [parameters] but not
    referenced".
  - **Results move under `method = "gn"` for a level block in a
    residual-error magnitude**, e.g.
    `DV ~ proportional(PROP_ERR * ERRSCALE[STUDY])`
    ([#1638](https://github.com/FeRx-NLME/ferx-core/issues/1638)). Its levels
    used to stay at their initial values; they are now estimated, as under
    `gradient = "fd"`. A bare named block is now accepted in a magnitude, and
    the levels are no longer reported as "declared in [parameters] but not
    referenced".
  - **`contrast = auto` sees the `y` readout and an eta reached through a
    variable** ([#1642](https://github.com/FeRx-NLME/ferx-core/issues/1642)).
    A block read next to a parameter carrying an eta (`E0 = TVE0 + ETA_E0`,
    `y = E0 + PLACEBO + ...`, or `E1 = E0 + PLACEBO`) now defaults to
    `sum_to_zero_within`, as the single-line spelling always did, so such a
    model has fewer free thetas and its fit moves. An explicit global
    contrast on these spellings is refused. A fit made before still predicts
    and simulates on its own saved layout.
  - **More level-block models are refused when they are parsed or bound**,
    instead of fitting silently wrong:
    a level block read in `[odes]`, `init(...)`, an ODE-accumulated
    `[event_model] hazard`, or an error-model selector `if (...)`
    ([#1637](https://github.com/FeRx-NLME/ferx-core/issues/1637)); a kappa
    `weight` reading an estimated level block
    ([#1639](https://github.com/FeRx-NLME/ferx-core/issues/1639)); and a block
    that would estimate no theta under any contrast, such as a single level
    under `ref` ([#1624](https://github.com/FeRx-NLME/ferx-core/issues/1624)).
    A refusal names the block and the remedy: assign it in
    `[individual_parameters]` for the ODE contexts, or use a data column for
    a selector. A bare named block in `[odes]`, already refused, now gets the
    same message instead of naming the internal `__level_` column.
  - **The engine reports the scale each kappa enters its parameter on**
    ([#1643](https://github.com/FeRx-NLME/ferx-core/issues/1643)): log-normal
    under `exp()`, logit under `inv_logit()`, additive when only `+` and `-`
    stand between the kappa and its parameter, custom otherwise. A kappa is
    followed through an intermediate variable (`IOVCL = KAPPA_CL`, then
    `CL = TVCL * exp(ETA_CL + IOVCL)` is log-normal). No estimate moves.
    `print()` and `fit$estimates` now use it (see Bug fixes), and
    `ferx_save_fit()` stores it in the `.fitrx` bundle.
  - **ODE models with more than 12 individual parameters now use exact
    analytic gradients instead of finite differences**
    ([#1661](https://github.com/FeRx-NLME/ferx-core/issues/1661)).
    Parameters copied from data columns, constants such as a modeled
    duration `D1`, and `F` scalings that start a compartment at baseline all
    counted towards that limit, so sequential PK/PD models crossed it easily.
    Such fits are now several times faster: on a 14-parameter
    myelosuppression model, 7.6 s instead of 92 s. Estimates can move
    slightly towards the optimum, because the finite-difference inner loop
    sometimes stopped short of the best EBEs. The engine's evaluation matches
    NONMEM 7.5.1 at its final estimates to 2e-5 in OFV. Separately, an ODE
    model with no theta and no eta is now labelled as using finite
    differences, which it always did.
  - **An ETA is labelled by where it sits, so more ETA rows print an SD**
    ([#1669](https://github.com/FeRx-NLME/ferx-core/pull/1669),
    [#1687](https://github.com/FeRx-NLME/ferx-core/pull/1687)). An ETA in a
    sum with more than one other term, such as
    `BASE = TVE0 + PLACEBO + ETA_E0 + KAPPA_ARM` or
    `E0 = TVE0 + B_FLARE * FLARE + ETA_E0`, is now additive: `print()` shows
    its SD where it showed `CV% = N/A`, and `fit$eta_param_types` reads
    `"additive"` instead of `"custom"`. In the bundled `mbma_placebo`
    example, `ETA_E0` now reads `[additive] ... SD = 2.1940`. An ETA reached
    through an intermediate variable (`ECL = ETA_CL`,
    `CL = TVCL * exp(ECL)`) takes the scale of the parameter it ends up in. A
    reassigned parameter is labelled by its last assignment:
    `CL = TVCL + ETA_CL` followed by `CL = CL * TVV` is now custom (no SD
    row), as the one-line `CL = (TVCL + ETA_CL) * TVV` always was. An ETA
    that shares an `exp()` with a second ETA (`exp(ETA_CL + ETA_V)`) now gets
    a row where it had none. Kappas follow the same rules. No other bundled
    example's labels change. Apart from two side effects, these are labels
    only and no estimate or OFV moves:
    `iiv_on_ruv = ETA_RUV` is now refused when `ETA_RUV` also sits in a
    structural `exp(ETA_CL + ETA_RUV)`, where it used to fit with the ETA
    doing two jobs; and a model too large for the compiled
    parameter program (more than 24 thetas and ETAs) whose ETA is reached
    through an intermediate, or shares an `exp()` with another ETA, now fits
    with finite-difference gradients instead of a wrong closed-form one, so
    such fits can move. Parsing a model with deep chains of intermediate
    variables is also much faster.
  - **A level block that absorbs a random effect is refused, and
    `contrast = auto` counts every random effect that reaches the
    prediction** ([#1675](https://github.com/FeRx-NLME/ferx-core/pull/1675)).
    - A one-column block whose levels each belong to one subject, such as
      `theta PLACEBO[STUDY]` with one subject per study next to
      `E0 = TVE0 + PLACEBO + ETA_E0`, makes each level the same quantity as
      that subject's ETA. `ferx_fit()` used to drive the ETA's omega to 0
      with no warning naming the cause; it now stops with an error that
      names the expression and advises removing the block or the ETA.
    - A block that takes a level at every observation, such as
      `PLACEBO[STUDY, TIME]` with one subject per study, can reproduce any
      per-subject effect, so it now counts an ETA that reaches the
      prediction through the compartments too (an ETA on `V` or `CL` read as
      `central / V`). For such a model `contrast = auto` now resolves to
      `sum_to_zero_within`, which estimates fewer thetas, so the fit moves;
      an explicit `sum_to_zero`, `ref` or `none` is refused.
    - On a block whose last column holds several observation times
      (`[STUDY, VISIT]`), an ETA that reaches the prediction only through a
      time-varying term (`EMAX` in `EMAX * TIME / (TIME + ET50)`) no longer
      counts, so a global contrast that used to be refused is accepted.

    A fit made before this still predicts and simulates on its own saved
    layout. The bundled `mbma_placebo` example is still accepted and fits
    to the same OFV and estimates.
  - **`ferx_covariance()` and `ferx_sir()` apply the model's
    `[data_selection]`** ([#1680](https://github.com/FeRx-NLME/ferx-core/pull/1680)).
    - For a model with a `[data_selection]` block in the model file, they now
      apply it. They used to compute on the unfiltered data: for the bundled
      `warfarin_data_selection` model, the standalone `TVCL` SE moves from
      0.006676 to 0.006709, next to 0.006710 from the fit's own covariance
      step, and the SIR intervals move.
    - After `ferx_fit(ignore_ids = ...)`, they now stop with an error that
      the data has more subjects than the fit. Before, `ferx_covariance()`
      silently returned standard errors computed on every subject (0.00767
      instead of 0.00895 for `TVCL` on `warfarin` with 3 of 10 subjects
      dropped), and `ferx_sir()` failed with an index-out-of-bounds error.
      Use `covariance = TRUE` / `sir = TRUE` in `ferx_fit()` for such a fit.
    - An `ignore =` filter passed to `ferx_fit()` that drops records but no
      whole subject is still not applied by the standalone steps; this is
      unchanged ([#462](https://github.com/FeRx-NLME/ferx-r/issues/462)).
  - **`ferx_sir()` and in-fit SIR now work on fits with a theta that may be
    negative** (level blocks, covariate slopes, shifts, NN weights); before,
    every SIR sample was rejected
    ([#1701](https://github.com/FeRx-NLME/ferx-core/issues/1701)). A theta now
    only has to lie inside its declared bounds; only sigma and the omega and kappa
    diagonals must be positive. `ferx_simulate_with_uncertainty()`'s
    asymptotic draws are no longer silently truncated to theta > 0, so its
    replicates move on such models. The rejection message now reads
    "... non-finite theta or non-positive sigma/omega/kappa variance ...".
    Models whose thetas all have a lower bound >= 0 give identical results.
  - **More level-block models are refused, and a kappa is measured on its
    occasions**
    ([#1679](https://github.com/FeRx-NLME/ferx-core/issues/1679),
    [#1678](https://github.com/FeRx-NLME/ferx-core/issues/1678),
    [#1696](https://github.com/FeRx-NLME/ferx-core/issues/1696)).
    - A block with levels that have no effect on the likelihood (for
      `PLACEBO[STUDY, TIME]` read as `PLACEBO * TIME`, or on `EMAX` in
      `EMAX * TIME / (TIME + ET50)`, every study's `TIME = 0` level) now
      binds only under a contrast that can carry them: `contrast = auto`
      takes `sum_to_zero_within`, so such a fit has fewer free thetas and
      moves, and `none`, or `ref` outside the reference, is refused with an
      error listing the levels.
    - A block that absorbs two random effects (an ETA on each of `E0` and
      `EMAX` with one subject per study) is refused under every contrast.
      Levels that nest in subjects sharing a key (two subjects of one study
      on disjoint times) now refuse a global contrast, and `auto` takes
      `sum_to_zero_within`.
    - A kappa counts toward `contrast = auto` when each level lies within one
      occasion of one subject. In the MBMA layout, where each arm is an
      occasion, a between-arm kappa no longer refuses an explicit
      `sum_to_zero`; a `[STUDY, OCC]` block, or occasions that split a
      subject's records into periods, now counts it.

    The bundled `mbma_placebo` example binds as before.
  - **Parsing models with many intermediate variables is faster**
    ([#1684](https://github.com/FeRx-NLME/ferx-core/issues/1684),
    [#1676](https://github.com/FeRx-NLME/ferx-core/issues/1676)): a
    20-level diamond of intermediates (`B = A + 1`, `C = A + 2`,
    `D = B + C`, ...) took 38.8 s to parse with a level block and now
    takes 1.1 s (debug build). No estimate moves.
  - Post-fit scoring of a model-file `method = foce` fit
    ([#1710](https://github.com/FeRx-NLME/ferx-core/issues/1710)): see the
    breaking change above.
  - ferx-core #1665, #1668, #1681, #1682, #1683, #1686, #1690, #1692,
    #1697, #1698, #1709 and #1719 change nothing an R user sees: a KAPPA
    section, kappa correlations and kappa shrinkage in the engine's own text
    summary,
    the wording of a weighted kappa's `at weight 1` label and weight line in
    the engine console (`print()` builds its own rows), `FitResult` carrying
    the fit's data bindings, a refusal for a symbolic-statistics model
    paired with a fit that records no bindings (no R fit records covariate
    statistics yet,
    [#412](https://github.com/FeRx-NLME/ferx-r/issues/412)), and
    documentation, changelog tooling and CI.

- **A fit whose `method = foce` comes from the model file now gets FOCE
  `CWRES` and FOCE-weighted in-fit SIR**
  ([ferx-core #1710](https://github.com/FeRx-NLME/ferx-core/issues/1710)).
  With no `method =` in the `ferx_fit()` call, the model file's `foce` left
  the engine's interaction flag at its `TRUE` default. The estimates and OFV
  were FOCE, but everything scored after the fit used FOCEI: the sdtab
  `CWRES`, the in-fit SIR weights, and the FOCE-M3 warning, which never
  fired. Now all of them are FOCE.
  - **`CWRES` move; OFV and estimates do not.** On `warfarin_iov` the first
    two `CWRES` go from -0.5666 to -0.5008 and from -0.6369 to -0.5765, at
    an unchanged OFV of 203.5575. The new values agree with NONMEM
    `$EST METHOD=1`: on `warfarin` the worst difference falls from 0.679 to
    0.006 (ferx-core's NONMEM anchor).
  - **In-fit SIR intervals move.** On `warfarin_iov` (1000/250 samples,
    seed 7) the effective sample size goes from 2.5 to 224, identical to
    `ferx_sir()` on the same fit.
  - **The FOCE-M3 warning can now appear** on such fits with BLQ data.

  A call that passes `method = "foce"`, and `ferx_sir()` /
  `ferx_covariance()`, were already scored under FOCE and do not move.
  Refit a saved fit to update its `CWRES` and in-fit SIR.

- **A fit of a non-FIX `block_sigma` model that carries no fitted
  correlation is refused** by `ferx_covariance()`, `ferx_sir()`,
  `ferx_predict()`, `ferx_simulate()`, `ferx_predict_survival()`,
  `ferx_calc_npde()` and `ferx_simulate_with_uncertainty()`
  ([#480](https://github.com/FeRx-NLME/ferx-r/issues/480)). These paths used
  to rebuild such a fit at the model's declared initial correlation, with no
  error; on a fit whose `fit$residual_correlations` had been dropped that
  moved `ferx_covariance()`'s standard errors by up to 23 %. The error names
  the correlation. **Fits made with ferx 0.3.x or earlier** of a non-FIX
  `block_sigma` model have no `fit$residual_correlations` and are refused
  too, including from a saved `.rds` or `.fitrx`, although their numbers
  were correct (that ferx held the correlation at its declared value).
  Re-fit them with `ferx_fit(model, data)`, which now estimates the
  correlation as the model declares. A `FIX` correlation and a diagonal
  sigma need no fitted value and are unaffected. A fitted correlation that
  is not finite or not strictly between -1 and 1 is refused as well.

- **`ferx_se()` returns `NA` for a FIX parameter, not `0`**
  ([#451](https://github.com/FeRx-NLME/ferx-r/issues/451)). A held parameter
  has no standard error. `fit$estimates$fixed` says which parameters were
  held. The "no standard errors" warning now fires only when every requested
  *free* parameter lacks one. Code that tested `ferx_se(fit) == 0` to find
  fixed parameters should read `fit$estimates$fixed` instead.

- **`fit$cov_matrix` names every off-diagonal `ROW ~ COL` and every variance
  by its bare name** ([#440](https://github.com/FeRx-NLME/ferx-r/issues/440)).
  An entry of a `block_omega` or `block_kappa` used to be named with a comma
  (`ETA_V,ETA_CL`), its diagonal too (`ETA_CL,ETA_CL`), while a `block_sigma`
  correlation in the same matrix read `ADD_ERR ~ PROP_ERR`. Block covariances
  are now `ETA_V ~ ETA_CL` / `KAPPA_V ~ KAPPA_CL`, block variances the bare
  `ETA_CL` / `KAPPA_CL` as in a diagonal omega, and unnamed kappa variances
  `KAPPA1` in a block too. `fit$cor_matrix` and `fit$cov_fixed` follow.
  Code that indexes these by the comma names must switch to the new ones;
  bundles reloaded with `ferx_load_fit()` take the new names as well.

- **A minus sign in front of a power applies to the whole power**
  ([ferx-core #3778](https://github.com/FeRx-NLME/ferx-core/issues/3778)): `-X^2` in a model file is now `-(X^2)`, as in R and NONMEM. It
  was read as `(-X)^2`. Refit a model that has one.

- **An `SS = 1` dose record cancels the `ADDL` doses still due**, as in NONMEM
  ([ferx-core #3762](https://github.com/FeRx-NLME/ferx-core/issues/3762)). They were still given after it, without a warning. Refit a model
  whose data has such a record.

- **`TAD` after an `SS = 1` dose keeps counting past `II` until the next dose in the data**
  ([ferx-core #3786](https://github.com/FeRx-NLME/ferx-core/issues/3786)). It used to restart at every multiple of `II`. Predictions of a
  model that reads `TAD` in `[odes]` could then depend on the other sample times. The `TAD`
  column of `fit$sdtab` and `ferx_vpc(idv = "TAD")` follow the new rule: a trough at exactly
  `II` reads `II`, not 0.

- **A model search started with another ferx version cannot be resumed**
  ([ferx-core #3768](https://github.com/FeRx-NLME/ferx-core/issues/3768)): `resume = TRUE` on its directory stops with an error. Run the
  search again.

- **An ODE solve that does not finish now counts as failed**
  ([ferx-core #3738](https://github.com/FeRx-NLME/ferx-core/pull/3738), pinned in #900). When the solver ran out of
  `ode_max_steps`, the times it had not reached repeated the last value it had, and were scored:
  an OFV could be wrong by orders of magnitude. Those predictions are now `NaN`, and the fit
  rejects such parameter values. `W_ODE_SOLVE_UNFINISHED` counts them, with guidance in
  `ferx_get_warnings()`. A fit without a usable objective no longer has standard errors. Leave
  `ode_method` at `"auto"`, name a stiff method, or raise `ode_max_steps`.

- **Without a `fit`, the simulate and predict functions now apply the model
  file's own `[data_selection]`** (#905): `ferx_predict()`, `ferx_simulate()`,
  `ferx_simulate_adaptive()`, `ferx_predict_survival()`, `ferx_vpc_tte()`,
  `ferx_vpc_kmmc()` and `ferx_vpc_cif()` leave out the records the block
  removes, doses included, as `ferx_fit()` does; they used to read every record
  in `data`. For a model whose block removes records, this can give fewer rows,
  a removed dose changes the predictions, and simulated numbers change even at
  the same `seed`, since removing records moves the random stream. A model
  without the block gives the same numbers as before, and with a `fit`,
  `selection = "all"` (the default) still reads every record. In a design
  template, leave `DV` empty (`.` / `NA`): such a row, dose or sample, stays
  under `ignore = DV < 1`, where a placeholder `DV = 0` is now removed. A
  block that leaves nothing to simulate or predict is an error.

## New features

- **New bundled example `mbma_canakinumab`**: the canakinumab rheumatoid-arthritis
  model-based meta-analysis of Bracis et al. (CPT Pharmacometrics Syst Pharmacol
  2026;15:e70158, doi:10.1002/psp4.70158, Case Study 2), 9 studies, 15 arms and
  140 longitudinal ACR20 responder proportions
  ([#877](https://github.com/FeRx-NLME/ferx-r/pull/877)). A weighted logit
  readout with between-arm variability weighted by arm size;
  `ex_mbma_canakinumab.R` fits it and compares the estimates with NONMEM FOCE-I
  and the published Monolix values. The data are licensed CC BY-NC-ND 4.0, not
  MIT: ferx ships the converted file by the authors' written permission, which
  does not grant commercial use of the data. `inst/COPYRIGHTS` and
  `mbma_canakinumab/README.md` carry the attribution and the transformations.
  The Docker images leave the example out.

- **Recurrent time-to-event with an ODE-accumulated hazard** (#876,
  ferx-core #3152): `type = rtte, clock = forward` with an `[event_model]`
  `hazard = ...` (joint PK-RTTE) now fits; each gap scores off the one
  integrated cumulative hazard. `clock = reset` fits too
  (ferx-core #3507), and `ferx_simulate()` simulates both.

- **`ferx_vpc_cif()` warns about a stratum with no band** (#876,
  ferx-core #3115): its `warnings` carry `W_VPC_EMPTY_STRATUM`, as the other
  time-to-event VPCs' do, and a panel with no band carries their note.

- **`ROW`, each output row's data-file row** (#874, ferx-core
  [#3591](https://github.com/FeRx-NLME/ferx-core/issues/3591)): `fit$sdtab`
  has a `ROW` column after `ID`, and the frames of `ferx_simulate()`,
  `ferx_simulate_with_uncertainty()` and `ferx_simulate_adaptive()`'s
  `trajectories` end with an integer `ROW`. It is the record's 1-based row in
  the data file, header excluded, counted before any `[data_selection]` (the
  row in the file, not among the records kept), so `data[sim$ROW, ]` is each
  simulated row's record. Match output to data on it rather than on `ID`,
  `CMT` and `TIME`. A sampled time-to-event row has `ROW = NA`; a
  `[simulation]` design and a model whose only endpoint is time-to-event
  simulate without `ROW`. A fit loaded from a bundle written before this
  version has none, unless its model named a data column `ROW` in
  `[output]`: that column's values then load as `ROW`, and `ferx_vpc()`
  pairs by `CMT`, `ID` and `TIME` wherever they disagree with them.

- **`ferx_vpc()` draws binary and count endpoints** (#865): a `[count_model]`
  endpoint goes to `vpc::vpc()` as percentiles of the count, a `[binary_model]`
  endpoint to `vpc::vpc_cat()` as the proportion of each outcome per bin. The
  model file says which endpoint is which. For a binary endpoint `pred_corr`,
  `stratify`, `lloq`, `uloq` and any `...` argument `vpc::vpc_cat()` does not
  take are refused by name, as is a limit under `stratify = "CMT"` that
  would also censor a count endpoint. A fit with a continuous and a binary or count
  endpoint now needs `cmt =` (it used to draw the continuous one), and a
  Markov fit is told it has no VPC yet instead of being pointed at
  `vpc::vpc_cat()`.

- **`ferx_get_warnings()` explains ferx-core's new `W_EBE_NOT_STATIONARY`**
  (#858, ferx-core#3205): subjects whose inner search stalled short of a
  stationary point, with the `inner_kick` / analytic-gradient remedies.

- **`settings = list(inner_kick = "auto")`** (ferx-core #3219, via #856): kick
  the inner solves only on a kink-flagged model, on the analytic inner
  gradient, and not in the ODE OFV settlement re-score. `TRUE` and `FALSE`
  keep their meaning (every solve that reads the option; never).

- **New with ferx-core `2819226..e4456e48`** (#856), besides `inner_kick`:

  - `ferx_fit()` with `npde_nsim > 0` and `ferx_calc_npde()` warn
    `W_NPDE_CENSORED_SUBJECTS` / `W_NPDE_RANK_DEFICIENT` with the number of
    subjects that got no NPDE (a subject with any M3-censored row, or with at
    least `npde_nsim` / `nsim` observations), where NPDE and PWRES were blank
    with no warning. `ferx_calc_npde()` now also raises the engine's
    `W_IOV_NO_OCCASIONS` and `W_SIMULATED_FLIP_FLOP`, which it dropped
    ([ferx-core #3573](https://github.com/FeRx-NLME/ferx-core/issues/3573)).
  - `W_FOCEI_M3_PREDICTION_DEPENDENT_VARIANCE` warns for `bloq_method = m3`
    with proportional or combined error under an interaction objective
    (FOCEI, `gn` / `gn_hybrid`, or `saem_ofv = focei`), where that
    approximation biases omega up and the objective down; use AGQ instead
    ([ferx-core #2647](https://github.com/FeRx-NLME/ferx-core/issues/2647)).
  - `W_EBE_NOT_STATIONARY` names a subject whose EBE search stalled at a large
    gradient that no kink escape checked
    ([ferx-core #3205](https://github.com/FeRx-NLME/ferx-core/issues/3205)).
  - SAEM, IMP and IMPMAP take Newton's M-step under a theta-free residual
    magnitude such as `weight = SE` (core measured a SAEM fit of
    `mbma_placebo` at 0.17 s instead of 7.2 s)
    ([ferx-core #3064](https://github.com/FeRx-NLME/ferx-core/issues/3064)).
  - A parameter read only by a named endpoint block is no longer reported
    "computed but never used"; a start-dependence warning names the subjects of
    the point the fit reports; a binding quadratic root in `[odes]` written as
    `0.5*B + S*0.5` compiles without cancellation
    ([ferx-core #1455](https://github.com/FeRx-NLME/ferx-core/issues/1455),
    [#2904](https://github.com/FeRx-NLME/ferx-core/issues/2904),
    [#3427](https://github.com/FeRx-NLME/ferx-core/issues/3427)).

- **Non-Gaussian random effects in model files** (#851), with ferx-core
  `0081e525..4acde317`: an omega line takes `density KIND` (t, logistic,
  Laplace, gamma, log-normal, Weibull, beta, logit-normal and many more),
  `truncated(KIND, lo, hi)`, and a block takes `density t(nu)`, `lognormal` or
  `copula(...)`; `ferx_fit()` and `ferx_simulate()` fit and draw them, and Bayes
  takes `bayes_omega_prior`. The ETA is the distributed quantity, so
  `CL = TVCL * ETA_CL` under `density gamma` is a Gamma clearance of mean
  `TVCL`. `print()` labels such an ETA `[custom]`, without a CV%, and does not
  yet show its distribution and percentiles
  ([ferx-core #1716](https://github.com/FeRx-NLME/ferx-core/issues/1716)).

- `fit$sir_settings` gains `keep_diagnostics`, and `?ferx_fit` documents the
  `sir_keep_diagnostics` setting (default `TRUE`): whether SIR keeps its per-draw
  record (ferx-core #3540) in the fit's bytes. A bundle written by this
  ferx-core no longer loses its SIR record on load, so `ferx_sir(fit)` keeps
  repeating the in-fit SIR (#850).

- New `ferx_sir_samples(fit, scale = c("reported", "packed"))` returns the SIR
  draws kept with `sir_keep_samples = TRUE` as a data frame, one row per
  resample and one column per parameter, labelled like `fit$cov_matrix`
  (`ETA_CL`, `ETA_V ~ ETA_CL`). On the reported scale the 2.5% / 97.5%
  quantiles of each column are the `sir_ci_*` intervals. The new
  `fit$sir_resamples_columns` describes how each column of `fit$sir_resamples`
  is packed (ferx-core #1863), and survives `ferx_save_fit()` /
  `ferx_load_fit()`. A fit that kept no draws is refused with a
  `ferx_no_sir_samples_error` (#848).

- **The adaptive-dosing verifier checks more** (#847,
  [ferx-core #947](https://github.com/FeRx-NLME/ferx-core/issues/947)): it
  re-derives each controller dose's bioavailability `F` from the PK its
  decision reads, and audits every decision of an `[adaptive_dosing]` block
  against the block's rules, failing the run on a decision, dose or interval
  that differs.

- **Engine features from ferx-core `3d00be04..37d3bbb`** (#843):

  - **`saem_px` setting for SAEM** (parameter-expanded SAEM,
    [ferx-core #3495](https://github.com/FeRx-NLME/ferx-core/issues/3495)):
    `settings = list(saem_px = TRUE)` speeds the convergence of Omega under
    strong shrinkage; fit time can roughly double. Off by default.
  - **`ferx_simulate()` simulates a discrete-time Markov (`type = dtmm`)
    endpoint** ([ferx-core #3319](https://github.com/FeRx-NLME/ferx-core/issues/3319)):
    each subject's first record keeps its data state and each later state is
    drawn given the state simulated before it, so a VPC of state occupancy
    works. `DV_SIM` carries the state code. It used to be refused.
    `ferx_predict()` on a population with no continuous observations is
    still refused, now with code `E_DTMM_UNSUPPORTED` instead of
    `E_CTMM_UNSUPPORTED`.
  - **`[derived]` compartment reads on a closed-form transit or
    inverse-Gaussian model** give exact states, instead of `NaN`, for a
    subject the model's ODE equivalent serves (a steady-state or infusion
    dose, a `TIME`-reading parameter, a time-varying covariate); the
    `W_DERIVED_CMT_TWIN_ANALYTICAL` warning is gone
    ([ferx-core #3179](https://github.com/FeRx-NLME/ferx-core/issues/3179)).

- **More `[derived]` readouts** (#842), with ferx-core `6e293d6f..3d00be04`:

  - `at(expr, time = T)` and `at(expr, tad = X)`: an expression's value at one
    time read off the model, e.g. `CTR = at(IPRED, tad = 12)` for the trough
    12 h after each row's dose
    ([ferx-core #3423](https://github.com/FeRx-NLME/ferx-core/issues/3423)).
  - `max`, `min`, `tmax` and `integral` take `cmt = N`, so a parent +
    metabolite subject's grid columns read compartment `N` instead of `NaN`; a
    grid column that reads `CMT` without `cmt = N` warns
    `W_DERIVED_GRID_CMT_NAN`
    ([ferx-core #3443](https://github.com/FeRx-NLME/ferx-core/issues/3443),
    [#3457](https://github.com/FeRx-NLME/ferx-core/issues/3457)).
  - Dense `step =` columns are computed on closed-form models with
    `[initial_conditions]` and through a closed-form `y = <expr>` output,
    instead of `NaN` with `W_DERIVED_DENSE_UNSUPPORTED`
    ([ferx-core #3441](https://github.com/FeRx-NLME/ferx-core/issues/3441),
    [#3442](https://github.com/FeRx-NLME/ferx-core/issues/3442)).
  - Dense columns are much faster: `max(IPRED, step = 0.05)` on 120 subjects
    went from 41 s to 0.2 s at 8 threads, with the same values
    ([ferx-core #3458](https://github.com/FeRx-NLME/ferx-core/issues/3458)).
  - An aggregate nested in a larger expression (`2 * max(IPRED, step = 0.1)`)
    now says it must be the whole right-hand side
    ([ferx-core #3423](https://github.com/FeRx-NLME/ferx-core/issues/3423)).

- **A converged single-start FOCE(I), Laplace or GN fit with an Omega
  correlation at |rho| >= 0.99 is checked for a lower optimum** (#842,
  [ferx-core #3366](https://github.com/FeRx-NLME/ferx-core/issues/3366)):
  ferx refits once from its own theta and sigma with the initial Omega. A refit
  more than 0.5 OFV lower raises the critical `W_LOWER_OPTIMUM_FOUND` (the
  reported estimates are a local optimum; the refit's estimates are in the
  warning's details), otherwise `W_LOWER_OPTIMUM_NOT_FOUND` at info.
  `ferx_get_warnings()` now gives guidance for each, under their category
  `lower_optimum_probe`, which it printed none for.

- **`ferx_simulate(etas = fit)` simulates the fitted subjects at their EBEs**
  (#836, ferx-core #3424): each subject at its own estimated eta and, on an IOV
  model, its kappa for each occasion it was fitted on, matched by occasion
  label. On the fit's data `IPRED` is the fit's sdtab `IPRED`, bit for bit; on
  a new design (a dense grid, another dose) it is each fitted individual's
  prediction. `etas` also takes a data frame such as `fit$ebe_etas`, and the
  new `kappas` argument a table such as `fit$ebe_kappas`, which replaces every
  kappa the etas carry. A subject without supplied random effects is refused,
  never drawn; `match` and `[mixture]` models cannot be combined with `etas`.

- **New bundled example `mbma_naproxen`**: the published naproxen-vs-placebo
  model-based meta-analysis of Boucher and Bennetts (CPT Pharmacometrics Syst
  Pharmacol 2018;7(5):288-297, doi:10.1002/psp4.12299), 18 osteoarthritis
  trials and 36 arms of longitudinal WOMAC pain
  ([#831](https://github.com/FeRx-NLME/ferx-r/issues/831)). The model is a
  compartment-free Emax time course with between-study variability on E0 and
  Emax and each arm weighted by its reported standard error;
  `ex_mbma_naproxen.R` fits it and compares the estimates with the paper's
  Table 2 (naproxen effect on Emax 0.79). The data are licensed CC BY-NC 4.0,
  not MIT: ferx ships them by the authors' written permission, which does not
  grant commercial use of the data. `inst/COPYRIGHTS` and
  `inst/licenses/CC-BY-NC-4.0.txt` carry the attribution and the licence.
  The Docker images leave the example out: the permission covers the R
  package.

- Both Docker images now carry `vpc` 1.3.11, pinned, so `ferx_vpc()` runs in
  the slim image too and draws prediction-corrected VPCs of censored data in
  both (#830).

- `ferx_vpc()` gains `idv =`, the x axis: any numeric column of `fit$sdtab`,
  such as `"TAD"` (time after dose) or `"TAFD"`, for a readable VPC of
  multiple-dose data. Each simulated row takes the value of the observation it
  is matched to; an observation with no value (TAD before the first dose) is
  left out with a `ferx_vpc_idv_dropped` warning. The default, `"TIME"`, is
  unchanged (#826).

- `ferx_calc_npde()` gains `match =`, propensity-score matching of the NPDE/NPD
  reference distribution with the same values as `ferx_simulate(match =)`
  (`FALSE`/`"none"`, `TRUE`/`"optimal"`, `"nearest"`, `"rank"`). On
  adaptively-dosed (TDM) data the unmatched reference drops the association
  between design and eta, so NPDE/NPD showed spurious misspecification. The
  fit-time equivalent is `settings = list(npde_match = ...)`. A `[mixture]`
  model is refused with code `E_PROPENSITY_INPUT`. Needs ferx-core #3388; the
  ferx-core pin moves to its `main` (#820).

- `ferx_example()` bundles count, Markov and repeated time-to-event examples
  that fit from R but had no example (#810): `ctmm_2state` and `dtmm_2state`
  (`[markov_model]`), `count_poisson` and `count_negbin` (`[count_model]`, with
  the seeded generator in `count/simulate_dataset.R`), and `rtte_exponential`
  and `rtte_weibull_reset` (`[event_model]` with `type = rtte`). Each is a copy
  of ferx-core's model and data with an `ex_*.R` script.

- **Skewed and heavy-tailed random effects: `boxcox()`, `tdist()`, `johndraper()`
  and the `[eta_shape]` block** (#806, ferx-core #1716): write
  `CL = TVCL * exp(boxcox(ETA_CL, LAMBDA))`, or keep `CL = TVCL * exp(ETA_CL)` and
  add `ETA_CL ~ boxcox()` under `[eta_shape]`, which declares `LAMBDA_ETA_CL` for
  you. A shaped ETA's omega row prints as `[custom]` with no CV% for now. Also from
  the engine: a fit's own estimate on a log-packed bound is accepted as a new
  starting value instead of being refused as outside its bounds.

- **`selection = "fit"` reads the data as the fit read them** (#793):
  `ferx_simulate()`, `ferx_simulate_with_uncertainty()`, `ferx_predict()`,
  `ferx_predict_survival()`, `ferx_vpc_tte()`, `ferx_vpc_kmmc()` and
  `ferx_vpc_cif()` take `selection = c("all", "fit")` when given a `fit`.
  `"fit"` applies the fit's own data selection (the model file's
  `[data_selection]` and any `ferx_fit(ignore =, accept =, ignore_ids =)`) to
  every record it removed, doses included: a simulation or prediction then has
  `fit$sdtab`'s observation rows in order, and a survival prediction or a TTE
  VPC (its observed curve and its replicates) covers the fit's subjects. On the
  fit's own data the rows are checked against `fit$population_fingerprint`.
  `"all"`, the default, reads every record as before. For one seed the two are
  different simulations, not one and a filter of it.

- **Markov models fit from R** (#788, part of #789). The package now builds
  ferx-core with its `markov` feature, so a `[markov_model]` block - a
  continuous-time (`type = ctmm`) or discrete-time (`type = dtmm`) Markov
  endpoint on an observed state - fits with `ferx_fit()` as it does from the
  `ferx` command line, instead of being refused with
  `E_BLOCK_FEATURE_DISABLED`. The `ferx` CLI in the Docker images carries the
  feature too.

- **`ferx_vpc()`: visual predictive check and pcVPC of a fit's continuous
  observations** (#787). `ferx_vpc(fit)` simulates `n_sim` replicates at the
  fit's estimates and hands them, with the fit's own observations, to
  `vpc::vpc()`; `pred_corr = TRUE` gives the prediction-corrected VPC. Each
  replicate is matched to the observations by compartment, subject, time and
  occurrence, so records a `[data_selection]` block ignored are not compared,
  every simulated row carries its observation's `PRED`, and `CENS = 1` / `-1`
  observations are blanked, with `lloq` / `uloq` taken from them (vpc takes
  one limit, so a fit censored on both sides is refused).
  `cmt =` picks one of several continuous endpoints, `stratify =` takes data
  columns (`"CMT"` shows every continuous endpoint), `horizon =` lets a joint
  PK-TTE model simulate, and `...` goes to `vpc::vpc()`. A pcVPC with a
  quantification limit is refused, since vpc 1.2.4 fails on it.

- **`ferx_simulate_adaptive(reference = "fixed")` reports the controller's
  effect as a contrast** (#785, ferx-core #946): the same patients are run
  under the `[adaptive_dosing]` rules and under the block with its rules
  cleared (the start dose at every due point), on one seed, so both arms share
  every random number. Every table gains a leading `ARM` column
  (`"adaptive"`, `"reference"`, and on the summary and decomposition tables
  `"difference"`, the paired adaptive - reference effect); `arm_labels =` names
  the arms, and an empty label is refused, coded `E_ADAPTIVE_OPTIONS`.

- **`summary_rows` of `ferx_simulate_adaptive()` gains `MC_SE`** (#785,
  ferx-core #3215), after `VALUE`: the Monte Carlo standard error of each mean
  and `fraction_at_least` row, the jackknife over the draw's sims. `NA` on
  median rows and with fewer than two sims. `N_RUNS` and `N_MISSING` move one
  column to the right; code that reads them by name is unaffected.

- **`ferx_simulate_adaptive()` summarises the population, decomposes the
  variance and runs assay replicates** (#779,
  [ferx-core #946](https://github.com/FeRx-NLME/ferx-core/issues/946)).
  Every run now returns `summary_rows` (the mean and median of each outcome
  metric and of the monitor's latent signal at each decision, per parameter
  draw), `summary_bands` (their quantiles across draws, `"not_drawn"` for a
  run with one draw) and `prediction_intervals` (the quantiles pooled over
  every run). `summary_probs` sets the three quantiles, and
  `summary_thresholds = list(PCT_READINGS_IN_WINDOW = 0.8)` adds the fraction
  of runs at or above a threshold. A new `n_reps` argument reruns each patient
  `n_reps` times with the same eta and new IOV and assay noise; the `REP`
  column of `doses`, `decisions` and `metrics` numbers them, and `n_reps = 1`
  is the run without replicates, bit for bit. `decompose = TRUE` splits the
  variance of each metric into parameter-uncertainty, between-subject and
  within-subject layers (`variance_components`, `variance_skipped`), with a
  Monte Carlo SE for each; it needs `n_reps >= 2`, `n_sim >= 2` and, with
  `uncertainty`, at least two draws, otherwise the call is refused before the
  simulation runs, with `E_ADAPTIVE_OPTIONS`.

- **`ferx_vpc_cif()`, a cumulative-incidence VPC for competing risks** (#778,
  [ferx-core #1887](https://github.com/FeRx-NLME/ferx-core/issues/1887)): every
  TTE endpoint of the model is a cause, and per stratum it returns the observed
  Aalen-Johansen cumulative incidence of each cause (equal to
  `survival::survfit()`'s multi-state fit) and the all-cause Kaplan-Meier curve,
  each beside the pointwise band of the replicates, with `print()` and `plot()`
  methods. The `ferx_vpc_tte()` / `ferx_vpc_kmmc()` refusal for several TTE
  endpoints and no `cmt` now names `ferx_vpc_cif()`.

- **New with ferx-core `a8f5f056..13e6c8bf`** (#777):

  - `settings = list(ode_ofv_check = FALSE)` skips the post-fit OFV settlement
    check on an ODE fit (`W_ODE_OFV_SETTLEMENT_UNCHECKED` then says so, and
    `ferx_get_warnings()` says that it was asked for)
    ([ferx-core #3157](https://github.com/FeRx-NLME/ferx-core/issues/3157),
    #774).
  - `settings = list(inner_kick = TRUE)` kicks every inner (EBE) solve to
    reach a second mode a clipped prediction puts a kink away, and escapes a
    stall on the kink; off by default (2-20x slower on four fast ODE examples
    without a kink), and
    recorded in `fit$scoring_settings`
    ([ferx-core #3159](https://github.com/FeRx-NLME/ferx-core/issues/3159)).
  - A residual-magnitude expression may read `IPRED`, e.g.
    `DV ~ additive(EPS * A * exp(B * IPRED) / sqrt(NIND))`, with analytic
    gradients under FOCE, FOCEI and Laplace, validated against NONMEM
    ([ferx-core #3121](https://github.com/FeRx-NLME/ferx-core/issues/3121)).
  - `ferx_simulate_adaptive()`'s `doses`, `decisions` and `metrics` tables gain
    a `REP` column after `SIM`, the 1-based assay replicate; `1` on every row
    until replicates can be requested
    ([ferx-core #946](https://github.com/FeRx-NLME/ferx-core/issues/946)).
  - The TTE VPCs warn with `W_VPC_EMPTY_STRATUM` when a stratum has no band
    at any grid time, naming why: `ferx_vpc_kmmc()` on any grid,
    `ferx_vpc_tte()` and `ferx_vpc_rtte()` only with a numeric `grid` (the
    `"auto"` and `"all_steps"` grids never raise it). The print method gives
    advice under it, and the plot writes a note in that panel instead of
    drawing the observed curve alone
    ([ferx-core #2947](https://github.com/FeRx-NLME/ferx-core/issues/2947)).

- **The package ships its license texts and third-party notices** (#773). The
  ferx package's own code stays MIT, but its compiled library statically links
  ferx-search (model search, now LGPL-3.0-or-later,
  [ferx-core #3183](https://github.com/FeRx-NLME/ferx-core/issues/3183)) and
  NLopt, whose Luksan routines are LGPL-2.1-or-later. The installed package now
  carries `COPYRIGHTS` (which license covers what, and how to rebuild with a
  modified ferx-search), `THIRD-PARTY-NOTICES.txt` (every linked crate's license
  files and the pinned ferx-core commit) and `licenses/` (the LGPL-3.0, GPL-3.0
  and LGPL-2.1 texts): `system.file("COPYRIGHTS", package = "ferx")`.
  `DESCRIPTION` gains a `Copyright` field pointing at them, the vendored
  release tarball is checked to keep every license file, and both Docker images
  install the notices (and `ferx --licenses`) under `/usr/local/share/doc/ferx`;
  the slim image's `org.opencontainers.image.licenses` label now reads
  `MIT AND LGPL-3.0-or-later AND LGPL-2.1-or-later`.

- **New with ferx-core `13e6c8bf..00b5c313`** (#773):

  - The inner (EBE) stall escape now runs by default on an ODE model whose
    prediction has a kink (an `if`, `min`, `max`, `clamp`, `abs`, `floor`,
    `ceil` or `round` reading a random effect or a state), so an EBE no longer
    stops on a kink's valley floor without `settings = list(inner_kick = TRUE)`.
    Such a fit can move, and can now end with `W_EBE_START_DEPENDENT`; a model
    without a kink is unchanged, bit for bit
    ([ferx-core #3210](https://github.com/FeRx-NLME/ferx-core/issues/3210)).
  - Per-subject passes balance better across few threads: FOCEI on a
    1,518-subject ODE+IOV model on 2 threads went from 277 s to 210 s, with
    unchanged results
    ([ferx-core #3216](https://github.com/FeRx-NLME/ferx-core/issues/3216)).

- **`ferx_simulate_adaptive()` can propagate a fit's parameter uncertainty**
  (#763, ferx-core #946): `uncertainty = list(method = "asymptotic" | "sir",
  n_draws = )`, together with `fit =`, draws `n_draws` parameter sets from the
  fit's covariance matrix or its kept SIR samples and simulates every subject
  and replicate under each. Every row of `trajectories`, `doses`, `decisions`
  and `metrics` is tagged with its `DRAW`, and the new `parameters` table holds
  each draw's theta, Omega, sigma and kappa, named as `fit$cov_matrix` names its
  rows (no rows without uncertainty). Draw 1 is unchanged by `n_draws`. Dose
  expressions that read only theta are evaluated at the fit's estimate, while
  a `dose_knowledge = oracle` subject is dosed from its own draw's parameters.
  Warning and refusal messages name the replicate as "(draw d, sim s)" only
  with uncertainty. Refused: `uncertainty` without `fit`, together with `etas`
  (`E_SUPPLIED_ETAS`), `method = "asymptotic"` on a fit without
  `fit$cov_matrix`, and `method = "sir"` on a fit without kept SIR samples.

- **ferx-core pin moved to `a8f5f056`** (#761). Engine changes that reach R:

  - `[mixture]` models fit under `method = "laplace"` and `"focei"` with
    `n_agq > 1`, with the exact outer gradient; they used to be refused
    (ferx-core #3025).
  - `optimizer = "auto"` on a `[mixture]` model now picks L-BFGS on the exact
    mixture gradient, as for a single population, instead of BOBYQA, so mixture
    estimates and OFVs can move. A fit started with nearly identical classes can
    stop at a merged-class saddle (`W_MIXTURE_MERGED_CLASSES`): start the classes
    apart, or ask for `optimizer = "bobyqa"`. `gradient = "fd"` on a mixture now
    really differentiates by finite differences (ferx-core #3025).
  - A FOCE / FOCEI / Gauss-Newton / Laplace fit of a non-mixture ODE model
    re-scores its OFV once at a tenfold tighter `ode_reltol` / `ode_abstol` and
    warns with `W_ODE_OFV_NOT_SETTLED` when it moves by more than 0.1 or the
    re-scored objective is not finite, or with `W_ODE_OFV_SETTLEMENT_UNCHECKED` when the
    check could not be completed (category `ode_solver`). `ferx_get_warnings()`
    gives each its own advice instead of the solver-setting advice for unclean
    integration. Estimates and OFV are unchanged (ferx-core #2994).
  - An ODE fit whose rejected trial step went through a region with no real
    right-hand side (e.g. a Hill term with a negative concentration) keeps its
    analytic gradient instead of falling back to finite differences on every
    evaluation; such fits can now converge (ferx-core #3065).
  - Less memory and time for ODE fits on the analytic gradient, correlated
    residuals and IOV EBE searches, with bit-identical results (ferx-core
    #3060, #3076, #3077, #3078, #3079, #3090).

- **`settings = list(mstep_optimizer = ...)` picks the SAEM / IMP / IMPMAP
  numerical M-step optimizer** (ferx-core
  [#3001](https://github.com/FeRx-NLME/ferx-core/issues/3001), ferx-core pin
  moved to `8391287e`). `"auto"` (the default) uses Fisher scoring on the exact
  adjoint score (`"newton"`) where the model is in its scope and `"bobyqa"`
  otherwise; `"bobyqa"` and `"lbfgs"` force those solvers. `fit$mstep_optimizer_used`
  says what `"auto"` resolved to (`NULL` where no numerical M-step runs). SAEM,
  IMP and IMPMAP estimates and OFVs move at the default: the M-step solves to
  its tolerance rather than a fixed evaluation budget, and ferx-core #3021
  also changes seeded SAEM / IMP draws. `mixture_gradient_fd` was removed from
  ferx-core (#3009); ferx-r did not use it.

- **`ferx_vpc_tte()` draws the VPC of a repeated-events (RTTE) endpoint**
  (#754, [ferx-core #1886](https://github.com/FeRx-NLME/ferx-core/issues/1886)).
  On an endpoint declared `type = rtte` it used to be refused; it now returns a
  `ferx_vpc_rtte` object with three families of observed curves, each beside
  the replicate band: the mean cumulative function (`mcf`, `mcf_band`), the
  Kaplan-Meier curve of the time to the k-th event (`absolute`,
  `absolute_band`) and of the time from the (k-1)-th event to the k-th (`gap`,
  `gap_band`), with `orders` giving the subjects in each curve. The new
  `max_order` argument sets the highest order; unset, it is the largest order
  at least 10 observed subjects reached. The observed curves match
  `survival::survfit` row for row. `plot()` draws an MCF panel and the curves
  by order (`which`, `orders`). A subject whose last record is an event raises
  `W_VPC_RTTE_ENDS_ON_EVENT`, and `print()` says how to fix the data.

- **New `ferx_vpc_kmmc()`, the Kaplan-Meier mean covariate VPC** (#754,
  [ferx-core #1886](https://github.com/FeRx-NLME/ferx-core/issues/1886)). It
  checks whether a single-event TTE model captures how a baseline covariate
  drives the hazard: at each step of the Kaplan-Meier curve it takes the
  covariate's mean over the subjects still at risk (or, with `level`, the
  share at one value), and returns the observed curve beside the band over
  `n_sim` replicates, per stratum. It takes every `ferx_vpc_tte()` argument
  plus `covariate`, `level` and `min_at_risk` (default 10), works at a fit's
  parameters with `fit =`, and has `print()` and `plot()` methods. A covariate
  that changes within a subject raises `W_VPC_KMMC_TIME_VARYING_COVARIATE`.

- **`ferx_calc_npde()` scores single-event time-to-event records** (#754,
  #210, [ferx-core #1889](https://github.com/FeRx-NLME/ferx-core/issues/1889)).
  On a TTE row `NPDE` and `NPD` now hold the record's simulation-based npde
  (the same number in both): an observed event is scored by the fraction of
  replicates with an earlier event, a right-censored time is imputed between
  that fraction and 1. They equal the scores a fit with
  `settings = list(npde_nsim = , npde_seed = )` writes, and they survive
  `ferx_save_fit()`. Repeated events, competing risks, left truncation and
  interval-censored records are not scored: their rows stay `NA` and a
  `W_NPDE_TTE_SKIPPED` warning says why. `EPRED` / `PWRES` stay `NA` on TTE
  rows.

- **A multi-start fit reports what every start did** (#753,
  [ferx-core #2867](https://github.com/FeRx-NLME/ferx-core/issues/2867)). With
  `n_starts > 1`, the new `fit$starts` is a data frame with one row per start:
  `start` (0 is the model file's own initial values), `ofv`, `penalized`,
  `objective`, `converged`, `status`, `status_reasons`, `n_iterations`,
  `wall_time_secs`, `theta` (that start's final theta, named), `selected` (the
  start the fit returned), and `error` / `error_code` for a start that failed.
  `print()` shows the engine's one-line verdict under the OFV, for example
  `Multi-start: 3 starts, 3 converged; best OFV -286.0042 (start 0); all 3
  converged starts within 1.0 of best (range 0.0000)`; a start that stopped
  elsewhere is named with its distance, e.g. `1 converged above it: start 4
  (+5.27)`.
  The rows survive `ferx_save_fit()` / `ferx_load_fit()`. A single-start fit has
  zero rows.

- **`ferx_simulate_with_uncertainty()` takes a `horizon`** (#753,
  [ferx-core #2003](https://github.com/FeRx-NLME/ferx-core/issues/2003)), the
  administrative censoring time of every draw, as in `ferx_simulate()`. A
  repeated-event (`type = rtte`) or drug-driven (joint PK-TTE) model needs one
  and was refused here before; it can now be simulated with parameter
  uncertainty.

- `fit$sdtab` gains `EPRED`, `PWRES` and `EWRES` whenever NPDE is computed
  (`settings = list(npde_nsim = ...)` or `ferx_calc_npde()`), from the same
  simulation at no extra cost (#748, ferx-core #2871). `EPRED` is the Monte-Carlo
  expected prediction; `PWRES` (also written as NONMEM's `EWRES`) is the
  population-weighted residual `Sigma_sim^(-1/2) (y - EPRED)`, the
  simulation-based analogue of CWRES, decorrelated like NONMEM's default
  `EWRES`. `ferx_xpose()` maps `EPRED` to the prediction role and
  `PWRES`/`EWRES` to the residual role.

- **A `[mixture]` per-class override is reported with its estimate, standard
  error and name** (#741,
  [ferx-core #2833](https://github.com/FeRx-NLME/ferx-core/issues/2833)). An
  `omega(k)` / `sigma(k)` override used to reach R as a bare number in
  `fit$mixture_overrides`, with no SE and no row anywhere. Now:

  - `fit$estimates` has one row per override, after the other parameters,
    named `<base> (class <k>)` (`"ETA_CL (class 2)"`) as in `cov_matrix` and
    `held_at_bound`, with its class in the new `class` column (`NA` on every
    other row). An omega override is the class variance on its base ETA's
    scale; a sigma override is read like its base sigma. `ferx_coef()` and
    `ferx_se()` take the name.
  - `print()` lists them under `MIXTURE  (per-class overrides)`, after SIGMA,
    in the rows of the family they override: `[FIX]` with `SE = ---` for a
    `FIX` override (or a sigma override SAEM held at its initial value),
    `SE = N/A` for one held at a bound. The base parameter keeps its own SE.
  - `ferx_runlog()` lists them in its parameter table too, and now the IOV
    kappas, which it left out. Its gradient section has a scale for those
    coordinates, so a mixture or IOV fit no longer falls back to
    `Gradient (raw - parameter count mismatch)`.
  - New fit fields: `se_mixture_overrides` (parallel to `mixture_overrides`,
    on its scales) and `mixture_override_params` (a data frame: `parameter`,
    `kind`, `index`, `class`, `fixed`). `mixture_overrides` is now named by
    those labels, and `summary()` carries both vectors. All of it survives
    `ferx_save_fit()` / `ferx_load_fit()`. A bundle saved before this release
    keeps its values but names none of them, so it has no rows for them;
    `ferx_covariance()` on it fills `se_mixture_overrides` unnamed. Refit to
    get the rows.
  - Two things existing code may trip over: `fit$estimates` now has rows that
    are not base parameters (filter `is.na(class)`), and a named
    `fit$mixture_overrides` no longer compares equal to a bare number
    (`unname()` it, or index with `[[`).

- **Clearer warnings when a gradient-driven fit stops without converging**
  (#740, ferx-core #2713). The outer-gradient fallback warning now counts the
  subjects that fell back per cause (an inner Hessian that was singular or
  indefinite, versus a subject no analytic recorder served), and a fit that
  stops unconverged says how many subjects use the fixed-EBE fallback at its
  estimates, how far that gradient is from the exact one, and the rerun that
  settles it: `settings = list(reconverge_gradient_interval = 1L)`.

- **`ferx_vpc_tte()`: Kaplan-Meier VPC for a single-event TTE endpoint**
  (#738, ferx-core #1886): simulates the observed design `n_sim` times and
  returns, per stratum (a covariate, or `by_dose = TRUE`), the observed
  Kaplan-Meier curve with its Nelson-Aalen cumulative hazard (matching
  `survival::survfit` row for row) beside the pointwise 5%-95% band of the
  replicate curves, with the replicates censored like the data
  (`censoring = "observed"`, or `"horizon"`). `fit =` simulates at the fitted
  parameters. `plot()` draws it with `vpc::plot_vpc()` when the vpc package is
  installed, otherwise with base graphics. Inputs the curve would be wrong on
  (competing risks without `cmt`, repeated events, left truncation, interval
  censoring, too few replicates) are refused with `e$code == "E_VPC_TTE_INPUT"`.

- **New fit fields and engine features from ferx-core `3cd15863..7c63c7a5`** (#737):

  - **`fit$status`, `fit$status_label` and `fit$status_reasons`: one verdict on
    whether a fit can be used as it stands**
    ([ferx-core #2799](https://github.com/FeRx-NLME/ferx-core/issues/2799)).
    `status` is `"converged"`, `"converged_with_issues"` or `"not_converged"`,
    and `status_reasons` says why, in the engine's order. The engine computes
    it from the fit on every read, so `ferx_covariance()` refreshes it and a
    `.fitrx` bundle written before it existed loads with one. `print()` shows
    it on its `STATUS` line (see Breaking changes).
  - **`fit$held_at_bound`: every parameter the covariance step reports no
    standard error for**
    ([ferx-core #2797](https://github.com/FeRx-NLME/ferx-core/issues/2797)),
    as a data frame of `parameter`, `kind`, `index` and `reason`
    (`"profiled_bound"` or `"collapsed_at_guard"`). `fit$profiled_levels_at_bound`
    is deprecated in its favour.
  - **`ferx_simulate_adaptive()` applies a residual-error magnitude to the
    controller's `Dv` reading**
    ([ferx-core #2741](https://github.com/FeRx-NLME/ferx-core/issues/2741)):
    a magnitude expression (`proportional(PROP * WT)`), `weight =`,
    `power(...)` or a magnitude on a `CMT=N:` line no longer refuses the run
    with `E_ADAPTIVE_UNSUPPORTED`. The reading's variance is the one
    `ferx_simulate()` gives an observation at the decision. A magnitude that is
    not positive and finite there fails with `E_RUV_MAGNITUDE_NONPOSITIVE`.
  - **`ferx_simulate_adaptive()` runs on data with `EVID=2` compartment on/off
    rows** (`CMT=-N` / `CMT=N`), which it refused before
    ([ferx-core #2753](https://github.com/FeRx-NLME/ferx-core/issues/2753)). A
    controller dose into an off compartment turns it back on, and a monitor on
    an off compartment reads 0.
  - **`[adaptive_dosing]` dose expressions can read a subject's individual
    parameters when they are known**
    ([ferx-core #944](https://github.com/FeRx-NLME/ferx-core/issues/944)): with
    `start_dose = 400 * CL`, each subject whose eta is supplied through `etas`
    is dosed from its own CL. A subject whose eta is drawn is refused
    (`E_ADAPTIVE_DOSE_KNOWLEDGE`) unless the block sets
    `dose_knowledge = oracle`, a perfect-information comparison arm that warns
    `W_ADAPTIVE_DOSE_ORACLE` and flags those subjects in the new
    `$metrics$DOSE_ORACLE` column.
  - **`round_to = <step>` in `[adaptive_dosing]`** puts every dose on a grid:
    the start dose and each percentage step are rounded to the nearest multiple
    (ties up) and clamped to the multiples inside `dose_bounds`. It cannot be
    combined with `levels`, and bounds that hold no multiple are refused with
    `E_ADAPTIVE_DOSE_VALUE`
    ([ferx-core #944](https://github.com/FeRx-NLME/ferx-core/issues/944)).
  - A `threads` count, or a `RAYON_NUM_THREADS` value, above the available CPUs
    now warns that the workers time-share the cores
    ([ferx-core #1811](https://github.com/FeRx-NLME/ferx-core/issues/1811)).
  - Faster fits: exact linear `[odes]` models propagate through an
    eigen-decomposition (1.6-3.4x fewer instructions, same estimates;
    [ferx-core #2747](https://github.com/FeRx-NLME/ferx-core/issues/2747)).
    Doses after a subject's last observation are left out of the likelihood, so
    long-treatment ODE fits can run an order of magnitude faster with the same
    objective; fits on time-varying-covariate and IOV routes can move around
    the ninth significant digit
    ([ferx-core #2778](https://github.com/FeRx-NLME/ferx-core/issues/2778)).
    Cold EBE solves under a strongly correlated `block_omega` are faster too
    (FOCEI 191 s to 13 s on a melphalan model;
    [ferx-core #2788](https://github.com/FeRx-NLME/ferx-core/issues/2788)).

- A slim Docker image - R, the ferx package and the `ferx` CLI, no RStudio or
  Rust toolchain - is now published to `ghcr.io/ferx-nlme/ferx-r` for
  `linux/amd64` and `linux/arm64`, tagged `latest` (newest `main` build),
  `release` (newest release), by release (`0.5.0`/`v0.5.0`: published once,
  never replaced or cleaned up) and by ferx-r commit SHA. Built from the new
  `Dockerfile.slim`; the README's Docker section covers picking a tag, pulling
  it, mounting a project and setting threads (#723).

- **Engine features from ferx-core `48546b91..3cd15863`** (#719):

  - **Probit link for `[binary_model]`**
    ([ferx-core #2603](https://github.com/FeRx-NLME/ferx-core/issues/2603)):
    write the predictor as `probit = ...` (or add `link = probit`) for
    `P(DV = 1) = pnorm(lp)`, NONMEM's `P = PHI(LP)`. `pnorm(x)` is a new
    expression function. Both are accepted by a `profile`d theta level block,
    as the logit forms are.
  - **Combined error under log-transform-both-sides**
    ([ferx-core #2729](https://github.com/FeRx-NLME/ferx-core/issues/2729)):
    `log(DV) ~ combined(PROP, ADD)` and `DV ~ log_combined(PROP, ADD)`, NONMEM's
    `W = SQRT(PROP**2 + ADD**2/IPRED**2)`. Per-CMT LTBS is accepted when every
    endpoint is on the log scale. `fit$model_structure$residual` and
    `ferx_model_inspect()` report it as `"combined (log-transformed)"`.
  - **Magnitude expressions on `CMT=N:` lines and inside `if/else` branches of
    `[error_model]`**
    ([ferx-core #2731](https://github.com/FeRx-NLME/ferx-core/issues/2731)),
    e.g. `CMT=1: DV ~ additive(S * (1.0 + (TPF - 1.0) * EARLY))`.
  - **`sin(x)` and `cos(x)` in the model DSL**
    ([ferx-core #2720](https://github.com/FeRx-NLME/ferx-core/issues/2720)),
    in radians, for circadian baselines ported from NONMEM's `SIN`/`COS`.
  - Analytic FOCE/FOCEI fits with time-varying covariates run 10-15% faster,
    with bit-identical results
    ([ferx-core #2558](https://github.com/FeRx-NLME/ferx-core/issues/2558)).

- **Engine features from ferx-core `92e632bc..0dabda75`** (#715):

  - **`imp_max_time` and `impmap_max_time` settings**
    ([ferx-core #2687](https://github.com/FeRx-NLME/ferx-core/issues/2687)):
    a wall-clock limit in seconds on the IMP / IMPMAP iterations. A fit that
    reaches it stops after the current iteration, reports the mean of the
    averaging iterations it reached (or the last iteration's parameters, if
    it stopped before the averaging window), and reports `converged = FALSE`
    with a warning. IMP and IMPMAP also stop
    rebuilding each subject's event schedule per draw, which speeds up models
    with time-varying covariates without changing results.
  - **Per-subject dose expressions in `[adaptive_dosing]`**
    ([ferx-core #944](https://github.com/FeRx-NLME/ferx-core/issues/944)):
    `start_dose`, each side of `dose_bounds` and each rung of `levels` can be
    an expression over THETA and data covariates, e.g. `start_dose = 15 * WT`,
    evaluated once per subject at the first decision. A bad value is refused
    with `E_ADAPTIVE_DOSE_VALUE` before any subject runs.
  - **A fit says when its `[odes]` right-hand side is not native code**
    ([ferx-core #2681](https://github.com/FeRx-NLME/ferx-core/issues/2681)):
    an informational `W_ODE_RHS_INTERPRETED` (or `W_ODE_RHS_NOT_NATIVE`) row in
    `fit$warning_details`, category `ode_rhs_route`, names the construct that
    keeps the model on the slower bytecode interpreter (or, for register
    code, the reason outside the model), and `ferx_get_warnings()` prints
    guidance for each. `ferx_model_validate()` shows the same info row before
    a fit.
  - **Inline `if`, `min`, `max` and `clamp` in `[odes]` are compiled**
    ([ferx-core #2680](https://github.com/FeRx-NLME/ferx-core/issues/2680)):
    they no longer drop the model to the interpreter, with bit-identical
    results; `warfarin_ode_time` fits about 3.5x faster.

- **Objects you add to a fit are saved with it** (#713). A new name
  (`fit$notes <- "reviewed"`, a data frame, a list) is yours to set, change
  and remove; `ferx_save_fit()` writes it into the bundle's
  `interface_extras.json` and `ferx_load_fit()` restores it, and
  `ferx_covariance()`, `ferx_sir()` and `ferx_calc_npde()` carry it to the fit
  they return. Plain data is kept exactly: base vectors and lists, data
  frames, factors, matrices, tables, dates and times. Anything else (an
  environment, a function, an S4 object, another class) is left out of the
  save with a warning of class `ferx_fit_user_field_dropped_warning`; loading
  decodes these objects as data and never deserializes R code from a bundle.

- **Engine features from ferx-core `86a05bd5..92e632bc`** (#706):

  - **`iiv_on_ruv` composes with `correlation` and `block_sigma`**
    ([ferx-core #2656](https://github.com/FeRx-NLME/ferx-core/issues/2656)):
    a model can carry both a within-group residual correlation and
    between-subject variability on the residual magnitude. A `correlation`
    line fits under `focei`, a `block_sigma` under `focei`, `saem`, `imp`,
    `laplace` and `vi`, and `iiv_on_ruv` may sit after an `if/else` selected
    error model.

- **Engine features from ferx-core `aa5f3b6e..86a05bd5`** (#701):

  - **Opt-in f-SAEM E-step kernel, `settings = list(saem_kernel = "imh")`**
    ([ferx-core #1449](https://github.com/FeRx-NLME/ferx-core/issues/1449),
    [#2639](https://github.com/FeRx-NLME/ferx-core/issues/2639)): each
    subject's block random-walk proposals become draws from a Laplace proposal
    centred on its conditional mode, with a small defensive prior component.
    It runs on analytic models and on ODE models the dual walk covers, and
    declines to the random walk, with a warning, elsewhere and on data with
    fewer than 2 observations per subject per random effect. New settings
    `saem_imh_proposals`, `saem_imh_refresh`, `saem_imh_defensive` and
    `saem_imh_min_obs_per_eta`. The default `saem_kernel = "rw"` is unchanged.
  - **The mid-leg basin probe no longer cuts every leg of a large fit short**
    ([ferx-core #2600](https://github.com/FeRx-NLME/ferx-core/issues/2600)):
    a probe now restarts only when at least 1 % of the subjects switched mode,
    so a 5,937-subject FOCEI fit is no longer stopped at evaluation 32 of each
    leg and left `converged = FALSE`.

- **Engine features from ferx-core `bbda824e..aa5f3b6e`** (#699):

  - **A profiled theta level block can be read by a `[binary_model] logit`
    predictor**
    ([ferx-core #2111](https://github.com/FeRx-NLME/ferx-core/issues/2111),
    [#2604](https://github.com/FeRx-NLME/ferx-core/pull/2604)):
    `logit = TVL + PLACEBO[STUDY, TIME] + ETA + EMAX * TRT` now profiles its
    placebo block instead of being refused with `E_PROFILE_SCOPE`, under
    `foce`, `focei`, `laplace` and adaptive quadrature. A model with a
    time-to-event or Markov endpoint is still refused, by a message naming
    that endpoint.
  - **`fit$stationary_start`**: `TRUE` when a fit that did not leave its
    start was restarted from a perturbation of it and came back to the same
    objective, i.e. a warm start at an optimum rather than a stall. It
    travels through `ferx_save_fit()` / `ferx_load_fit()`
    ([ferx-core #2506](https://github.com/FeRx-NLME/ferx-core/issues/2506),
    [#2524](https://github.com/FeRx-NLME/ferx-core/pull/2524)).
  - **Faster inner solves at a tight `inner_tol`** and a **faster covariance
    step on models with `FIX` parameters**: a one-compartment IIV+IOV FOCEI
    fit drops from about 15 s to 1.6 s, and the analytic R-matrix skips held
    coordinates, with standard errors unchanged bit for bit
    ([ferx-core #2497](https://github.com/FeRx-NLME/ferx-core/issues/2497),
    [#2597](https://github.com/FeRx-NLME/ferx-core/issues/2597)).

- **`ferx_simulate()` and `ferx_simulate_with_uncertainty()` return the
  parameters each subject was drawn with** (#698, ferx-core #2505): a
  per-subject table - the drawn etas, one `<kappa>_<occasion>` column per
  IOV kappa and occasion, the `[individual_parameters]`, the `[derived]` /
  `[output]` values, and `MIXNUM` on a `[mixture]` model - travels as
  `attr(sim, "parameters")` and is read with the new `ferx_sim_parameters()`.
  It has one row per `(DRAW, SIM, ID)` and joins back to the observation rows
  on those columns. Values are taken at each subject's first observation row
  (NONMEM's `$TABLE ... FIRSTONLY`); the table's `varying` attribute, repeated
  when it prints, names every column that changes within a subject. Steady-state
  AUC as `F * dose / CL`, for example, no longer needs `IPRED` integrated.

- **Engine features from ferx-core `0703293c..497f918b`** (#692):

  - **Adaptive dosing can change the dosing interval, not only the dose**
    ([ferx-core #945](https://github.com/FeRx-NLME/ferx-core/issues/945),
    [#2563](https://github.com/FeRx-NLME/ferx-core/pull/2563),
    [#2575](https://github.com/FeRx-NLME/ferx-core/pull/2575)): the
    `[adaptive_dosing]` block takes a ladder, `intervals = [12, 24, 36]`, a
    `start_interval = 24`, and the rule effects `lengthen` / `shorten`, alone
    or after one dose effect (`when signal > 20 : decrease 25%, lengthen`).
    The review grid `at` stays fixed; on an `at = every S ...` grid each
    interval must be a whole multiple of `S`. Grid points that are not due are
    logged with `OUTCOME = "not_due"` and what the monitor read.
    `ferx_simulate_adaptive()` gains `$decisions$INTERVAL` (the interval in
    force after the decision, `NA` without a ladder) and `$metrics$N_NOT_DUE`.
  - **`ferx_simulate_adaptive()` runs a base regimen with `EVID = 3`/`4`
    resets under time-varying covariates and IOV**
    ([ferx-core #932](https://github.com/FeRx-NLME/ferx-core/issues/932),
    [#2556](https://github.com/FeRx-NLME/ferx-core/pull/2556)); it was refused
    with `E_ADAPTIVE_UNSUPPORTED`. **`auc_target` works with time-varying
    covariates, `TIME` in the PK and IOV**
    ([ferx-core #943](https://github.com/FeRx-NLME/ferx-core/issues/943),
    [#2555](https://github.com/FeRx-NLME/ferx-core/pull/2555)).
  - **A profiled theta level block fits under `method = "laplace"` and under
    `n_agq > 1`**
    ([ferx-core #2107](https://github.com/FeRx-NLME/ferx-core/issues/2107),
    [#2550](https://github.com/FeRx-NLME/ferx-core/pull/2550),
    [#2561](https://github.com/FeRx-NLME/ferx-core/pull/2561)), reaching the
    unprofiled fit's optimum and standard errors. `foce` with `n_agq > 1`,
    which ignores `n_agq`, is no longer refused.
  - **Faster fits**
    ([ferx-core #2549](https://github.com/FeRx-NLME/ferx-core/issues/2549),
    [#2551](https://github.com/FeRx-NLME/ferx-core/pull/2551),
    [#2542](https://github.com/FeRx-NLME/ferx-core/issues/2542),
    [#2543](https://github.com/FeRx-NLME/ferx-core/pull/2543),
    [#2507](https://github.com/FeRx-NLME/ferx-core/issues/2507),
    [#2515](https://github.com/FeRx-NLME/ferx-core/pull/2515)): FOCE/FOCEI
    fits take up to 60% fewer outer iterations (inner solves start at the
    predicted modes); IOV fits up to 5.9x fewer instructions; closed-form fits
    on time-varying covariates about a third faster; an unprofiled L-BFGS /
    SLSQP fit skips a second verification leg that gained nothing.
    Estimates are the same optimum; OFVs can move within the optimizer's
    tolerance.
  - **SAEM: a one-line additive typical value is mu-referenced**
    ([ferx-core #2544](https://github.com/FeRx-NLME/ferx-core/issues/2544),
    [#2553](https://github.com/FeRx-NLME/ferx-core/pull/2553)):
    `BASE = TVE0 + PLACEBO + ETA_E0` gets the same closed-form update as
    `E0 = TVE0 + ETA_E0`, so SAEM on `mbma_placebo` lands at the FOCEI
    minimum. Under a `[mixture]`, SAEM now warns about an additive
    mu-referenced theta it cannot shift
    ([ferx-core #2548](https://github.com/FeRx-NLME/ferx-core/issues/2548),
    [#2565](https://github.com/FeRx-NLME/ferx-core/pull/2565)).
  - **New fit warning `W_NN_UNSCALED_INPUT`** names each `[covariate_nn]`
    input whose centred and scaled data saturate a hidden unit at the
    initial weights
    ([ferx-core #2549](https://github.com/FeRx-NLME/ferx-core/issues/2549),
    [#2551](https://github.com/FeRx-NLME/ferx-core/pull/2551)).

- **Engine features from ferx-core `3f87757e..0703293c`** (#687):

  - **Time-to-event residuals in `fit$sdtab`**
    ([ferx-core #901](https://github.com/FeRx-NLME/ferx-core/issues/901),
    [#2509](https://github.com/FeRx-NLME/ferx-core/pull/2509)): every TTE
    record gets a row after the Gaussian and binary rows, with `COXSNELL`,
    `MARTINGALE`, `DEVIANCE` and `PIT` at the subject's EBE (delayed entry,
    clock-forward and clock-reset RTTE, competing risks); `DV` is the event
    indicator and `PRED`/`IPRED` are `NaN`. `fit$subject_summary` gains
    `n_obs_tte`, each subject's TTE rows. `ferx_save_fit()` does not keep
    these rows and warns (`ferx_tte_rows_dropped_warning`); a reloaded fit's
    sdtab has the Gaussian and binary rows only
    ([ferx-core #911](https://github.com/FeRx-NLME/ferx-core/issues/911)).
    `ferx_calc_npde()` on a joint PK-TTE fit fills `NPDE`/`NPD` on the
    Gaussian rows and leaves them `NA` on the TTE rows.
  - **`ferx_simulate_adaptive()` accepts an `auc_target` metric on subjects
    with `EVID = 3`/`4` resets**
    ([ferx-core #943](https://github.com/FeRx-NLME/ferx-core/issues/943),
    [#2546](https://github.com/FeRx-NLME/ferx-core/pull/2546)): the window AUC
    is integrated on the run's own trajectory, with a node on each side of
    every dose, reset and infusion end, so a bolus or reset inside a decision
    window is exact (a mid-window bolus carried up to about 1% bias before).
    Attainment on smooth windows moves by up to about 1e-4 relative.
    Time-varying covariates, `TIME` in the PK and IOV are still refused with
    `auc_target`. The attainment itself now reaches R as
    `$metrics$AUC_TARGET_ATTAINMENT`, the fraction of windows between
    consecutive decisions whose AUC fell inside the `auc_target` band (`NA`
    without one); before, R dropped it.
  - **Faster covariance step and AGQ fits**
    ([ferx-core #1564](https://github.com/FeRx-NLME/ferx-core/issues/1564),
    [#2481](https://github.com/FeRx-NLME/ferx-core/issues/2481),
    [#2526](https://github.com/FeRx-NLME/ferx-core/pull/2526)): the exact
    covariance step runs 1.2-1.4x faster, and an NLopt fit that retries or
    restarts runs it once instead of once per attempt; an ODE fit with
    `method = "laplace"`, `n_agq = 3` runs about 1.9x faster. The engine's
    gradient tape buffers are released when a fit ends, so an R session no
    longer holds each thread's largest recording.

- `ferx_simulate_adaptive()` gains `etas =` and `unmatched =` (ferx-core #1594,
  #2162). `etas` is a data frame with an `ID` column and one column per eta, in
  the model's order; `fit$ebe_etas` has that shape, so
  `ferx_simulate_adaptive(model, fit = fit, etas = fit$ebe_etas)` runs each
  fitted subject at its EBEs instead of a draw from omega. Kappas (drawn per
  decision window) and the assay error are still drawn. `unmatched = "refuse"`
  (the default) refuses a data subject without a row (`E_SUPPLIED_ETAS`, naming
  `unmatched = "draw"` as the way out); `"draw"` draws that
  subject's eta and leaves the supplied subjects on their rows, and warns when
  no row matched any subject (IDs keyed differently, `01` against `1`). Wrong or
  misordered eta names, a repeated ID, a non-finite value and a `[mixture]` model
  are refused with `E_SUPPLIED_ETAS`. `$metrics` gains `ETA_SUPPLIED`. Works with
  and without `fit` (#686).

- **The package's Rust code runs on the mimalloc allocator** (#685) instead of the
  system allocator: an estimation allocates many small, short-lived buffers per subject
  per evaluation. On the bundled examples a fit (`ferx_fit(threads = 1)`) runs 2–5.5%
  fewer instructions (`warfarin_iov` −5.5%, `warfarin_ode` −4.5%, `two_cpt_oral_cov`
  −2.5%, `mm_oral` −2.0%, whole R process) with identical results. The `ferx`
  command-line tool has used it since ferx-core #2435.

- `fit$final_gradient_source` says what kind of gradient `fit$final_gradient`
  is: `"optimizer"`, or for a derivative-free fit (`bobyqa`) `"analytic"` when
  the model can use the exact outer gradient and `"finite_difference"` when it
  cannot. `NULL` exactly when `final_gradient` is. Both now travel in `.fitrx`
  bundles, which did not carry `final_gradient` before, so `ferx_runlog()` shows
  the gradient on a reloaded fit too (#684).

- **`ferx_predict_survival(type = "individual")` returns each subject's
  survival curve at its fit's EBEs** (#1885): `survival`, `cum_hazard`,
  `hazard`, `cif` and the median/mean survival time at `fit$ebe_etas` instead
  of eta = 0. `"population"` (the default) keeps the eta = 0 curve. Every
  subject in `data` needs a row in `fit$ebe_etas`, so pass the fitted data or a
  subset of it (a subject without a row is refused with `E_SUPPLIED_ETAS`,
  pointing at `type = "population"`); a `[mixture]` model is refused
  ([ferx-core #1885](https://github.com/FeRx-NLME/ferx-core/issues/1885),
  [#2488](https://github.com/FeRx-NLME/ferx-core/pull/2488)).

- **Engine features from ferx-core `b259dd10..3f87757e`** (#681):

  - **`block_sigma` now works together with inter-occasion variability
    (`kappa`)** under `method = "foce"` and `"focei"`
    ([ferx-core #979](https://github.com/FeRx-NLME/ferx-core/issues/979),
    [#2478](https://github.com/FeRx-NLME/ferx-core/pull/2478)). Such a model,
    for example total and unbound concentrations with correlated residuals and
    a kappa on CL, used to be refused with `E_BLOCK_SIGMA_IOV_UNSUPPORTED`. On
    a two-endpoint NONMEM anchor the objective matches to 5e-8. Other
    estimators (`saem`, `imp`, `laplace`, `vi`, `n_agq > 1`) still refuse the
    combination.
  - **A binary endpoint with IOV is accepted**
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482)); it
    was refused with `E_BINARY_IOV_UNSUPPORTED`.
  - **Exact derivatives replace the remaining finite differences**
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482)):
    time-to-event, binary and CTMM endpoints, drug-driven CTMM generators,
    hazards reading `TIME`, the Gaussian rows of steady-state subjects on
    joint PK-TTE models and mixtures with IOV or a block omega now have exact
    gradients in the fit, the covariance step and the SAEM/IMP M-step. With a
    gradient optimizer time-to-event fits run 7-14x faster and binary, CTMM
    and joint PK-TTE fits 1.5-2x faster; Gauss-Newton fits with an endpoint up
    to 2.9x. Only SDE models, `gradient = "fd"` and out-of-scope subjects
    still use finite differences.
  - **Fits take fewer evaluations**
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482)): a
    gradient fit's tight-tolerance verification legs stop once a leg improves
    by no more than the objective's own measured resolution
    (`ctmm_pd_2state`: 248 -> 173 evaluations, same optimum), and a model
    without random effects (a binary or CTMM model with no `omega`) no longer
    runs an inner search per subject per evaluation.
  - **ODE models with IOV fit in about 4x fewer outer evaluations under
    FOCE/FOCEI again**
    ([ferx-core #2508](https://github.com/FeRx-NLME/ferx-core/issues/2508),
    [#2521](https://github.com/FeRx-NLME/ferx-core/pull/2521)): the outer
    loop restarts kappa at 0 on ODE + IOV models instead of carrying the
    previous evaluation's estimate, which had made the objective depend on the
    optimizer's path. OFVs can move in the integration-error digits.
  - **On a fit with a `profile`d level block, the warning for subjects whose
    level gradient fell back to finite differences now starts with
    `W_PROFILE_FD_GRADIENT`** and is classified `gradient_fallback` (info) by
    that code; with `verbose = TRUE` the fit ends with a line summing its
    profile work (Newton steps, EBE re-solves, adjoint vs finite-difference
    level gradients)
    ([ferx-core #2405](https://github.com/FeRx-NLME/ferx-core/issues/2405),
    [#2493](https://github.com/FeRx-NLME/ferx-core/pull/2493)).
  - **A `[covariate_nn]` with no `init` is warned about**
    (`W_NN_BARE_OUTPUT_START`): every output then starts at `softplus(0)`
    whatever parameter it feeds, a start from which a two-compartment DCM fit
    reported convergence far from the optimum
    ([ferx-core #1561](https://github.com/FeRx-NLME/ferx-core/issues/1561),
    [#2479](https://github.com/FeRx-NLME/ferx-core/pull/2479)).
  - **`ferx_simulate_with_uncertainty()` checks the model and data once per
    run, not once per draw**
    ([ferx-core #1288](https://github.com/FeRx-NLME/ferx-core/issues/1288),
    [#2503](https://github.com/FeRx-NLME/ferx-core/pull/2503)).

- **`ferx_update_model(fit, path)` writes the fitted model with its final
  estimates as initial values** (#678), NONMEM's `final.mod`: theta, omega,
  sigma, kappa, `block_sigma` and `[mixture]` override inits take the fitted
  values, while bounds, `FIX`, `(sd)` scale, block structure, comments and
  every other block stay as written. It builds on the engine's own edit, the
  one the searches write their `final.ferx` with, so a refit from the file
  starts at the fit's OFV. A theta level block (`theta NAME[...]`) takes one
  init for all its levels, so it is left as declared, with a warning.
  `ferx_save_fit(..., write_model = TRUE)` writes the same file next to the
  bundle as `<name>_final.ferx`.

- `progress` on `ferx_bootstrap()` and on every search (`ferx_covsearch()`,
  `ferx_iivsearch()`, `ferx_iovsearch()`, `ferx_ruvsearch()`,
  `ferx_modelsearch()`, `ferx_globalsearch()`, `ferx_amd()`) now also takes
  `"lines"`: plain progress on stdout, one record per line, flushed as each fit
  finishes, so a script's log or a job card shows it live. The bootstrap prints
  a line per replicate (sample index, OFV, `converged` / `not_converged` /
  `stalled` / `failed`, and the exclusion filter that skips it); a search
  prints its per-step summary plus a line per candidate (step, id, features,
  OFV, criterion value, `passed` or `failed (<gate>)`). `progress = "bar"`
  names the interactive display (#677).

- **`ferx_simulate_with_uncertainty()` simulates a `[mixture]` fit with
  per-class overrides** (#656, #671;
  [ferx-core #2163](https://github.com/FeRx-NLME/ferx-core/issues/2163),
  [#2429](https://github.com/FeRx-NLME/ferx-core/pull/2429)). It used to
  refuse such a fit with `E_MIXTURE_SIMULATION`. Each subject now draws its
  class from the mixing probabilities in every `DRAW` and `SIM`, and runs
  under that class's Omega and Sigma, drawn with the rest of the parameters:
  an `omega(k)` / `sigma(k)` override is drawn around its fitted value in
  `fit$mixture_overrides`, and a FIX one is held there.

- **Simulations of a `[mixture]` model carry each subject's drawn class as an
  integer `MIXNUM` column** (#670;
  [ferx-core #2372](https://github.com/FeRx-NLME/ferx-core/issues/2372),
  [#2442](https://github.com/FeRx-NLME/ferx-core/pull/2442)), in
  `ferx_simulate()`, `ferx_simulate_with_uncertainty()` and the `trajectories`
  of `ferx_simulate_adaptive()`. It is NONMEM's `$TABLE MIXNUM` under
  `$SIMULATION`: one class per subject and replicate, so a VPC can be split by
  class with `split(sim, sim$MIXNUM)`. Other models' frames are unchanged, with
  no `MIXNUM` column.

- **ferx now builds against ferx-core `b259dd10`**, up from `32dbb309` (#669,
  which supersedes #664 and carries its changes). These engine changes reach
  R as new behaviour; the fixes are listed under Bug fixes:

  - **ODE fits run on compiled code and are faster**, as measured by
    ferx-core on one core: 1.1-1.4x from a register-code right-hand side
    ([ferx-core #2454](https://github.com/FeRx-NLME/ferx-core/pull/2454)),
    another 1.15-1.8x from compiling it to machine code with Cranelift
    ([#2456](https://github.com/FeRx-NLME/ferx-core/pull/2456)), both with
    bit-identical estimates and OFV, and 1.06-1.34x on the example models
    (1.3-1.8x on larger ones) from running the exact gradient and the
    covariance step's exact Hessian on that code
    ([#2468](https://github.com/FeRx-NLME/ferx-core/pull/2468), which keeps
    predictions, inner gradients and inner Hessians bit for bit). Setting the
    environment variable `FERX_NO_RHS_JIT=1` keeps the interpreter; a
    platform Cranelift cannot target falls back to it on its own.
    Closed-form models are unchanged.
  - **A profiled fit's covariance step is exact wherever the outer gradient
    is analytic**
    ([ferx-core #2109](https://github.com/FeRx-NLME/ferx-core/issues/2109),
    [#2417](https://github.com/FeRx-NLME/ferx-core/pull/2417)): its standard
    errors now match the unprofiled fit's to about 1e-8 (they were off by the
    finite-difference stencil's truncation error, up to about 0.5%), and the step is about 25x faster
    on a 100-study placebo model. A new warning names subjects whose level
    blocks fell back to finite differences. Under `gradient = "fd"` or
    `analytic_cov_hessian = FALSE` the step is unchanged.
  - **New warning `W_ZERO_DV_MAGNITUDE_ONLY`**
    ([ferx-core #2459](https://github.com/FeRx-NLME/ferx-core/pull/2459)):
    `ferx_fit()` and `ferx_model_validate(data = )` warn when observations with `DV = 0` are
    scored by a proportional, power or zero-additive error model, where a fit
    can stop at a wrong optimum that still reports converged. It suggests an
    additive component, removing the rows, or `CENS = 1` with
    `bloq_method = "m3"`.
  - **An edited model file is refused with `e$code == "E_FIT_INPUT_CHANGED"`**
    by `ferx_sir()`, `ferx_covariance()` and `ferx_calc_npde()`, as an edited
    data file already was
    ([ferx-core #2027](https://github.com/FeRx-NLME/ferx-core/issues/2027),
    [#2451](https://github.com/FeRx-NLME/ferx-core/pull/2451)), also on a
    level-block fit reloaded with `ferx_load_fit()`, whose
    `fit$unavailable_theta_levels$code` carries it. The `model hash
    mismatch` refusal had no code; its message is unchanged. An unreadable
    or non-UTF-8 model file is now refused with `E_MODEL_READ`, and one that
    no longer parses with its parse code.
  - **A `profile`d level block may be read through an `if` on data, or more
    than once**
    ([ferx-core #2114](https://github.com/FeRx-NLME/ferx-core/issues/2114),
    [#2432](https://github.com/FeRx-NLME/ferx-core/pull/2432)):
    `B = if (WT > 70) PLACEBO * 2 else PLACEBO` and a sum of reads were
    refused with `E_PROFILE_NOT_LINEAR`.
  - **`method = "gn"`, `"gn_hybrid"` and `optimizer = "trust_region"` now
    report `W_EBE_START_DEPENDENT`**
    ([ferx-core #2097](https://github.com/FeRx-NLME/ferx-core/issues/2097),
    [#2430](https://github.com/FeRx-NLME/ferx-core/pull/2430)), as the NLopt
    optimizers do. `trust_region` reports the best of the cold and seeded
    EBE re-solves; `gn` and `gn_hybrid` run the check for diagnosis only and
    keep their own EBEs and OFV. On all three, a cold re-solve that is
    materially better than the optimizer's EBEs now reports the fit not
    converged (`fit$converged` is `FALSE`).

- **A source tarball can now carry its Rust dependencies and build offline.**
  (#666) `tools/vendor-rust.sh` vendors every crate `src/rust/Cargo.lock`
  pins - ferx-core and ferx-tools at the pinned commit, plus the crates.io
  crates - into `src/rust/vendor.tar.xz`, which `R CMD build` then ships. A
  tarball built that way installs with no network and a read-only
  `CARGO_HOME`, as GxP validation rebuilds require. The vendored tarball is a
  release artifact and is not committed, so an install from GitHub still
  fetches the pinned ferx-core online, exactly as before. A new CI job
  installs the vendored tarball with networking disabled.

- **Faster Laplace fits** (#664): the engine update brings ferx-core #2422,
  which builds Laplace's exact inner Hessian by the chain rule through each
  observation's prediction. Laplace fits run 1.45-1.56x faster on models with
  five or six random effects (1.37x with the covariance step), with the same
  estimates. ferx-core #2434 trims the FOCE/FOCEI gradient's per-subject setup
  on models with many parameters.

- **`settings = list(inner_twin_seed = )`** (#664): the engine's flip-flop twin
  seed for the inner multi-start (ferx-core #2425, on by default for closed-form
  `one_cpt_oral` models) is documented in `?ferx_fit` and recorded in
  `fit$scoring_settings`. A fit saved before it was recorded reads it as
  `FALSE`, so `ferx_covariance()` and `ferx_sir()` re-score that fit without a
  twin seed, as it was fitted.

- **ferx now builds against ferx-core `32dbb309`**, up from `81468734`
  (#658). These engine changes reach R:

  - **`covariance_method = "s"` and `"rsr"` work on a fit with a `profile`d
    theta level block**
    ([ferx-core #2108](https://github.com/FeRx-NLME/ferx-core/issues/2108),
    [#2403](https://github.com/FeRx-NLME/ferx-core/pull/2403)). Both were
    refused with `E_PROFILE_SCOPE`, by `ferx_fit()` and by
    `ferx_covariance()` (#640). `rsr` is the unprofiled sandwich with the
    profiled R^-1; `s` is S^-1 over every parameter, levels included, and
    still needs more subjects than free parameters (on `mbma_placebo`'s six
    subjects S is singular and the step reports `covariance_failed`).
    `ferx_covariance()` repeats either step bit for bit, also after
    `ferx_save_fit()` / `ferx_load_fit()`.
  - **New warning `W_COV_RSR_ONE_SUBJECT_LEVELS`**
    ([ferx-core #2415](https://github.com/FeRx-NLME/ferx-core/pull/2415)): an
    `rsr` step on a model with a theta level block, profiled or not, says
    when some levels are each read by a single subject, as every
    `[STUDY, TIME]` level of `mbma_placebo` is. Those levels' `rsr` standard
    errors are not usable (1.5 to 4.8 times below `r`'s there).
    `ferx_get_warnings()` says the other `rsr` standard errors stand and to
    read those levels' from `covariance_method = "r"`.
  - **A `profile`d level block may declare bounds**, `theta PLACEBO[STUDY,
    TIME](0.0, -10.0, 4.0) profile`
    ([ferx-core #2112](https://github.com/FeRx-NLME/ferx-core/issues/2112),
    [#2402](https://github.com/FeRx-NLME/ferx-core/pull/2402),
    [#2416](https://github.com/FeRx-NLME/ferx-core/pull/2416)); it was
    refused with `E_PROFILE_SCOPE`. The levels are the exact minimiser over
    the box. A level that ends on its bound is held there, reported in a
    `boundary_estimate` warning, and held by the covariance step as a FIX
    theta is: the new `fit$profiled_levels_at_bound` names those levels,
    `print()` shows their SE as `N/A`, `fit$estimates` and `fit$theta_levels`
    give them an `NA` `se`, and every other standard error is computed with
    them held. `ferx_covariance()` and `ferx_save_fit()` / `ferx_load_fit()`
    keep the list. On `mbma_placebo` with that box the profiled fit's OFV is
    6.5e-9 below the unprofiled fit with the same bounds.
  - **A profiled fit's structural covariance stencil steps at `3e-3` by
    default**, not `fd_hessian_step = 1e-2`
    ([ferx-core #2414](https://github.com/FeRx-NLME/ferx-core/pull/2414)),
    bringing its standard errors about ten times closer to the exact ones.
    An explicit `fd_hessian_step` is used as written. At the smaller step a
    profiled fit with an exactly confounded pair of thetas can now report
    standard errors where its covariance step used to fail; the pair still
    shows a correlation of -1.00 and a high condition number. Profiled
    standard errors change for fits that did not set `fd_hessian_step`.
  - **A profiled block solves its levels on the exact analytic gradient**
    wherever the outer gradient is analytic
    ([ferx-core #2109](https://github.com/FeRx-NLME/ferx-core/issues/2109),
    [#2401](https://github.com/FeRx-NLME/ferx-core/pull/2401)): the same
    estimates and OFV, about twice as fast on a 100-study placebo model. A
    subject the adjoint cannot serve falls back to finite differences and is
    named in a warning.
  - **A profiled fit with `optimizer = bobyqa` is converged only once its
    tolerance stop is polished**
    ([ferx-core #2336](https://github.com/FeRx-NLME/ferx-core/issues/2336),
    [#2399](https://github.com/FeRx-NLME/ferx-core/pull/2399)), as an
    unprofiled BOBYQA fit is. Such fits had stopped as converged up to 32 OFV
    above the optimum; they now cost about 2.4 times the objective
    evaluations.
  - **`ferx_fit(inits_from_nca = ...)` / `ferx_inits_from_nca()` route each
    NCA estimate reproducibly, and only to a parameter that has a theta**
    ([ferx-core #1930](https://github.com/FeRx-NLME/ferx-core/issues/1930),
    [#2397](https://github.com/FeRx-NLME/ferx-core/pull/2397)). A parameter's
    theta is now found through the mu-reference on its own line, so the same
    model on the same data no longer starts from different values on
    different runs. When two random effects point one parameter at
    different thetas, nothing is written for it and a warning names both. A
    parameter bound to a literal or to `TIME` is no longer matched to a theta
    by name.

- **ferx now builds against ferx-core `81468734`**, up from `d66c0c51`
  (#657). These engine changes reach R:

  - **A `profile`d theta level block now fits together with a residual
    `correlation cs|ar1|car1(RHO) by ...` line**
    ([ferx-core #2110](https://github.com/FeRx-NLME/ferx-core/issues/2110),
    [#2390](https://github.com/FeRx-NLME/ferx-core/pull/2390)), including the
    MBMA shape of an arm kappa with `correlation car1(RHO) by OCC`. Before,
    `ferx_fit()` refused the pair with `E_PROFILE_SCOPE`. The profiled fit
    reaches the unprofiled fit's optimum: on `mbma_placebo` with
    `correlation car1(RHO) by OCC` the OFV is 89.4513 either way, and
    `ferx_covariance()` repeats the profiled fit's standard errors bit for
    bit, also after `ferx_save_fit()` / `ferx_load_fit()`. As for every
    profiled fit, only `covariance_method = "r"` is available.
  - **A profiled fit's covariance step guards and times its re-solve of the
    levels** ([ferx-core #2214](https://github.com/FeRx-NLME/ferx-core/issues/2214),
    [#2388](https://github.com/FeRx-NLME/ferx-core/pull/2388)). A re-solve
    that leaves too many subjects' EBEs unconverged (`max_unconverged_frac`),
    or rejects one at its inner start, now fails the step with a
    `covariance_failed` warning that gives the counts, instead of feeding the
    standard errors. `ferx_get_warnings()` gives each form its own advice
    (a larger `inner_maxiter` for the unconverged fraction; for a start
    rejection, which no setting moves, a check of the estimates and the
    subject's data), not the generic identifiability text. The new
    `fit$covariance_wall_time_secs` reports the covariance step's wall-clock
    time, the re-solve included; `ferx_covariance()` refreshes it and
    `ferx_save_fit()` / `ferx_load_fit()` keep it.
  - **A profiled fit now reports subjects that fell back from the analytic
    outer gradient to finite differences**, with the warning an unprofiled fit
    gives, worded for the reconverged gradient those subjects take
    ([ferx-core #2394](https://github.com/FeRx-NLME/ferx-core/pull/2394)).
    Before, a profiled fit said nothing.
  - **A finite-difference gradient probe the EBE guard rejects is no longer
    differenced as a value**
    ([ferx-core #2378](https://github.com/FeRx-NLME/ferx-core/issues/2378),
    [#2389](https://github.com/FeRx-NLME/ferx-core/pull/2389)). The
    reconverged FD outer gradient and the reported final gradient scored such
    a probe at the objective's `1e20` wall, and the IOV per-subject salvage
    gradient scored an unusable subject at the `1e20` sentinel, so one
    gradient component could come out near `1e23`. A rejected probe now
    counts as missing: that component takes the one-sided difference from
    the other side, or is zero when both sides (or the centre) are rejected.
  - **Bayes's final EBE pass on an IOV model starts each occasion at its
    posterior-mean kappa**, not at 0
    ([ferx-core #2377](https://github.com/FeRx-NLME/ferx-core/issues/2377),
    [#2384](https://github.com/FeRx-NLME/ferx-core/pull/2384)). The modes are
    the same (to about 1e-9).

- **New bundled example `nested_levels`**: random effects at three nested
  levels, the subject and two below it ([ferx-core #1082](https://github.com/FeRx-NLME/ferx-core/issues/1082),
  [#609](https://github.com/FeRx-NLME/ferx-r/pull/609)). 12 sponsors (`ID`) each ran 2 studies of 2 arms, observed at 5 visits;
  `level STUDY by STUDY in ID` and `level ARM by ARM in STUDY` declare the
  levels, `kappa K_ST ... at STUDY` and `kappa K_ARM ... at ARM weight = NARM`
  put a kappa at each. `ex_nested_levels.R` fits it with FOCEI from NONMEM's
  initial estimates to NONMEM 7.6.0's optimum (OFV 107.04357), and shows
  `fit$kappa_levels`, `fit$ebe_kappas_by_level`, the arm-size weight, a
  simulation on the fitted design and a `.fitrx` round trip. The data are
  ferx-core's synthetic, MIT-licensed NONMEM anchor `nested_levels_3`.

- **`ferx_simulate_adaptive()` gains `fit =`**
  ([ferx-core #1594](https://github.com/FeRx-NLME/ferx-core/issues/1594)).
  It simulates the `[adaptive_dosing]` controller at a fit's estimates
  rather than the model file's initial values, as `ferx_simulate(fit = )`
  does, and with `data` omitted it uses the fit's own data. A theta level
  block is laid out as the fit laid it out, so a design that observes only
  some of the fit's levels reads each one's fitted value. Random effects are
  still drawn from the fitted omega; carrying a subject's own estimates over
  is ferx-core #1594's second half.

- **`inner_screen` setting** ([#589](https://github.com/FeRx-NLME/ferx-r/issues/589)).
  `ferx_fit(settings = list(inner_screen = 200L))` sets the size of the
  Sobol screen in the cold inner multi-start (default 100;
  `inner_screen = 0L` turns it off), as
  `[fit_options] inner_screen` does in a model file. `fit$scoring_settings`
  and `fit$sir_settings$scoring` record it, `ferx_covariance()` /
  `ferx_sir()` re-score under it, and `ferx_save_fit()` / `ferx_load_fit()`
  keep it. A fit or `.fitrx` bundle saved before the setting existed reads it
  as `0`, the screen that fit did not run. The pinned ferx-core moves to
  `e3fb3d1`, which adds the screen (ferx-core #2094): it is on by default, so
  fits whose cold inner solves find a distant lower mode can move.

- `fit$estimates` gains a `level` column: on a model with nested variability
  levels it names the level each kappa is drawn at (`STUDY` for `K_ST`, which
  `print()` shows as `K_ST at STUDY`), and is `NA` on every other row and model.
  `param`, `cor_matrix` and `sir_ci_kappa` keep the bare declared name (#588).

- **Per-level output for nested variability levels**
  ([ferx-core #1082](https://github.com/FeRx-NLME/ferx-core/issues/1082)).
  A fit with `level STUDY by STUDY in ID` / `level ARM by ARM in STUDY` gains
  `fit$kappa_levels` (each kappa's level, named by kappa) and
  `fit$ebe_kappas_by_level` (one data frame per level with `ID`, `GROUP`, the
  label columns and that level's kappas, each group's estimate once, where
  `fit$ebe_kappas` repeats a study kappa on each of its arms). `print()`
  labels the KAPPA rows and their shrinkage `K_ST at STUDY`, the `sdtab` has
  one column per kappa holding the estimate of the row's own group, and
  `ferx_save_fit()` / `ferx_load_fit()` carry both in ferx-core's layout
  (`iov.kappa_levels`, `iov.levels` and one `ebes_kappa_<LEVEL>.csv` per
  level), so ferx-core's own loader reads an R-written bundle, and
  `ferx_load_fit()` refuses a malformed one where ferx-core's loader does
  (a missing or misheaded level CSV, an unknown subject, GROUPs that do not
  run 1..n, levels that disagree with `kappa_levels`). Every other
  model's fit, print and bundle is unchanged.

- **`fit$ode_linear_exact` and `ode_method = "linear"`**
  ([#578](https://github.com/FeRx-NLME/ferx-r/issues/578)).
  `fit$ode_linear_exact` is `TRUE` when the fit's `[odes]` system was solved
  exactly by the matrix exponential at the final estimates, with no segment
  falling back to integration; `print()` and `summary()` then report
  the exact solution, as the ferx CLI does. It survives
  `ferx_save_fit()` / `ferx_load_fit()`, and a bundle saved before it existed
  reads back `FALSE`. `fit$uses_ode_solver` is now set on a fresh fit too, so
  a saved ODE fit no longer records `FALSE` for it. `ode_method = "linear"`
  asks for the exact path outright, and a model that cannot take it is
  refused with the reason (`E_ODE_METHOD_LINEAR` when set through
  `settings`, `E_PARSE` from the model file's `[fit_options]`); the default `"auto"`
  already takes it on a linear model.

- **Sobol quasi-random importance sampling works with every proposal, and
  `imp` gets it too**
  ([#574](https://github.com/FeRx-NLME/ferx-r/issues/574),
  [ferx-core #1965](https://github.com/FeRx-NLME/ferx-core/issues/1965)).
  `settings = list(impmap_sobol = TRUE)` now applies to the default
  Student-t proposal and combines with `imp_defensive_alpha > 0`, where it
  used to be ignored with a warning; under Sobol the defensive fraction is
  stratified. The new `imp_sobol` setting is the same switch for the
  estimating `imp` method (`imp_eval_only` stays pseudo-random). Under
  Sobol, `impmap_proposal_df` / `imp_proposal_df` must be at most 1000 (use
  `"normal"` beyond that). Sobol points are now Owen-scrambled instead of
  shifted (Cranley-Patterson), so seeded fits with `impmap_sobol = TRUE`
  change; fits without Sobol do not. Both settings stay off by default:
  they pay off with a fixed, small sample count (e.g. `impmap_auto = FALSE`,
  `impmap_samples` of 100-300), not under the adaptive default.

- **New in ferx-core `e9156c98`** (see Breaking changes for the bump):

  - **Within-group residual correlation**: `correlation cs(RHO) by COL` or
    `correlation ar1(RHO) by COL` in `[error_model]` correlates the residuals
    of one subject's rows that share `COL`, with `RHO` an ordinary theta
    (FOCE/FOCEI); `print()`'s Residual line names it
    ([ferx-core #1081](https://github.com/FeRx-NLME/ferx-core/issues/1081)).
  - **A level block with no intercept, or read through a difference of
    random effects, is no longer refused** where it is identified
    ([ferx-core #1840](https://github.com/FeRx-NLME/ferx-core/issues/1840),
    [#1852](https://github.com/FeRx-NLME/ferx-core/issues/1852)).
  - **A model can read its `iov_column` or a record column in
    `[individual_parameters]` without a `[covariates]` block**
    ([ferx-core #1936](https://github.com/FeRx-NLME/ferx-core/issues/1936)).
  - **An all-arm `if`/`else` individual parameter read only by an analytical
    `[initial_conditions]` now parses**
    ([ferx-core #1904](https://github.com/FeRx-NLME/ferx-core/issues/1904)).

- **`ferx_model_inspect()` and `print()` of a `ferx_model` read a model's
  structure from the engine**: the theta, IIV, IOV and residual labels they
  show before a fit are the ones the fit reports, from the same parse. A
  file the engine refuses is still described, by the old best-effort reader
  ([#573](https://github.com/FeRx-NLME/ferx-r/pull/573)).

- **A data.frame is accepted wherever `data` is**: `ferx_fit()`,
  `ferx_fit_async()`, `ferx_bootstrap()`, `ferx_check_init()`,
  `ferx_inits_from_nca()`, the simulation and prediction functions,
  `ferx_calc_npde()`, `ferx_contrast_vpc()`, `ferx_model()`,
  `ferx_model_validate()`, `ferx_model_to_frem()`, `ferx_get_columns()`,
  `ferx_search_space()` and every search. That includes a `ferx_mbma_data()`
  table, so its "write it to a CSV first" step is gone, and a `ferx_data`
  that `ferx_apply_selection()` built from a data.frame, which `ferx_fit()`
  used to refuse and now fits with its selection rules. A `ferx_data` that
  was subset or edited after selection, whether built from a path or a
  frame, is now fitted as the rows it holds, with a warning; before, a
  path-built one silently refitted its whole source file. The frame is
  written to a CSV in the session's temporary directory: numbers at full
  precision, so a fit of the frame is identical to a fit of the CSV it was
  read from; missing values as `.`; factors as their labels; date-times in
  UTC; text IDs verbatim; every column kept; duplicate column names refused.
  The fit keeps the written text as `fit$data_source`, so `ferx_sir()`,
  `ferx_covariance()`, `ferx_calc_npde()` and `ferx_contrast_vpc()` still
  work on the fit once that file is gone, `ferx_save_fit()` always bundles
  it, and `ferx_load_fit()` restores it. A bundle of a CSV fit saved with
  `include_data = TRUE` is unchanged: re-saving the loaded fit without
  `include_data` leaves the data out
  ([#419](https://github.com/FeRx-NLME/ferx-r/issues/419)).

- **`fit$eta_cov` reads `.` and blank cells as missing**, as the engine
  does, so a covariate with a missing value is no longer dropped from it
  ([#419](https://github.com/FeRx-NLME/ferx-r/issues/419)).

- **`ferx_contrast_vpc()`: a VPC of the treatment contrast**, for MBMA,
  active-comparator and crossover designs. Within each study and time
  (`time =`, e.g. time since period start for a crossover) it forms `DV[by != ref] - DV[by == ref]` on the data and on
  every replicate of `ferx_simulate(fit = fit)`, so study-level random
  effects cancel, and
  returns one row per study, time and active arm with that pair's simulated
  band, a per-dose VPC table and a `plot()` method. Studies without a
  reference arm are named in one warning and left out; a study with two is
  refused. Multi-endpoint data are contrasted one endpoint per call
  (`cmt =`), and censored records (`CENS != 0`) are left out with a
  warning. `scale` (`"observed"`, `"log"`, `"logit"`, `"expit"`) says
  explicitly on which scale the difference is formed; under
  `log(DV) ~ ...` the simulated DV is put back on the data's scale first
  ([#297](https://github.com/FeRx-NLME/ferx-r/issues/297)).

- **`fit$subject_summary`**: one row per subject, in fit order, with `ID`,
  `ofv_contribution`, `n_obs` (continuous observations) and
  `n_obs_discrete` (binary observation records). These are the engine's
  per-subject results, and they say which subject owns each `fit$sdtab`
  row. `ferx_load_fit()` restores the table from the bundle
  ([#554](https://github.com/FeRx-NLME/ferx-r/issues/554)).

- **A fit shows how it was scored: `fit$scoring_settings`,
  `fit$sir_settings` and `fit$packed_estimate`**
  ([#511](https://github.com/FeRx-NLME/ferx-r/issues/511),
  [#472](https://github.com/FeRx-NLME/ferx-r/issues/472)).
  `scoring_settings` holds the inner-loop and ODE settings of the stage
  that produced the estimates (`inner_maxiter`, `inner_tol`,
  `inner_optimizer`, `mu_referencing`, `ode_reltol`, ...; ferx-core
  #1805); `sir_settings` holds what the fit's SIR ran under (sample sizes,
  seed, `df`, `scale`, and the scoring settings of each draw; ferx-core
  #1758), `NULL` without SIR; `packed_estimate` is the optimizer's exact
  estimate. `ferx_save_fit()` / `ferx_load_fit()` keep both records in
  ferx-core's `.fitrx` layout (with the top-level `sir_seed` ferx-core
  checks against `sir.settings.seed`); `packed_estimate` is not saved
  ([ferx-core #1815](https://github.com/FeRx-NLME/ferx-core/issues/1815)).

- **`ferx_sir()` gains `sir_df`**, and an explicit argument to `ferx_sir()`
  or `ferx_covariance(mu_referencing =)` always wins over the fit's record,
  also when it is the default value
  ([#472](https://github.com/FeRx-NLME/ferx-r/issues/472)).

- **A `ferx_engine_error` shows the engine's suggestion in its message**, on
  a `hint: ...` line after the `[CODE]`, the same way for `ferx_fit()` and
  every other entry point (`ferx_predict()`, `ferx_simulate()`,
  `ferx_calc_npde()`, `ferx_sir()`, `ferx_covariance()`, ...). The advice
  used to be only in `$suggestion`, so it never reached the console. A
  suggestion the engine's text already gives (e.g. "did you mean
  `[fit_options]`") is not repeated. The engine's text still opens the
  message and the code stays on its first line, so existing `tryCatch()` /
  `expect_error()` matches keep working
  ([#504](https://github.com/FeRx-NLME/ferx-r/issues/504)).

- **`.fitrx` bundles carry theta level layouts both ways between R and
  ferx-core.** `ferx_save_fit()` writes `fit$theta_levels` into ferx-core's
  own `data_bindings.levels` slot of `fit.json`, so the engine reads an R
  bundle's layout. `ferx_load_fit()` reads it from there, so a bundle written
  by ferx-core loads with its `theta_levels` (values included) and drives
  `ferx_predict()`, `ferx_simulate()`, `ferx_sir()` and the other from-fit
  paths instead of being refused. Bundles saved before this change still load
  from their R-only copy, and new bundles keep writing that copy for one
  release so an older ferx can read them. When the two copies disagree, the
  load is refused, naming the columns that differ
  ([#466](https://github.com/FeRx-NLME/ferx-r/issues/466)).

- **`fit$theta_levels` has a `value` column, and `print()` collapses large
  theta blocks.** `value` is each level's fitted value, the levels a
  contrast derives included (minus the group sum under `sum_to_zero` /
  `sum_to_zero_within`, 0 for a `ref` reference level), computed by
  ferx-core as the model applies it, so a placebo time course needs no
  contrast arithmetic in R
  ([#430](https://github.com/FeRx-NLME/ferx-r/issues/430)). It survives
  `ferx_save_fit()` / `ferx_load_fit()`; a bundle saved earlier reads `NA`.
  `print.ferx_fit()` moves a theta block with 20 or more free coefficients
  out of the THETA table into a one-line THETA BLOCKS summary (count, min,
  median, max), by ferx-core's own rule; every level stays in `fit$theta`,
  `ferx_estimates()` and `fit$theta_levels`
  ([#413](https://github.com/FeRx-NLME/ferx-r/issues/413)).

- **A VI fit carries its variational-inference result as `fit$vi`, and
  `ferx_save_fit()` / `ferx_load_fit()` keep it** (#508, part of #507).
  `fit$vi` holds the -2 x ELBO bound and its data / KL halves, convergence,
  the variational family, the ELBO and objective traces, each subject's
  posterior means (`eta_means`, keyed by `ID`), posterior covariances
  (`eta_covs`, with eta-name dimnames) and per-occasion IOV means
  (`kappa_means`), and the engine's diagnostics (`n_fd_subjects`,
  `elbo_tightness_ratio`, `superseded_by`). The `.fitrx` bundle stores it in
  ferx-core's own `vi` slot (ferx-core #2058), so ferx-core loads an R VI
  bundle with its VI result and R loads the engine's; it used to be dropped
  on every round trip. A bundle whose VI posterior names a different subject
  than `ebes.csv` at the same position is refused, as the engine refuses it.

- A variational-inference fit (`method = "vi"`) now explains itself: `print()`
  and `summary()` show a VI block with -2*ELBO (labelled as a bound, not an
  OFV), convergence, iterations, family and the ELBO tightness ratio (flagged
  above 25), plus finite-difference subjects and a superseding stage when set,
  and say why the OFV is `NaN` under the default `vi_final_ofv = "none"`,
  pointing at `vi_final_ofv = "laplace"` or `method = c("vi", "laplace")` with
  `agq_eval_only = TRUE`. `ferx_bic()` returns `NA` with that pointer and
  `ferx_runlog()` reports `NA` instead of passing the `NaN` on. `?ferx_fit`
  documents that under VI the EBEs, sdtab ETAs and shrinkage come from the
  posterior means (#507).

- **`ferx_fit(method = "vi")` runs variational inference** (#506): the token used
  to be refused twice, once by R and once by the glue, before it reached the
  engine, so VI could only be selected from a model file. Chains such as
  `c("vi", "laplace")` with `agq_eval_only = TRUE` and `c("vi", "imp")` with
  `imp_eval_only = TRUE` work as they do in `[fit_options]`. `method` tokens are
  now read by ferx-core's own parser, so every method the engine gains is
  accepted without an R-side change.

- **Engine refusals from prediction, simulation, NPDE, `ferx_sir()` and
  `ferx_covariance()` now carry ferx-core's own diagnostic code** (e.g.
  `E_COV_LEVEL_UNKNOWN`) on the `ferx_engine_error` condition, including on
  designs bound from a fit
  ([#498](https://github.com/FeRx-NLME/ferx-r/issues/498),
  [ferx-core #1746](https://github.com/FeRx-NLME/ferx-core/issues/1746)).
  The code used to be recovered by re-validating the model and data, which
  could not see a from-fit design and left those refusals uncoded. A refusal
  the engine gives no code still goes through re-validation. Theta
  level-block and `[covariate_model]` statistics refusals carry their code
  since the bump to ferx-core `826d3bb9`
  ([ferx-core #1773](https://github.com/FeRx-NLME/ferx-core/issues/1773)).
  `ferx_sir()` and `ferx_covariance()` refusals are now classified like the
  other entry points': the engine's code when it gives one, otherwise
  re-validation of the model and data.

- **`sir_scale` chooses the scale SIR's target is flat on**
  ([ferx-core #1723](https://github.com/FeRx-NLME/ferx-core/issues/1723)):
  `ferx_sir(fit, sir_scale = "natural")`, or
  `ferx_fit(..., sir = TRUE, settings = list(sir_scale = "natural"))`, or
  `sir_scale = natural` in `[fit_options]`. `"packed"` stays the default.
  `"natural"` is the PsN SIR convention: flat on the reported scale, so the
  lower limit of a variance the data cannot bound away from zero no longer
  tracks the parameter box, at the cost of a heavy upper tail for a variance
  informed by few groups. On `warfarin_iov` fitted with FOCEI
  (`sir_seed = 7`) the ESS goes from 14.9 to 276 of 1000 draws, and the
  `ETA_KA` interval from [0.00033, 0.096] to [0.0031, 0.32]. It is refused
  for a model with `prior(...)`. Any other value is an error.
  `ferx_sir()` does not read the model file's `sir_scale`; pass it.

- **`[covariate_model]` relations with a data-derived centre
  (`center = median`, `ref = mode`, `levels = auto`) can be fitted,
  predicted and simulated from R**
  ([#412](https://github.com/FeRx-NLME/ferx-r/issues/412)). `ferx_fit()`,
  and `ferx_predict()` / `ferx_simulate()` without a fit, refused them with
  an error that told the R user to call a Rust function, although
  `ferx_model_validate()` accepted the model.
  - `ferx_fit()` resolves the statistics on the fitted data (after
    `[data_selection]` and `ignore =`; each subject contributes each
    distinct value it takes, so one value for a static covariate) and records
    them in the new `fit$covariate_stats`: one row per covariate, with
    `median`, `mean`, `min`, `max`, `mode` and the list column `levels`. On
    `two_cpt_oral_cov` with `CL ~ WT power(center = median)` the fit is its
    `center = 70.85` twin to the last bit (OFV and theta identical).
  - Every function that takes a `fit` (`ferx_predict()`, `ferx_simulate()`,
    `ferx_simulate_with_uncertainty()`, `ferx_calc_npde()`,
    `ferx_predict_survival()`, `ferx_sir()`, `ferx_covariance()`) centres the
    relations on the **fit's** statistics, never on the design's. On the
    heavier half of the same subjects (median `WT` 80.6 against the fit's
    70.85), centring on the design would have moved `PRED` by up to 13 %.
    Without a fit, the statistics come from `data`.
  - `ferx_save_fit()` writes the statistics into ferx-core's own
    `data_bindings` slot of `fit.json`, so the engine reads them from an R
    bundle and `ferx_load_fit()` reads them from an engine bundle. A bundle
    without the slot loads `covariate_stats` as `NULL`.
  - A fit that does not carry the statistics, on a model that needs them, is
    refused on every path with the engine's own text, which names the
    covariate and asks for a refit
    ([#487](https://github.com/FeRx-NLME/ferx-r/issues/487)). The empty
    theta-level-binding refusal of a level-block model is unchanged.

- **SIR reports intervals for the IOV kappa variances: `fit$sir_ci_kappa`**
  ([ferx-core #1705](https://github.com/FeRx-NLME/ferx-core/issues/1705)).
  `ferx_fit(sir = TRUE)` and `ferx_sir()` now return a 95% interval for each
  kappa variance, next to `sir_ci_theta`, `sir_ci_omega` and `sir_ci_sigma`:
  a matrix with columns `lower` and `upper`, one row per kappa named by
  `kappa_names`. `print()` lists them in its SIR block. The two paths give
  identical intervals for the same seed and sample sizes, and the field
  survives `ferx_save_fit()` / `ferx_load_fit()`. A model without IOV has no
  `sir_ci_kappa`, and a `.fitrx` written by an earlier ferx loads without
  one. On the bundled `mbma_placebo` example (seed 7, 1000/250 samples, ESS
  342), `KAPPA_ARM` = 156.0 gets the SIR interval [68.3, 415.6], against
  the covariance step's [30.2, 281.9]. On `warfarin_iov` (1000/250
  samples, seed 7), `KAPPA_CL` = 0.0390 gets [0.0198, 0.1101] at ESS 224.

- **New bundled example `mbma_placebo`**: a model-based meta-analysis of
  arm-level summary data
  ([#370](https://github.com/FeRx-NLME/ferx-r/issues/370)). Six synthetic
  studies, each with a placebo arm and 2-3 dose arms, are fitted with a
  study-by-visit placebo level block (`PLACEBO[STUDY, TIME]`,
  `contrast = sum_to_zero_within`), an Emax dose-response that builds up over
  time, between-study variability on the baseline, between-arm variability
  scaled by arm size (`kappa ... weight = NARM`), and inverse-variance
  weighting (`weight = SE`). `ex_mbma_placebo.R` compares the estimates with
  the simulation truth, reads the kappa as gamma^2, runs a visual predictive
  check on the fitted grid, and shows that a denser grid is refused. The data
  come from a seeded, base-R generator in `mbma_placebo/simulate_dataset.R`,
  independent of the engine. It is synthetic, so the truth it is fitted against
  is known.

- **`ferx_mbma_data()` builds and checks a summary-level dataset** for a
  model-based meta-analysis
  ([#370](https://github.com/FeRx-NLME/ferx-r/issues/370),
  [#298](https://github.com/FeRx-NLME/ferx-r/issues/298)). From one row per
  study, arm and timepoint it writes `ID` (the study, so a random effect on
  `ID` is between-study variability), a separate `STUDY` column for level
  blocks, `OCC` (the arm), `TIME`, `DV`, `NARM` and `SE`, plus any
  covariates, with character columns coded as integers in C-locale order
  (the same on every machine).
  - It refuses a missing, zero, negative or infinite SE (or SD) or `n`, an
    infinite mean, a mean outside
    `[0, 1]` for `scale = "proportion"` (pointing at `scale = "percent"` when
    the values look like percentages) or outside `[0, 100]` for
    `scale = "percent"`, and a repeated (study, arm, time) row, naming the
    offending rows. It converts `sd =` to a standard error and a percentage
    to a proportion, and says so.
  - It warns on an arm whose `n` changes between timepoints, a study with a
    single arm, and an arm without a `time = 0` record. A negative mean is
    accepted: change from baseline is negative by nature.
  - `levels = c("STUDY", "TIME")` adds a `LEVEL_IDX` column, numbered in the
    order the engine discovers a `theta NAME[STUDY, TIME]` block's levels,
    so the counted form `theta NAME[N]` read at `NAME[LEVEL_IDX]` estimates
    the same levels. Levels are built from the values `write.csv()` writes
    (15 significant digits), which are what the engine reads, so
    `0.1 + 0.2` and `0.3` are one level. `index =` checks a level index you
    built yourself.
  - `print()` reports studies, arms per study, timepoints per arm, and the
    range of the between-subject SD the standard errors imply.
  - The fitting functions take a CSV path, so write the result out first
    with `utils::write.csv(d, path, row.names = FALSE)`.

- **`theta NAME[COL, ...]` level blocks can be fitted and simulated from R**
  ([#370](https://github.com/FeRx-NLME/ferx-r/issues/370)). A level block
  declares one theta per observed combination of the columns - the
  unstructured placebo of a model-based meta-analysis, one theta per study
  and timepoint - so its theta count comes from the data.
  - `ferx_fit()` binds the block to the fitted data (after `[data_selection]`
    and `ignore =`), and the fit names each free level `PLACEBO[STUDY=1,TIME=1]`.
    The new `fit$theta_levels` lists every level, its contrast group, the
    resolved contrast, and the theta it is reported under (`NA` for the level
    the contrast derives from the others). Search tools' final fits carry it
    too.
  - `ferx_simulate()`, `ferx_predict()`, `ferx_simulate_with_uncertainty()`,
    `ferx_calc_npde()` and `ferx_predict_survival()` with a `fit` place the
    design on the fit's own levels, so a fitted theta is never read at a
    position the fit did not give it. A design level the fit never observed
    is refused, naming every such level: a block keyed on `TIME` can be
    simulated only at the fit's observation times, and a study the fit never
    saw cannot be simulated with fitted level thetas. Without a `fit`, these
    functions bind the design's own levels and use the model's initial values.
  - `ferx_save_fit()` / `ferx_load_fit()` carry `theta_levels`. A fit that
    lacks them - a `.fitrx` written by ferx-core, or one saved before this
    release - cannot drive a simulation of a level-block model; the refusal
    says so and asks for a refit.
  - `ferx_sir()` and `ferx_covariance()` run on a level-block fit, on the
    fit's own level layout: they hand `fit$theta_levels` to the engine, which
    binds the re-read data to it
    ([#463](https://github.com/FeRx-NLME/ferx-r/issues/463)). A fit without
    the bindings is refused with the same text as the predict paths, and a
    `fit$theta_levels` that no longer lays out `fit$theta` is refused naming
    both counts. SIR runs on blocks whose levels can be zero or negative
    since ferx-core #1701 (see the engine-bump entry above). Malformed
    bindings in `fit$theta_levels` (a split contrast group, a recorded `auto`
    contrast, a block the model does not declare) are refused up front, by
    the validation ferx-core's `bind_from_fit` runs
    ([#469](https://github.com/FeRx-NLME/ferx-r/issues/469)).

- **`ferx_model_from_dcm()` exports a fitted deep compartment model as a plain
  population PK model** (#344,
  [ferx-core #1331](https://github.com/FeRx-NLME/ferx-core/issues/1331)): each
  `[covariate_nn]` block becomes ordinary `[individual_parameters]` equations
  at the fitted weights, and every other theta / omega / sigma / kappa is
  written at the fit's estimate. The exported model predicts exactly what the
  fitted network does, bit for bit, and loads in a build without the `nn`
  feature, which can also run the export. `weights = "fixed_theta"` keeps each
  weight as a named `FIX` theta instead of a literal; `network_only = TRUE`
  keeps the model file's other values; `theta =` exports from a weight vector
  without a fit. A fit of a different model is refused.

- **Engine features from ferx-core `497f918b..bbda824e`** (#344):

  - **`tanh(x)` and `softplus(x)` in model expressions**
    ([ferx-core #1331](https://github.com/FeRx-NLME/ferx-core/issues/1331),
    [#2498](https://github.com/FeRx-NLME/ferx-core/pull/2498)), running the
    `[covariate_nn]` activations' own code.
  - **`method = "imp"` / `"impmap"` estimate models with inter-occasion
    variability**
    ([ferx-core #2301](https://github.com/FeRx-NLME/ferx-core/issues/2301)):
    random effects and per-occasion kappas are importance-sampled jointly.
    IOV with a `[mixture]` block is still refused under these methods.
  - **A profiled theta level block can be read through a logit link**
    ([ferx-core #2111](https://github.com/FeRx-NLME/ferx-core/issues/2111)),
    and **a theta level block and time-varying covariates can be read in a
    `[binary_model]` predictor**
    ([ferx-core #2562](https://github.com/FeRx-NLME/ferx-core/issues/2562)).
  - **Faster Laplace and AGQ fits**: predicted EBE warm starts and cheaper
    quadrature gradient sweeps
    ([ferx-core #2549](https://github.com/FeRx-NLME/ferx-core/issues/2549)).

- **Faster Laplace fits and standard errors from the ferx-core pin** (#901), most of all with
  inter-occasion variability or many random effects ([#3739](https://github.com/FeRx-NLME/ferx-core/pull/3739)).

- **Faster fits from the ferx-core pin** (#900): closed-form models, most of all with inter-occasion
  variability, linear and stiff ODE models, SDE models, and fits on many threads
  ([#3724](https://github.com/FeRx-NLME/ferx-core/pull/3724), [#3735](https://github.com/FeRx-NLME/ferx-core/pull/3735),
  [#3737](https://github.com/FeRx-NLME/ferx-core/pull/3737)). Results can differ from earlier versions in the last digits.

- **More engine features** (#898): ordered comparisons on `ID` in `[data_selection]`
  ([ferx-core #3641](https://github.com/FeRx-NLME/ferx-core/issues/3641)); the exact Hessian for the trust-region optimizer
  (`settings = list(trust_region_hessian = "exact")`, [ferx-core #3638](https://github.com/FeRx-NLME/ferx-core/issues/3638)); and the
  warning `practically_unidentifiable`, with guidance in `ferx_get_warnings()`
  ([ferx-core #3657](https://github.com/FeRx-NLME/ferx-core/issues/3657)).

## Bug fixes

- **Transit absorption in the flip-flop regime is served by the closed form**
  (ferx-core #3258). `one_cpt_transit` / `two_cpt_transit` fits, predictions and
  simulations whose elimination is at least as fast as absorption no longer go
  through the equivalent ODE model, so their results change by that model's
  integration error (about 6e-5 relative), and a twin-less transit model that
  started in flip-flop now fits instead of being refused. `E_TRANSIT_FLIP_FLOP` and
  `W_TRANSIT_FLIP_FLOP` are gone; the inverse-Gaussian codes and their guidance are
  unchanged, and the flip-flop guidance no longer suggests a `transit()` rewrite.

- `ferx_vpc()` simulates the data as the fit read them (`ferx_simulate(selection = "fit")`), so
  the records the fit's `[data_selection]` removed are no longer simulated. A model that keeps
  one compartment of a multi-compartment data file no longer gets a `W_OBS_CMT_UNREAD`
  diagnostic advising the `[data_selection]` it already has. With the same `seed` the simulated
  values change for a fit with a data selection or with an observation whose `DV` is empty,
  since those records no longer draw from the random stream (#892).

- **`ferx_bic()` no longer counts a prior's penalty in the BIC** (#889): on a
  fit with priors every variant was too high by `fit$ofv_prior`, and
  `ferx_bic(fit, "fixed")` differed from `fit$bic`. `ferx_bic()` now returns
  ferx-core's `model_selection::bic()` on the fit's bundle, which builds the BIC
  on `fit$ofv_data`. Fits without priors get the same values as before.
  Where `ferx_bic()` returned `NA` silently (a parameter tally that does not
  add up to `n_parameters`, or a needed log of a zero count) it now also
  warns, and a fit with no `.fitrx` bundle gets `NA` with a warning.

- **`fit$cor_matrix` reads a block omega or block kappa on the natural scale**
  (#876, ferx-core #3605): the engine now computes it, as NONMEM's `.cor`
  reports it, and R no longer takes the correlation of `cov_matrix`, which
  holds a block as its packed Cholesky factor. The block rows of
  `cor_matrix` change (`ferx_example("warfarin_block_omega")`:
  r(ETA_CL, ETA_V ~ ETA_CL) is 0.1556 where it was 0.0789; NONMEM's `.cor`
  reads 0.1617 at its own estimates); fits without a block are unchanged.
  `cor_matrix` is now the matrix `max_abs_correlation` is the largest
  off-diagonal of. A block omega or kappa the engine cannot put on the
  natural scale (a bundle too old to record its layout, a block that is not
  positive definite or does not fit the covariance matrix) gives
  `cor_matrix = NULL` rather than the wrong scale.

- **`max_abs_correlation` and `check_strictness(max_correlation =)` no longer
  count a block variance held on the internal guard** (#876, ferx-core
  #3605): its correlations could read |r| = 0.999 and fail the gate, or
  penalise a model in a search, for an artifact of the hold.

- **Binary, count and time-to-event rows of `fit$sdtab` carry `TAD`, `TAFD`
  and `OCC`** (#876, ferx-core #3586), by the rules of the Gaussian rows;
  they were `NaN`. `ferx_vpc(idv = "TAD")` now draws binary and count
  endpoints. A bundle the ferx command line wrote and `ferx_load_fit()`
  reads gets them too, when it holds its data.

- **After an `EVID = 3`/`4` reset that restarts `TIME`, a model reads `TIME` as
  written** (#876, ferx-core #1978): in `[odes]` (`TIME`, `T`), in a
  `[binary_model]` or `[count_model]` predictor and in an `[event_model]`
  hazard, as NONMEM's `$DES` and `$ERROR` do. They read the engine's
  shifted clock, so a crossover's second period ran on the wrong times
  (objective off NONMEM's by up to 7648). Re-run affected fits.

- **An observation between two co-timed doses sees only the first** (#876,
  ferx-core #2568), as in NONMEM, also when the first is an `ADDL` dose and
  the second `SS = 1`. Time-to-event, count and discrete-state records follow
  record order at a co-timed dose too. A tie whose records would move past an
  event within 1e-10 is refused with `E_TIE_TOO_CLOSE`, and one holding a
  compartment on/off row with `E_CMT_TOGGLE_TIE`.

- **Resets co-timed with records and doses** (#876, ferx-core #3593,
  #3595): a time-to-event, count or discrete-state record between a co-timed
  reset and a dose reads the reset state; a dose co-timed with a reset no
  longer reaches an event before the reset, nor is wiped by it, in the
  time-to-event objective and `ferx_predict_survival()`; an `EVID = 4` row
  with an empty `AMT` no longer acts as a dose; at `TIME` >= 524288 records
  on either side of a co-timed reset are no longer read as one instant.

- **Events closer together than the event-matching band** (#876, ferx-core
  #3602): a `[diffusion]` (SDE) fit read a later dose within 1e-12 of a
  record, and the zero-order duration gradient doubled the rate-off term
  when another event lay within 1e-9 of the infusion's end. Each now fires
  once.

- **The automatic VPC grid ends at the horizon exactly** (#876, ferx-core
  #2957): `ferx_vpc_tte()`, `ferx_vpc_rtte()`, `ferx_vpc_kmmc()` and
  `ferx_vpc_cif()` could put their last grid point 1 ULP past the horizon,
  or 1 ULP before an observed time at it. No other grid value changes.

- **`TAFD` and `TAD` restart with a reset that restarts `TIME`** (#876,
  ferx-core #3611, #3612): inside a period that an `EVID = 3`/`4` reset
  starts by writing `TIME` from 0 again, both clocks count only that
  period's doses, in `[odes]`, the sdtab, `[derived]` and
  `ferx_simulate_adaptive()`. Before the period's first dose `[odes]` reads
  them negative and the sdtab `TAD` reads `NaN`, as at a subject's start.
  `TAFD` in `[odes]` used to count from the subject's first dose on the
  engine's internal shifted clock, and `TAD` across the gap from period 1's
  last dose. A new warning, `W_DOSE_CLOCK_NO_DOSE`, names the subjects whose
  `TAFD`/`TAD`-reading predictions are `NaN` because their dose history has
  no dose. Fits of such data whose `[odes]` read `TAFD` or `TAD` change.

- **A model search's `max_correlation` rejection names the parameter pair
  by its natural names** (#876, ferx-core #3241): the reason copied into
  a search's step table read `CL ~ chol_eta_V_eta_CL`, the packed Cholesky
  coordinate; it now reads `(CL and eta_V ~ eta_CL)`, the names
  `fit$cov_matrix` uses.

- **A block `if` on `TIME` in `[odes]` gets the right derivatives** (#876,
  ferx-core #3514): an `if (...) { ... }` statement whose condition reads
  `TIME` or `time` (not `T`) kept the branch taken at t = 0 for the whole
  subject in the analytic derivatives. An ETA acting only in a branch that
  switched on later had a zero gradient, its EBE stayed at 0, and the
  objective was wrong without a warning; predictions were right. Re-run
  fits of such models.

- **`ferx_fit(gradient = "fd")` takes an IOV model's KAPPA columns by finite
  differences too** (#876, ferx-core #3515): on an IOV model the FOCE/FOCEI
  linearisation and the importance-sampling proposal still took those
  columns analytically, so `"fd"` did not check them, and where they were
  wrong (ferx-core #3514) the objective was too low by about a constant per
  subject. `gradient = "fd"` on an IOV model is slower, as on the ETA
  columns; `"auto"` is unchanged.

- **`ferx_vpc(stratify =)` and `ferx_contrast_vpc()` read each record's own
  data columns where a data selection drops one of two records at the same
  `ID`, `CMT` and `TIME`** (#874): output rows now find their data record, and
  the simulated replicates their observations, by `ROW` (ferx-core #3591).
  Pairing by `(CMT, ID, TIME, occurrence)` gave the kept record the dropped
  one's columns. A `ROW` is taken only where it pairs rows of the same `CMT`,
  `ID` and `TIME`; elsewhere that key pairs, as it does for a fit without
  `ROW` (from a bundle written before it). Data edited since the fit still
  pairs by key, and a record the data no longer has is still refused. The
  data file is now read as the engine reads it: a line with more fields than
  the header no longer shifts every later record, and a blank `EVID` or `MDV`
  cell counts as 0, so neither ends in a refusal that blames a data change.

- **Engine fix with ferx-core `c9730d7e..53ebf712`** (#874): Gauss-Newton's
  and the trust region's final EBE check no longer read a cold re-solve that
  lands on the optimizer's own mode, worse or better only across a kink of a
  clipped prediction, as start dependence or a basin shift; the optimizer's
  EBE is kept. A fit where such a subject masked a lower cold mode in another
  subject now reports that basin shift and is not marked converged. The
  `W_EBE_START_DEPENDENT` messages that print the cold objective say how many
  subjects were given back the optimizer's EBE
  ([ferx-core #3588](https://github.com/FeRx-NLME/ferx-core/issues/3588)).

- **`ferx_vpc(stratify =)` and `ferx_contrast_vpc()` pair each observation
  with its own data record** (#872): a stratify column, and in the contrast
  VPC each record's simulated values, now reach an observation by its
  record's compartment, subject, time and occurrence, not by row position.
  Before, a fit with a continuous and a discrete endpoint whose records
  interleave in the data was refused by both, on every endpoint; and in
  `ferx_vpc()` data whose `ID` or `TIME` header was not upper case (`id`,
  `time`), or was renamed in the model's `[data]` block, was stratified by
  position without a word, so observations could carry another record's
  stratum. The data's record columns are now read as the engine reads them
  (an absent or missing `CMT` as 1; in the contrast VPC a lower-case `evid`,
  `amt` or `mdv` now drops the doses), a `stratify` column the model's
  `[data]` block renames goes by its new name, and in `ferx_vpc()` an
  observation with no record (data edited since the fit) is refused before
  anything is simulated. `ferx_contrast_vpc()` now takes its records from the
  simulation, so a fit with a time-to-event endpoint, or `selection = "fit"`
  passed through `...`, is contrasted on the records simulated instead of
  being refused.

- **Engine fixes with ferx-core `e4456e48..c9730d7e`** (#871), with the
  earlier ones whose entries were owed:

  - A binding quadratic's root in `[odes]`, the quasi-steady-state form
    `B + sqrt(B*B + C)` and its spellings (`^0.5`, `B^2`, `- D` under the root,
    `B - S`, `-B + S`, ...), compiles in a form that does not cancel when `B`
    is large; the issue's FcRn-recycling model gives OFV 429.89 at the true
    values on `rk45` instead of 1119.23. Fits of models that write it change
    ([ferx-core #2846](https://github.com/FeRx-NLME/ferx-core/issues/2846)).
  - `W_ODE_SOLVER_ESCALATION_NOTE` names the one stiff method
    `ode_method = "auto"` escalated to (`rodas5p` at `ode_reltol <= 1e-9`,
    `rodas4` otherwise) instead of offering both, and `ferx_get_warnings()`
    says so; the ODE solver warnings name the model file's own `ode_method`
    and `ode_stiff_abort_after` when `ferx_fit(settings =)` leaves them at
    their defaults, instead of reporting `ode_method = auto` for a model that
    pins `rk45`
    ([ferx-core #3206](https://github.com/FeRx-NLME/ferx-core/issues/3206),
    [#3273](https://github.com/FeRx-NLME/ferx-core/issues/3273)).
  - A fit that records no settings (an older bundle) gets the `ode_abstol`
    `ferx_fit()` would pick for the data, instead of the unscaled `1e-6`, in
    `ferx_covariance()`, `ferx_sir()`, `ferx_simulate(etas = fit)`,
    `ferx_simulate_with_uncertainty()` and `ferx_simulate_adaptive()`;
    standard errors on small-unit `[odes]` data move by up to 8e-5
    (relative). `ferx_predict(fit =)`, `ferx_simulate(fit =)` without
    `etas`, and `etas =` given as a table such as `fit$ebe_etas` keep the
    model file's, so on such a fit `etas = fit` and `etas = fit$ebe_etas`
    can now differ. A model file's own `ode_abstol` is kept
    ([ferx-core #3579](https://github.com/FeRx-NLME/ferx-core/issues/3579)).
  - `fit$scoring_settings` records every ODE setting the fit ran at, a model
    file's pinned `ode_reltol` or `ode_method` included, where it recorded
    only the call's options; the from-fit steps that integrate at it then
    match the fit
    ([ferx-core #3565](https://github.com/FeRx-NLME/ferx-core/issues/3565)).
  - A fit whose EBE sits on a kink of a clipped prediction keeps a verified
    optimum instead of sending it to restarts that cannot lower the objective;
    a subject given its held EBE back is no longer named in warnings about the
    cold re-solve. On macOS the kicked `clipped_decay` fit converges in 95
    outer iterations instead of 342, at the same OFV
    ([ferx-core #3578](https://github.com/FeRx-NLME/ferx-core/issues/3578)).

- **`ferx_vpc()` no longer says a discrete-time Markov endpoint cannot be
  simulated** (#870). For a `type = dtmm` endpoint it now says that
  `ferx_simulate()` draws its states (`DV_SIM` on its CMT) but `ferx_vpc()`
  has no VPC for it yet; only a `type = ctmm` endpoint is still refused as one
  ferx cannot simulate. `?ferx_vpc` says the same.

- **`ferx_model_inspect()` on a model the engine cannot parse no longer lists
  `~ 0 FIX` placeholder etas the engine removes** (#860): its fallback reader
  now drops them as the engine does, including every eta of an
  all-placeholder model under a FOCE, FOCEI or Laplace method (ferx-core
  #3150, #3201, #3381).

- **`ferx_covariance(fit, mu_referencing =)` and `ferx_sir(fit, sir_* =)` on a
  fit that records no settings keep the model file's ODE tolerances** (#858,
  ferx-core#3579): the argument goes to the engine as an option instead of into
  a synthesised default record, whose `ode_abstol = 1e-6` overrode the file's,
  so the same fit no longer scores differently with and without the argument.

- **A newer bundle's settings record keeps every setting this ferx knows.**
  When a `.fitrx` from a newer ferx-core has a `scoring_settings` or
  `sir.settings` record naming a setting this ferx does not know,
  `ferx_load_fit()` now drops only that setting, not the whole record: `fit$scoring_settings` / `fit$sir_settings`
  keep the rest (`inner_tol`, `inner_maxiter`, the ODE tolerances, ...), and
  the post-hoc steps that read the record re-score under it. The
  `ferx_settings_record_dropped_warning` names exactly the settings left out
  ([#857](https://github.com/FeRx-NLME/ferx-r/issues/857)).

- `ferx_calc_npde()` scores a fit under the `bloq_method` it was fitted with.
  A fit made with `ferx_fit(..., bloq_method = "m3")` of a model file that does
  not state m3 had its censored rows scored as ordinary observations, so its
  subjects with a censored row got an NPDE and no `W_NPDE_CENSORED_SUBJECTS`
  warning, unlike the same fit with `npde_nsim > 0` (#855).

- **Steps that start from a fit integrate at the fit's ODE tolerances** (#853):
  `ferx_predict()`, `ferx_predict_survival()`, `ferx_simulate()` (and so
  `ferx_vpc()`), `ferx_simulate_with_uncertainty()`, `ferx_simulate_adaptive()`,
  `ferx_vpc_tte()`, `ferx_vpc_kmmc()`, `ferx_vpc_cif()` and `ferx_calc_npde()`
  given `fit =` now use the `ode_reltol`, `ode_abstol`, `ode_max_steps`,
  `ode_method`, `ode_stiff_abort_after` and `ode_auto_switch` in
  `fit$scoring_settings`, not the model file's. Before, a tolerance passed through
  `ferx_fit(settings =)`, or the data-scaled default `ode_abstol`, was dropped
  after the fit: on a x1e-4-unit fixture, `ferx_predict()` PRED differed from the
  fit's own PRED by 25 % and `ferx_simulate(etas = )` IPRED from its IPRED by
  48 %. The fit's settings also win over the ODE settings of a `model =` override
  (as with `ferx_simulate_adaptive()`, whose model carries `[adaptive_dosing]`),
  like the fit's estimates do. A fit that records no scoring settings (an older
  bundle) runs at the model file's, as before.

- `ferx_apply_selection()`, `fit$eta_cov` and `ferx_contrast_vpc()` read a
  `[data]` remap source from the column the fit reads. They re-read the CSV
  and renamed the first header matching the source in any case, so over
  headers `bW,Bw` the map `WT = Bw` renamed `bW` while the fit read `Bw`.
  They now ask the engine which header a source reads (ferx-core's
  `columns::column_match`), and a source two headers match only by case is
  refused with `E_DATA_AMBIGUOUS_COLUMN`, as in `ferx_fit()`. The
  `[data_selection]` column lookup goes through the same engine call instead of
  an R copy of the rule. `ferx_apply_selection()` also reads `ID`, `TIME`,
  `EVID` and the other record columns by the engine's record-column rule, so
  a dataset with two of them spelt in different cases (`TIME,time`) is
  refused with `E_DATA_AMBIGUOUS_RECORD_COLUMN`, as `ferx_fit()` refuses it,
  instead of previewed on whichever came first. A fit saved with a `[data]`
  map that its data now makes ambiguous still loads; `fit$eta_cov` then
  reads the raw headers (#851).

- **Engine fixes from ferx-core `0081e525..4acde317`** (#851):

  - A `max`, `min` or `if` on a state in `[odes]` no longer sends the fit to
    finite-difference gradients (`W_PLAN_FD_FALLBACK`): such fits run about
    14x faster and can reach a better optimum; the objective at given
    parameters is unchanged
    ([ferx-core #3350](https://github.com/FeRx-NLME/ferx-core/issues/3350)).
  - The FOCEI gradient is exact for an `[odes]` right-hand side with a kink
    (`min`, `max`, or an `if` whose arms meet) that depends on a parameter; it
    missed a jump there that could stop a fit short. A FOCE/FOCEI fit whose
    line search fails now reports whether the objective jumps at the final
    estimates, and for how many subjects
    ([ferx-core #2713](https://github.com/FeRx-NLME/ferx-core/issues/2713)).
  - `ferx_model_to_frem(covariates = "WT")` over a data column `wt` reads it;
    before, every value read as missing. A categorical covariate spelt
    otherwise than its column (`race` over `RACE`) is now expanded into
    indicators instead of modelled as continuous, which changes that fit
    ([ferx-core #3533](https://github.com/FeRx-NLME/ferx-core/issues/3533)).
  - Bayes mixes when a log mu-referenced typical value is left to the random
    walk (a model with only some ETAs mu-referenced, say): it now moves jointly
    with its ETAs
    ([ferx-core #1716](https://github.com/FeRx-NLME/ferx-core/issues/1716)).
  - Two record-column headers spelt identically (`ID,ID`) are still refused
    with `E_DATA_AMBIGUOUS_RECORD_COLUMN`, but the message no longer calls them
    a case difference
    ([ferx-core #3548](https://github.com/FeRx-NLME/ferx-core/issues/3548)).

- **Engine fixes from ferx-core `37d3bbb..0081e525`** (#847):

  - An ODE model with IOV no longer holds every subject's `kappa` at the last
    cold solve's estimate, which cost 1.6-2.6x the fit time and sometimes a
    worse endpoint
    ([ferx-core #3386](https://github.com/FeRx-NLME/ferx-core/issues/3386)).
  - A reset (`EVID` 3 or 4) at the same `TIME` as the record before it stays
    at that `TIME`, after the tied records, as in NONMEM; before, it and every
    later row of the subject moved past a running infusion's end or an `ADDL`
    train's last dose. `W_ADAPTIVE_DECISION_BEFORE_MOVED_RESET` is gone
    ([ferx-core #3470](https://github.com/FeRx-NLME/ferx-core/issues/3470)).
  - A `[data_selection]` condition on a dataset with two columns spelt alike
    (`BW`, `bw`) reads the header spelt as written, always the same one; two
    headers matching only by case (`Bw` and `bW` for `BW`) are refused with
    `E_FILTER_AMBIGUOUS_COLUMN`
    ([ferx-core #3493](https://github.com/FeRx-NLME/ferx-core/issues/3493)).
  - A `[count_model]` or `[binary_model]` predictor that reads a PK state is
    refused when the model is parsed, with `E_ENDPOINT_READS_STATE`, so
    `ferx_check()`, `ferx_fit()`, `ferx_simulate()` and `ferx_predict()`
    agree
    ([ferx-core #3165](https://github.com/FeRx-NLME/ferx-core/issues/3165)).
  - `correlation cs(RHO) by ID` next to a subject-level additive eta, under a
    plain additive error, is refused with
    `E_RESIDUAL_CORRELATION_CONFOUNDED_ETA`: the two are the same covariance.
    Less plain cases warn with `W_RESIDUAL_CORRELATION_CONFOUNDED_ETA` or
    `W_RESIDUAL_CORRELATION_PARTLY_CONFOUNDED_ETA`
    ([ferx-core #2928](https://github.com/FeRx-NLME/ferx-core/issues/2928)).

- **`ferx_apply_selection()` reads a covariate column as the fit does** (#846):
  the header spelt as written, else the single header the condition's column
  is the all-upper- or all-lower-case spelling of. With `BW` and `bw` headers
  it used to read whichever came first for both, and `Bw` read `BW`, so the
  preview could select other records than `ferx_fit()`. Two headers matching
  only by case are now an error naming `E_FILTER_AMBIGUOUS_COLUMN`, and a
  missing covariate column warns as `W_FILTER_COLUMN_ABSENT`, naming it as
  written. Standard columns (`TIME`, `DV`, `CMT`, ...) stay case-insensitive,
  and one the data does not have now reads the engine's default (`SS`, `MDV`,
  `CENS` 0, `CMT` 1, `EVID` from `AMT`), where the preview used to match
  nothing: with no `SS` column, `ignore = "SS == 0"` removed every record from
  the fit but none from the preview.

- **Engine fixes from ferx-core `3d00be04..37d3bbb`** (#843):

  - A `[data_selection]` rule that removes every subject is refused with
    `E_NO_SCORED_OBSERVATIONS`, which names the filter, instead of an
    unrelated covariate-column error
    ([ferx-core #3190](https://github.com/FeRx-NLME/ferx-core/issues/3190)).
  - `ln` in `[odes]` no longer sends subjects to finite differences (a
    hand-coded transit input `ln(KTR * TAD)` took 32 s instead of 0.3 s, at
    the same OFV)
    ([ferx-core #3193](https://github.com/FeRx-NLME/ferx-core/issues/3193)).
  - An individual parameter named like a block keyword (`PK`, `ODE`, `D`,
    `Y`, ...) no longer gives `omega_param_corr` the wrong sign
    ([ferx-core #3283](https://github.com/FeRx-NLME/ferx-core/issues/3283)).
  - A SAEM fit with `saem_ofv = "imp"` no longer warns that `imp_seed`,
    `imp_proposal_df`, `imp_low_ess_threshold` or `imp_adapt_passes` will be
    ignored ([ferx-core #3318](https://github.com/FeRx-NLME/ferx-core/issues/3318)).

- **`TAD` follows record order at a same-`TIME` dose tie** (#842,
  [ferx-core #3422](https://github.com/FeRx-NLME/ferx-core/issues/3422)): in
  `fit$sdtab` and `[derived]`, a sample listed before its co-timed dose reads
  the time since the previous dose, the history its `PRED` comes from, instead
  of `-1.4e-14` (or `II` for an `SS=1` dose); a sample before the first dose
  reads `NaN`, and no `TAD` is negative. The `[error_model]` `TAD` and
  `ferx_ruvsearch()`'s `TAD` cuts now match Pharmpy at such ties, so a fit
  whose error model reads `TAD` can move on such data, and so can simulated
  residuals. The `[derived]` idiom `min(IPRED, TAD < 1e-10)` finds a dose-time
  sample only when the dose record comes first; filter on `TIME` instead, or
  read a trough per dosing window off the model with
  `min(IPRED, window = 24, anchor = 0, step = 0.1)`. The `warfarin_derived`
  example's `CTROUGH` used the idiom and was `NaN` on its data; it is now
  `min(IPRED, TIME > 12)`, as in ferx-core's copy. `?ferx_vpc` no longer says
  a pre-dose sample at a dose time reads `TAD` 0.

- **Engine fixes with ferx-core `6e293d6f..3d00be04`** (#842):

  - An `[output]` or `[derived]` name reads the column spelt as written when
    two differ only in case (`WT` and `wt`, `CL` and `cl`); before, either
    could win, differing between rows and runs
    ([ferx-core #3474](https://github.com/FeRx-NLME/ferx-core/issues/3474),
    [#3476](https://github.com/FeRx-NLME/ferx-core/issues/3476)).
  - A time-varying column read only by `[derived]` or echoed only by
    `[output]` reads each row's value, not the subject's first value on every
    row; fit numbers are unchanged
    ([ferx-core #3456](https://github.com/FeRx-NLME/ferx-core/issues/3456)).
  - `compartments[i]` in `[derived]` always reads compartment `i`, never a
    column spelt `__cmt_<i>`
    ([ferx-core #3465](https://github.com/FeRx-NLME/ferx-core/issues/3465)).
  - An `EVID=3`/`4` reset inside a running infusion or `ADDL` train stays at
    its written `TIME`, stops the infusion and cancels the later `ADDL` doses,
    as NONMEM does; it used to be moved past the dose's end, with every later
    row of the subject
    ([ferx-core #1609](https://github.com/FeRx-NLME/ferx-core/issues/1609)).
  - A mu-referenced hazard written directly in an endpoint block
    (`[event_model]`, `[binary_model]`, `[count_model]`, `[markov_model]`) is
    detected, so SAEM and IMP give its theta the closed-form shift and SAEM no
    longer warns; SAEM estimates on such event-only models can move
    ([ferx-core #3306](https://github.com/FeRx-NLME/ferx-core/issues/3306)).
  - A search resumed with `resume = TRUE` (`ferx_modelsearch()`,
    `ferx_covsearch()`, ...) refits a candidate whose cached fit is gone, instead of ranking it on the criterion
    its journal recorded
    ([ferx-core #3421](https://github.com/FeRx-NLME/ferx-core/issues/3421)).
  - `ferx_load_fit()` reloads an IOV, nested-level or conditional-distribution
    fit whose subject ID names two subjects; it refused it as corrupt
    ([ferx-core #3469](https://github.com/FeRx-NLME/ferx-core/issues/3469)).

- **Engine fixes already in the ferx-core pin, not listed before** (#842):

  - An analytical model's `[initial_conditions]` baseline is laid down again at
    an `EVID=3`/`4` reset, so an `EVID=4` first dose no longer loses it
    ([ferx-core #3140](https://github.com/FeRx-NLME/ferx-core/issues/3140)).
  - `obs_scale = <expr>` is evaluated per observation, so a time-varying
    covariate on `V` no longer divides every observation by the baseline `V`;
    this also reaches the signal an adaptive monitor without `observe` hands
    its controller
    ([ferx-core #3248](https://github.com/FeRx-NLME/ferx-core/issues/3248)).
  - `omega_param_corr` and `omega_iov_param_corr` have the right sign for a
    negated ETA (`exp(-ETA)`, `TV / exp(ETA)`) and a negative typical value; an
    ETA entering with both signs falls back to the eta-level value with a
    warning, and that fallback warning names each ETA's actual scale
    ([ferx-core #3262](https://github.com/FeRx-NLME/ferx-core/issues/3262),
    [#3249](https://github.com/FeRx-NLME/ferx-core/issues/3249)).
  - `method = "gn_hybrid"` with `maxiter = 0` evaluates the objective instead
    of fitting
    ([ferx-core #3261](https://github.com/FeRx-NLME/ferx-core/issues/3261)).
  - A dosed IOV subject with no observations keeps exact derivatives and gets a
    kappa of 0 for each of its occasions in `fit$ebe_kappas`
    ([ferx-core #3233](https://github.com/FeRx-NLME/ferx-core/issues/3233)).
  - Starting a fit from a fit's own estimate on a declared bound is no longer
    refused with `E_THETA_INIT_OUTSIDE_BOUNDS`
    ([ferx-core #2896](https://github.com/FeRx-NLME/ferx-core/issues/2896)).
  - An analytical or compartment-free model whose `y[CMT=N]` entries miss an
    observed compartment is refused with `E_PER_CMT_SCALING` instead of
    fitting to `NaN`
    ([ferx-core #1457](https://github.com/FeRx-NLME/ferx-core/issues/1457)).
  - `W_FILTER_COLUMN_ABSENT` names the missing columns per key (`ignore`,
    `accept`)
    ([ferx-core #1492](https://github.com/FeRx-NLME/ferx-core/issues/1492)),
    and `E_ENDPOINT_TV_COVARIATE` names a theta level block instead of
    `__level_<NAME>` and says how to re-key it
    ([ferx-core #2592](https://github.com/FeRx-NLME/ferx-core/issues/2592)).

- **Engine fixes with ferx-core `805fae4b..6e293d6f`** (#839):

  - `print()` shows an additive ETA's spread as a range,
    `+/-1 SD = [TVV - SD, TVV + SD] at TVV = ...`, instead of a CV% that grew
    without limit for a theta at or near 0; a location theta such as
    `TVE0(0, -50, 50)` now shows one too
    ([ferx-core #3250](https://github.com/FeRx-NLME/ferx-core/issues/3250)).
  - A sigma scaled per observation (a `weight =`, a magnitude expression or a
    `power(...)` exponent) no longer prints a CV%, which held only at magnitude
    1; the new `fit$sigma_magnitude` says which sigma is scaled
    ([ferx-core #3251](https://github.com/FeRx-NLME/ferx-core/issues/3251)).
  - A model search that ranks on BIC (the default criterion) no longer ranks
    candidates with parameter priors partly on their prior penalties.
    `fit$bic` is unchanged (it never included the penalty); `ferx_bic()` still
    adds its penalty to `fit$ofv`, the penalized total, until it follows core
    ([ferx-core #3399](https://github.com/FeRx-NLME/ferx-core/issues/3399)).
  - `[derived]` `integral()` of `IPRED` / `PRED` reads the model between
    records instead of the nearest observation, and `max`, `min`, `tmax` take
    `step=` and a window (`integral()` takes `obs = true`); closed-form transit
    and inverse-Gaussian absorption compute such columns exactly
    ([ferx-core #3423](https://github.com/FeRx-NLME/ferx-core/issues/3423),
    [#3440](https://github.com/FeRx-NLME/ferx-core/issues/3440)).
  - A seeded `[covariate_model]` clause (`ferx_update_model()`) carries over to
    data with other bounds or categorical levels
    ([ferx-core #3228](https://github.com/FeRx-NLME/ferx-core/issues/3228)); an
    unparseable model file is named in the error
    ([ferx-core #3227](https://github.com/FeRx-NLME/ferx-core/issues/3227)); a
    fit whose plateau check rejects its stop says why
    ([ferx-core #2194](https://github.com/FeRx-NLME/ferx-core/issues/2194)).
  - ODE fits: `EVID=2` rows that change nothing no longer restart the
    integrator
    ([ferx-core #2764](https://github.com/FeRx-NLME/ferx-core/issues/2764)); a
    warm-started inner search completes a small move of its mode
    ([ferx-core #3282](https://github.com/FeRx-NLME/ferx-core/issues/3282));
    faster exact gradients with time-varying parameters and on the
    matrix-exponential path
    ([ferx-core #3356](https://github.com/FeRx-NLME/ferx-core/issues/3356),
    [#3003](https://github.com/FeRx-NLME/ferx-core/issues/3003)).
  - An `ADDL`-implied dose whose lag variable is read elsewhere in the same
    `d/dt` line reads that use at its own record, as NONMEM does
    ([ferx-core #2873](https://github.com/FeRx-NLME/ferx-core/issues/2873)).

- **`fit$ebe_kappas$OCC` names the occasion each kappa belongs to** (#836,
  ferx-core #3424): it is now the engine's label. It used to be rebuilt from
  the observation occasions, so a subject with an occasion that has no
  observations (a dose-only one) got wrong labels on its kappa rows, one of
  them a duplicate. On a fit saved before the engine recorded the labels,
  `OCC` keeps the observation-occasion labels the fit's data gives and is
  `NA` for any other occasion (on every row when the bundle holds no data),
  rather than a guessed label.

- **The refusal of `method = "sir"` without kept SIR draws now says which case
  it is** (#834): "SIR has not run on this fit" when the fit has no SIR, and
  "SIR did not keep its draws" only when SIR ran without
  `sir_keep_samples = TRUE`. `?ferx_sir` and `?ferx_fit` now name
  `ferx_simulate_adaptive(uncertainty = list(method = "sir"))` alongside
  `ferx_simulate_with_uncertainty()` as a consumer of the kept draws.

- `ferx_vpc()` hands a censored observation (`CENS = 1` / `-1`) to `vpc::vpc()`
  as a value past the limit instead of `NA`. `vpc` 1.3.5 and later remove a
  missing value instead of counting it as censored, which left the observed
  percentiles too high next to the simulated band. A prediction-corrected VPC
  with a quantification limit is now refused only with `vpc` older than 1.2.9,
  which fails on it; later versions draw it (#824).

- `ferx_check_init(method = "saem")` now runs a short pilot: its `maxiter`
  (default 20) is split between `n_exploration` and `n_convergence`. SAEM
  does not cap its iterations with `maxiter`, so the pilot used to run the
  default 150 + 250 iterations (#823).

- **`ferx_update_model()` writes the fitted `[covariate_model]` coefficients**
  (#821): each coefficient with no `theta` line of its own goes into its
  relation's `=>` clause as `NAME(estimate)`. Before, none was written, so a
  refit from the file restarted every coefficient at its form's default
  instead of at the fit's optimum. A relation with a symbolic centre
  (`center = median`) is centred on the fit's own statistics; on a fit saved
  without them its coefficients are left as written, with a warning.

- **`omega_param_corr` / `omega_iov_param_corr` follow each ETA's type**
  (#809, ferx-core #3256): ferx-core 45e6904, the pin since #807, chooses the
  parameter-level correlation from the ETA types in `eta_param_types` /
  `kappa_param_types` instead of the single-theta mu-reference flag. Log-normal x
  log-normal uses the bivariate log-normal formula, log-normal (i) x additive (j)
  `omega_ij / sqrt(omega_jj * (exp(omega_ii) - 1))`, additive x additive the
  eta-level value, and any pair with a logit, logit_probability, custom or
  unknown type the eta-level value with a warning. Values move for log-normal
  ETAs whose typical value is covariate-scaled, a log-theta or in a conditional,
  and for an ETA sharing one `exp` with a kappa. `?ferx_fit` now describes this
  rule, and says that `eta_log_transformed` is `TRUE` only for a single-theta
  log mu-reference, not for every log-normal ETA.

- **`print()` shows the engine's CV% for an additive ETA and a log-scale
  sigma** (#807, [ferx-core #3236](https://github.com/FeRx-NLME/ferx-core/issues/3236)).
  An additive ETA's `CV% = ... at NAME = theta` is printed only when that
  theta is declared non-negative; a location theta such as `TVE0(0, -50, 50)`
  prints the SD alone. Under log-transform-both-sides, a log-scale sigma
  (`log(DV) ~ additive(S)`, the proportional sigma of `log_combined`) prints
  the exact CV% `sqrt(exp(sigma^2) - 1) * 100` (53.3 at sigma = 0.5), not
  `sigma * 100` or no CV% at all. The SIGMA rows now come from ferx-core's
  formatter, and the fit carries the new `theta_lower` and `sigma_log_scale`
  fields. The engine pin moves to ferx-core `45e69040`.

- **`ferx_apply_selection(model = )` now applies the model's `[data_selection]`
  block** (#794): its `ignore`, `accept` and `ignore_subjects` clauses are
  applied first, then the call's, so the preview keeps the records
  `ferx_fit(model, data)` keeps and its `exclusions` match `fit$exclusions`,
  fired rules in the engine's order and listed subjects included. Before, only
  the model's `[data]` column map was read. Fitting such a `ferx_data` with the
  same model no longer lists the model's own clauses as call-time settings in
  `fit$call_settings`. A selection replayed from a fit that used `ignore_ids`
  (`ferx_apply_selection(fit)`) can now be fitted; it used to fail with
  `malformed filter expression 'ignore_subjects: ...'`. Subject IDs are
  matched and reported as the CSV spells them, padding trimmed, as the
  engine does: an ID
  `02` is no longer read as `2`, which made the preview and the replay miss
  `ignore_ids = "02"`.

- **An endpoint-only model no longer prints a PK structure it does not have**
  (#790): a binary, count, Markov or TTE model with no `[structural_model]`
  printed `Structural: 1-cpt IV`, `Residual: per-CMT ()`, an empty SIGMA
  section and `Obs: 0`. It now prints `Structural: none (<endpoints>)`, e.g.
  `none (markov_model ctmm)`, no Residual line or SIGMA section, and counts
  every scored record as `Obs`, as do `fit$n_obs`, `summary(fit)$n_obs` and
  the estimation log, which said "0 observations" (ferx-core #3232);
  `model_structure$model_type` says the same and `model_structure$residual` is
  absent. `ferx_calc_npde()` on a Markov fit now says NPDE is not available for
  its endpoints instead of asking for a refit.

- **SIR intervals are type-7 percentiles** (#790, ferx-core #1864): the
  `sir_ci_*` bounds are now `quantile(draws, c(0.025, 0.975), type = 7)`, R's
  default, of the kept draws, so they can be recomputed from
  `fit$sir_resamples`. They used an asymmetric nearest-rank rule, so a bound moves,
  most with few kept draws.

- **A function called `data.frame` in your global environment no longer breaks
  ferx** (#780): `ferx_predict()` (with or without `fit =`),
  `ferx_predict_survival()`, `ferx_simulate_adaptive()` and `ferx_calc_npde()`
  (including its time-to-event scores) used to stop with a Rust panic that
  printed the whole result table. They now return the same tables as before,
  whatever `data.frame` means in the global environment.

- **Engine fixes with ferx-core `a8f5f056..13e6c8bf`** (#777):

  - A closed-form fit with an `SS=1` dose whose lag is longer than `II` gets
    the right gradient, and its compartment states (`[derived]` columns) follow
    the predictions; a one-compartment IV fit with a lag of 15 at `II = 12`
    used to stay at its initial estimates
    ([ferx-core #1353](https://github.com/FeRx-NLME/ferx-core/issues/1353),
    [#3028](https://github.com/FeRx-NLME/ferx-core/issues/3028)).
  - A trough listed before a co-timed dose reads pre-dose on an ODE model when
    a lag arrival lands one ulp below the dose
    ([ferx-core #2534](https://github.com/FeRx-NLME/ferx-core/issues/2534)).
  - `sqrt` in `[odes]` no longer sends subjects to finite differences (a QSS
    TMDD fit: 6.8x faster, same OFV)
    ([ferx-core #3002](https://github.com/FeRx-NLME/ferx-core/issues/3002)).
  - A `[data_selection]` rule that excludes one record no longer drops a whole
    binary, time-to-event or count subject
    ([ferx-core #3148](https://github.com/FeRx-NLME/ferx-core/issues/3148)).
  - Finite differences on a small theta (a covariate or Hill exponent declared
    near 0) are resolved in the AGQ / Laplace score and the profiled covariance
    step too, so such a profiled step no longer fails as not positive definite
    ([ferx-core #2678](https://github.com/FeRx-NLME/ferx-core/issues/2678)).
  - `covariance_method = "s"` says why `S` is singular: the parameters whose
    score is zero or collinear, or the rank on a design with fewer subjects
    than free parameters, and advises `"r"` / `"rsr"` only for the design
    case; `ferx_get_warnings()` follows it
    ([ferx-core #1780](https://github.com/FeRx-NLME/ferx-core/issues/1780)).
  - An unconverged `method = "gn"` fit on fewer subjects than free parameters
    says why it stalled and points to `method = "gn_hybrid"`, and
    `ferx_get_warnings()` no longer suggests other initial values or more
    starts for it
    ([ferx-core #2438](https://github.com/FeRx-NLME/ferx-core/issues/2438)).
  - `[error_model]` refusals name what the model file says: a `weight =` that
    reads `IPRED` is reported as a `weight =` expression, and a
    `[structural_model]` name in a magnitude as a prediction-side name, not as
    an undeclared covariate
    ([ferx-core #3121](https://github.com/FeRx-NLME/ferx-core/issues/3121)).
  - The `ode_method = "auto"` escalation note no longer offers `rk45` as an
    equal choice, and neither does `ferx_get_warnings()`: name a stiff method
    (`rodas5p`, `rodas4`) to skip the stiffness probe
    ([ferx-core #3154](https://github.com/FeRx-NLME/ferx-core/issues/3154),
    #775).
  - An ODE inner solve whose mode ties a neighbouring point keeps the mode's
    predictions
    ([ferx-core #3042](https://github.com/FeRx-NLME/ferx-core/issues/3042)); a
    cancelled fit returns promptly during a reconverged finite-difference
    gradient
    ([ferx-core #2776](https://github.com/FeRx-NLME/ferx-core/issues/2776)); a
    Laplace fit reports its stage optimizer and gradient route
    ([ferx-core #3123](https://github.com/FeRx-NLME/ferx-core/issues/3123)).
  - Faster, with the same estimates: IOV subjects whose random effects stay at
    zero and profiled subjects with a zero mode are not re-scanned
    ([ferx-core #2900](https://github.com/FeRx-NLME/ferx-core/issues/2900),
    [#2899](https://github.com/FeRx-NLME/ferx-core/issues/2899)); FOCE with many
    observations per subject past the Woodbury gate (100 infusions per subject:
    52 s to 4.9 s)
    ([ferx-core #2988](https://github.com/FeRx-NLME/ferx-core/issues/2988)); the
    IOV EBE search scores value and gradient in one pass
    ([ferx-core #3088](https://github.com/FeRx-NLME/ferx-core/issues/3088)).

- **`ferx_sim_parameters()` column names are unique** (#764): a random
  effect, individual parameter or `[derived]` column spelled like a key
  (`DRAW`, `SIM`, `ID`) or a kappa column (`KAPPA_CL_1`) no longer gives a
  second column of that name - it gets a `make.unique()`-style suffix
  (`<name>.1`), the key or kappa column keeps its name, and
  `attr(, "varying")` names the renamed column. Before,
  `merge(sim, params, by = c("DRAW", "SIM", "ID"))` could join on the
  model's column instead of the key, and `params$KAPPA_CL_1` could return an
  eta. Likewise an individual parameter named `ID` is `ID.1` in
  `fit$individual_estimates`, so its `ID` column is always the subject.

- **`ferx_get_warnings()` reads a loaded fit's own structured warnings** (#760):
  a fit read back with `ferx_load_fit()` already carries the
  `warnings_structured` table and `details` payloads it was saved with, so the
  R layer no longer re-classifies its flat warning strings or merges them into
  the table. A round trip now gives an `identical()` table and
  `ferx_get_warnings()` output, which the tests pin.

- **Engine fixes and new warnings with ferx-core `a959f4b6..4f3ce9b4`** (#753):

  - An evaluation-only fit (`maxiter = 0`) now warns
    `W_THETA_INIT_OUTSIDE_BOUNDS` when a theta starts outside its own declared
    bounds, naming the bound and the value the OFV was scored at; it used to
    clamp silently. `gn_hybrid` and `vi` at `maxiter = 0` get the start checks
    every searching method gets
    ([ferx-core #2865](https://github.com/FeRx-NLME/ferx-core/issues/2865)).
  - The positive Durbin-Watson warning on a model whose occasions follow one
    another in time now suggests `correlation ar1(RHO) by ID`, a line whose
    block is the whole subject, instead of a line `by` the occasion column,
    which cannot correlate rows across occasions; a second warning reports
    autocorrelation between consecutive blocks
    ([ferx-core #2858](https://github.com/FeRx-NLME/ferx-core/issues/2858)).
  - A `[mixture]` fit that ends with two classes merged or a class empty warns
    `W_MIXTURE_MERGED_CLASSES`
    ([ferx-core #2907](https://github.com/FeRx-NLME/ferx-core/issues/2907)), and
    a theta used only in a mixing expression no longer draws `W_UNUSED_PARAM`
    ([ferx-core #2766](https://github.com/FeRx-NLME/ferx-core/issues/2766)).
  - Adaptive dosing: a run with `round_to` warns `W_ADAPTIVE_STEP_ABSORBED`
    when the dose grid absorbs the smallest `increase N%` at a dose a subject
    can be at, so that rule cannot raise the dose
    ([ferx-core #2810](https://github.com/FeRx-NLME/ferx-core/issues/2810)). A
    run under a time-varying covariate or IOV no longer fails with
    `frozen-schedule replay verification failed` on a compartment off row
    inside an `ADDL` train
    ([ferx-core #2811](https://github.com/FeRx-NLME/ferx-core/issues/2811)).
  - An `ADDL`-implied dose takes a route's own lag from the row that carried
    `ADDL`, as NONMEM does; with a covariate in the lag that changed along the
    train it used to arrive at the wrong time
    ([ferx-core #2367](https://github.com/FeRx-NLME/ferx-core/issues/2367)).
  - `ode_method = "auto"` no longer switches a stiff segment back to `rk45`
    mid-way
    ([ferx-core #2845](https://github.com/FeRx-NLME/ferx-core/issues/2845)), and
    `sqrt()` at a zero argument has a zero derivative on every gradient path
    instead of sending the subject to finite differences
    ([ferx-core #2892](https://github.com/FeRx-NLME/ferx-core/issues/2892)).
  - An `[error_model]` with `iiv_on_ruv` after a covariate-selected
    `if/else` parses again
    ([ferx-core #2912](https://github.com/FeRx-NLME/ferx-core/issues/2912)).
  - `[data] path` is optional, so a model whose data is always passed as
    `data =` parses and can be copied away from its dataset
    ([ferx-core #2914](https://github.com/FeRx-NLME/ferx-core/issues/2914)).
  - Faster fits: subjects with an exactly-zero EBE no longer rerun the cold
    inner multi-start
    ([ferx-core #2688](https://github.com/FeRx-NLME/ferx-core/issues/2688)), a
    trial the EBE guard is certain to reject stops solving subjects
    ([ferx-core #2709](https://github.com/FeRx-NLME/ferx-core/issues/2709)),
    linear ODE models with idle states skip them in the matrix exponential
    ([ferx-core #2760](https://github.com/FeRx-NLME/ferx-core/issues/2760)),
    closed-form event walks no longer rescan the dose list
    ([ferx-core #2754](https://github.com/FeRx-NLME/ferx-core/issues/2754)),
    `sqrt` in `[odes]` compiles to native code
    ([ferx-core #2844](https://github.com/FeRx-NLME/ferx-core/issues/2844)), and
    one mixture subject outside the analytic gradient no longer sends the whole
    gradient to finite differences
    ([ferx-core #2906](https://github.com/FeRx-NLME/ferx-core/issues/2906)),
    which that subject now reports with the "could not be given the exact
    analytic outer gradient" warning. The linear-ODE change (#2760) and the
    mixture change (#2906) alter the gradient a fit follows, so a fit they
    touch can reach the same optimum by a different path and stop at slightly
    different values, within the optimizer's tolerance; the others leave
    estimates and OFVs unchanged.

- **An explicit `optimizer = "bobyqa"` on a `[mixture]` model no longer warns
  that it "was replaced by BOBYQA"** (#741,
  [ferx-core #2852](https://github.com/FeRx-NLME/ferx-core/issues/2852)).
  BOBYQA is an optimizer the mixture path runs, so the request was honoured
  all along and only the warning was wrong. An explicit `trust_region` still
  runs under the optimizer `"auto"` resolves to on a mixture and still says
  so, now naming it as a model file spells it (`trust_region`, not `TrustRegion`).

- **`inst/examples/ex_warfarin_sir.R` runs again** (#741). It asked for
  `sir = TRUE` on `warfarin_iov`, whose model file sets `covariance = false`,
  and stopped with an error; the call now passes `covariance = TRUE`, the step
  SIR takes its proposal from.

- **`gn_lambda` is deprecated: setting it now warns** (#740, ferx-core #1841,
  #2828). It never had an effect: Gauss-Newton has used a trust region, not
  Levenberg-Marquardt damping, since ferx 0.1.0. The setting is still
  accepted, on every method, with a warning; the next minor release rejects
  it. `?ferx_fit` marks it deprecated, `ex_optimizer_tuning.R` no longer
  sets it, and the Gauss-Newton trace now says what its `lm_lambda` column holds, the trust
  radius: `?ferx_trace` describes it, `plot()` of a GN fit labels the panel
  "Trust radius", and the run-log iteration table heads it `TR_RADIUS`. The
  trace column keeps the name `lm_lambda`.

- **A `[mixture]` per-class override collapsed onto the internal guard is held**
  (#739): an `omega(k)` / `sigma(k)` override that collapses onto the internal
  lower guard is now held at the floor like a FIX parameter and listed in
  `fit$held_at_bound`, labelled `<base> (class <k>)` as in `cov_matrix`, with
  its class in the new `class` column (`NA` for a base parameter). The base
  parameter keeps its own SE, uncertainty draws hold the override at its
  value, and the other SEs and SIR intervals equal a fit with the override FIX
  ([ferx-core #2809](https://github.com/FeRx-NLME/ferx-core/issues/2809)).

- SIR and the profiled `covariance_method = "s"` step now hold a parameter
  collapsed onto the internal guard as FIX, so their intervals and SEs equal
  the same fit with it fixed (#739,
  [ferx-core #2816](https://github.com/FeRx-NLME/ferx-core/issues/2816)).

- **Engine fixes from ferx-core `3cd15863..7c63c7a5`** (#737):

  - **The positive Durbin-Watson warning on a compartment-free model** (an MBMA
    or other algebraic `[structural_model]`) no longer recommends a transit
    absorption model, an extra compartment or IOV on ka/F, none of which such a
    model has. It names a `correlation ar1(RHO) by ...` line instead, and
    `ferx_get_warnings()` no longer appends the compartment advice under it
    ([ferx-core #2798](https://github.com/FeRx-NLME/ferx-core/issues/2798)).
  - An M3-censored row whose limit is astronomically far on the certain side
    (an LLOQ of `1e300` on a `CENS=1` row) no longer sends the objective to the
    divergence sentinel. The row now scores as the certain observation it is
    ([ferx-core #2762](https://github.com/FeRx-NLME/ferx-core/issues/2762),
    [#2772](https://github.com/FeRx-NLME/ferx-core/issues/2772)).
  - The analytic inverse-Gaussian absorption (`one_cpt_ig` / `two_cpt_ig`, and
    an infused dose into an `igd()` input) is correct for a narrow
    absorption-time distribution. Below a CV of about 5% its predictions were
    wrong (about `1e48` at CV 0.05, infinite from 0.03 down)
    ([ferx-core #2769](https://github.com/FeRx-NLME/ferx-core/issues/2769)).
  - A `.fitrx` bundle with a `held_at_bound` reason that a later ferx added now
    loads: the reason reads as `"unknown"` and its SE still shows as `N/A`
    ([ferx-core #2817](https://github.com/FeRx-NLME/ferx-core/issues/2817)).
  - `ferx_covsearch()` no longer loses its backward phase on a model that reads
    `D1` by name for `RATE=-2` doses. A backward phase that ends with effects it
    could not test now says so
    ([ferx-core #2789](https://github.com/FeRx-NLME/ferx-core/issues/2789)).
  - On data whose only records are time-to-event, count or CTMM state records,
    a `theta NAME[COL]` level block with no levels is no longer refused as "the
    data carries no observation rows". `E_THETA_LEVEL_BINDING` names the record
    kinds the data carries and ends on a next step
    ([ferx-core #2751](https://github.com/FeRx-NLME/ferx-core/issues/2751),
    [#2808](https://github.com/FeRx-NLME/ferx-core/issues/2808),
    [#2819](https://github.com/FeRx-NLME/ferx-core/issues/2819)).

- `ferx_simulate_with_uncertainty(method = "asymptotic")` now keeps a
  coordinate the fit's covariance step held (a profiled level on its bound, or a
  variance collapsed onto ferx's internal guard, listed in `fit$held_at_bound`)
  at its estimate in every draw. Before, the draws scattered it about `1e-4`
  around its value and rejected the draws that fell outside its bound (#737).

- The RStudio Docker image (root `Dockerfile`) now builds the R package and the
  `ferx` CLI from the ferx-core commit ferx-r pins, on stable Rust. It used to
  build the package against ferx-core `main` HEAD, and the CLI with no survival
  or neural-network support, on a nightly toolchain rustup installed unasked
  (#725).

- **A data.frame column holding a 1-d array is accepted** (#722): a column made
  with `$<-` or `dplyr::mutate()` from `tapply()` (a 1-d array, which
  `data.frame()` would have flattened) was refused as "cannot be written as
  CSV" by `ferx_fit()`, `ferx_model_validate()` and every other entry point
  that takes a data.frame. It is now written as the vector it holds; a matrix
  column is still refused.

- **`fit$se_omega`, `fit$se_sigma` and `fit$shrinkage_eta` are named** (#722),
  as `fit$omega`, `fit$se_theta` and `fit$se_kappa` already were: by the eta and
  sigma names, and under a block omega by the same `ETA_V ~ ETA_CL` labels as
  `fit$cov_matrix` (`OMEGA(i,j)` for an unnamed eta). `fit$omega_param_corr`
  and `fit$omega_iov_param_corr` carry the dimnames of `fit$omega` and
  `fit$omega_iov`. The names survive `ferx_save_fit()`/`ferx_load_fit()`.

- **Engine fixes from ferx-core `48546b91..3cd15863`** (#719):

  - **A `.fitrx` bundle of a time-to-event model now loads its sdtab rows
    whole from ferx-core's own `predictions_tte.csv`**
    ([ferx-core #911](https://github.com/FeRx-NLME/ferx-core/issues/911)):
    a bundle written by ferx-core alone, without the R package's endpoint
    entry, now loads with its `COXSNELL` / `MARTINGALE` / `DEVIANCE` / `PIT`
    rows.
  - **`EVID=2` compartment on/off records now work on `[odes]` models**
    ([ferx-core #2732](https://github.com/FeRx-NLME/ferx-core/issues/2732)):
    `CMT=-N` used to be ignored, so collection compartments kept accumulating.
    It now zeroes and holds the compartment, as NONMEM does; a record the model
    cannot honour is refused.
  - An observation between a co-timed `EVID=3` reset and a dose is scored on
    the reset state, as NONMEM does. Before, the objective could be thousands of
    units off with no warning
    ([ferx-core #2728](https://github.com/FeRx-NLME/ferx-core/issues/2728)).
  - `ferx_simulate_adaptive()` no longer drops a residual-error magnitude
    expression from the controller's `Dv` reading, which drew from the bare
    sigma while the run reported success; it refuses the model instead (see
    Breaking changes)
    ([ferx-core #2741](https://github.com/FeRx-NLME/ferx-core/issues/2741)).
  - Adaptive monitors (`observe`, a `[scaling]` readout reading `TIME`, and
    `auc_target` windows) read `TIME` as written after a reset that restarts
    it, instead of the engine clock
    ([ferx-core #2756](https://github.com/FeRx-NLME/ferx-core/issues/2756)).
  - On binary or Markov-only data, a theta level block with no levels is no
    longer refused as "the data carries no observation rows", and
    `E_THETA_LEVEL_BINDING` says whether the read or the reader is the cause
    ([ferx-core #2623](https://github.com/FeRx-NLME/ferx-core/issues/2623)).
  - The refusal for a `weight = ...` kappa referenced outside
    `[individual_parameters]` names every such block, in a stable order
    ([ferx-core #2624](https://github.com/FeRx-NLME/ferx-core/issues/2624)).

- **Engine fixes from ferx-core `92e632bc..0dabda75`** (#715):

  - **IMP and IMPMAP fits no longer report `converged = TRUE` on a collapsed
    run** ([ferx-core #2652](https://github.com/FeRx-NLME/ferx-core/issues/2652)):
    a non-finite or diverged importance-sampling marginal demotes the fit with
    `W_NONFINITE_MARGINAL`, and a final marginal far above the lowest one the
    iterations reached demotes it with `W_MCEM_OBJECTIVE_ROSE`. An
    `imp_eval_only` readout gets the first check, and a chain ending in an
    `agq_eval_only` readout now publishes the marginal and gets both.
  - **A starting point the EBE convergence guard rejects is re-solved warm
    before it is judged**
    ([ferx-core #2682](https://github.com/FeRx-NLME/ferx-core/issues/2682)):
    when too many subjects' inner loops failed from the cold start
    (`max_unconverged_frac`), every later trial failed the same way and the fit
    walked toward the middle of its bounds. With `verbose = TRUE` a rejected
    evaluation now prints as a rejection with its unconverged count instead of
    an `OFV = 1000000...` line.
  - **`imp_eval_only` on IOV models scores the likelihood IMP/IMPMAP
    estimate** ([ferx-core #2627](https://github.com/FeRx-NLME/ferx-core/issues/2627)):
    with `imp_adapt_passes = 0` the readout left out FREM covariate rows and
    TTE / binary / categorical endpoints and ignored `imp_defensive_alpha`.

- `print()` and `summary()` of a fit whose chain ends with an estimating `"imp"`
  or `"impmap"` stage now label the objective `OFV (Laplace):`, as the engine's
  own report does, and add a line saying that OFV, AIC and BIC come from the final
  Laplace pass and that NONMEM `METHOD=IMP` objectives compare with the IS
  marginal. A trailing `imp_eval_only` stage after another estimator, and every
  non-IMP fit, keep the plain `OFV:` label (#714).

- **`ferx_covariance()`, `ferx_sir()` and `ferx_calc_npde()` return a new fit
  with new bytes** (#712): each runs on the fit's bundle and leaves its input
  unaltered, in place of grafting fields onto the list, so a fit's list and its
  saved bundle agree in any order of save, load and post-hoc step. The steps now
  see the whole fit, and `ferx_covariance()` keeps a fit's SIR draws and
  `ferx_calc_npde()`'s columns survive `ferx_save_fit()`. A background job that
  did not ask for a trace leaves none in its bundle either (`ferx_collect()`).
  A failed `ferx_save_fit()` leaves what was at the path.
  A subject ID holding a line break no longer stops a saved bundle loading in
  the CLI, which shows the ID with a placeholder for the break.

- **A saved and loaded fit keeps what it used to lose** (#711, #689): the
  time-to-event rows of `fit$sdtab` survive `ferx_save_fit()` /
  `ferx_load_fit()` instead of being dropped with a warning, and so do
  `fit$neural_networks`, `fit$importance_sampling`, the seeds and the rest of
  the engine's record. `fit$cond_dist` keeps `nsamp` and `burnin`, and
  `fit$individual_estimates` comes back when the bundle holds the data.

- `ferx_xpose()`, `ferx_save_fit()`, `ferx_calc_npde()` and `ferx_vpc()` no
  longer split a re-sorted `fit$sdtab` (e.g. ordered by TIME) by the subject
  counts as if it were in the fit's order. When an `N_OBS` or `COXSNELL`
  marker sits on a row the counts cannot put it on, the rows are split by
  those columns instead, with a `ferx_sdtab_order_warning` (#709).

- `ferx_calc_npde()` now works on fits with discrete (e.g. binary) endpoint
  rows, which it used to refuse with "cannot align": NPDE and NPD are
  attached to the Gaussian `sdtab` rows and are `NA` on the discrete and
  time-to-event rows (#708).

- **Engine fixes from ferx-core `86a05bd5..92e632bc`** (#706):

  - **The reported OFV no longer sits above the best objective the fit saw**
    ([ferx-core #2646](https://github.com/FeRx-NLME/ferx-core/issues/2646)):
    the final cold EBE re-solve was accepted whenever it landed within
    `1e-3 * (1 + |OFV|)` of the best objective seen, so the optimizer's better
    EBEs could be dropped, and the reported OFV could be several units above
    them, with `converged = TRUE`. The bound is now an absolute 0.05 OFV
    units, also tested per subject. On FOCE, FOCEI, Laplace and adaptive
    quadrature (`n_agq > 1`) fits that had such a gap, `ofv`, the EBEs and
    `sdtab` change, and the fit now carries `W_EBE_START_DEPENDENT`, which
    names the subjects.
  - **A parameter that moves an `[odes]` `if` switch is no longer silently
    frozen** ([ferx-core #2649](https://github.com/FeRx-NLME/ferx-core/issues/2649)):
    a THETA that reaches the equations only through a switch such as
    `if (tau > LAGT)` got a gradient of exactly zero and stayed at its initial
    value, sometimes with `converged = TRUE`. Such models now run on
    finite-difference gradients, with a warning naming the parameter, so their
    fits can take longer.
  - **`method = "imp"` no longer blows up at iteration 2 on correlated
    subjects** ([ferx-core #2650](https://github.com/FeRx-NLME/ferx-core/issues/2650)):
    capping the proposal covariance at Omega now keeps it positive definite.
    IMP results change on any model where the cap was reached.
  - **`imp_proposal_df = "normal"` evaluates a real multivariate-normal
    proposal** ([ferx-core #2651](https://github.com/FeRx-NLME/ferx-core/issues/2651)):
    under `imp_eval_only` and in the final marginal of an `imp` fit it gave
    `-2 log L = Inf` with ESS 0 for every subject.
  - **The importance-sampled marginal `-2 log L` no longer reads high on sparse
    subjects** ([ferx-core #2653](https://github.com/FeRx-NLME/ferx-core/issues/2653)):
    each subject's proposal is adapted over pilot passes before the marginal in
    `fit$importance_sampling` is drawn, so reported marginals change and cost
    6x the draws by default. The new setting `imp_adapt_passes` (default 5;
    `0` restores the old proposal) sets the passes, and
    `fit$importance_sampling$adapt_passes` reports them.

- **`ferx_xpose()` works again on R older than 4.6.0 for fits with binary or
  time-to-event rows.** (#702) Its "left out ... sdtab rows" note called
  `messageCondition()`, which base R only gained in 4.6.0, so on earlier R the
  call stopped with `could not find function "messageCondition"` instead of
  returning the Xpose data. Gaussian-only fits were not affected.

- **Engine fixes from ferx-core `aa5f3b6e..86a05bd5`** (#701):

  - **`W_COVARIATE_MISSING` is raised only for a covariate the model reads**
    ([ferx-core #2599](https://github.com/FeRx-NLME/ferx-core/issues/2599)):
    a data column with missing values that no relation reads no longer warns
    that the objective goes `NaN`.
  - **A fit stopped just above the log-packing floor is no longer reported
    converged**
    ([ferx-core #2629](https://github.com/FeRx-NLME/ferx-core/issues/2629)):
    such a fit, up to 68 OFV above the optimum, was `converged = TRUE`; it is
    now `converged = FALSE`, and its `convergence` warning names the THETA.
  - **Adaptive simulation no longer refuses a run whose first decision comes
    before the subject's first record**
    ([ferx-core #2125](https://github.com/FeRx-NLME/ferx-core/issues/2125)):
    the run failed with "prediction 0 diverges from the frozen-schedule
    replay". The reactive predictions were already right and are unchanged.

- **Engine fixes from ferx-core `bbda824e..aa5f3b6e`** (#699):

  - **A fit warm-started at a converged optimum reports converged**: a
    bootstrap replicate or a refit from a previous fit's estimates no longer
    carries `W_STALLED_AT_INIT` with `converged = FALSE`. The engine restarts
    an outer optimizer that did not move and reports the lower of the start
    and the restart; profiled fits are covered too
    ([ferx-core #2506](https://github.com/FeRx-NLME/ferx-core/issues/2506),
    [#2591](https://github.com/FeRx-NLME/ferx-core/issues/2591)).
  - **A fit with a `profile`d theta level block is held against its own
    start**: one that ends materially above its starting objective carries
    `W_ABOVE_START` and is no longer reported as converged, also when the
    first profile solve fails outright
    ([ferx-core #2519](https://github.com/FeRx-NLME/ferx-core/issues/2519),
    [#2619](https://github.com/FeRx-NLME/ferx-core/issues/2619)).
  - **`min_obs_for_convergence_check` counts time-to-event and binary
    records**, not only Gaussian observations, so the unconverged EBE of a
    non-Gaussian-only subject now counts toward `max_unconverged_frac`; such
    fits can report, and stop on, unconverged EBEs they used to hide.
    `W_COV_RSR_ONE_SUBJECT_LEVELS` likewise counts binary records
    ([ferx-core #2111](https://github.com/FeRx-NLME/ferx-core/issues/2111)).
  - **`ferx_predict_survival()` returns each subject's rows in ascending
    `CMT` order on every call**, and multi-endpoint objectives no longer vary
    in their last bits between runs
    ([ferx-core #2531](https://github.com/FeRx-NLME/ferx-core/issues/2531)).
  - **`total_ebe_fallbacks` counts the EBEs a fallback returned**, not every
    inner solve in which one ran; a solve is counted in at most one of it and
    `total_ebe_nm_polished`, and the count can only go down
    ([ferx-core #2589](https://github.com/FeRx-NLME/ferx-core/issues/2589)).

- `ferx_xpose()`, `ferx_save_fit()` and `ferx_calc_npde()` now split
  `fit$sdtab` into its Gaussian, discrete and time-to-event rows with one
  shared rule (#696). Two edge cases change. `ferx_calc_npde()` on a fit
  whose `subject_summary` counts are missing or do not add up now finds the
  time-to-event rows by their `COXSNELL` value instead of refusing the fit.
  `ferx_save_fit()` on a fit whose `subject_summary` has no `n_obs_discrete`,
  `ID` or `ofv_contribution` column now places each row's subject ID from the
  counts instead of from the ID run-length.

- **`ferx_xpose()` carries time-varying covariates to the right subject when
  `fit$sdtab`'s IDs do not line up with `fit$covtab`'s.** (#695) The covariate
  join now places each observation by its `fit$subject_summary` position.
  Two adjacent subjects whose IDs parse to one number (`"1"`, then `"01"`) lost
  the second subject's covariates to `NA`, and a subject with no Gaussian
  observations sent the whole join back to the raw ID, which merged the
  records of a reused ID and gave `NA` for every non-numeric ID.

- **Engine fixes from ferx-core `0703293c..497f918b`** (#692):

  - **A failed event-time solve no longer aborts a drug-driven TTE
    simulation**
    ([ferx-core #2087](https://github.com/FeRx-NLME/ferx-core/issues/2087),
    [#2566](https://github.com/FeRx-NLME/ferx-core/pull/2566)): the subject
    whose ODE hazard cannot be solved is censored at the observation window
    and named in a `W_TTE_SOLVE_FAILED` warning; the rest of the population
    still simulates. From R this was an error.
  - **Competing-risks TTE simulation with a fixed seed is reproducible across
    runs**
    ([ferx-core #2569](https://github.com/FeRx-NLME/ferx-core/issues/2569),
    [#2572](https://github.com/FeRx-NLME/ferx-core/pull/2572)).
  - **An ETA or kappa that enters its scale twice no longer prints a CV% or
    SD** (`TVV * exp(ETA_V) * exp(ETA_V)` is `2 * eta` on its scale); the row
    is labelled `custom`
    ([ferx-core #1724](https://github.com/FeRx-NLME/ferx-core/issues/1724),
    [#2514](https://github.com/FeRx-NLME/ferx-core/pull/2514)).
  - **`ferx_trace()`'s `method` column names the objective a fit scores**:
    `"laplace"` at one quadrature node, `"agq"` with `n_agq > 1`, where a
    Laplace fit was traced `"foce"` and an AGQ fit `"focei"` or `"laplace"`
    ([ferx-core #2552](https://github.com/FeRx-NLME/ferx-core/issues/2552),
    [#2560](https://github.com/FeRx-NLME/ferx-core/pull/2560)).
  - **`inner_optimizer = "nelder_mead"` reports a subject converged only at
    its mode**; fits under this option can move slightly, to the stationary
    EBEs
    ([ferx-core #2557](https://github.com/FeRx-NLME/ferx-core/issues/2557),
    [#2564](https://github.com/FeRx-NLME/ferx-core/pull/2564)).
  - **A profiled fit near its optimum keeps the exact level gradient**, so
    `W_PROFILE_FD_GRADIENT` fires less
    ([ferx-core #2539](https://github.com/FeRx-NLME/ferx-core/issues/2539),
    [#2554](https://github.com/FeRx-NLME/ferx-core/pull/2554)).
  - **A FOCE/FOCEI verification leg starts at the incumbent's EBEs**, so an
    ODE fit no longer reports a point far above the optimum it had reached
    after a cold leg was rejected
    ([ferx-core #2549](https://github.com/FeRx-NLME/ferx-core/issues/2549),
    [#2551](https://github.com/FeRx-NLME/ferx-core/pull/2551)).

- `ferx_xpose()` now hands Xpose the Gaussian observation rows of `fit$sdtab`
  only. On a model with a binary or time-to-event endpoint, the discrete
  rows and the TTE residual rows (`COXSNELL`, `MARTINGALE`, `DEVIANCE`, `PIT`)
  that follow them used to be counted in `nobs`, plotted as DV values, and
  made the parameter / eta join fall back to matching by ID. They are now
  left out, with a message saying how many, and each row picks up its own
  subject's parameters from the `fit$subject_summary` counts. A fit with no
  Gaussian observations at all is refused with a clear error (#688).

- **Engine fixes from ferx-core `3f87757e..0703293c`** (#687). Predictions,
  OFVs or estimates change for the models each item names:

  - **On ODE models, an observation listed before a co-timed dose reads
    pre-dose**, as NONMEM does
    ([ferx-core #2124](https://github.com/FeRx-NLME/ferx-core/issues/2124),
    [#2485](https://github.com/FeRx-NLME/ferx-core/pull/2485)): at the
    subject's first record time, at its last observation, and (for times up
    to 8) on `ferx_simulate_adaptive()`'s time-varying path, the dose was
    applied first, so the trough read post-dose. This reached
    `ferx_predict()`, `ferx_fit()` (objective and gradient), the sdtab state
    columns, `[derived]`, the survival hazard and adaptive dosing.
  - **`ferx_simulate_adaptive()` no longer refuses an observation listed
    before a co-timed `EVID = 2` row** under time-varying covariates or IOV
    ([ferx-core #2123](https://github.com/FeRx-NLME/ferx-core/issues/2123),
    [#2485](https://github.com/FeRx-NLME/ferx-core/pull/2485)); it reads the
    observation before the row.
  - **`ferx_simulate_adaptive()` with IOV or time-varying covariates: a trough
    listed before a co-timed pre-scheduled dose reads pre-dose**, and so does
    a decision at that time; both read post-dose, off by the dose
    ([ferx-core #2532](https://github.com/FeRx-NLME/ferx-core/issues/2532),
    [#2533](https://github.com/FeRx-NLME/ferx-core/pull/2533)).
  - **Adaptive dosing with an `ADDL` base regimen**
    ([ferx-core #2371](https://github.com/FeRx-NLME/ferx-core/issues/2371),
    [#2528](https://github.com/FeRx-NLME/ferx-core/issues/2528),
    [#2530](https://github.com/FeRx-NLME/ferx-core/pull/2530)): under IOV an
    implied dose takes the kappa of the record that governs it, as
    `ferx_simulate()` takes its `OCC` (the trajectory drifted 5.6% from
    `ferx_simulate()` on the regression fixture), and a decision no longer
    reads covariates an implied dose carries from a later record (its
    context, readout and the `F` of the dose it injects).
  - **`method = "laplace"` is the Laplace approximation exactly**
    ([ferx-core #2538](https://github.com/FeRx-NLME/ferx-core/issues/2538),
    [#2526](https://github.com/FeRx-NLME/ferx-core/pull/2526)): a relative
    1e-6 diagonal jitter on the eta Hessian raised every subject's objective;
    `profile_mbma` now matches NONMEM's `METHOD=COND LAPLACE` to 4e-8 (was
    9e-5). Laplace and AGQ OFVs move by about 1e-6 relative.
  - **SAEM takes the closed-form update for an additive typical value**
    written on its own line (`E0 = TVE0 + ETA_E0`)
    ([ferx-core #2540](https://github.com/FeRx-NLME/ferx-core/issues/2540),
    [#2545](https://github.com/FeRx-NLME/ferx-core/pull/2545)): SAEM used to
    stop 1-11 OFV above the optimum on `mbma_placebo`, with omega inflated up
    to 6x. A typical value summed with other terms in one line is still not
    mu-referenced, and the SAEM warning now says to split it. Single-population
    fits only.
  - **A `saem`, `imp`, `impmap` or `vi` fit whose estimate is not a
    stationary point now warns `W_COV_NON_STATIONARY_ESTIMATE`** instead of
    reporting standard errors silently, when the Newton decrement of the
    covariance step's objective exceeds 1 OFV unit; the SEs are unchanged
    ([ferx-core #2541](https://github.com/FeRx-NLME/ferx-core/issues/2541),
    [#2547](https://github.com/FeRx-NLME/ferx-core/pull/2547)). The warning
    after these methods now suggests a chain the parser accepts
    (`method = [saem, focei]` in the model file, `method = c("saem", "focei")`
    in R), says that the polish moves the estimates, and offers `sir = true`
    for intervals
    ([ferx-core #2536](https://github.com/FeRx-NLME/ferx-core/issues/2536),
    [#2537](https://github.com/FeRx-NLME/ferx-core/pull/2537)).

- **Engine fixes from ferx-core `b259dd10..3f87757e`** (#681). Estimates,
  OFVs or standard errors change for the models each item names:

  - **IOV fits with a time-to-event, binary or CTMM endpoint optimise the
    right objective**
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482)):
    under IOV the FOCE/FOCEI marginal left out the endpoint's data term that
    the EBE search included. Their OFV and estimates change.
  - **The FOCEI objective of a non-Gaussian model with etas is smooth in
    theta** ([ferx-core #2437](https://github.com/FeRx-NLME/ferx-core/issues/2437),
    [#2445](https://github.com/FeRx-NLME/ferx-core/pull/2445)): the
    eta-Hessian of analytic-family TTE, binary and time-homogeneous CTMM data
    terms is exact instead of a finite difference that was mostly round-off.
    OFVs of these models shift slightly, and on a flat direction the point an
    optimizer stops at can move.
  - **The M3 (BLOQ) likelihood uses an accurate normal CDF**
    ([ferx-core #2482](https://github.com/FeRx-NLME/ferx-core/pull/2482));
    M3 fits' OFVs move in the 7th digit.
  - **`method = "gn"` on a model with IOV no longer stops near its initial
    estimates while reporting convergence**
    ([ferx-core #2455](https://github.com/FeRx-NLME/ferx-core/issues/2455),
    [#2516](https://github.com/FeRx-NLME/ferx-core/pull/2516)):
    `warfarin_iov` ended 22.9 OFV above the optimum and now stops 0.013 above
    it.
  - **An IOV occasion that only an `EVID = 3`/`4` reset row carries gets its
    own kappa**, not kappa = 0, as NONMEM estimates an `ETA` for it (the
    objective now matches NONMEM's to 1.6e-8, where it sat 40 OFV units off).
    Such a subject on an ODE model without time-varying covariates no longer
    falls back to finite-difference gradients
    ([ferx-core #1153](https://github.com/FeRx-NLME/ferx-core/issues/1153),
    [#2494](https://github.com/FeRx-NLME/ferx-core/pull/2494)).
  - **A fit that ends above its own starting objective is no longer reported
    converged**, including one restarted off the log-packing floor or after a
    stall or basin shift: `W_ABOVE_START` is now judged once per fit (per
    stage in a chain) against the fit's first evaluation
    ([ferx-core #2461](https://github.com/FeRx-NLME/ferx-core/issues/2461),
    [#2499](https://github.com/FeRx-NLME/ferx-core/pull/2499),
    [#2517](https://github.com/FeRx-NLME/ferx-core/pull/2517)).
  - **SIR (`ferx_fit(sir = TRUE)` and `ferx_sir()`) on an ODE model with IOV
    re-solves a subject whose warm inner start was rejected from a cold
    start** and scores the draw from it,
    instead of scoring the unoptimised start; a draw with a subject rejected
    even cold gets weight 0 and is counted in the all-draws-rejected error
    ([ferx-core #2382](https://github.com/FeRx-NLME/ferx-core/issues/2382),
    [#2489](https://github.com/FeRx-NLME/ferx-core/pull/2489)).
  - **`W_NONFINITE_OBJECTIVE` reads its label from the subjects** ("at the
    divergence sentinel" or "too large to be a fit"), and when only the sum of
    usable contributions fails it lists the ten largest; its details gain
    `reason_read_from` and `largest_subjects`
    ([ferx-core #2265](https://github.com/FeRx-NLME/ferx-core/issues/2265),
    [#2413](https://github.com/FeRx-NLME/ferx-core/pull/2413)).
  - **A parameter assigned inside an `if { ... } else { ... }` block in
    `[individual_parameters]` gets each branch's derivative**, so initial
    estimates read which random effect it uses
    ([ferx-core #2471](https://github.com/FeRx-NLME/ferx-core/issues/2471),
    [#2495](https://github.com/FeRx-NLME/ferx-core/pull/2495)).

- **A `[mixture]` fit that records its per-class override values only in its
  packed estimate is no longer refused** (#675): `ferx_simulate(fit = )`,
  `ferx_calc_npde()`, `ferx_simulate_adaptive(fit = )`,
  `ferx_simulate_with_uncertainty()` and the TTE VPCs refused such a fit (a
  `.fitrx` saved before `fit$mixture_overrides` existed) with
  `E_FIT_INPUT_MISSING`, while `ferx_sir()` and `ferx_covariance()` accepted
  it. They now read the overrides from `fit$packed_estimate`, and give the
  same result as on a fit that records them. `ferx_update_model()` on such a
  fit now seeds the `omega(k)` / `sigma(k)` lines from it too, instead of
  leaving them as written with a warning.

- **`ferx_simulate(fit = )`, `ferx_calc_npde()` and `ferx_simulate_adaptive(fit = )`
  on a `[mixture]` fit use the fitted per-class Omega and Sigma** (#672). Every
  class used to run at the model file's values, ignoring `fit$omega`,
  `fit$sigma` and `fit$mixture_overrides`, so a from-fit simulation or NPDE
  reference drew each class at its initial spread (on the `mixture_override`
  fixture, ETA_CL variance 0.086 against a fitted 0.018 in class 1). Each class
  is now rebuilt from the fitted base Omega/Sigma plus `fit$mixture_overrides`,
  as `ferx_simulate_with_uncertainty()` does. These three refuse, with
  `E_FIT_INPUT_MISSING`, a `[mixture]` fit with per-class overrides but no
  `fit$mixture_overrides` (a `.fitrx` bundle saved before #655) instead of
  simulating it at the model file's values; `ferx_predict(fit = )` and
  `ferx_predict_survival()`, whose output reads no class Omega/Sigma, still
  run on such a fit.

- **Engine fixes from ferx-core `32dbb309..b259dd10`** (#669). Estimates,
  OFVs or standard errors change for the models each item names:

  - **The objective no longer depends on the units of `DV`**
    ([ferx-core #2441](https://github.com/FeRx-NLME/ferx-core/issues/2441),
    [#2443](https://github.com/FeRx-NLME/ferx-core/pull/2443)): residual
    variances were floored at an absolute `1e-12`, so under proportional error
    a prediction near zero, or an additive `sigma <= 1e-6`, was scored at the
    floor. Only a variance that cannot be scored (`NaN`, `<= 0`, subnormal)
    is replaced now. Such fits change their OFV, toward NONMEM's.
  - **SAEM, IMP, IMPMAP and VI score a negative prediction as it is**
    ([ferx-core #2440](https://github.com/FeRx-NLME/ferx-core/issues/2440),
    [#2444](https://github.com/FeRx-NLME/ferx-core/pull/2444)), instead of
    clamping it to `1e-12`, so a baseline-minus-effect or change-from-baseline
    model reaches the same objective as FOCE/FOCEI/Laplace.
  - **A dose implied by `ADDL` takes covariates, `F`, `D{n}`, `TIME` and
    occasion from the record that ends its interval, and its lag from the row
    that carried `ADDL`, as in NONMEM**
    ([ferx-core #1909](https://github.com/FeRx-NLME/ferx-core/issues/1909),
    [#2333](https://github.com/FeRx-NLME/ferx-core/pull/2333)). Predictions on
    `ADDL` trains with time-varying covariates change. The population
    fingerprint scheme moves from 6 to 7, so a fit saved by an earlier ferx
    loads with its stored fingerprint treated as absent.
  - **FREM models use the covariate sigma on covariate rows on every
    fixed-EBE gradient path**
    ([ferx-core #2023](https://github.com/FeRx-NLME/ferx-core/issues/2023),
    [#2334](https://github.com/FeRx-NLME/ferx-core/pull/2334)): `method =
    "gn"` / `"gn_hybrid"`, `optimizer = "trust_region"` and `covariance_method
    = "s"` / `"rsr"` read the PK error model there. Such FREM fits change and
    are slower (finite differences per subject).
  - **Gradient optimizers on `[event_model]` / `[binary_model]` models with
    random effects take the reconverged score**
    ([ferx-core #1778](https://github.com/FeRx-NLME/ferx-core/issues/1778),
    [#2439](https://github.com/FeRx-NLME/ferx-core/pull/2439)) and no longer
    stop short of the optimum as converged; such fits take 1.5-2.5x as long.
  - **Convergence is not reported from a stop above the optimum**:
    an unprofiled FOCE / FOCEI fit with L-BFGS or SLSQP verifies a converged
    stop with a leg at a tight inner tolerance
    ([ferx-core #2462](https://github.com/FeRx-NLME/ferx-core/issues/2462),
    [#2472](https://github.com/FeRx-NLME/ferx-core/pull/2472)); a profiled
    L-BFGS / SLSQP verification leg that stopped on its step tolerance while
    still moving is followed by another
    ([ferx-core #2340](https://github.com/FeRx-NLME/ferx-core/issues/2340),
    [#2465](https://github.com/FeRx-NLME/ferx-core/pull/2465)); and a theta
    driven onto the internal `1e-10` log-packing floor while the objective
    still falls is restarted from its initial value
    ([ferx-core #2339](https://github.com/FeRx-NLME/ferx-core/issues/2339),
    [#2460](https://github.com/FeRx-NLME/ferx-core/pull/2460)). A fit that
    keeps improving past its last leg, or stays on the floor, is reported not
    converged with a warning. Fits can take noticeably longer.
  - **SAEM mixture fits move subjects between classes**
    ([ferx-core #2458](https://github.com/FeRx-NLME/ferx-core/issues/2458),
    [#2467](https://github.com/FeRx-NLME/ferx-core/pull/2467)): with a
    class-switched mu-referenced typical value (`if (MIXNUM == 1)
    TVCL1 * exp(ETA_CL) else TVCL2 * exp(ETA_CL)`) the class-switched values
    and mixing fractions land on the maximum-likelihood estimate (the NONMEM
    anchor's `TVCL2` 3.14 -> 2.82). Where SAEM still cannot move the class
    (IOV, `mu_referencing = false`, a negative lower bound on a class theta)
    the fit warns.
  - **`ferx_simulate()` on a `[mixture]` model draws each subject's class**
    ([ferx-core #2163](https://github.com/FeRx-NLME/ferx-core/issues/2163),
    [#2429](https://github.com/FeRx-NLME/ferx-core/pull/2429)) from its mixing
    probabilities, per replicate, and simulates it under that class's Omega
    and Sigma; every subject used to be simulated as class 1. The same holds
    for adaptive dosing and the NPDE reference simulation. Seeded eta and
    epsilon draws are unchanged. `ferx_simulate_with_uncertainty()` still
    refuses a mixture fit (`E_MIXTURE_SIMULATION`) until the R side passes
    the fit's per-class values through.
  - **Profiled covariance follow-ups**
    ([ferx-core #2418](https://github.com/FeRx-NLME/ferx-core/issues/2418),
    [#2419](https://github.com/FeRx-NLME/ferx-core/issues/2419),
    [#2420](https://github.com/FeRx-NLME/ferx-core/issues/2420),
    [#2453](https://github.com/FeRx-NLME/ferx-core/pull/2453)): asymptotic and
    SIR uncertainty draws keep a level held on its bound fixed; the covariance
    step reports the re-solved level estimates its standard errors are
    computed at, with a new warning `W_COV_PROFILED_LEVELS_RESOLVED`; and a
    held-layout re-solve that fails the EBE guard fails the covariance step,
    and `ferx_get_warnings()` gives that failure the guarded re-solve's
    advice, naming which re-solve it was. A profiled fit no longer names sparse subjects below
    `min_obs_for_convergence_check` in its finite-difference warnings
    ([ferx-core #2408](https://github.com/FeRx-NLME/ferx-core/issues/2408)).
  - **The covariance step of an ODE model that finite-differences runs at
    `ode_reltol = 1e-6` / `ode_abstol = 1e-8`** when the fit ran looser
    ([ferx-core #520](https://github.com/FeRx-NLME/ferx-core/issues/520),
    [#2344](https://github.com/FeRx-NLME/ferx-core/pull/2344)); at the default
    tolerances its standard errors could come out 2-7x too large with no
    warning. Standard errors move for ODE models on the finite-difference or
    salvaged route, and under `covariance_method = "s"`. A step that cannot
    tighten warns `W_COV_ODE_TOLERANCE_NOT_TIGHTENED`.
  - **Finite-difference gradients step a small theta relative to its size**
    ([ferx-core #2187](https://github.com/FeRx-NLME/ferx-core/issues/2187),
    [#2398](https://github.com/FeRx-NLME/ferx-core/pull/2398)): the reconverged
    outer gradient, the mixture gradient and the SAEM / VI theta differences
    stepped by an absolute `eps`, 15% off on a theta of 8e-4.
  - **A hand-written Box-Cox eta, or any `exp(eta)` under a `^`, `+` / `-` or
    function, no longer prints a log-normal `CV%`**
    ([ferx-core #1714](https://github.com/FeRx-NLME/ferx-core/issues/1714),
    [#1720](https://github.com/FeRx-NLME/ferx-core/pull/1720)); labels only.
  - **`inits_from_nca` no longer writes the volume onto `TVCL`**
    ([ferx-core #1922](https://github.com/FeRx-NLME/ferx-core/issues/1922),
    [#2400](https://github.com/FeRx-NLME/ferx-core/pull/2400)) when `V = TVV`
    has no eta: the name fallback matches whole words only, and two roles
    that resolve to one theta are left at the model default with a warning.
  - **An `ode_solver` warning about a rejected analytic-sensitivity solve no
    longer recommends another `ode_method`**
    ([ferx-core #1347](https://github.com/FeRx-NLME/ferx-core/issues/1347),
    [#2475](https://github.com/FeRx-NLME/ferx-core/pull/2475)), which its own
    text said would not help.

- **`nested_levels` validates without warnings** (#664): with this engine the
  `W_LEVEL_SUMMARY` per-level counts arrive with severity `"info"`
  (ferx-core #2427), so the info handling of #660 now applies to a real
  model: `ferx_model_validate()` on `nested_levels` prints those rows as
  `info` and reports `VALID (with notes)`.

- `ferx_save_fit()`, and so `ferx_fit(output = ...)`, no longer needs an
  external `zip` program. It shelled out through `utils::zip()`, so on a Linux
  machine without Info-ZIP installed the save failed after the whole fit with
  "'zip' must be a non-empty character string"; the `.fitrx` bundle is now
  written by the package itself (#662).

- **`ferx_model_validate()` reports informational findings as `info`** (#660):
  the glue no longer matches the engine's severity exhaustively, so it builds
  against ferx-core with `Severity::Info` (ferx-core #2427). An `info` row
  prints as `info` rather than `warning`, and a model whose only findings are
  informational reads `Result: VALID (with notes)` instead of
  `VALID (with warnings)`.

- **`ferx_covariance()` replays the fit's own covariance-step settings**
  (#658): `fd_hessian_step`, `analytic_cov_hessian` and `cov_inner_tol`, as
  the model file's `[fit_options]` set them, overridden by what `ferx_fit()`
  was called with (`fit$call_settings`). The
  engine does not record these, and the replay used its defaults whatever the
  fit had used, so `ferx_covariance(fit)` was not the fit's own step: on
  warfarin with finite differences and `fd_hessian_step = 0.1` its standard
  errors sat up to 6.5% from the fit's. A profiled fit made with
  `fd_hessian_step = 0.01` would have been replayed at the new profiled
  default `3e-3`. The replay is now `identical()` to the fit's step, also
  after `ferx_save_fit()` / `ferx_load_fit()`. The model file's values are
  read from the model file, so a bundle written by ferx-core keeps them too.
  `covariance_method` is still `ferx_covariance()`'s own argument.

- **`ferx_covariance()` holds a theta the engine froze during the fit** (#613):
  a theta with no effect on the objective is frozen at its initial value
  (the `flat_parameter` warning) and recorded in `fit$theta_fixed`, not in the
  model file. The replay rebuilt the FIX mask from the file, differentiated the
  frozen theta and failed on its zero diagonal, so a fit whose own step computed
  printed `(covariance_failed)` afterwards. It now holds the fit's
  `theta_fixed`, reproducing the in-fit step (the frozen theta's SE is 0);
  `ferx_sir()` does the same, and `fit$cov_fixed` marks such a theta as held.

- **`ferx_covariance()` and `ferx_sir()` classify their replay's warnings the
  way `ferx_fit()` does** (#611): the engine's warnings from a post-hoc
  covariance or SIR run are classified by ferx-core's `classify_warning`
  instead of being stamped `warning` / `covariance` (or `sir`). A replayed
  "Covariance step failed ..." is now the same `critical` / `covariance_failed`
  row as the fit's own would be, so it counts as critical in the warning tally
  and shows `(covariance_failed)` on `print()`'s STATUS line. That is new
  wherever the fit's own step did not fail - it was off, or it succeeded where
  the replay does not - which used to show the replay's failure as a plain
  warning. The replay's covariance warnings also replace the fit's own, so a
  fit whose step failed no longer reports `covariance_failed` beside the matrix
  a successful `ferx_covariance()` just computed, nor the fit's old "High
  condition number" once the replay's is no longer high, and a failure is no
  longer listed twice under two classes. `check_strictness()` is unaffected: it does
  not read severity. The `SIR: ` messages were already classed `sir` /
  `warning` and are unchanged; the step's other notes (such as the stale
  population-fingerprint note) now take their engine class, usually `general`.

- **The covariance warnings of a profiled theta level block get their own
  guidance in `ferx_get_warnings()`.** The eight messages
  ferx-core `00e5b2cc` emits from the profiled `r` covariance step all fell
  to the generic "Standard errors unavailable. Check identifiability"
  answer, which is wrong for most of them. Each now gets advice that fits
  what failed: `covariance_method = "r"` when `"s"` / `"rsr"` was asked for,
  `fit$theta_levels` for a level the data do not inform (no curvature, or a
  non-positive-definite level Hessian), overflow advice for a non-finite
  objective, and a smaller `fd_hessian_step` when only a finite-difference
  point over the structural parameters is non-finite (the level steps are
  fixed, so a non-finite level point points at the levels instead).
  "Covariance step failed: the profile solve did not converge at the
  estimates", which ferx-core files under `convergence`, used to be told to
  re-fit from new initial values; it now reaches the covariance advice,
  chosen by the reason the solve gives (#599).

- `ferx_covariance()` on a fit with a `profile` theta level block now refuses
  `covariance_method = "s"` or `"rsr"` with an error carrying
  `E_PROFILE_SCOPE` on `e$code`, as `ferx_fit()` does. It used to return the
  fit with no standard errors and the reason only in `fit$warnings` (#597).
  Superseded in this release: #658 runs both steps on a profiled fit
  (ferx-core #2108), so the refusal is gone again.

- **Fitted `block_sigma` correlations are matched to the model by their
  sigma pair, not their row position (#486).** Every from-fit path
  (`ferx_predict()`, `ferx_simulate()`, `ferx_calc_npde()`,
  `ferx_predict_survival()`, `ferx_simulate_with_uncertainty()`,
  `ferx_sir()`, `ferx_covariance()`) used to zip
  `fit$residual_correlations$rho` onto the model's correlations in
  declaration order, so a frame reordered (sorted by `name`, say) rebuilt
  each block at the other block's fitted rho with no error, and
  `ferx_covariance()` wrote each refreshed SE onto the wrong row. Each row is
  now matched on its (`sigma_i`, `sigma_j`) pair, in either orientation. A
  row whose pair the model does not declare, a pair given twice, and a frame
  without the `sigma_i` / `sigma_j` columns are refused, and the row-count
  mismatch error names `fit$residual_correlations` instead of the internal
  `residual_rho` argument. A hand-built engine result whose FIX flags do not
  match its correlations now reads as all free in `ferx_fit()`'s output too,
  as it already did on the from-fit paths and in ferx-core's validation. The
  plural and mixed FIX / free wording of the missing-correlation refusal
  (#480) is now under test (#485).

- **`ferx_covariance()` on an SAEM, Gauss-Newton or VI fit takes the step
  the fit took, and with `kappa` (IOV) starts from the fit's kappa EBEs**
  ([#591](https://github.com/FeRx-NLME/ferx-r/issues/591)). The fit
  `ferx_covariance()` and `ferx_sir()` rebuild for the engine always said
  FOCE or FOCEI, whatever method produced the estimates. The engine routes
  the covariance step on the method: at an SAEM estimate, where the FOCE R
  matrix need not be positive definite, the in-fit step replaces an
  eigenvalue-floored R by S^-1 (`W_COV_NON_STATIONARY_ESTIMATE`), and the
  standalone step kept the floored R. On `warfarin_iov` with
  `method = "saem"` the standard errors came out about 2000x the in-fit
  ones (TVCL 19.4 against 0.0094) with `covariance_status` `"computed"`.
  Both now hand the engine `fit$method` / `fit$method_chain`, and
  `ferx_covariance()` also `fit$ebe_kappas`, without which an IOV fit
  restarted from a cold inner solve (a 6e-8 relative difference on that
  fit). `ferx_covariance(fit)` is now `identical()` to the in-fit step on
  SAEM, Gauss-Newton, FOCE and FOCEI IOV fits, live and after
  `ferx_load_fit()`. Fit lists now carry `fit$interaction`, the flag the
  objective ran under: SAEM, VI and Gauss-Newton inherit it, so an SAEM fit
  through a model file's `method = saem` runs with interaction, which R
  used to read as `FALSE`.

- **`fit$data_hash` names the data that was fitted, and
  `ferx_save_fit(include_data = TRUE)` bundles only that data.**
  `ferx_fit()` used to read the population from the data file and, once the
  fit returned, hash the file a second time, so a CSV edited while a long fit
  ran gave a `data_hash` of the edited file: from-fit calls then took the
  edited rows for the fitted ones. The data file is now read once, and the
  population and the hash both come from those bytes. `ferx_save_fit(include_data
  = TRUE)` used to copy the file as it was at save time; it now reads it once
  and bundles it only when it still hashes to `fit$data_hash`, refusing
  otherwise with an error of class `ferx_data_edited_error` (on `e$data_path`)
  that names the file, before anything is written. A fit of a data.frame is
  bundled from its own `fit$data_source` should its cached file have changed;
  a fit with no recorded hash (an older ferx) is bundled unchecked
  ([#585](https://github.com/FeRx-NLME/ferx-r/issues/585)).

- **`ferx_save_fit()` writes the model bytes that were fitted, not the file
  as it is at save time.** `ferx_fit()` now parses, binds, hashes and stores
  one read of the model file (`fit$model_text`, `fit$model_hash`), so an edit
  made while the fit runs reaches none of them, and the writer puts that
  text in the bundle's `model.ferx` byte for byte (CRLF endings, a BOM and a
  missing trailing newline included). A model file edited after the fit no
  longer reaches the bundle, so it matches its own `model_hash`, reloads with
  its level layout, and `ferx_sir()` / `ferx_covariance()` run on it.
  `ferx_load_fit()` keeps the bundled bytes in `fit$model_text`, so a reloaded
  fit re-saves the same `model.ferx`. The `ferx_model_edited_warning` (#576)
  now fires only for a fit that does not carry the fitted text (one made by an
  older ferx), which still falls back
  to copying the file
  ([#577](https://github.com/FeRx-NLME/ferx-r/issues/577)).

- **A derived `iov_occasion = dose | time(...)` rule now reaches
  `ferx_simulate()`, `ferx_predict()`, `ferx_calc_npde()`,
  `ferx_predict_survival()` and `ferx_simulate_with_uncertainty()`.** These
  paths re-read the data with readers that fill occasions from `iov_column`
  only, so under a rule every subject came back unlabelled and each
  occasion ran at kappa = 0, with no message: simulations had no
  inter-occasion variability and post-hoc NPDE used a reference without it.
  The from-fit paths now derive occasions with the fit's rule
  (`fit$iov_occasion`, which carries a rule passed only through
  `ferx_fit(settings = )`), as `ferx_sir()` / `ferx_covariance()` do since
  #512. A fit that records no rule (a bundle saved before ferx recorded one)
  falls back to the model file's with a warning, and is refused when that
  derives nothing and the data carries no occasion labels. `ferx_simulate()`
  and `ferx_simulate_adaptive()` without a fit, and `ferx_predict()` /
  `ferx_predict_survival()` without one, apply the model file's rule. On
  `warfarin_iov` each path now matches its OCC-column twin; before, the
  simulated IPRED differed by up to 8.5 and NPDE by up to 3.4
  ([#523](https://github.com/FeRx-NLME/ferx-r/issues/523),
  [#519](https://github.com/FeRx-NLME/ferx-r/issues/519)).

- **An engine refusal longer than `warning.length` keeps its code** (#542).
  R truncates every error the glue raises at `warning.length` (1000 bytes
  by default), and the truncated text no longer matched the glue's
  diagnostic record byte for byte, so the refusal arrived as a plain
  `simpleError`, cut off before its `[E_...]` code. The flip-flop refusals
  of `ferx_simulate_with_uncertainty()` (`E_TRANSIT_FLIP_FLOP`) are over
  that limit. A raised text that is the record's text cut off at the limit
  now matches it, and the `ferx_engine_error` carries the code and the full,
  untruncated text. A long refusal of the call itself (an unknown
  `settings` name) likewise stays uncoded instead of borrowing an unrelated
  finding's code from the re-validation fallback.

- **A VI fit reloaded with `ferx_load_fit()` reports its method as `"VI"`,
  not `"vi"`, and keeps its NaN OFV, AIC and BIC as NaN** (#508). The
  `.fitrx` method token is now mapped to its label, and back on save, from
  the engine's own `EstimationMethod::label()`, so a method the engine gains
  can no longer read back lowercase. A VI fit under the default
  `vi_final_ofv = none` has no OFV by design; the bundle stores it as JSON
  `null`, which used to read back as a zero-length `numeric(0)`. The VI
  result itself (`fit$vi`) is not on the fit yet (#507), so it is not in the
  bundle either.

- **`ferx_load_fit()` loads a level-block bundle whose layout this ferx
  cannot make.** Since #529 the loader lays `data_bindings.levels` out on the
  bundle's model file, and any engine error there - a missing model file, a
  model edited since the fit, one the engine no longer parses or bindings it
  no longer accepts - failed the whole load. Now the bundle loads with
  `fit$theta_levels = NULL`, one warning (class
  `ferx_levels_unavailable_warning`) names the engine's message and code, and
  `fit$unavailable_theta_levels` keeps the reason. Estimates, `print()`,
  `fit$estimates` and the runlog work; `ferx_predict()`,
  `ferx_simulate()`, `ferx_calc_npde()`, `ferx_sir()` and
  `ferx_covariance()` refuse the fit with that same reason (class
  `ferx_levels_unavailable_error`) instead of claiming it was saved before
  ferx recorded the bindings. `ferx_save_fit()` writes such a fit's bindings
  back unchanged. Malformed or disagreeing bindings still refuse the load
  ([#531](https://github.com/FeRx-NLME/ferx-r/issues/531)).

- **`ferx_save_fit()` warns when the model file changed since the fit.** The
  bundle's `model.ferx` is a copy of the file at `fit$model_path` as it is at
  save time, so an edit made after `ferx_fit()` went into the bundle silently
  beside a `model_hash` it no longer matches; on reload the level layout could
  not be made and `ferx_sir()` / `ferx_covariance()` refused the fit. The
  bundle is still written, with a `ferx_model_edited_warning` naming the file.
  The check uses `tools::sha256sum()` and is skipped on R older than 4.5
  ([#531](https://github.com/FeRx-NLME/ferx-r/issues/531)).

- **A fit reloaded with `ferx_load_fit()` prints exactly like the live one.**
  The SIGMA row keeps its `[additive]` / `[proportional]` tag, SD and CV%
  (`fit$sigma_types` comes back unnamed), the diagnostics line keeps its
  `Cond:` figure (`fit$condition_number` and `fit$eigenvalues` are restored
  under the live names), and `fit$covariance_status` keeps the live spelling
  (`"computed"`, not `"Computed"`)
  ([#455](https://github.com/FeRx-NLME/ferx-r/issues/455)).

- **`ferx_save_fit()` treats a FIX flag vector that is not one per parameter
  as missing.** A fit loaded from a bundle without the `fixed` field carries
  `logical(0)`, which skipped both the missing-flags warning and the writer's
  fill-in and wrote `fixed: []` beside the estimates. Such a class is now
  named in the warning and written as all-free
  ([#459](https://github.com/FeRx-NLME/ferx-r/issues/459)).

- **The `emax_pkpd` example no longer forces `gradient = fd`.** The model
  file, `inst/examples/ex_emax_pkpd.R` and `?ferx_example` said FD was
  required for its per-CMT readouts, and `?ferx_fit` and the
  special-features vignette said `y[CMT=N]` readouts fall back to finite
  differences. Per-CMT `y[CMT=N]`
  readouts have been differentiated analytically since ferx-core #439; only
  `obs_scale[CMT=N]` still falls back. With FD forced, `optimizer = "auto"`
  picked BOBYQA, which stopped short in the PD parameters while reporting
  converged: on the bundled data, OFV −36.70 vs −36.94 on Linux, and −34.13
  on macOS arm64. Results from this example move to the analytic optimum
  ([ferx-core #1625](https://github.com/FeRx-NLME/ferx-core/issues/1625)).

- **ferx-core's parameter table (`ferx amd`) names OMEGA/SIGMA rows and
  reports their standard errors**
  ([ferx-core #1748](https://github.com/FeRx-NLME/ferx-core/issues/1748)).

- **`fit$estimates$estimate_natural` is filled for every free `log` /
  `logit` theta**, also on a fit run with `covariance = FALSE` or whose
  covariance step failed, where it used to be `NA`. The back-transform of a
  point estimate needs no standard error; the natural-scale interval
  (`lower_95_natural` / `upper_95_natural`) still does, and stays `NA`
  without one ([#457](https://github.com/FeRx-NLME/ferx-r/issues/457)).

- **An unknown ETA scale is `NA`, on a live fit and a loaded one alike.**
  An ETA no `[individual_parameters]` statement classifies (e.g. one declared
  but unused) is now `NA` in `fit$eta_param_types` and
  `fit$estimates$scale`, where it was guessed as `"log_normal"`; when the
  engine classified no ETA at all, a live fit leaves `eta_param_types` empty,
  as a reloaded bundle always did. `ferx_save_fit()` writes no scale for an
  unknown ETA, so it reloads as unknown. `print()` still shows such an ETA's
  log-normal `CV%`, but without the `[log-normal]` tag it used to claim, as
  ferx-core's console prints it
  ([#447](https://github.com/FeRx-NLME/ferx-r/issues/447)).

- **`ferx_runlog()` shows a held parameter's value**, marked `(FIX)`
  (e.g. `1 (FIX)`), in the INITIAL and FINAL columns, where it printed
  `FIXED` and the value appeared nowhere in the log. The SE and %RSE columns
  still say `FIXED`. It now reads the FIX flags through the same helper as
  `print()` ([#450](https://github.com/FeRx-NLME/ferx-r/issues/450)).

- **`fit$residual_correlations$se` is `NA` for a `block_sigma ... FIX`
  correlation**, with `fixed = TRUE`, where it reported the engine's `0`.
  Live, after `ferx_covariance()` and after `ferx_load_fit()` alike, as
  `fit$estimates` has done since #454; a `.fitrx` still carries the engine's
  `0` ([#458](https://github.com/FeRx-NLME/ferx-r/issues/458)).

- **`print()` of a fit with an unreadable OMEGA or OMEGA_IOV field now refuses
  before printing anything.** (#567) The `ferx_fit_field_error` for a scale
  vector of the wrong length, an unknown scale or an unreadable covariance
  status used to come after the header and the THETA table were written, so
  `capture.output()` and knitr kept a truncated report. The checks now run
  first: the report is printed whole or not at all.

- **`fit$estimates` / `ferx_estimates()` refuse an `eta_param_types` or
  `kappa_param_types` of the wrong length** with a `ferx_fit_field_error`
  naming the field, the same rule `print()` applies (#562). The `scale`
  column used to read the vector by position, so one that was too long
  labelled each random effect with another's scale and no error, and one that
  was too short gave `NA`. A `NULL` or empty field (a fit from before
  ferx-core #1643) still gives `NA` for every row. Only a hand-edited fit can
  reach this: rebuilding its estimates (e.g. `ferx_covariance()`) now refuses
  it instead of reporting a misaligned table
  ([#566](https://github.com/FeRx-NLME/ferx-r/issues/566)).

- **`print()` spells a FIX THETA or SIGMA the way it spells a FIX OMEGA or
  KAPPA**: `TVKA [FIX]` with `---` in the SE and %RSE columns, and
  `ADD_ERR [FIX] ... SE = ---`, instead of `FIXED`. One print now uses one
  spelling, ferx-core's. `summary()` prints no parameter rows and is
  unchanged. `fit$estimates` / `ferx_estimates()` still carry
  `fixed = TRUE` with an `NA` SE, and `ferx_runlog()` keeps its NONMEM-style
  `FIXED` columns
  ([#563](https://github.com/FeRx-NLME/ferx-r/issues/563); public engine
  formatters for these rows are ferx-core
  [#1896](https://github.com/FeRx-NLME/ferx-core/issues/1896)).

- **`print()` refuses an `eta_param_types` or `kappa_param_types` of the
  wrong length** with a `ferx_fit_field_error` naming the field and both
  lengths. It used to drop the vector (OMEGA) or pass it short (KAPPA), and
  either way the engine's formatter read every missing scale as log-normal:
  an additive or logit ETA printed a log-normal CV% with no error. A `NULL`
  or empty field (a fit from before ferx-core #1643) still prints every row's
  log-normal CV% with no scale tag
  ([#562](https://github.com/FeRx-NLME/ferx-r/issues/562)).

- **A `.fitrx` bundle puts every subject's values on the right subject**
  ([#540](https://github.com/FeRx-NLME/ferx-r/issues/540)).
  `ferx_save_fit()` and `ferx_load_fit()` worked out which subject owns
  each sdtab row from the run length of `sdtab$ID`. That ID is a number: the
  ID parsed as one, or the subject's position for a text ID. In two cases
  the runs were wrong:
  - two adjacent subjects with the same number, such as `a` at position 1
    followed by `1`, formed one run. `ebes.csv` then gave `a`'s
    `ofv_contribution` and `n_obs` to subject `1` and left `a`'s empty;
  - a subject without observations has no rows. ferx-core refused the
    bundle (`bad ofv in row 1`). If the subjects either side of it shared
    a text ID, the reload put both subjects' rows on the first.

  Rows are now assigned from each subject's observation count, as ferx-core
  does.

- **A binary fit's `.fitrx` bundle loads in ferx-core**
  ([#554](https://github.com/FeRx-NLME/ferx-r/issues/554)). `ebes.csv` had
  an empty `n_obs` column, because sdtab's `N_OBS` is blank on a binary
  row, and ferx-core refused the bundle (`bad n_obs in row 1`).
  `ofv_contribution` and `n_obs` are now the engine's per-subject values,
  written as ferx-core writes them. The binary rows go to a new entry,
  `predictions_discrete.csv`, and their count per subject goes to an
  `n_obs_discrete` column in `ebes.csv`. ferx-core reads neither, so the
  two entries it does read are what it wrote itself. `ferx_load_fit()`
  puts the rows back after the continuous ones, as in the live `sdtab`. A
  bundle written before this still loads.

- **`print()`'s OMEGA rows are ferx-core's console rows too**, so they agree
  with the OMEGA_IOV rows under them: a FIX ETA reads `ETA_KA [FIX] = ...
  SE = ---` (also on its correlation lines), no CV%/SD is shown after a failed
  or SIR-fallback covariance step, an additive or logit ETA's note reads
  `(SD = ..., CV% = ... at TVV = ...)` / `(SD = ..., logit scale, +/-1 SD =
  [lo, hi])`, and a custom ETA prints no note instead of `CV% = N/A`
  ([#543](https://github.com/FeRx-NLME/ferx-r/issues/543); ferx-core
  `deaa92f6`).

- **The `Structural:` line of `print()` and `summary()` names each theta block
  once**, as `PLACEBO[STUDY, TIME] (18 coefficients)`, instead of listing
  every level, whatever the block's size; the levels stay in the THETA table
  and `fit$theta` ([#538](https://github.com/FeRx-NLME/ferx-r/issues/538)).

- `sir_ci_theta`, `sir_ci_omega`, `sir_ci_sigma` and `sir_ci_kappa` now fall
  back to `THETA<i>` / `OMEGA(i,i)` / `SIGMA(i)` / `KAPPA<i>` for each empty or
  `NA` name, not only when the name count is wrong, by the same rule the kappa
  print labels use. A malformed interval vector is refused instead of dropped
  or shifted: an odd-length one from the engine, and, in `ferx_load_fit()`, a
  `sir.ci_*` pair list with a `null`, missing or non-numeric bound (#557).

- **`ferx_save_fit()` writes large kept SIR pools quickly** (#556): the retained
  draws (`sir.resamples_packed`) go to `fit.json` as one matrix instead of one
  list per value, so a 10000 x 50 pool saves in well under a second instead of
  ~18 s. The bundle holds the same values in the same shape.

- **`ferx_sir()` / `ferx_covariance()` say to re-fit a text-ID fit that
  predates `fit$subject_ids`** (#555): on such a fit with no random effects and
  no `[individual_parameters]` (e.g. kept with `saveRDS()`), the IDs come from
  `fit$sdtab$ID`, which holds a text ID's position, and the engine refused the
  population as not the fit's. The refusal now adds that cause and the advice
  to re-fit with `ferx_fit(model, data)`; the engine's message and code are
  unchanged.

- **`ferx_sir()` and `ferx_covariance()` run on a fit without random effects
  again**, such as the bundled `binary_logistic` example
  ([#550](https://github.com/FeRx-NLME/ferx-r/issues/550)). Since
  [#468](https://github.com/FeRx-NLME/ferx-r/issues/468) both read the
  fit's subject IDs from `fit$ebe_etas` or `fit$individual_estimates`, and a
  fit with no etas and no `[individual_parameters]` has neither, so both
  stopped with "the fit carries no subject IDs". Every fit now carries
  `fit$subject_ids`: each subject's ID verbatim, in fit order, with or
  without random effects. A fit made before this falls back to one ID per
  `fit$sdtab` subject block, which is right for numeric IDs.

- **`ferx_load_fit()` loads a fit without random effects**
  ([#461](https://github.com/FeRx-NLME/ferx-r/issues/461)). It stopped with
  `'data' must be of a vector type, was 'NULL'`, because the bundle's empty
  omega came back as `NULL` rather than a 0 x 0 matrix. `ferx_save_fit()`
  also wrote such a fit's `ebes.csv` with no rows. It now writes one row per
  subject, as ferx-core does, so ferx-core's loader reads the bundle and
  `fit$subject_ids` survives the round trip.

- **SIR draws survive `ferx_save_fit()` / `ferx_load_fit()`**
  ([#549](https://github.com/FeRx-NLME/ferx-r/issues/549)). A fit that kept
  its draws (`ferx_sir(fit, sir_keep_samples = TRUE)`, or `ferx_fit(...,
  sir = TRUE, settings = list(sir_keep_samples = TRUE))`) lost them on save,
  so `ferx_simulate_with_uncertainty(method = "sir")` refused the reloaded
  fit. The writer now fills `sir.resamples_packed` in `fit.json`, in the
  shape ferx-core writes it (one array per draw), and the loader restores
  `sir_resamples`, `sir_resamples_n` and `sir_resamples_dim`, so the
  reloaded fit simulates `identical()` results. The draws are the bulk of
  such a bundle: `n_resamples x n_packed x 8` bytes, and about as much in
  the compressed `.fitrx` (1000 warfarin draws added 60 kB). Columns are in the
  engine's packed parameter space; a per-column descriptor is
  [ferx-core #1863](https://github.com/FeRx-NLME/ferx-core/issues/1863).
  Bundles without draws load as before. Saving refuses draws that are non-finite
  or lack `sir_resamples_n` / `_dim`, and loading refuses a bundle whose
  draws are not equal rows of numbers, instead of returning them shifted.
  `ferx_sir()` run without
  `sir_keep_samples` now drops the input fit's draws instead of keeping
  ones from an earlier run beside its new intervals. The error for a fit
  without draws names both calls above; it used to say to re-fit with
  `sir_keep_samples` in `settings`, which `ferx_sir(fit)` makes unnecessary.

- **`ferx_load_fit()` keeps the row names of `sir_ci_theta`, `sir_ci_omega`
  and `sir_ci_sigma`** ([#482](https://github.com/FeRx-NLME/ferx-r/issues/482)):
  the declared names, with `THETA<i>` / `OMEGA(i,i)` / `SIGMA(i)` when a
  name is missing, as on the live fit.

- `print()`'s check of `kappa_param_types`, `eta_param_types` and
  `covariance_status` now takes the known random-effect scales and covariance
  statuses from the compiled engine glue that reads them, instead of a copy
  in R, so a scale or status a newer ferx-core adds no longer makes `print()`
  refuse a valid fit with a `ferx_fit_field_error` ([#551](https://github.com/FeRx-NLME/ferx-r/issues/551)).

- `print()` of a fit whose `se_kappa` has an `NA` entry (e.g. a `.fitrx` with a
  null entry) shows `SE = N/A` in that KAPPA row instead of `SE = NaN`. The
  ferx-core pin moves past ferx-core #2225, which prints any non-finite SE in
  the THETA/OMEGA/SIGMA/KAPPA rows as `N/A` (#546).

- **`print()`'s OMEGA_IOV rows are ferx-core's console rows**
  ([#470](https://github.com/FeRx-NLME/ferx-r/issues/470)). R printed
  its own copy of them, which had drifted from the engine: a log-normal
  kappa's CV% was `sqrt(exp(var) - 1) * 100` where the console prints
  `sqrt(var) * 100`; a weighted kappa's weight line always said `SD =`, also
  under a CV% row, and had no `logit scale` tag; and both kept their CV%/SD
  when the covariance step failed or fell back to SIR, which the console
  hides. The rows now come from ferx-core's own formatter, so they cannot
  drift again. A FIX kappa reads `KAPPA_V [FIX] = ...  SE = ---`, as on the
  console, and pooled kappa shrinkage moves from the row to the SHRINKAGE
  section next to the ETAs. A fit whose `kappa_param_types` holds an `NA` or
  an unknown scale, or whose `covariance_status` is `NA` or unknown, is
  refused by `print()` with a `ferx_fit_field_error` naming the field
  ([#545](https://github.com/FeRx-NLME/ferx-r/issues/545)), not an
  unexplained engine error. `fit$se_kappa` is documented as what it always
  was, one SE per kappa (the diagonal) for a `block_kappa` too; the R code
  that read it as a packed triangle is gone.

- **Subject IDs survive `ferx_save_fit()` / `ferx_load_fit()` as the same
  text** ([#475](https://github.com/FeRx-NLME/ferx-r/issues/475)). An ID
  spelled `NA` came back as a missing value, and an ID with a comma or a
  quote (`Smith, 2019`, the usual MBMA study name) split its row in
  `ebes.csv`, `ebes_kappa.csv` and `conddist.csv`, so `ferx_sir()` and
  `ferx_covariance()` refused the reloaded fit although the live one ran.
  Bundle text cells are now quoted as ferx-core's own writer quotes them.
  `predictions.csv` now carries each row's subject ID as text, as
  ferx-core writes it. The R writer put `sdtab`'s number there, so ferx-core's
  loader refused any bundle whose IDs were not plain numbers (`001`, `PT01`).
  `ferx_load_fit()` turns the text back into that number, so a reloaded
  `fit$sdtab$ID` is now numeric, as on the live fit, also for bundles
  ferx-core wrote (it used to come back as the text ID).

- `ferx_fit(output = )` now reports warnings and errors raised while writing
  the `.fitrx` bundle under its own name (`ferx_fit: ...`) instead of
  `ferx_save_fit: ...`, a function the caller never called. Condition classes
  such as `ferx_data_edited_error` are kept (#537).

- `ferx_sir()` refuses a `sir_samples` / `sir_resamples` beyond the integer
  range (`3e9`) or `Inf` with its own "must be NULL or a single positive
  integer" message instead of R's "missing value where TRUE/FALSE needed",
  and accepts any whole `sir_seed` from 0 to 2^53, since the engine's seed is
  64-bit (#536).

- **A settings record from another ferx no longer blocks a fit.**
  `ferx_load_fit()` used to refuse a whole `.fitrx` bundle whose
  `scoring_settings` or `sir.settings` record named a setting this ferx does
  not know - one written by a newer ferx-core. It now loads the bundle and the
  record without those keys, with a warning of class
  `ferx_settings_record_dropped_warning` naming them (#857). A record on a fit
  in memory that lacks a setting (one saved before the engine recorded it, as
  in a fit kept with `saveRDS()`) is read with the value that engine ran under,
  instead of being refused with `missing key`:
  `inner_restarts` as its default,
  `inner_screen` as `0` (the screen that fit did not run) and
  `gradient_method` as `"auto"`. An unknown or missing key on a fit in memory
  is still refused by name, and the error now says how to recover: remove or
  restore the key, or set the record to `NULL`
  ([#535](https://github.com/FeRx-NLME/ferx-r/issues/535)).

- **`ferx_covariance(fit)` and `ferx_sir(fit)` repeat the in-fit steps
  exactly** ([#511](https://github.com/FeRx-NLME/ferx-r/issues/511),
  [#472](https://github.com/FeRx-NLME/ferx-r/issues/472)). They ran under
  the engine's default inner-loop and ODE settings and SIR `sir_df`,
  whatever the fit used: on warfarin, a fit with `inner_maxiter = 5` had an
  in-fit SIR effective sample size of 1.00 and a standalone one of 1.62
  (`sir_df = 3`: 113.7 against 119.6), and `inner_tol = 1e-3` moved the
  covariance by 6e-3 relative. Even at
  default settings `ferx_covariance(fit)` differed from the in-fit step in
  the last digits (warfarin_iov SE 0.76168056 vs 0.76168066), because Omega
  was rebuilt from `fit$omega` rather than the optimizer's own factor. Both
  steps now read `fit$scoring_settings`, `fit$sir_settings` and
  `fit$packed_estimate`, and are `identical()` to the in-fit results. After
  `ferx_load_fit()` the covariance differs in the last digits again, since
  bundles carry no packed estimate. A fit with no record (one saved before
  this) is scored as before. A fit whose estimates were edited after the
  fit does not use its packed estimate.

- **`ferx_covariance()`, `ferx_sir()` and `ferx_calc_npde()` no longer refuse a
  fit whose re-read data are its own** (#530): on a fit that records a
  population fingerprint but no reader settings, the legacy selection guard
  credited a dropped row to the first clause matching it, so a call-time
  `ignore =` whose rows the model file's `accept =` drops anyway was named as
  lost. The guard now reads the data the way the step will and compares it with
  the fit's fingerprint; the same population runs, and only a fit with no
  fingerprint to compare is refused on the clause names alone.

- **`ferx_covariance()` and `ferx_sir()` run on the fit's thread width, and
  report the width they ran on.** (#527) Both used to run on the engine's
  default width (every core) whatever the fit was pinned to, while still
  reporting the fit's `n_threads_used`. They now take a `threads` argument:
  `NULL` (the default) uses `fit$n_threads_used`, `0` the engine default, and
  a positive integer pins the width. The returned fit's `n_threads_used` is
  the width the step ran on. Results do not depend on the width.

- **`ferx_covariance(fit)`, `ferx_sir(fit)` and `ferx_calc_npde(fit)` use
  the data selection the fit was made with**
  ([#462](https://github.com/FeRx-NLME/ferx-r/issues/462),
  [#416](https://github.com/FeRx-NLME/ferx-r/issues/416)). They re-read
  `fit$data_path` with the model file's `[data_selection]` only, so a
  selection passed through `ferx_fit(ignore =, accept =, ignore_ids =)` was
  lost: covariance and SIR silently scored other rows than the fit (standard
  errors 2e-5 to 2e-4 off relative, an SIR effective sample size of 369 for
  the in-fit 382), `ignore_ids =` and npde refused with a wrong cause, and
  npde on a theta level-block fit refused levels the fit had excluded. The
  fit now records the reader settings it read its data with and the engine's
  fingerprint of what it read, as `fit$reader_settings` and
  `fit$population_fingerprint` (the engine's JSON, about 270 bytes per
  subject); the three steps re-read the fit's own rows and covariance / SIR
  verify them against the fingerprint. `ferx_save_fit()` / `ferx_load_fit()`
  keep both under the keys ferx-core writes. A fit made before this change
  whose `fit$exclusions` show a clause, or whose `settings =` set an
  `iov_column`, that its model file does not state is refused, naming it,
  instead of being scored on other data. `ferx_calc_npde(model = )` replays
  only the fit's selection on the override's own reader settings.

- **`ferx_load_fit()` loads a bundle whose `iov_occasion` it does not
  recognise** ([#524](https://github.com/FeRx-NLME/ferx-r/issues/524)). A value
  other than `"column"`, `"per_dose"` or `{"time_windows": [...]}` - a newer
  ferx-core's variant, or a hand-edited key - used to stop the whole load. The
  field is now dropped with a `ferx_iov_occasion_dropped_warning` naming the
  value, `fit$iov_occasion` is `NULL`, and `ferx_sir()` / `ferx_covariance()`
  fall back to the model file's rule, as for a bundle saved before ferx-core
  #1783.

- **`ferx_fit()` no longer labels a failure with a validation code that does
  not apply to it** ([#521](https://github.com/FeRx-NLME/ferx-r/issues/521)).
  - A fit interrupted with Ctrl-C now raises a condition of class
    `ferx_cancelled`, and a panic in the engine one of class `ferx_panic`
    (both also `error`), with no `code`. Before, on a model and data where
    validation found exactly one error, either came back as a
    `ferx_engine_error` carrying that unrelated code
    (`ferx_fit: cancelled by user [E_IOV_MISSING_OCC]`).
  - A failure the engine raised without a code is labelled from re-validating
    the model and the data only when the call changes nothing that
    re-validation cannot see. With `settings =`, `ignore =`, `accept =`,
    `ignore_ids =`, `method =`, `covariance =` or another argument that
    overrides `[fit_options]`, only a model that does not parse is still
    labelled that way; any other failure without a text match keeps no code
    rather than a code that may describe a different fit.

- **`ferx_fit()` no longer labels a bad `settings =` entry with an unrelated
  diagnostic code** ([#517](https://github.com/FeRx-NLME/ferx-r/issues/517)).
  On a model and data with exactly one validation error, a reserved, unknown
  or mis-valued setting was refused as a `ferx_engine_error` carrying that
  error's code: `settings = list(sir = TRUE)` on an IOV model without an
  occasion column read "setting `sir` conflicts with a dedicated ferx_fit()
  argument ... [E_IOV_MISSING_OCC]". A refusal of the call itself is now a
  plain error with no code. The model's and the data's own refusals keep
  theirs.

- **`ferx_sir()` and `ferx_covariance()` run on a fit whose `iov_occasion`
  was passed only through `settings =`**
  ([#512](https://github.com/FeRx-NLME/ferx-r/issues/512)). With the model
  file setting no rule and the data no occasion column, both refused the fit
  after ferx-core #1790 ("this fit records no IOV occasion rule"), and before
  it ran without occasions. The fit now records the rule as
  `fit$iov_occasion` (`"column"`, `"dose"` or `"time(24, 48)"`), hands it to
  both steps, and `ferx_save_fit()` / `ferx_load_fit()` keep it under the key
  ferx-core writes. `ferx_sir()` then repeats the fit's own SIR exactly.

- **`ferx_fit()` no longer warns about a `[fit_options]` "conflict" between two
  spellings of one value.** (#515) The check compared the model file's value
  with the call's as text, so a file `gradient = autodiff` against
  `gradient = "ad"`, `bloq_method = none` against `"drop"`, `method = [saem,
  imp]` against `c("saem", "imp")`, or `ode_reltol = 1e-4` against `0.0001`
  each warned that the call overrode the file. Both values are now read the way
  the engine reads them and compared after that, so only a real difference
  warns, with the same message as before. A value the engine refuses is still
  compared as text.

- **A model file that pins `threads` in `[fit_options]` now takes effect from
  `ferx_fit()`** ([#505](https://github.com/FeRx-NLME/ferx-r/issues/505)).
  `threads = NULL` (the default) was sent to the engine as "engine default",
  which overwrote the file's value, so a file with `threads = 16` ran on at
  most 8 workers without a message. This is the `threads` case that the
  FeRx-NLME/ferx-core#558 fix missed. `NULL` now keeps the file's value.
  `threads = 0` still asks for the engine default by name and overrides the
  file. **Visible change:** a file that pins a count now runs on that count,
  even on a machine with fewer cores. Separately, a file `threads = auto` with
  an explicit `threads = 0` no longer triggers an override warning, since both
  mean the engine default. `ferx_fit_async()` gets both changes.

- **`ferx_sir()` and `ferx_covariance()` report a model file edited after
  the fit as edited** ([#492](https://github.com/FeRx-NLME/ferx-r/issues/492)).
  An edit that adds a theta level block (`theta TVKA[ID, ...]`) or a
  symbolic centre (`center = median`) used to be refused with "this fit
  carries no theta level bindings" or "this fit carries no data-derived
  bindings", which blames the fit. The model file is now checked against
  `fit$model_hash` first, so both edits get ferx-core's
  `model hash mismatch ... The .ferx file has changed since the fit was
  produced`. So does an edit that leaves the file unparsable: the hash is
  compared before the file is parsed. A fit with no recorded hash is not
  checked, as before. On such a fit a model file that does not parse is now
  reported as `ferx_sir: <parser message>` (or `ferx_covariance: ...`)
  instead of `ferx_sir: error parsing model at <path>: <parser message>`,
  so the message no longer names the file
  ([ferx-core #1807](https://github.com/FeRx-NLME/ferx-core/issues/1807)).

- **An explicit `optimizer_trace`, `scale_params` or `inits_from_nca`
  argument now wins over both `settings` and the model file** (#509). Given
  both as an argument and in `settings`, `optimizer_trace` and `scale_params`
  failed with "`settings` must be a uniquely-named list"; now the argument is
  used. An explicit `FALSE` is also sent to the engine, so it turns off a
  model file's `[fit_options] optimizer_trace = true` (or `scale_params`,
  `inits_from_nca`) instead of leaving it on. Left at its default, the
  argument sends nothing and a `settings` or model-file value is used.

- **A `ferx_fit(method = ...)` chain sets `interaction` as the same model-file
  `method` line does** (#506): a final `focei` turns it on, a final `foce` off,
  and any other final stage keeps the default (on). The call used to switch it
  off for every chain not ending in `focei`, so `method = "vi"`,
  `c("saem", "imp")` or `c("vi", "laplace")` scored CWRES, SIR and the
  reported objective without interaction where `[fit_options] method = ...`
  used it.

- **`ferx_sir()` and `ferx_covariance()` refuse a `[mixture]` fit with
  per-class `omega(k)` / `sigma(k)` overrides by name**
  ([ferx-core #1704](https://github.com/FeRx-NLME/ferx-core/issues/1704),
  [#1765](https://github.com/FeRx-NLME/ferx-core/issues/1765)). The fit R
  hands the engine carries no fitted override values. With it, `ferx_sir()`
  used to stop on a covariance dimension mismatch and `ferx_covariance()`
  returned no matrix. Both now stop with an error that names the overrides.
  The in-fit covariance step and SIR of `ferx_fit()` are unaffected. Since
  [#511](https://github.com/FeRx-NLME/ferx-r/issues/511) the overrides are
  read from `fit$packed_estimate`, which a `.fitrx` bundle also carries
  ([ferx-core #1815](https://github.com/FeRx-NLME/ferx-core/issues/1815)),
  so the refusal is left for a fit without one: a SAEM, IMP or Bayes fit,
  or one loaded from a bundle saved before the key. `ferx_covariance()` on
  a fit that carries it reproduces the in-fit matrix exactly, with a direct
  `p(1) = P1` mixing probability, a kappa or a `block_sigma` too; it had
  returned `"failed"` with a Hessian flat in the class-2 theta and the
  mixing probability
  ([#441](https://github.com/FeRx-NLME/ferx-r/issues/441)).

- **`ferx_covariance()` refuses a `kappa` fit that has lost its kappa
  matrix** ([#473](https://github.com/FeRx-NLME/ferx-r/issues/473)). With
  `fit$omega_iov` missing it silently computed standard errors around the
  model file's *initial* kappa instead of the fitted one: on `warfarin_iov`
  started at `KAPPA_CL ~ 0.4`, the kappa entry of `cov_matrix` came out
  0.26 instead of 0.049, with no error. It now stops with the message
  `ferx_sir()` gives since #465. A kappa matrix of the wrong size, which used
  to fail with an engine panic (`Gemv: dimensions mismatch`), gets the same
  named refusal. An intact fit, with or without IOV, gives identical results.
  The two functions now rebuild the fit through one shared builder, so this
  check cannot drift between them again.

- **`ferx_sir()` and `ferx_covariance()` run on any subject IDs**
  ([#468](https://github.com/FeRx-NLME/ferx-r/issues/468)). Both refused
  every dataset whose IDs were not exactly `1..n` in file order (`101, 102,
  ..`, gaps, descending, `PT001`): the fit they rebuild for the engine gave
  its subjects made-up IDs `1..n`, which the engine's check against the data
  rejected. They now pass the fit's own IDs, and the same data under any
  labels gives identical standard errors and SIR intervals. A fit that
  carries no subject IDs at all is refused with a message naming the two
  fields it looked at. `ferx_load_fit()` now reads the ID column of `ebe_etas`,
  `covtab`, `ebe_kappas` and `cond_dist` verbatim: IDs such as `001` or `1.0`
  used to come back as `1`, so a loaded fit with them was refused too.

- **`ferx_sir()` resamples an IOV fit around its fitted kappa, and a FOCEI
  fit under the FOCEI inner loop**
  ([#465](https://github.com/FeRx-NLME/ferx-r/issues/465)). Standalone SIR
  on a model with a `kappa` (every MBMA fit) silently rebuilt the fit at the
  model file's *initial* kappa and resampled around the wrong centre: on the
  MBMA example without its level block it reported ESS 1.8 against the
  in-fit SIR's 212, with intervals to match. On every FOCEI fit it also ran
  the FOCE inner loop, because it read a `fit$interaction` field the fit
  never carries. `ferx_sir(fit, ...)` now reproduces `ferx_fit(sir = TRUE)`
  exactly for the same seed and sample sizes (since ferx-core
  [#1710](https://github.com/FeRx-NLME/ferx-core/issues/1710), also for a
  FOCE fit whose method comes from the model file), so **standalone SIR
  intervals change on every IOV fit and every FOCEI fit**; a FOCE fit
  without IOV is unchanged. A kappa fit whose `fit$omega_iov` has been
  removed is now refused rather than resampled around the initial value, and
  `ferx_covariance()` now stops on a `fit$omega_iov` that is not a square
  matrix instead of treating it as "no IOV". `ferx_sir()` still runs with the
  default `sir_df`, inner-loop settings and call-time ODE tolerances
  (`settings = list(ode_reltol = ...)`), whatever the fit used
  ([#472](https://github.com/FeRx-NLME/ferx-r/issues/472)).

- **`print()` shows `FIXED` for the standard error of a FIX parameter, and
  `fit$estimates` gives it `NA`**
  ([#451](https://github.com/FeRx-NLME/ferx-r/issues/451)). The engine
  reports SE 0 for a parameter it held, so a fixed theta printed `SE 0` and
  `%RSE 0.0`, and a fixed omega, sigma or kappa printed `SE = 0.000000`, as if
  it were perfectly determined. Every MBMA fit showed this on its
  `sigma ... FIX` (`weight = SE`). The SE of a fixed theta, omega (diagonal
  and the off-diagonals of a fixed block), sigma or kappa now prints as
  `FIXED`, with or without a covariance step. `fit$estimates` has a new
  `fixed` column, and a fixed row's `se`, `rse_pct` and intervals are `NA`.
  The decision comes from the fit's `theta_fixed` / `omega_fixed` /
  `sigma_fixed` / `kappa_fixed` flags, never from the SE itself: a free
  parameter whose SE is 0 still prints 0. A fit without those flags (from
  ferx 0.4.0) prints as before. `ferx_se()` follows the table (see Breaking
  changes).

- **`ferx_save_fit()` warns when a fit carries no FIX flags**
  ([#452](https://github.com/FeRx-NLME/ferx-r/issues/452)). A fit made by
  ferx 0.4.0 and kept with `saveRDS()` has no `*_fixed` vectors, and the
  bundle recorded each of its parameters as estimated, without a word. The
  bundle still has to record something, but `ferx_save_fit()` now names the
  classes whose flags are unknown, and says to refit. The flags are not
  recovered from the model text: no R-reachable parser returns them for
  omega, sigma or kappa, and a parser's theta flags miss the thetas the
  engine fixes because they do not affect the objective.

- **`ferx_save_fit()` keeps the FIX flags of a fit made in this session**
  ([#436](https://github.com/FeRx-NLME/ferx-r/issues/436)). A fresh fit
  carried no per-parameter FIX flags, so the bundle recorded every theta,
  omega, sigma and kappa as estimated, and so did `ferx_load_fit()` and any
  other reader of it. `ferx_fit()` now returns `theta_fixed`, `omega_fixed`,
  `sigma_fixed` and `kappa_fixed`, the bundle stores them, and
  `ferx_runlog()` now prints `FIXED` for a fixed theta, omega or sigma of an
  in-memory fit.

- **An additive or logit kappa no longer prints a CV%**
  ([#1643](https://github.com/FeRx-NLME/ferx-core/issues/1643)). The
  `OMEGA_IOV` rows of `print()` gave every kappa a log-normal CV%, so the
  additive, `NARM`-weighted `KAPPA_ARM` of the `mbma_placebo` example
  (variance about 156) printed `CV% = 7.6e35` written out in full. A kappa row now shows `(CV% = ...)` for a
  log-normal kappa, `(SD = ...)` for an additive one and
  `(SD = ..., logit scale)` for a logit one, and nothing for any other
  expression. A weighted kappa's SD reads `at weight 1`, the SD of a
  one-subject arm, and the SD at the typical weight follows on the next
  line as before. The new `fit$kappa_param_types` holds each kappa's
  scale, parallel to `kappa_names`. `fit$estimates` gains a `scale` column
  with the scale of each omega and kappa row (`NA` on theta and sigma
  rows). `transform` stays `"variance"` on those rows, and their intervals
  are unchanged. A `.fitrx` saved before this version carries no kappa
  scale: it loads with `kappa_param_types` empty and prints as before.

- **Each ETA's scale is matched to the ETA by name**
  ([#438](https://github.com/FeRx-NLME/ferx-r/issues/438)). The engine lists
  `eta_param_info` in `[individual_parameters]` statement order. It can skip
  an ETA, and it lists an ETA once for each parameter it enters. ferx read
  that list by position, so when the ETAs were declared in a different
  order from the statements, `print()` gave each ETA another ETA's scale.
  For example, with `omega ETA_V` declared before `omega ETA_CL` and
  `CL = TVCL * exp(ETA_CL)` written before `V = TVV + ETA_V`, it printed
  `ETA_V` as log-normal with a CV%, and `ETA_CL` as additive. Each ETA now
  takes the scale of its own entries. An ETA whose entries disagree is
  `custom`, and one with no entry stays log-normal.
  `fit$eta_param_types`, `fit$eta_linked_theta` and `ferx_load_fit()` (for
  a bundle written by ferx-core, which keeps the statement order) all use
  the name. A `.fitrx` written by `ferx_save_fit()` before this version
  keeps the labels it was saved with. The old writer stored the mismatched
  types under each ETA's own name, and the bundle carries nothing a loader
  could correct them from. Re-fit to get the corrected labels. Estimates
  are unaffected.

- **`ferx_model_get_section()` and `ferx_model_set_section()` address
  instance-named sections**
  ([#445](https://github.com/FeRx-NLME/ferx-r/issues/445)). Headers are now
  read with the engine's grammar, the one `ferx_model_validate()` uses since
  #306. An instance-named section is addressed as its header reads
  (`"event_model cause_a"`), and a bare type addresses the unnamed header of
  that type (`[event_model]`, also beside named instances of it) or, when
  there is none, the type's only instance (`"covariate_nn"`). A bare type
  with several instances and no unnamed header, such as `"event_model"` in
  `tte_competing_risks`, is refused with the instances to choose from, where
  it used to report the section missing. A duplicated header is refused
  rather than one copy picked. The type matches case-insensitively and the instance exactly, as in the engine.
  A `[0.01, 0.1]` row of a multi-line `block_omega` is no longer taken for a
  section header, and a header followed by a comment is recognised.

- **`ferx_model_validate()` accepts binary and time-to-event models, and sees
  instance-named sections**
  ([#306](https://github.com/FeRx-NLME/ferx-r/issues/306)). It required
  `[individual_parameters]`, `[structural_model]` and `[error_model]` from an
  R-side list, so the bundled `binary_logistic`, `tte_competing_risks`,
  `tte_gompertz` and `tte_weibull` models were reported INVALID although the
  engine accepts them. Which sections a model needs now comes from the engine:
  a missing one is its `E_MISSING_BLOCK` diagnostic, and the report marks that
  section `[MISSING]`. The engine names the first missing section, where the
  old list named every one. Present sections are no longer tagged
  `(optional)`. A header with an instance name, such as
  `[event_model cause_a]`, is now read as a section. It used to be taken for
  a body line, so the header and its body were appended to the section before
  it, and `event_model` and `covariate_nn` were never listed.

- **The `ss_absorption`, `infusion_absorption` and `adaptive_vanco_loading`
  examples pass `ferx_model_validate()`**
  ([#410](https://github.com/FeRx-NLME/ferx-r/issues/410)). Each declared a
  free omega starting at `0.0` or `1e-10`, which the engine refuses as a start
  on the optimizer's lower rail (`E_OMEGA_INIT_AT_RAIL`), so the validator
  reported the shipped models INVALID and the commented-out fits in the first
  two scripts were refused as written. They now say `omega ETA_CL ~ 0.0 FIX`.
  The two prediction examples give identical output. `adaptive_vanco_loading`
  no longer draws a vanishing eta (SD `1e-5`), so its simulated doses and
  concentrations move by less than 0.03 %.

- **`fit$cov_matrix` and `fit$cor_matrix` carry row and column names on IOV
  models** ([#437](https://github.com/FeRx-NLME/ferx-r/issues/437)). Any
  model with a `kappa` used to come back with no names at all, from
  `ferx_fit()` and from `ferx_covariance()`. The labels now come from the
  engine in its own packing order: thetas, omega, sigma, then the kappas,
  named like the omega block (`KAPPA_CL`, or `KAPPA_CL,KAPPA_V` within a
  `block_kappa`). A `[mixture]` per-class override is labelled with its
  class, as in `ETA_CL (class 2)`. `fit$cov_fixed` takes the same names.

- **A fit with a `FIX` parameter no longer warns "One or more diagonal
  elements are non-positive"**, in `ferx_fit()`, `ferx_covariance()` or
  `ferx_load_fit()` ([#424](https://github.com/FeRx-NLME/ferx-r/issues/424)).
  That was every MBMA fit, since `sigma ... FIX` with `weight = SE` is the
  standard inverse-variance weighting. The new `fit$cov_fixed` marks the
  coordinates of `cov_matrix` the engine held rather than estimated (a `FIX`
  parameter, or a structural-zero covariance of a mixed block omega), and
  their rows and columns of `cor_matrix` are `NA`. A non-positive variance
  on an *estimated* parameter still warns, now naming the parameter; before,
  a negative one slipped past the check with only R's `NaNs produced`.

- **`ferx_predict_survival()` now relays the engine's findings** (#433). Both
  the model-file and the `fit =` path return the non-fit bundle
  `ferx_predict()` reports - parse warnings, data-reader findings, the
  model/data checks and a joint PK-TTE hazard's ODE solver diagnostics - on the
  `simulation_warnings` attribute and as one R warning. The attribute is now
  always present (empty for a clean run) instead of appearing only with an
  occasion note. Needs ferx-core's `predict_survival_diag` (ferx-core #2164).

- **`ferx_predict()` no longer reports `W_CMT_DEFAULTED` / `W_NO_DOSES` on a
  compartment-free model**, such as the `emax_timecourse` example, where
  `ferx_fit()` and `ferx_simulate()` already stayed quiet
  ([ferx-core#1645](https://github.com/FeRx-NLME/ferx-core/issues/1645),
  [#426](https://github.com/FeRx-NLME/ferx-r/issues/426)). A model with
  compartments and no doses still gets `W_NO_DOSES`.

- **`ferx_predict()` now reports the engine's non-fit warning bundle**:
  model-parse, model/data, experimental-feature and ODE-solver findings, not
  only the data reader's findings
  ([#426](https://github.com/FeRx-NLME/ferx-r/issues/426)).

- **`ferx_simulate_with_uncertainty()` now reports its warnings**, including
  a note naming each parameter draw skipped because it landed in the
  flip-flop regime. Before, it relayed only the data reader's findings, and
  a skipped draw went unmentioned
  ([#426](https://github.com/FeRx-NLME/ferx-r/issues/426)).

- **`ferx_simulate_adaptive()` relays the engine's full warning bundle** for
  the run, model/data and ODE-solver findings included, instead of the data
  reader's findings alone. A dataset with no dose rows still raises no
  `W_NO_DOSES` there
  ([#426](https://github.com/FeRx-NLME/ferx-r/issues/426)).

- **A `ferx_save_fit()` / `ferx_load_fit()` round trip now gives back
  `sigma`, `cov_matrix`, `sdtab` and the per-subject tables `identical()` to
  the live fit, names and column types included** (#417). The reloaded
  `cov_matrix` (and so `cor_matrix` and `cov_fixed`) had no row or column
  names, since `fit.json` stores none; they are now taken from the engine's
  labels for the bundled model file laid out on the fit's own levels, the
  ones `ferx_fit()` names the matrix with (a model file that no longer hashes
  to `model_hash` leaves it unnamed), so bundles written before this fix - and bundles written by ferx-core
  itself - load named too. `fit$sigma` and `fit$sigma_types` are now named by
  `sigma_names` on the live fit, as a reloaded fit already had them. A column
  of whole numbers or of missing values in `sdtab`, `ebe_etas`, `covtab`,
  `ebe_kappas` or the conditional-distribution table used to load as integer
  or logical, where the live fit has double (`sdtab$N_OBS` always did); it
  now loads as double.

- **A `ferx_save_fit()` / `ferx_load_fit()` round trip now gives back every
  number bit for bit.** (#415) Theta, omega, sigma, the covariance matrix and the
  CSV tables (sdtab, EBEs, covtab, conditional distributions, trace) used to
  be written with 15 significant digits, so a reloaded fit's estimates moved
  in their last bit and its predictions by about 1e-14 (the warfarin
  example's by up to 1.4e-14). `fit.json` is now written with 17 significant
  digits, and each CSV double with the shortest text that reads back
  exactly. R's own number parser is not correctly rounded on every platform
  (on aarch64, up to four in five 17-digit numbers come back off, depending
  on magnitude), so
  the loader reads those columns through jsonlite's parser instead. The
  trace file an `optimizer_trace = TRUE` fit reads from the engine goes
  through the same reader. A bundle written before this fix still loads, with
  the 15 digits it was written with.

- **Engine fixes from ferx-core `497f918b..bbda824e`** (#344):

  - **An observation listed before a same-`TIME` steady-state dose reads
    pre-dose**, as NONMEM does; it used to read the post-dose steady state
    ([ferx-core #2510](https://github.com/FeRx-NLME/ferx-core/issues/2510)).
    Predictions and fits on such data change.
  - **Laplace and AGQ fits no longer stop short on a slow descent**
    ([ferx-core #2549](https://github.com/FeRx-NLME/ferx-core/issues/2549)),
    and **one that stalls short of its optimum is reported
    `converged = FALSE`** with a warning naming the predicted gain
    ([ferx-core #2585](https://github.com/FeRx-NLME/ferx-core/issues/2585)).
  - **A `[covariate_nn]` input absent from the covariate map reads as `0`**,
    like every other expression
    ([ferx-core #1331](https://github.com/FeRx-NLME/ferx-core/issues/1331)).
    Fits are unaffected: a missing column is refused before any fit.

- **`FIX` thetas keep their value in multi-start fits and model searches**
  ([ferx-core #3768](https://github.com/FeRx-NLME/ferx-core/issues/3768)). With `n_starts > 1`, and in searches by default, every start but
  the first moved them, and the result reported the moved value as fixed.

- **Closed-form models: wrong predictions or objectives around infusion ends and resets**
  (ferx-core [#3760](https://github.com/FeRx-NLME/ferx-core/issues/3760), [#3764](https://github.com/FeRx-NLME/ferx-core/issues/3764), [#3770](https://github.com/FeRx-NLME/ferx-core/issues/3770)). They needed an infusion end or a
  dose arrival that coincides, or nearly coincides, with another event, such as a reset, and gave no
  warning.

- **Fits with a steady-state infusion and an estimated duration or rate no longer run without
  end** (ferx-core [#3761](https://github.com/FeRx-NLME/ferx-core/issues/3761), [#3766](https://github.com/FeRx-NLME/ferx-core/issues/3766), [#3774](https://github.com/FeRx-NLME/ferx-core/issues/3774)). Such a fit can still end as
  not converged; `settings = list(optimizer = "bobyqa", n_starts = 5)` helps
  ([ferx-core #3780](https://github.com/FeRx-NLME/ferx-core/issues/3780)).

- **`method = "foce"` no longer scores a subject whose ODE solve at `eta = 0` did not finish**
  ([ferx-core #3767](https://github.com/FeRx-NLME/ferx-core/issues/3767)), which gave a wrong OFV and wrong estimates.

- **`method = "laplace"` on ODE models reaches the optimum more reliably, with right standard
  errors** ([ferx-core #3757](https://github.com/FeRx-NLME/ferx-core/pull/3757), pinned in #904). The default `ode_abstol` is
  `1e-8` for such fits, for `1e-6` did not control the second derivatives they use: fits stopped
  short as not converged, and standard errors could be far off. A value you set is kept. Some
  models take up to a third more time.

- **A dose into a compartment that had emptied is no longer partly lost**
  ([ferx-core #3746](https://github.com/FeRx-NLME/ferx-core/pull/3746), pinned in #902). It affected ODE models with an
  elimination by a power below 1, such as `central^0.7`, under the default solver, without a warning.

- **ODE models with `igd()`, `transit()` or another built-in absorption input give the same fit on
  every number of threads** ([ferx-core #3745](https://github.com/FeRx-NLME/ferx-core/pull/3745), pinned in #902). Their OFV can
  differ slightly from earlier versions.

- **Steady-state doses in closed-form models with time-varying covariates, inter-occasion
  variability or resets use the exact steady state**
  ([ferx-core #3735](https://github.com/FeRx-NLME/ferx-core/pull/3735), pinned in #900), instead of a limited number of
  doses. Where none exists (`CL` of 0, for example) a warning says so.

- **Fits with `method = "saem"`, `"imp"` or `"impmap"` no longer converge to a wrong typical
  value beside a fixed one under `block_omega`**
  ([ferx-core #3717](https://github.com/FeRx-NLME/ferx-core/pull/3717), pinned in #898). With the typical value of one of two
  correlated random effects `FIX`, on a bound or without a mu-reference, the other settled away
  from the maximum of the likelihood, whatever the number of iterations. Refit such models.

- **Engine fixes from the new ferx-core pin** (#898): a FOCEI fit whose error magnitude reads
  `sqrt(IPRED)` no longer fails on a prediction of exactly 0
  ([#3710](https://github.com/FeRx-NLME/ferx-core/pull/3710)); an infusion under a bioavailability of zero delivers nothing instead
  of the whole dose ([#3700](https://github.com/FeRx-NLME/ferx-core/pull/3700)); a wrapped `ignore_subjects` list is read to its
  closing bracket, and a malformed `[data_selection]` line is an error instead of being skipped
  ([#3640](https://github.com/FeRx-NLME/ferx-core/issues/3640)); `estimate_natural` is filled for every theta on the log or logit
  scale, however the model writes it ([#3624](https://github.com/FeRx-NLME/ferx-core/issues/3624)).

- **The simulate and predict functions now say when a data selection takes out
  whole subjects, or when there is nothing to return** (#906): a subject whose
  records are all removed by an `ignore` or `accept` condition is named in the
  result's warnings (`W_SELECTION_SUBJECTS_REMOVED`). With a `fit`,
  `selection = "fit"` on data the fit's selection empties is an error instead
  of an empty table. `ferx_predict()` warns when the data hold no continuous
  observation (`W_NOTHING_TO_PREDICT`), and `ferx_simulate()` and
  `ferx_simulate_with_uncertainty()` when they hold no observation at all
  (`W_NOTHING_TO_SIMULATE`); they returned no rows and no reason.

## Documentation

- **The bundled oral examples record their observations on the central
  compartment (`CMT = 2`)**, where they recorded them on the depot
  (`CMT = 1`), which ferx-core 0.5.0 warns about as
  `W_OBS_CMT_NOT_PREDICTED`
  ([ferx-core #3621](https://github.com/FeRx-NLME/ferx-core/issues/3621)).
  Sixteen datasets change - `warfarin` and its variants, `two_cpt_oral_cov`,
  `three_cpt_oral` and `one_cpt_transit_iov` - and so does the dense-grid
  example in `?ferx_simulate`. Estimates, OFV, predictions and simulated
  values are unchanged: a `pk` model predicts the central concentration
  whatever the observation's CMT. Only dose rows stay on `CMT = 1`. What
  does change:
  - `ferx_simulate()` output for these examples reports its rows on `CMT` 2,
    and a fit's `fit$sdtab` gains a `CMT` column, which the engine writes once
    any observation is off CMT 1, so a `ferx_vpc()` stratified by a data
    column keys its records by CMT too. Code that picks observations with
    `CMT == 1` needs `CMT == 2`, or `EVID == 0`.
  - A `.fitrx` bundle saved by an earlier ferx does not load in this one
    anyway (see the `format_version` entry above): refit. A fit of one of
    these examples made with a 0.5.0 development build before this change,
    and kept, no longer matches the installed CSV it points to, so a call
    that re-reads its data (`ferx_vpc()`, for one, with
    `E_POPULATION_MISMATCH`) reports the data as changed: refit it, or point
    it at a copy of the CSV it was made from.

- **`?ferx_fit` and the parameter-transforms article say what the omega,
  kappa and sigma 95% interval in `fit$estimates` is** (#880): the symmetric
  Wald `estimate +/- 1.96 * se`, whose `lower_95` is negative once the RSE
  exceeds about 51%. Omega and kappa are variances, as in NONMEM's `$OMEGA`;
  sigma is an SD, and `?ferx_fit` (`se_sigma`) gives the conversion to a
  `$SIGMA` variance. A negative bound means the parameter is poorly
  determined; whether an ETA is needed is a likelihood-ratio test, whose
  plain chi-squared cut-off is conservative on the variance's boundary.

- The `*_ode` example models (`bioavailability_ode`, `warfarin_ode`, the one-,
  two- and three-compartment `*_ode` twins) now say that their `[odes]` systems
  are linear, so the default `ode_method = "auto"` solves them exactly rather
  than integrating them: their tight `ode_reltol` / `ode_abstol` apply only
  under a named integrator such as `ode_method = "rk45"`. The ODE-analytical
  equivalence test now checks both routes, the exact linear path and RK45,
  against the closed form (#879).

- **The `warfarin_logit_f`, `bioavailability` and `bioavailability_ode`
  examples now ship IV/oral crossover data** (#878). On oral data alone F
  cannot be told apart from CL and V, so the old fits returned F = 0.013 (RSE
  2858%) and F = 0.79 (RSE 31%), both with a condition-number warning. With an
  IV period F is estimated at 0.77 (truth 0.80) and 0.68 (truth 0.70), RSE under 3%,
  without warnings. An `ORAL` data column keeps F off the IV dose, since a
  plain `f = F` scales every dose; the generator is
  `inst/examples/logit_f/simulate_datasets.R`.

- **The README no longer says that building without `nn` saves memory** (#869).
  `nn` adds no dependencies, and measured build time and peak memory are the
  same with and without it, so dropping it only drops Deep Compartment Model
  support. A new section, "Building on a machine short on memory", points at
  `CARGO_BUILD_JOBS=2 R CMD INSTALL .`, which does lower the peak.

- **The frailty RTTE reference's exact MLE is omega^2 = 0.1608, not 0.1646**
  (#847, [ferx-core #3496](https://github.com/FeRx-NLME/ferx-core/issues/3496)):
  0.1646 is the Laplace approximation. `?ferx_fit`'s `saem_px` entry quotes
  0.1608.

- `?ferx_example` links the CC BY-NC 4.0 licence of the `mbma_naproxen` data, and
  the example script and model header say the data are derived from the
  article's supplementary file (columns renamed, `DV` divided by `WPSE`) (#835).

- `?ferx_fit` now says what `maxiter` counts: objective evaluations on the
  NLopt optimizers (`nlopt_lbfgs`, `slsqp`, `mma`, `bobyqa`), iterations on
  `trust_region` and Gauss-Newton, and that `n_iterations` and
  `outer_maxiter` count in the same unit. `ferx_runlog()` labels the budget
  `maxiter:` instead of `Max iterations:` (#823).

- **`ferx_simulate()` documents its row order** (#808): within each replicate, rows are grouped by subject, and within a subject continuous rows come first, then time-to-event, binary and count rows, so on a multi-endpoint model the frame is not in the row order of `data`. Join it back one `SIM` at a time on `ID`, `CMT`, `TIME` and the order within repeated times.

- **`?ferx_fit` no longer says SAEM's HMC proposals need an autodiff build**
  (#804): `fit$saem_n_subjects_hmc` is documented against the engine's analytic
  eta gradient, including which models never use HMC (ODE, IOV, mixture and
  IIV-on-residual-error) and so report `NA`.

- **`?ferx_apply_selection` no longer says an unknown column excludes nothing**
  (#776): a condition on a column the data does not have (or an unparseable
  one) never matches, so an `ignore` on it excludes no record but an `accept`
  on it excludes every record.

- `?ferx_fit` (`threads`) and the README's Docker threads note now state the
  engine's default worker count correctly: the available cores minus one, but
  at least 2 when there are two or more cores (1 on a single core), at most 8.
  They said "floored at 1", so a 2-core machine or `docker run --cpus 2` was
  documented as getting 1 worker instead of 2 (#745).

- **`?ferx_fit`'s `dw_statistic` entry opens with a complete sentence** (#743):
  its first sentence now says that a subject's residual series is split at
  parallel occasions and, under a `correlation ... by` line, at each residual
  block, but not at occasions that follow one another in time, so a reference
  that quotes only the first sentence no longer drops the occasion rule.

- The RStudio Docker instructions now bind RStudio Server to `127.0.0.1` and
  ask you to choose your own password. The old example published it on every
  network interface, with a password printed in the README. The image itself
  never contained a password (#733).

- **`?ferx_fit` no longer says eight starts cost the wall time of one**
  (#721): the "Multi-start optimization" section claimed that
  `n_starts = 8` on an 8-core machine takes about as long as a single run. The
  starts share one thread pool with the per-subject loops, so wall time grows
  with `n_starts` unless a single fit leaves part of that pool idle. The section now says
  so and links to the ferx-core multi-start page for when to use it. The
  comments in the bundled `mm_multistart` model and `ex9_mm_multistart.R`
  carried the same claim and are corrected too.

- **`analytic_cov_hessian` scope** (#664): `?ferx_fit` described the exact
  analytic R-matrix as closed-form Gaussian FOCE/FOCEI only and all-or-nothing.
  It now states the current scope: FOCE, FOCEI, Laplace and AGQ, on closed-form
  and ODE models, with or without IOV. Out-of-scope subjects are differenced on
  their own, with a `W_COV_ANALYTIC_SALVAGE` note.

- **`parameter_scaling` / `scale_params` docs match the engine** (#634):
  `?ferx_fit` said `parameter_scaling = "auto"` applies `"rescale2"` to the
  gradient-based optimizers and recommended it for cold starts. The engine's
  `"auto"` applies `"abs"` to `nlopt_lbfgs` and `slsqp`, leaves `bobyqa`, `mma`
  and `trust_region` unscaled, and uses `"rescale2"` for none of them (it drove
  L-BFGS into a bound on warfarin FOCEI). The entries now also say that an
  identity-packed theta switches magnitude scaling off on the NLopt optimizers,
  and that `"abs"` differs from `scale_params = TRUE` by the near-zero
  identity-theta probe it alone runs (ferx-core #2159).

- **The README no longer calls RK45 the default ODE stepper** (#510). The
  engine default is `ode_method = "auto"`, which solves a linear `[odes]`
  system exactly and otherwise picks the stepper per integration segment, as
  `?ferx_fit` already said. `?ferx_fit` now also links ferx-core's "Letting
  ferx pick the stepper" section, and a test ties the defaults `?ferx_fit`
  documents for the ODE, inner-loop and SIR settings to the engine's own.

- **`?ferx_fit` now documents every `settings` key the engine accepts**
  (#509). About 40 keys that worked but were not listed are now described: the
  variational-inference `vi_*` keys and `agq_eval_only` / `n_agq` in new groups,
  the SAEM M-step and dead-band keys (`mstep_damping`, `mstep_solver`,
  `mstep_draws`, `scale_deadband` and their `saem_*` spellings),
  `ode_auto_switch`, `ode_stiff_abort_after`, `max_unconverged_frac`,
  `min_obs_for_convergence_check`, `report_final_gradient`, `npde_seed`, and
  the neural-network penalties `nn_l2` / `nn_smooth`. A test compares the list
  with the engine's own, so a new engine key without documentation fails CI.

- **`?ferx_predict_survival` now documents what its `simulation_warnings`
  attribute carries** (#433): the engine's parse, data-reader, model/data and
  ODE-solver findings, after any occasion note, as `?ferx_predict` does.

- **The `emax_timecourse` model header no longer suggests a plain `source()`**
  of its example script (#428), which hid the script's auto-printed output. It
  now points to `file.edit()` to step through the script, as `?ferx_example`
  does, with `source(..., echo = TRUE)` for a one-shot run.

- **Transit / inverse-Gaussian IOV docs follow ferx-core #1560** (#411): IOV and
  time-varying-covariate subjects of `one_cpt_transit`, `two_cpt_transit`,
  `one_cpt_ig` and `two_cpt_ig` now run analytic, so `?ferx_fit`'s
  `ode_reltol` / `ode_abstol` name the cases that still fall back to the ODE twin
  (flip-flop, SS or infusion doses, `TIME`-dependent parameters, 24 or more stacked
  IOV random effects). The `one_cpt_transit_iov` example no longer says it reroutes
  to the twin, and its model file now runs the covariance step: on the current
  engine the fit with standard errors takes about 0.3 s, against 2.5 s before.

- **The vignette articles run their fits live** (#374). Their `eval = FALSE`
  chunks with hand-pasted output had gone stale (wrong estimates, labels such as
  `OMEGA(ETA_CL)` the package cannot print, `fit$estimates` listings missing the
  `fixed`, `scale` and `weight` columns, a SIR effective sample size of 4.71 where
  a fit now gives about 365); every fit in `parameter-transforms`,
  `special-features`, `uncertainty-sir` and `derived-output` now runs and prints
  its real output, and R-CMD-check knits every article. The `simulation`
  article's contrast-VPC example no longer assigns into a fit, which fits refuse
  since #713, and `vignette("model-workflow")` saves fits as `.fitrx`, not RDS.

- **Binary and count endpoints: what R does not give yet, and the workaround**
  (#274). `?ferx_predict` and the simulation article say that a
  `[binary_model]` or `[count_model]` endpoint has no prediction function yet
  (`ferx_predict_categorical()` is planned for 0.6.0). They show the
  workaround on `ferx_example("binary_logistic")`: `ferx_simulate()`'s
  `IPRED` is the probability each draw was made around (at the EBEs with
  `etas = fit`, at eta = 0 with an `etas` frame of zeros) and `DV_SIM` gives
  the band. `?ferx_simulate` no longer says a binary row's `IPRED` is `NA`:
  it is the probability, and a count row's is its mean.

- **The `pktte_joint` example now simulates from its fit** (#210). Its closing
  note still said `ferx_simulate()` errors on an ODE-accumulated hazard, which
  has not been true since joint PK-TTE event-time simulation shipped in 0.2.0.
  The script now calls `ferx_simulate(..., horizon = 24)` and shows the sampled
  event and censoring times and the `OBSERVED` flag.

## Internal

- `ferx_model_inspect()`'s reader for a file the engine refuses asks the engine
  which `~ 0 FIX` placeholders it drops (ferx-core `zero_fix_drops`, #3583)
  instead of mirroring that selection in R (#871).

- ferx now builds on ferx-core 0.5.0 (#785): the pin moves to ferx-core
  586c4d26, which carries core #3217 (`AdaptiveSummaryRow::mc_se`) and the
  0.5.0 release (core #3223); `inst/THIRD-PARTY-NOTICES.txt` names the new
  versions. The adaptive summary and decomposition labels now come from
  core's `label()` methods (core #3213) instead of a glue-side table.

- **Model search builds from ferx-core's new `ferx-search` crate** (#777,
  [ferx-core #3185](https://github.com/FeRx-NLME/ferx-core/issues/3185)): the
  glue's `ferx_search_*()` bindings now call `ferx_search::` instead of
  `ferx_tools::`, with no change to any search's behaviour or results.
  `ferx-search` is a third git dependency from the ferx-core repository, pinned
  to the same revision as `ferx-core` and `ferx-tools`; the pin check, the
  sibling build wrapper (which now patches all three and says so in its last
  line), Makevars and Dependabot's ignore list cover it, and the crate list
  lives once, in `tools/ferx-core-lock-lib.sh`.

- **Time-to-event, binary, count and Markov support can no longer be built
  out** (#755): `src/rust/Cargo.toml` turns ferx-core's `survival` and `markov`
  features on through the dependency itself, so the package compiles with any
  `CARGO_FEATURES` choice, including the no-`nn` build
  (`CARGO_FEATURES="--no-default-features --features ci"`), which failed to
  compile since the VPC glue of #738. The package no longer has `survival` or
  `markov` features of its own: the old no-`nn` command,
  `--features ci,survival,markov`, now stops with cargo's `does not contain these features`
  error; drop the two names. `nn` is the only feature that changes what is
  built.

- **A test holds ferx-core's own `.fitrx` loader to the FIX flags
  `ferx_save_fit()` writes**: a bundle with one FIX and one free entry per
  class goes through core's `load_fit()` and back out through core's
  `save_fit()`, and the flags core wrote are the fit's
  ([#453](https://github.com/FeRx-NLME/ferx-r/issues/453)).

- `print.ferx_fit()`'s `--- Correlations ---` blocks under the OMEGA rows and
  a `block_kappa`'s KAPPA rows now report the pairs and correlations ferx-core's
  own `offdiag_corrs` reports (ferx-core #2231), instead of an R copy of its
  rule (the `|cov| > 1e-15` threshold, the pair order and the `param_corr` /
  cov-over-sqrt(var) fallback). The lines keep the documented
  `KAPPA_V ~ KAPPA_CL : cov = ...  (param corr = ...)` labels. The ferx-core
  pin moves to 59a4fe3 (#547).

- **The agent-guidance file is now `AGENTS.md`**
  ([#489](https://github.com/FeRx-NLME/ferx-r/issues/489)). It was
  `CLAUDE.md`, renamed as ferx-core did in
  [ferx-core #1528](https://github.com/FeRx-NLME/ferx-core/issues/1528), so
  any agent that follows the [AGENTS.md](https://agents.md) convention reads
  it. Every reference in the repository moved with it. A new CI step,
  `tools/check-agents-md.sh`, fails in any of three cases, matching names in
  any letter case:
  - a file under the old name is at the root or in a tracked subdirectory;
  - a tracked file other than this one names it, plainly or regex-escaped;
  - `AGENTS.md` is missing or lacks its `# AGENTS.md` title.

  `tools/test-check-agents-md.sh` tests that check against stub repositories.

- **The `simulation_warnings` attribute can only carry a ferx-core
  diagnostics bundle and the glue's own occasion notes**
  ([#432](https://github.com/FeRx-NLME/ferx-r/issues/432)). The glue helper
  that attaches it takes the engine's `*_diag` result itself (through a
  `CoreDiag` trait on `SimulationOutput`, `PredictionOutput`,
  `SurvivalPredictionOutput` and `AdaptiveSimulationResult`) and an
  `OccasionNotes` value that only the occasion-deriving functions can build,
  rather than plain character vectors, so relaying the data reader's raw
  warnings - the #426 regression - no longer compiles through either
  argument. No change to what any call returns.

# ferx 0.4.0

## Breaking changes

- **ferx now builds against the released ferx-core 0.4.0**
  ([`v0.4.0`](https://github.com/FeRx-NLME/ferx-core/releases/tag/v0.4.0),
  commit `2a6076af`). Read the
  [ferx-core 0.4.0 changelog](https://github.com/FeRx-NLME/ferx-core/blob/v0.4.0/CHANGELOG.md#040---2026-09-25)
  before upgrading. The entries below describe the changes that reach R through
  the package's own code; these engine changes reach every `ferx_fit()`,
  `ferx_check()`, `ferx_predict()` and `ferx_simulate()` call without one:

  - **A model file that ran before can now fail to parse**, where the engine
    used to ignore or misread part of it: a call to a function ferx does not
    have (`tanh(ETA_CL)` used to evaluate as `ETA_CL`;
    [ferx-core #1332](https://github.com/FeRx-NLME/ferx-core/issues/1332)); a
    `[fit_options]` or `[error_model]` line that matches no known form
    ([#1390](https://github.com/FeRx-NLME/ferx-core/issues/1390)); more than
    one plain `DV ~` line
    ([#1022](https://github.com/FeRx-NLME/ferx-core/issues/1022)); both
    spellings of one `pk(...)` slot bound to different values
    ([#1048](https://github.com/FeRx-NLME/ferx-core/issues/1048)); a free
    variance declared on the optimizer's lower rail
    ([#1229](https://github.com/FeRx-NLME/ferx-core/issues/1229)).
    `ferx_check()` reports each one.
  - **A dataset that read before can now be refused**: a cell that is not a
    number (`DV = abc` used to score as a measured `0`;
    [#1501](https://github.com/FeRx-NLME/ferx-core/issues/1501)), and a `CENS`
    cell that is not a whole number on a kept Gaussian observation row
    ([#1496](https://github.com/FeRx-NLME/ferx-core/issues/1496)). A whole
    number written as `1.0` in an integer column now reads as that number
    ([#1502](https://github.com/FeRx-NLME/ferx-core/pull/1502)), so a fit on
    such a file can change.
  - **Results can move on an unchanged model**: SAEM now defaults to
    `scale_adaptation = "robbins_monro"`
    ([#1449](https://github.com/FeRx-NLME/ferx-core/issues/1449)),
    `n_mh_steps = "auto"`
    ([#1459](https://github.com/FeRx-NLME/ferx-core/issues/1459)) and
    `mstep_damping = 1` outside `iiv_on_ruv` models
    ([#1415](https://github.com/FeRx-NLME/ferx-core/issues/1415)), so an
    existing SAEM fit's estimates move; pass the old values through
    `settings =` (`scale_adaptation = "interval"`, `n_mh_steps = 20`,
    `mstep_damping = 0.03`) to get the old behaviour back. `?ferx_fit` now
    documents the new defaults. `CWRES` is now NONMEM's decorrelated CWRES
    ([#1182](https://github.com/FeRx-NLME/ferx-core/issues/1182)), and a plain
    `block_sigma` estimates its correlation
    ([#847](https://github.com/FeRx-NLME/ferx-core/issues/847)).
  - **Known issue**: a `[covariate_nn]` (DCM) FOCEI fit can report convergence
    at an objective far above the point where every network weight is zero
    ([#1561](https://github.com/FeRx-NLME/ferx-core/issues/1561)).

- **A `.ferx` `[parameters]` line that ferx-core used to ignore is now an error**
  ([ferx-core #1377](https://github.com/FeRx-NLME/ferx-core/issues/1377),
  [ferx-core #1388](https://github.com/FeRx-NLME/ferx-core/pull/1388)). Every
  line must be consumed end to end by exactly one declaration. Before, trailing
  or leading text, a misspelt scale tag, a stray line, or a `;` comment was
  dropped with `ferx_model_validate()` reporting the model valid. The most
  consequential case: a scale tag on a block, as in
  `block_omega (ETA_CL, ETA_V) = [...] (sd)`, now fails with
  `E_BLOCK_VARIANCE_ONLY` and a repair suggestion; before, it was read as
  variances. A non-numeric `theta` bound (`theta CL(50, 0.001-10.0)`) is an
  error rather than the default bound. `;` does not start a comment in a
  `.ferx` file; use `#` (accepting `;` is
  [ferx-core #1393](https://github.com/FeRx-NLME/ferx-core/issues/1393)).
  None of the bundled `inst/examples/models` changes.

- **The reported OFV can be lower on a fit whose empirical Bayes estimates
  depend on their starting point**
  ([ferx-core #833](https://github.com/FeRx-NLME/ferx-core/issues/833),
  [#1349](https://github.com/FeRx-NLME/ferx-core/issues/1349)). The final inner
  loop re-derived the EBEs from a cold start, so on a multimodal individual
  objective the reported OFV (and AIC, BIC and the covariance step) could sit
  above the point the optimizer had found: +3.5 on a fluconazole binding model,
  +6.96 on the FREM warfarin fixture. It now keeps whichever EBE set scores
  lower, and says so with the new `ebe_start_dependent` warning. A FREM inner
  restart also no longer resets covariate etas to zero.

- **A `block_omega` declared beside a separate diagonal `omega` now fits the
  model it declares, so estimates, OFV, AIC and BIC of such a fit change**
  ([ferx-core #1018](https://github.com/FeRx-NLME/ferx-core/issues/1018),
  [ferx-core #1364](https://github.com/FeRx-NLME/ferx-core/pull/1364)). Every
  estimator that runs the outer optimizer - `foce`, `focei`, `laplace`, `gn`,
  `gn_hybrid`, under any `optimizer` - searched the cross-block Cholesky entries
  anyway, so `block_omega (ETA_CL, ETA_V)` beside `omega ETA_KA` estimated
  `Cov(ETA_KA, ETA_CL)` and `Cov(ETA_KA, ETA_V)` and returned the full 3x3 block
  fit, while `n_parameters` counted only the declared block. Those covariances
  are now held at exactly 0, report a standard error of exactly 0, and are not
  perturbed by `ferx_sir()` or by asymptotic uncertainty draws - a SIR run on
  such a model also loses those dimensions from its Student-t proposal, so its
  weights and effective sample size move. `n_parameters` is unchanged and now
  matches what was estimated. The same applies to a `block_kappa` beside a
  separate `kappa`.

  **The bundled `warfarin_block_omega` example is exactly this shape**, and the
  move was measured at both pins:

  | | OFV | AIC | BIC | n_parameters | Cov(KA,CL) | Cov(KA,V) |
  |---|---|---|---|---|---|---|
  | old pin `8694824` | `-283.316670` | `-267.316670` | `-245.712827` | 8 | `-0.031659` | `0.020686` |
  | new pin `8372248c` | `-280.485777` | `-264.485777` | `-242.881934` | 8 | `0` | `0` |

  Declaring the full block instead - `block_omega (ETA_CL, ETA_V, ETA_KA)` -
  fits at OFV `-283.316670` with 10 parameters and the same two covariances to
  every digit, which is what the old mixed declaration was returning: the same
  answer as a full block, reported as an 8-parameter model, so its AIC and BIC
  were computed from a parameter count two short of what had been estimated.
  The remaining four omega entries move by less than 1e-3, and the `se_omega`
  entries for the two held covariances are now exactly `0`.

  `ferx_iivsearch()` is affected for the same reason: a block-stage candidate
  with a block beside another eta is now ranked on the model it declares, and
  the caveat note that said otherwise is gone.

- **A model file that calls a function the engine does not have now fails to
  parse** ([ferx-core #1332](https://github.com/FeRx-NLME/ferx-core/issues/1332)).
  `CL = TVCL * tanh(ETA_CL)` used to parse, validate, fit and converge while
  computing `TVCL * ETA_CL`, because an unknown name evaluated as the identity.
  This covers every block that parses expressions - `[individual_parameters]`,
  `[odes]`, `[scaling]`, `[derived]`, `[error_model]` magnitudes - and
  conditions. Names stay case-insensitive, so `EXP(...)` / `LOG(...)` are
  unaffected. A file that relied on the no-op was already computing something
  other than what it reads as, so the new errors are all true positives.

- **A `pk(...)` call that binds both spellings of one PK slot to *different*
  values is now a parse error**
  ([ferx-core #1048](https://github.com/FeRx-NLME/ferx-core/issues/1048)).
  `v=`/`v1=` (central volume), `q=`/`q2=` (inter-compartmental clearance) and
  `lagtime=`/`alag=` (absorption lag) each name one slot, so
  `pk one_cpt_iv(cl = CL, v = VA, v1 = VB)` used to parse, fit and return
  predictions off by the ratio of the two volumes with no warning at all. Both
  spellings bound to the same value stays legal.

  **No bundled example is affected by either new parse error**: all 67 models in
  `inst/examples/models/` were parsed at the new pin and none fails.

- **A `theta` whose initial estimate lies strictly outside its own declared
  range is now refused before any fitting**
  ([ferx-core #1251](https://github.com/FeRx-NLME/ferx-core/issues/1251),
  [#1309](https://github.com/FeRx-NLME/ferx-core/pull/1309)). The pinned
  `ferx-core` / `ferx-tools` revision moves to `944cbf1e` to pick this up.
  `theta TVCL(0.05, 0.1, 10.0)` used to fit quietly from `0.1` — a factor of two
  away from the number in the file — on every run; it now stops with
  `E_THETA_INIT_OUTSIDE_BOUNDS` before the first objective evaluation. NM-TRAN
  refuses the same stream outright (error 24). The comparison is against the
  **declared** numbers, so `theta TVCL(-5.0, 0.0, 10.0)` is caught even though
  the start and the declared lower bound both pack onto the engine's internal
  `1e-10` floor. A start sitting *exactly* on a bound is left alone, and
  `maxiter = 0` runs are exempt, as for `E_OMEGA_INIT_AT_RAIL`.

  A start outside one of the engine's *internal* rails instead — the implicit
  theta cap, the `omega` guards, the `sigma` guard — stays a warning
  (`W_INIT_OUTSIDE_BOUNDS`), and now carries remediation guidance in
  `ferx_warnings()` (see New features).

  **No bundled example is affected**: `ferx check` was run over all 66 models in
  `inst/examples/models/` at the new pin and none carries a start outside its
  declared range.

- **An unrecognised `[section]` in a `.ferx` file is now an error** (ferx-core #1040).
  Sections were read by name lookup, so one the engine did not know was never read
  and never reported: a misspelled `[fit_option]` left the model validating clean
  while the fit ran with the default method and no covariance step, returning
  without standard errors. Section names are now closed-world — an unknown header
  fails the parse with `E_UNKNOWN_BLOCK`, naming the offender, its line, the valid
  set and a did-you-mean.

  `ferx_model_validate()` follows suit on two counts. An unknown section now
  counts against the returned `$ok`; it was printed as `[unknown section]` and
  then left out of the status, so `res$ok` was `TRUE` for a model carrying a
  section the engine would ignore. And the list of valid sections comes from the
  engine (`ferx_rust_known_blocks()`) instead of a copy maintained in R — the copy
  had drifted, so `ferx_model_validate(ferx_example("two_cpt_oral_cov")$model)`
  reported `covariates [unknown section]` for a perfectly valid model, and it
  still advertised `[initial_values]`, which the engine dropped years ago
  (ferx-core e5e934d).

  **If your model file carries `[initial_values]`, delete it.** It has been dead
  weight since initial estimates moved inline into `[parameters]`, and it now
  fails the parse with `E_DEPRECATED_BLOCK`, naming the replacement. The three
  files under `examples/models/` that still had one have been fixed.

- **A dose attribute your model also reads is now an error** (ferx-core #993).
- **A dose attribute your model also reads is now an error**
  ([ferx-core #993](https://github.com/FeRx-NLME/ferx-core/issues/993),
  [ferx-core #1004](https://github.com/FeRx-NLME/ferx-core/issues/1004)).
  `F`, `LAGTIME`/`ALAG` and the compartment-indexed `F{n}`/`ALAG{n}`/`LAGTIME{n}`
  are applied by the engine **at the dose event**. A model that declared one and
  *also* referenced it in `[odes]` (the right-hand side or an `init(...)` seed),
  the `[scaling]` readout, or the `[adaptive_dosing] observe` signal was applying
  it twice — silently, and by exactly that factor. Such a model now fails to parse
  with `E_DOSE_ATTR_DOUBLE_USE`, naming both readings and the fix. `D{n}`/`R{n}`
  carry the same reservation but are consulted only for a coded `RATE=-2`/`-1`
  dose, so that collision is reported against the **dataset** instead and a model
  whose data never codes `RATE` is untouched. Reads from `[derived]` / `[output]`
  are post-solve reporting and stay silent.

  **Analytical (`pk ...`) models are covered too** (#1004). The first pass
  rejected ODE models only, on the argument that an explicit `pk(..., f=F)`
  mapping made a second use "stated rather than silent". It did not: nothing in
  the model file says the value is applied twice, and a `[scaling]` or
  `[adaptive_dosing] observe` expression that reads a mapped
  `f=`/`lagtime=`/`alag=` parameter applied it once at the dose and once where it
  was read — on the **default** engine, with no diagnostic, measured at exactly
  `F` on the prediction. Both engines now reject it with the same
  `E_DOSE_ATTR_DOUBLE_USE` code.

  The **remedy differs by engine**, and the message says which applies. On an
  ODE model the *name* routes the parameter, so renaming it fixes the model. On
  an analytical model the name is inert and the **mapping** binds it, so the fix
  is to drop the `f=`/`lagtime=`/`alag=` argument from the `pk(...)` call —
  renaming changes nothing, because the mapping follows the parameter. The
  message quotes the mapping as you wrote it, `alag=` spelling included.

  **If you map a dose attribute and also read it** — e.g.
  `pk one_cpt_oral(cl=CL, v=V, ka=KA, f=F)` together with
  `[scaling] obs_scale = V / F` — that model now fails to parse. Drop whichever
  half was not meant.

  **If you have an ODE model that folds `F` into the absorption flux** — the
  pre-dose-entry convention, e.g. `d/dt(central) = F * KA * depot / V - ...` — it
  will now fail to parse instead of quietly computing `F²`. Drop the `F` from the
  right-hand side; if the parameter was never bioavailability, rename it (the name
  is what routes it).

  Two shapes stay accepted. A parameter merely *named* `F` that no `pk(...)`
  argument maps is an ordinary parameter, so the usual `CL/F`, `V/F`
  apparent-parameter convention is unaffected. And an **analytical**
  `[initial_conditions]` read is fine: an initial condition is not an absorbed
  dose, so the engine seeds the amount with `F = 1` and no lag, and
  `init(depot) = F * 500` — the bioavailable residue of a pre-study dose —
  applies `F` exactly once. Note the scope of that second one: the same reasoning
  has not yet been carried over to the ODE engine, where an `init(...)` seed
  reading a dose attribute is still rejected
  ([ferx-core #1046](https://github.com/FeRx-NLME/ferx-core/issues/1046)).

  **One analytical shape still escapes the check.** A parameter assigned only
  inside an `if` with no `else` is bound by `pk(..., f=F)` but resolves to nothing
  when `[scaling]` reads it, giving `NaN` predictions on a clean parse — tracked
  as [ferx-core #1026](https://github.com/FeRx-NLME/ferx-core/issues/1026).
  Do not read a mapped dose attribute back in
  `[scaling]` on the assumption that the parser will stop you.

  Both readings make ferx **stricter than NONMEM**, measured on NONMEM 7.6.0:
  `$PK` defining `F1` *and* `S2 = V/F1` runs clean under `ADVAN2` and returns
  predictions scaled by exactly `F1`, and a `$PK` `F1` referenced in `$DES` under
  `ADVAN13` quietly computes `F²` — neither draws a diagnostic (ferx-core's
  `nonmem_anchor/analytical_dose_attr_double_use_*` and
  `nonmem_anchor/dose_attr_double_use_*`). A control stream translated literally
  can therefore fail to parse in ferx even though it ran in NONMEM.

- **An unrecognised `[block]` name is now an error**
  ([ferx-core #1040](https://github.com/FeRx-NLME/ferx-core/issues/1040)).
  Blocks were read by name lookup, so a header the parser did not know was never
  read and never reported: a misspelled `[fit_option]` left the model validating
  clean while the fit ran with the default method, the default iteration cap and
  **no covariance step** — returning without standard errors and no indication
  why. The same went for `[scalings]`, `[outputs]` and friends. Block names are
  now closed-world, like the keys inside a block already were: an unknown header
  is `E_UNKNOWN_BLOCK`, listing every offender with its line, the full valid set,
  and a did-you-mean for a near match. Three neighbouring silent drops go with
  it — an instance name on a block that takes none (`[fit_options DOSE]`) or
  missing where one is required (`[covariate_nn]`) is `E_BLOCK_INSTANCE_NAME`; a
  block whose cargo feature this build lacks (`[event_model]`, `[markov_model]`)
  is `E_BLOCK_FEATURE_DISABLED`; and `[initial_values]` — ferx's own former
  spelling for initial estimates, unread since they moved inline into
  `[parameters]` — is `E_DEPRECATED_BLOCK`. **If a model of yours still carries
  an `[initial_values]` block, delete it**: it has done nothing for several
  releases and now stops the parse. No bundled model under `inst/` carries one.
  One rough edge to know about: `ferx_model_validate()` still prints its own
  "Sections present" table from a list that predates this change, so on an
  unusual block that table can disagree with the verdict below it — the engine
  diagnostics are the authoritative half.

- **`obs_scale = TIME` is now a parse error, and an undefined name in `[scaling]`
  no longer reads as zero**
  ([ferx-core #1028](https://github.com/FeRx-NLME/ferx-core/issues/1028)). `obs_scale` is
  subject-static — evaluated once at `t = 0` — so `obs_scale = TIME` (or `= T`)
  could only ever have read `0`; the error names the Form C `y = <expr>` readout
  as the place for a time-dependent term. Separately, `[scaling]` expressions
  never registered their covariate references as required data columns, and
  `ferx_predict()` ran no covariate check at all, so an unresolvable identifier
  reached the predictor as the covariate map's `0.0` default. Both halves now
  register their references, and **`ferx_predict()` reports
  `E_MISSING_COVARIATE`** for a missing column just as `ferx_fit()` and
  `ferx_simulate()` already did — so a `ferx_predict()` call that silently used
  `0` for a missing column now errors. One more narrow break: a `[scaling]`
  expression referencing an *undeclared* data column named `T` now reads the
  model-time built-in instead, matching `[odes]` where that name has always been
  reserved. Declare `T` in `[covariates]` to keep it a data column; whenever the
  fold does happen ferx warns and names both escapes, so it is never silent.
  `TAFD` / `TAD` are unaffected and stay ordinary covariate references.

- **`method = "imp"`, `"impmap"` and `"bayes"` are rejected on a model with no
  random effects, and pure `"gn"` warns**
  ([ferx-core #1006](https://github.com/FeRx-NLME/ferx-core/issues/1006),
  [ferx-core #1007](https://github.com/FeRx-NLME/ferx-core/issues/1007)).
  All three already refused `n_eta = 0` at run
  time, so a `method = c("focei", "imp")` chain ran its whole FOCEI stage before
  failing. `E_METHOD_NO_RANDOM_EFFECTS` now fires up front, anywhere in a chain.
  One consequence when upgrading: a chain with `imp_eval_only = TRUE` on a
  fixed-effects-only model previously returned a fit result with the IMP failure
  downgraded to a warning, and now returns this error instead. Pure Gauss-Newton
  is start-sensitive at `n_eta = 0` — with no inner EBE loop to absorb a poor
  `sigma` start the BHHH step can collapse far from the optimum, with only
  `Converged: NO` as the signal — so it warns (`W_GN_NO_RANDOM_EFFECTS`) and
  points at `"gn_hybrid"` / `"focei"`. Both are suppressed when a later stage
  re-optimises the GN result. The bundled fixed-effects-only examples
  (`one_cpt_iv_pooled`, `binary_logistic`) request `focei` and are unaffected.

## New features

- **A priored fit now reports which half of its objective is the data and which
  is the penalty** ([#366](https://github.com/FeRx-NLME/ferx-r/issues/366)).
  `fit$ofv_data`, `fit$ofv_prior` and the per-parameter `fit$prior_summary`
  (one row per priored parameter: where the prior sat, where the estimate
  landed, the signed shift in prior SDs, that parameter's penalty, the realised
  family and the implied 95% prior interval) are surfaced from the Rust glue,
  written into a `.fitrx` bundle and read back out of one. `fit$ofv` is
  unchanged - it is still the penalized total - and `print()` and `summary()`
  now say so under the OFV line when a `prior(...)` is declared, naming the
  data half that AIC and BIC were actually computed from. A model that declares
  no prior reports `ofv_data == ofv`, `ofv_prior == 0` and a `NULL` summary, and
  prints exactly as before.

  A bundle written by `ferx_save_fit()` *before* this change carries neither
  half even when the fit had a prior, so reading a missing split as "no prior"
  would relabel that bundle's penalized objective as its likelihood. Such a
  bundle instead has its split recovered from the stored AIC, which the engine
  computes as `ofv_data + 2 * n_parameters` for every fit: `ferx_load_fit()`
  reports the recovered halves and warns once that the per-parameter
  `prior_summary` is not recoverable and a refit would restore it. The recovery
  is guarded - a recovered prior half below zero means the identity does not
  hold for that file, and the unpriored reading is kept - and re-saving such a
  fit writes the two halves explicitly, so the split is not lost again.

  This closes the gap recorded below when the engine gained priors. It also
  removes a silent assumption in `ferx_sir()`: the engine takes SIR's reference
  objective as `ofv - ofv_prior` and adds the prior penalty back itself, so
  handing it a penalized `ofv` beside a hard-coded zero prior half counted the
  penalty twice. Nothing moved - the double count was a constant offset on
  `ofv_hat`, and `dofv` only ever enters normalized importance weights - so the
  correctness of `ferx_sir()` on a priored model rested on a cancellation
  documented in another repository. `ferx_sir()` now passes the fit's own
  `ofv_prior` through. `ferx_covariance()` passes it too; that path was already
  right, because the covariance step re-derives the prior curvature from the
  model file rather than from the fit, and a test now pins that rather than
  leaving it to be re-read out of ferx-core.

- **`fit$final_gradient` is now reported for derivative-free fits too**
  ([ferx-core #997](https://github.com/FeRx-NLME/ferx-core/issues/997),
  [#1380](https://github.com/FeRx-NLME/ferx-core/pull/1380)). A BOBYQA run,
  which `optimizer = "auto"` picks for ODE models, used to return `NULL`; it
  now carries a finite-difference gradient computed at the reported estimates,
  so `converged` can be checked where it is least trustworthy. It is still
  `NULL` for the built-in BFGS and SAEM, and `report_final_gradient = false` in
  `[fit_options]` turns the extra evaluations off.

- **Two new warning categories with guidance in `ferx_get_warnings()`**:
  `stalled_at_init`, when a fit never left its initial estimates, so its OFV
  describes the starting values even if `converged` is `TRUE`
  ([ferx-core #1380](https://github.com/FeRx-NLME/ferx-core/pull/1380)); and
  `ebe_start_dependent`, when the EBEs, and every diagnostic built on them,
  depend on where the inner loop starts
  ([ferx-core #1386](https://github.com/FeRx-NLME/ferx-core/pull/1386)).

- **`ferx_globalsearch()` - global model search from R**
  ([#364](https://github.com/FeRx-NLME/ferx-r/issues/364), option 3 of
  [#347](https://github.com/FeRx-NLME/ferx-r/issues/347)). The sixth and last
  tool of the search family, over ferx-core's `run_globalsearch`. Where
  `ferx_modelsearch()` decides the structure with the covariate model fixed and
  `ferx_covsearch()` the covariates with the structure fixed, this lays both
  out as one grid - every structural category an axis with its values as
  alleles, every optional `COVARIATE?` pair an axis with `none` and each of its
  forms - and decides them together, either exhaustively or with pyDarwin's
  genetic algorithm (`algorithm = "ga"`, the default). It takes the two entry
  forms every other tool has (`config = "x.ferxsearch"` or inline `model` /
  `data` / `search_space`), the same `directory` / `resume` / `threads` /
  `progress` meanings, and a `print()` / `summary()` pair in the same idiom.

  `[rank] type` defaults to `"penalized"` here, where every other tool defaults
  to a BIC, and the search charges three things the criterion cannot see under
  *any* criterion: a gene that changed nothing in the rendered model, a
  candidate that produced no fit, and a fit the strictness gate refused. Those
  are `charge_non_influential`, `charge_gate` and `charge_crash` on `$models`,
  beside the `criterion` and the `fitness` they sum to, so a genome that lost
  to a tie-break penalty does not read as though it lost on OFV; `$penalties`
  is the effective schedule the run charged. `$axes` and `$space_size` are the
  grid, `$generations` the genetic algorithm's trajectory, and `$models` the
  engine's own `models.csv` - which `ferx_search_results(dir, type = "models")`
  now recognises as a fourth model-table schema, so a run produced by
  `ferx globalsearch` on the command line reads back the same way.

  Two knobs take a named list validated against the engine's own key list, so
  an unknown setting is refused by name before a config file is rendered: `ga`
  for `[globalsearch.ga]` and `penalties` for `[rank.penalties]`. `algorithm`
  is matched exactly rather than by prefix.

  `[globalsearch]` is therefore no longer reported as a section no R tool runs.
  Note the name collision this shares with nothing else in the package:
  `ferx_fit(settings = list(global_search = TRUE))` is a global *optimizer*
  phase inside the estimation of one model; `ferx_globalsearch()` is a global
  search over *models*. The name here is the engine's, the `.ferxsearch`
  file's, the CLI's and Pharmpy/pyDarwin's, so a search stays portable between
  them. New bundled example `two_cpt_oral_global` (a one-compartment,
  covariate-free model on the `two_cpt_oral_cov` dataset, with its own
  `.ferxsearch`) and `inst/examples/ex_globalsearch.R`.

- **The engine gained per-parameter priors for penalized ML / MAP estimation**
  ([ferx-core #254](https://github.com/FeRx-NLME/ferx-core/issues/254)),
  declared inline in the model file as `prior(value, rse = 25%)` on any `theta`,
  `omega`, `sigma` or `kappa`. Reachable from R today by writing the declaration
  into the `.ferx` file: the fit runs, the penalty reaches the standard errors
  and the SIR intervals, and AIC/BIC stay on the data half of the objective.

  `fit$ofv` is the *penalized* objective:
  `theta TVCL(0.134, 0.001, 10.0) prior(0.15, rse = 10%)` on the bundled
  `warfarin` model fits to `fit$ofv = -279.1978` while the console trace reports
  the data half, `-280.126253`. The three fields the engine added to report that
  split - `ofv_data`, `ofv_prior` and the per-parameter `prior_summary` - are
  surfaced on the `ferx_fit` object, per the entry at the top of this section.

- **`[covariate_nn]` models with IOV now get the exact analytic FOCE/FOCEI outer
  gradient** ([ferx-core #1339](https://github.com/FeRx-NLME/ferx-core/issues/1339)),
  so `settings = list(optimizer = "auto")` on such a model resolves to L-BFGS
  instead of derivative-free BOBYQA over every network weight, and `gradient`
  reports analytic. This also covers IOV models
  carrying an `[initial_conditions]` baseline, an `obs_scale` expression or an
  analytic Form C readout, and drops the old 24-wide cap on an `obs_scale`
  expression's `(theta, eta)` width.

- **A `.ferxsearch` section no R tool can run now says so, instead of loading
  clean and being ignored** ([#347](https://github.com/FeRx-NLME/ferx-r/issues/347),
  part of the [#334](https://github.com/FeRx-NLME/ferx-r/issues/334) search
  epic). The engine's `TOOL_SECTIONS` admits `[globalsearch]` and
  `[structsearch]`; this package binds neither. So a file written from the
  ferx-core docs loaded without complaint, and whichever R tool it was handed to
  ignored the section addressed to a different tool - a `[globalsearch]` space
  run through `ferx_covsearch()` was a stepwise search, silently, with a
  different answer than the one asked for. `ferx_search_config()` and every tool
  that takes `config =` now warn, naming the section and the caller, and
  `print()` of a config marks the section under `Tool sections:` as one no R tool
  runs. The warning is classed `ferx_search_unconsumed_section`, so a script that
  knows it is running the stepwise half can muffle that one condition without
  suppressing the rest. What the warning reports is the *complement* of the
  sections this package has a tool for - not a list of the two known names - so a
  section a later ferx-core adds to `TOOL_SECTIONS` is reported from the day a
  file can carry it, and stops being reported on the day a binding for it lands
  here. Where a section can be run somewhere else the warning says where, by
  name: `[globalsearch]` pointed at `ferx globalsearch`, while `[structsearch]`,
  which is accepted vocabulary with no engine module and no CLI command behind
  it, is reported without a remediation rather than with one that names a
  command that does not exist. (`ferx_globalsearch()`, above, has since taken
  `[globalsearch]` off the reported list entirely; `[structsearch]` is the one
  section left.)

- **`ferx_search_config()` reports the `[rank.penalties]` schedule it
  validated** ([#348](https://github.com/FeRx-NLME/ferx-r/issues/348), folded
  into [#332](https://github.com/FeRx-NLME/ferx-r/issues/332)). `[rank] type =
  "penalized"` ranks on pyDarwin's penalized fitness and `[rank.penalties]`
  overlays the individual charges; the loader validated the table - a negative
  charge and an unknown key are both errors - and then dropped it, so `cfg$rank`
  held `type` and `cutoff` only and a config with `theta = 5.0` printed
  byte-identically to one with the defaults. `cfg$rank$penalties` is now a named
  numeric of the *effective* schedule (the file's keys over the engine's
  defaults, which is what the run would charge) and `cfg$rank$penalties_set`
  names the charges the file changed. `print()` shows the schedule, starred like
  the strictness block, whenever the file ranks on `penalized` or changes a
  charge, and stays quiet otherwise. Results were never affected: the tools pass
  the config path to the engine, which reads the table itself.

- **`ferx_coef(fit, "TVCL")` and `ferx_se(fit, "TVCL")` pull a parameter by
  name, and `fit$estimates` now carries row names**
  ([#299](https://github.com/FeRx-NLME/ferx-r/issues/299)). The tidy estimates
  table identified its rows only through a `param` column, so the first natural
  attempt at reading a coefficient - `fit$estimates["TVCL", "estimate"]` -
  returned `NA` rather than erroring, because that is what `[` does to a data
  frame with default row names. Row names are now set from `param`. A name the
  engine allows in two blocks - a `CL` declared as both a theta and an eta - is
  qualified by its block on both rows (`CL.theta`, `CL.omega`), so the bare name
  never addresses one of a colliding pair by position and both stay reachable;
  non-colliding names, which is the whole table in practice, are untouched, and
  `param` still holds the name as declared. The two accessors are the loud
  version of the same lookup: an unrecognised name is an error naming the
  closest available parameters, and an ambiguous bare name is an error naming
  the qualified keys, so a mistyped or colliding coefficient can never be read
  as an unestimated one. `ferx_se()` additionally warns when the fit carries no
  standard errors at all (no covariance step, or a failed one) instead of
  handing back a silent `NA`; note that a parameter declared `FIX` is not that
  case - the engine gives it an exact `0`, which both the table and `ferx_se()`
  report as such.
- **`ferx_get_warnings()` explains a start value the packer could not
  represent** ([ferx-core #1307](https://github.com/FeRx-NLME/ferx-core/issues/1307)).
  `W_INIT_NOT_REPRESENTABLE` arrives under the new `init_not_representable`
  category: a theta, omega or sigma start at or below the `1e-10` log-packing
  floor, or a free residual correlation past its Fisher-z rail, was moved
  before the first objective evaluation. Every coordinate it names is inside
  its box, so `init_outside_bounds` stays silent. The guidance says the fit did
  not start from the declared value and points at the remedy in the engine's
  message.
- **`ferx_warnings()` now explains a clamped initial estimate**
  ([ferx-core #1251](https://github.com/FeRx-NLME/ferx-core/issues/1251)).
  `W_INIT_OUTSIDE_BOUNDS` arrives under the new `init_outside_bounds` category,
  which this package did not know: the warning printed with no remediation
  guidance at all. It now says that the fit did not start from the value in the
  model file, and what to change. (The scale is left to the engine's own
  message, which since #1251 reads `an SD of 1.000e3` for a `sigma`.) The
  category is deliberately distinct
  from `boundary_estimate`, which is about where a fit *ended* and which drives
  `bootstrap`'s `skip_estimate_near_boundary`, `reject_on_boundary` and this
  package's own strictness gate; a clamped start wearing that category would
  silently drop bootstrap replicates.

- **Two new `[covariate_model]` forms, both reachable from `.ferx` files and
  from `.ferxsearch` spaces via `ferx_covsearch()` / `ferx_modelsearch()`.**

  *Additive (`+`) covariate effects*
  ([ferx-core #1313](https://github.com/FeRx-NLME/ferx-core/issues/1313)).
  A trailing operator token makes a relation a term added to the parameter
  instead of a factor on it — `CL ~ WT linear(center = 70) +` becomes
  `CL = TVCL * exp(ETA_CL) + THETA_CL_WT*(WT - 70)`. `*` stays the default.
  Mu-referencing switches off for a parameter carrying an additive relation
  (the typical value is a sum) and the parser warns. This closes the last MFL
  operator gap, so `COVARIATE(..., +)` is no longer reported by
  `ferx_search_coverage()`. **Note:** Pharmpy reuses its multiplicative template
  under `+`, so a model translated from Pharmpy will not reproduce its equations.

  *`categorical2`* ([ferx-core #1312](https://github.com/FeRx-NLME/ferx-core/issues/1312)),
  Pharmpy MFL's `cat2`. It contributes `theta_k` at each non-reference level
  where `categorical` contributes `1 + theta_k` — the same degrees of freedom and
  an exact reparameterisation, so it is a choice of how theta reads, not a
  cheaper test. The **null moves with the form**: `fix = 1` is "no effect" for
  `categorical2` where `fix = 0` is for `categorical`.

- **`[rank] type = "penalized"` now works in a `.ferxsearch` configuration**
  ([ferx-core #1185](https://github.com/FeRx-NLME/ferx-core/issues/1185)).
  Previously declared but unimplemented, so `ferx_search_config()` refused it;
  it is now implemented for **every** search tool, which means
  `ferx_covsearch()` and `ferx_modelsearch()` can rank on pyDarwin's penalized
  fitness: OFV + 10 per estimated theta / omega / sigma element + 100 for
  non-convergence, a failed or absent covariance step, a parameter correlation
  above 0.95, or a condition number above 1000. `[rank.penalties]` overlays any
  individual charge.

- **SAEM residual SD is less noisy.** For eligible single additive and
  proportional error models SAEM now averages the residual sufficient statistic
  instead of taking the final draw
  ([ferx-core #1321](https://github.com/FeRx-NLME/ferx-core/pull/1321)), which
  reduces Monte Carlo noise in the reported residual SD.

- **`cov_inner_tol` is now honoured as a framework-level covariance key**
  ([ferx-core #956](https://github.com/FeRx-NLME/ferx-core/issues/956)), so it no
  longer reports that it is ignored for estimators whose covariance step applies
  it. A fit whose last estimating stage is `bayes` runs no covariance step and
  now says exactly that for all six covariance keys. A non-positive or
  non-finite value is rejected at parse time; such a value used to parse and then
  silently make every covariance-step EBE reconvergence exhaust `inner_maxiter`.

- **Performance: `settings = list(n_agq = ...)` with `method = "focei"`.** The
  Gauss-Newton-anchored quadrature refinement now assembles its grid-response
  gradient term analytically rather than rebuilding the anchor at `x +/- h` for
  every free population parameter
  ([ferx-core #251](https://github.com/FeRx-NLME/ferx-core/issues/251)):
  30-50% fewer provider calls on warfarin fixtures, and roughly 2x less provider
  time and ~30% faster wall-clock on an ODE model. **This is on by default and
  changes the optimizer trajectory**, so converged estimates, OFVs and standard
  errors may move within the convergence tolerance relative to the previous pin.

- **Performance: `[covariate_nn]` models with a time-varying network input** are
  now analytic on both the FOCE and FOCEI loops
  ([ferx-core #1300](https://github.com/FeRx-NLME/ferx-core/issues/1300)).
  Subjects that fell back to reconverged finite differences (~300x per objective
  evaluation on the vancomycin DCM) now take the exact gradient; models without a
  network are numerically unchanged. Requires the `nn` cargo feature, which is
  off in the default package build.

- **Closed-form steady-state bolus models with estimated lag times** now use
  analytical event sensitivities instead of falling back to finite differences
  ([ferx-core #1311](https://github.com/FeRx-NLME/ferx-core/pull/1311)).

- **`data` beside `config` is now an error, and an infinite numeric argument
  is refused** in `ferx_covsearch()`, `ferx_allometry()` and
  `ferx_modelsearch()` (#335 review). Both were silent drops. `data` was left
  out of the config-vs-inline mutual exclusion, so
  `ferx_covsearch(config = "x.ferxsearch", data = "other.csv")` ran the search
  on the dataset the *file* names and said nothing - a result for a different
  dataset than the one asked for. And `Inf` passed R's validation while the
  bindings emit a key only when its value is finite, so `cutoff = Inf` or
  `p_forward = Inf` disappeared on the way to the configuration and the search
  ran as though the argument had never been given. Both now stop with a message
  naming the argument.

- **Automatic model development: `ferx_amd()` and `ferx_amd_plan()`** (#338,
  the last phase of the #334 search epic; ferx-core #1184). Pharmpy's `amd`
  from R: the whole pipeline over one model and one search space - structural
  (`modelsearch`), variability (`iivsearch`), residual error (`ruvsearch`),
  inter-occasion variability (`iovsearch`), allometric scaling (`allometry`)
  and covariates (`covsearch`) - each step starting from the model the previous
  one selected, seeded with its estimates. `strategy` reorders them
  (`"default"`, `"reevaluation"`, `"SIR"`, `"SRI"`, `"RSI"`) and `skip` leaves
  one out; both entry forms of every other search tool work here too, a
  `.ferxsearch` file or the inline arguments rendered into the same
  configuration.

  **One space describes every step.** The engine partitions it by statement
  kind and hands each tool only the statements it can read, so
  `ABSORPTION(FO); PERIPHERALS(0..1); IIV?(@PK, exp)` is a structural search
  and a variability search without either tool being handed the other's
  statements - both of which would refuse them. A `[rank]` criterion is
  narrowed the same way: the two steps that select on a likelihood-ratio test
  keep their own p-values rather than being handed a BIC they would reject.

  **A winner-only view is not what this returns.** The strictness verdict
  (`passed`, with the gate's own `failures`) and the termination status
  (`converged`) are columns at both levels - on every candidate of every step
  in `$candidates`, and on the model each step selected in `$steps` - beside
  the criterion, the dOFV and the wall clock. A step that was skipped carries
  the reason in as many words, and a step that ran and failed is a row saying
  so rather than a missing one: the pipeline carries on from the model that
  step was handed. `print()` shows the step table, `summary()` adds every
  step's candidates and everything the gate excluded, and `$summary_text` is
  the engine's own report as `ferx amd` prints it.

  `ferx_amd_plan()` answers the same question before any fitting: which steps
  would run, in which order, and why one would not. It is the plan the engine
  computes before its first fit rather than a second derivation of it, so a
  space can be checked for a few seconds instead of an afternoon.

  A run writes `steps.csv`, `candidates.csv`, `final.ferx` and one directory
  per step (each holding that tool's own fuller record) into `directory`;
  `directory = NULL` runs the pipeline in a temporary directory that is removed
  on the way out, which keeps the tables on the object but leaves nothing to
  resume from.

  `inst/examples/ex_amd.R` runs it end to end, and the new `warfarin_amd`
  example ships the starting model (the plainest thing the warfarin data
  supports, so the pipeline has something to decide) with a `.ferxsearch`
  carrying a structural and a variability space plus an `[amd]` section.

  **An empty inline `search_space` is now refused by every search tool that
  requires one** (`ferx_amd()`, `ferx_covsearch()`, `ferx_modelsearch()`,
  `ferx_iivsearch()`). `search_space = ""`, `character(0)` and a vector of
  blank lines used to pass R's validation and reach the engine as no `[space]`
  section at all - a covariate search with nothing to search, and for AMD a
  pipeline that plans every step but the residual one as skipped, which is
  `ferx_ruvsearch()` wearing six rows. The rule was about the argument being
  absent; it is now about the search having a space.

- **Variability-structure search: `ferx_iivsearch()` and `ferx_iovsearch()`**
  (#337, part of the #334 search epic; ferx-core #1183). Pharmpy's `iivsearch`
  and `iovsearch` from R. `ferx_iivsearch()` decides which parameters carry an
  eta and which of those etas are correlated; `ferx_iovsearch()` decides which
  parameters earn a kappa and whether the etas beside them are still worth
  keeping. Both take a `.ferxsearch` file or the inline arguments, rendered
  into the same configuration by the same loader.

  **The two stages stay two stages.** An iivsearch is two searches in sequence
  - the number of etas (`step_kind = "no_of_etas"`), then the block structure
  over the winner of that (`"block_structure"`), then a comparison with the
  input (`"compare_to_input"`) - and an iovsearch is a kappa-removal step
  followed by an eta-removal step. Every row of `$models` carries the stage it
  was fitted in, and `$steps` is the engine's own per-stage ranking: the parent
  each candidate was compared with, its improvement over that parent, and where
  it placed. Collapsing them into one table would report a search that was
  never run. `starts` is on every row too, because a candidate whose largest
  block has more than two etas is fitted from more starting points than a
  diagonal one (`block_retries` per eta beyond two).

  **Every structure row is labelled with the model's own declared names.** The
  engine's `description` column is Pharmpy's spelling, in parameter names
  (`[CL,V]+[KA]`), and is what `models.csv` carries; beside it `structure`,
  `eta_labels`, `block_labels` (and `kappa_labels` / `kappa_block_labels` for
  iovsearch) say the same thing in the model's declared random-effect names
  (`[ETA_CL,ETA_V]+[ETA_KA]`), per the output label convention. The mapping is
  read off each candidate's *own* text with the engine's `VariabilityText`, so
  a model that calls its eta something other than `ETA_<P>` is labelled as it
  is written rather than as R would have guessed; a random effect the model
  does not name falls back to `OMEGA(i,i)` / `KAPPA<i>`. `print()` names the
  correlated pairs with the convention's tilde (`ETA_V ~ ETA_CL`), which is the
  whole point of this search's output.

  `ferx_iovsearch()` reads its occasions from the base model's
  `[fit_options] iov_column`; a base without one, or a `column` argument that
  disagrees with it, is refused by name before anything is fitted, as is a
  `distribution = "explicit"` without `groups`. `ferx_iivsearch()` refuses a
  structural or covariate space, `algorithm = "skip"` with the block stage also
  skipped, and `correlation_algorithm` beside `simultaneous_stepwise` (which
  decides the blocks as it adds each eta and so has no second stage).

  `ferx_search_results(type = "models")` now tells the three tools that write a
  `models.csv` apart - modelsearch's 21 columns, iivsearch's 18, iovsearch's 19
  - off the file's own header, and reports which in the `tool` attribute, the
  way `type = "steps"` already did for the two stepwise tools. A run produced
  by `ferx iivsearch` or `ferx iovsearch` on the command line is readable from
  R either way.

  `inst/examples/ex_iivsearch.R` and `ex_iovsearch.R` run them end to end.
  `warfarin_block_omega` now ships a variability `.ferxsearch` as `$search`
  (its base already blocks ETA_CL with ETA_V and keeps ETA_KA diagonal, so the
  search tests those decisions rather than confirming them), and `warfarin_iov`
  an inter-occasion one.

- **Residual-error model search: `ferx_ruvsearch()`** (#336, part of the #334
  search epic; ferx-core #1182). Pharmpy's `ruvsearch` from R: each iteration
  adds one residual-error feature to the model the last one kept, fits every
  candidate, and accepts the largest improvement the likelihood-ratio test
  calls significant at `p_value`. The four families are `IIV_on_RUV` (a
  per-subject scale on the residual SD, tested only when the estimation method
  has eta-epsilon interaction), `power`, `combined` and `time_varying`
  (`groups - 1` candidates, cut at the time-after-dose quantiles); `skip`
  leaves a family out, and `cwres_prescreen` takes Pharmpy's cheap path of
  screening on the parent's CWRES and refitting only the winner.

  There is no search space to state, and a file that states one - or a `[rank]`
  asking for a BIC or a dOFV `cutoff` - is refused by name when it is read:
  this search selects on the likelihood-ratio test, not on a ranking criterion.
  The search always starts from a plain proportional error model, fitting one
  first when the input is not one, and the final comparison checks the accepted
  stack against the input as well, so a search can return the model it started
  from.

  The object is the engine's step table - one row per model fitted, with the
  **p-value**, `converged` and the strictness verdict beside the dOFV, plus the
  `RuvFeature` label and its `Family`, so "which residual form won, and at what
  p-value" is a table rather than prose. `print()` shows the iteration table
  and the selected error model; `summary()` adds every form that was not
  selected with its reason. Every fitted model's text comes back named by
  candidate id, and the winner comes back as a fitted `ferx_fit`.

  `$candidates` is scoped to the steps the run actually took, in every search
  tool. The engine rewrites the steps it executes but removes nothing, so
  re-using a run directory for a shorter search - two iterations, then one -
  used to fold the earlier run's leftover candidate tables into the new
  result, which then contradicted its own step table. `ferx_covsearch()` and
  `ferx_modelsearch()` carried the same defect and are fixed with it.

  `ferx_search_results()` gained `type = "steps"`, which reads a stepwise run's
  `steps.csv` back with the engine's own column list. Both `ferx_covsearch()`
  and `ferx_ruvsearch()` write a file of that name with different columns, so
  the schema is read off the file's own header and reported as the `tool`
  attribute - a run produced by `ferx covsearch` or `ferx ruvsearch` on the
  command line is readable from R either way.

  `inst/examples/ex_ruvsearch.R` runs it end to end, and the `one_cpt_transit`
  example now ships a residual-error `.ferxsearch` as `$search`. That model is
  `ka`-free while its anchor dataset was simulated with a transit chain *and* a
  first-order `ka` step, so the absorption-phase residuals carry the
  misspecification: at `p = 0.05` a time-varying magnitude below TAD 1.375 is
  accepted for 6.2 OFV, while at Pharmpy's default `p = 0.001` nothing is and
  the search correctly hands back the model it was given.

- **Structural model search: `ferx_modelsearch()`** (#335, part of the #334
  search epic; ferx-core #1181). Pharmpy's `modelsearch` from R: a space of
  structural features - `ABSORPTION`, `ELIMINATION`, `PERIPHERALS`,
  `TRANSITS`, `LAGTIME` - searched by `reduced_stepwise` (the default),
  `exhaustive_stepwise` or `exhaustive`, with candidates ranked on the mixed
  BIC unless `rank` says otherwise. `iiv_strategy` says how a candidate's new
  parameters get a random effect (`absorption_delay`, `add_diagonal`,
  `no_add`); Pharmpy's `fullblock` is refused by name, since a block over the
  new and existing eta is a variability search's move.

  The object is the engine's model table - one row per model built, with
  `converged`, the strictness verdict and its reason beside the criterion, so
  a model the gate excluded is a row saying why rather than an absence. Every
  candidate's model text comes back named by id (`$model_text`), so the model
  ranked second can be read or refitted without re-running the search, and the
  winner comes back as a fitted `ferx_fit`. Both entry forms - `config =` a
  `.ferxsearch` file, or inline arguments - render the same configuration and
  go through the engine's own loader, exactly as `ferx_covsearch()` does.

  A space that is not a structural one, or a feature the engine cannot build
  (`ABSORPTION(SEQ-ZO-FO)`), is an error naming the offender before the first
  fit.

  `ferx_search_results()` gained `type = "models"`, which reads a structural
  run's `models.csv` back with the engine's own column list - so a run
  produced by `ferx modelsearch` on the command line is readable from R.

  `inst/examples/ex_modelsearch.R` runs it end to end, and the `warfarin`
  example now ships a structural `.ferxsearch` as `$search`. On that example
  the search is a real decision and lands on the base model: adding a lag time
  buys 2.3 OFV for two parameters and a second compartment 2.1, so the mixed
  BIC prefers one compartment with first-order absorption and no delay. At
  `rank = "ofv"` - no penalty for parameters - the lag model wins instead, and
  the two-compartment candidates are excluded by the strictness gate for being
  ill-conditioned (`|r| = 1.0` between `TVKA` and `TVV2`) rather than being
  quietly ranked first.

- **Covariate search and allometric scaling: `ferx_covsearch()` and
  `ferx_allometry()`** (#332 Parts 2 and 3; ferx-core #1180). The search
  surface shipped its validation half first; these are the first two tools to
  run on it, and the first model-space search reachable from R at all.

  `ferx_covsearch()` is stepwise covariate modelling - PsN `scm`, Pharmpy
  `covsearch` - with `scm-forward` and `scm-forward-then-backward`,
  `p_forward` / `p_backward`, `max_steps` and adaptive scope reduction. It
  returns the engine's own step table: one row per candidate of every step,
  with `converged` and the strictness verdict beside the dOFV. That pairing is
  the point rather than a detail - a candidate that stalled at its initial
  estimates carries an OFV that says nothing about the model, so a step table
  showing only dOFV hides exactly the failure that turns a search into a
  selection error. A candidate the gate excluded is a row carrying its reason,
  never an absence. The winning model comes back as a fitted `ferx_fit`, its
  relation set as a table saying where each relation came from (the base model,
  a forced `COVARIATE(...)`, or the step that added it), and the runner's full
  candidate table as `$candidates`.

  `ferx_allometry()` is the convention rather than new machinery:
  `(WT/70)^0.75` on every clearance the template line binds and `(WT/70)^1.0`
  on every volume, as `[covariate_model]` relations. `fit = FALSE` makes it a
  **model transform** - you get the scaled model back and nothing is fitted, so
  allometry can be one step of a hand-built workflow; `fit = TRUE` fits the base
  and scaled models side by side and reports both, which is what makes the
  scaling's cost visible. `estimate = TRUE` estimates the exponents instead of
  fixing them.

  Both take **either** a `.ferxsearch` file (`config =`, the reproducible
  artifact) **or** inline arguments. The inline form is rendered into the same
  configuration and handed to the engine's own loader, so the two cannot
  disagree, and `search_space` is MFL text quoted verbatim - which is what keeps
  a space portable to and from Pharmpy. `directory`, `resume`, `threads` and
  `progress` mean what they mean in `ferx_bootstrap()`, journal the same way,
  and make a long search resumable; Ctrl-C stops one, in-flight fits included.

  `inst/examples/ex_covsearch.R` and `inst/examples/ex_allometry.R` run both
  end to end.

  On the bundled `two_cpt_oral_base` example the candidates converge and pass
  the strictness gate, and selection is decided on the p-value. The WT-only
  space `ex_covsearch.R` runs inline selects nothing at `p_forward = 0.01` -
  CL-WT is the best candidate at dOFV 5.4 (p = 0.020), and V1-WT is weaker
  still - while the wider space in the bundled `.ferxsearch`, which adds CRCL,
  does select relations and goes on to run a backward step.

  This is a change from what this branch first reported. Every candidate used
  to stall at its initial estimates, so its dOFV came out ~0.01 and the gate
  rejected it - a model carrying covariate thetas simply did not optimize on
  that dataset, whether the effect was written inline or as a
  `[covariate_model]` relation
  ([ferx-core #1290](https://github.com/FeRx-NLME/ferx-core/issues/1290), fixed
  by anchoring the EBE warm start to the best point seen). That was the failure
  the verdict column exists for: without it the run would have read as "no
  covariate is worth adding" on data whose covariate effects are real, and the
  column is what made the difference visible.

- **New bundled example: `two_cpt_oral_base`** - the covariate-free base of
  `two_cpt_oral_cov`, sharing its dataset, with its own `.ferxsearch` as
  `$search`. It exists because a search needs a base model that does *not*
  already carry the answer: `two_cpt_oral_cov` multiplies CL by
  `(WT/70)^THETA_WT` in `[individual_parameters]`, so a covariate search on it
  asks whether to add an effect the model has, and allometric scaling on top of
  it would count body size twice. Its `[fit_options]` set `gradient = fd`,
  which was needed while ferx-core #1290 was open (the default
  analytic-gradient path stalled at the initial estimates on this model and
  dataset, so the search rejected its own base fit). Both paths converge on the
  pinned engine; the explicit `fd` is kept so the example's numbers do not move
  with the gradient default.

- **The search surface: `ferx_search_config()`, `ferx_search_space()`,
  `ferx_search_coverage()` and `ferx_search_results()`** (#332 Part 1;
  ferx-core #1178, #1179). R had the *judging* half of model-space search
  (`ferx_bic()`, `check_strictness()`) and none of the *searching* half - the
  `.ferxsearch` loader, the MFL parser, the coverage check and the
  `@`-symbol resolver were all reachable only from Rust.

  `ferx_search_config(path)` loads and validates a `.ferxsearch` file with the
  engine's own loader, so an unknown section, an unparseable `[space] mfl`, an
  empty space, a feature the engine cannot express or an unimplemented
  `[rank] type` is an R error naming the offender - *before* the first fit,
  rather than a run debugged by watching fits fail. It returns the resolved
  `base` / `data` paths, the space as a feature table, and the rank, strictness
  and run settings, with the strictness gate reported as the file's keys
  overlaid on the engine's defaults.

  `ferx_search_space(mfl, model, data)` parses an MFL space and resolves its
  `@`-symbols and wildcards against a model and its dataset, so
  `COVARIATE?(@IIV, @CONTINUOUS, [pow, lin])` can be seen as the explicit
  parameter x covariate x effect set it stands for on *your* model before
  committing to a run. MFL is Pharmpy's grammar, quoted verbatim, which is what
  makes a space portable in both directions; the R side never translates
  arguments into MFL itself.

  `ferx_search_coverage(space)` reports the same coverage information
  non-fatally, as a data frame - an unsupported feature such as
  `ELIMINATION(MM)` is a row with the engine's reason, not an aborted run.

  `ferx_search_results(directory)` reads a run's `candidates.csv` (or a
  cancelled run's `candidates.partial.csv`) back with the columns typed:
  logical `converged` / `passed` / `reused`, numeric `criterion` / `ofv` /
  `seconds`, and `NA` for the engine's empty cells rather than `NaN` or `""`.
  The column list comes from the engine, never a copy maintained in R.

  A `.ferxsearch` search space ships with the `two_cpt_oral_cov` example and is
  reachable as `ferx_example("two_cpt_oral_cov")$search`;
  `inst/examples/ex_search_config.R` runs the whole surface end to end.

  The search *tools* - `ferx_covsearch()` and `ferx_allometry()` - wait on
  ferx-core #1180.


- **`ferx_bic()` and `check_strictness()`: ranking and gating a candidate fit**
  (#326, #327; ferx-core #1177). The two things an automated model search needs
  from a finished fit, and neither was reachable from R.

  `fit$bic` is the classical `OFV + p * log(n_obs)`. Pharmpy's `modelsearch` and
  `iivsearch` rank on the Delattre et al. (2014) *mixed* BIC instead, which
  penalises random-effects parameters on `log(n_subjects)` - ranking IIV
  structures on the observation count systematically favours the wrong model.
  `ferx_bic(fit, type)` offers all four of Pharmpy's variants (`"mixed"`,
  `"iiv"`, `"random"`, `"fixed"`; the last reproduces `fit$bic`). The tally it
  needs, `fit$bic_inputs`, comes off the same packed parameter mask the engine
  counts `n_parameters` from, and travels in the `.fitrx` bundle, so a saved fit
  can be re-ranked without the model or the data in hand.

  `check_strictness(fit, ...)` answers whether a candidate is *eligible* to be
  ranked at all. `fit$converged` is one flag and does not separate a genuine
  optimum from a run that never left its initial estimates, a theta pinned to a
  declared bound, an ill-conditioned covariance step or a near-singular
  correlation matrix - under automation each of those is a model-selection
  error. It returns `list(passed, failures, skipped)` with the reasons, on
  pyDarwin's default posture, and reports a gate whose input is missing as
  *skipped* rather than failing or silently passing it.

  Four fields feed them and are new on `ferx_fit()`'s result: `left_init` (the
  outer optimizer's own init-escape verdict), `stalled_at_init`,
  `estimate_near_boundary`, and `max_abs_correlation` - the largest absolute
  parameter correlation on the natural theta / OMEGA / SIGMA scale, which for a
  `block_omega` model is a Cholesky Jacobian away from the packed `cov_matrix`
  and so could not be computed in R. All four, and `bic_inputs`, survive a
  `ferx_save_fit()` / `ferx_load_fit()` round-trip, and `ferx_covariance()`
  refreshes `max_abs_correlation` alongside the matrix it is read off.

  The bundle also carries what a *reader* needs to reach the same verdicts:
  the condition number (it was written from the wire field name, which
  `ferx_fit()` had already renamed and cleared, so every bundle this package
  wrote stored a null and the condition-number gate came back *skipped* after a
  reload), the initial estimates the engine's own `stalled_at_init()` checks
  for shape before it consults `left_init`, and the packed OMEGA / KAPPA layout
  (`fit$omega_is_diagonal` / `fit$kappa_is_diagonal`, also new on the result)
  without which a reader takes correlations off the Cholesky scale for a
  `block_omega` model.

- **A fitted `block_sigma` correlation now reaches R** (ferx-core #847). A plain
  (non-`FIX`) `block_sigma` estimates its off-diagonal, but the R layer never
  carried it: everything that rebuilds parameters from a finished fit -
  `ferx_predict()`, `ferx_simulate()`, `ferx_simulate_with_uncertainty()`,
  `ferx_calc_npde()`, `ferx_sir()`, `ferx_covariance()` - read the correlation
  back off the *model file*, so a fit whose rho had moved was silently
  reconstructed at its declared initial value. The fitted correlations now come
  off the FFI as `fit$residual_correlations` (a data frame of `sigma_i`,
  `sigma_j`, `name`, `rho`, `fixed`, `se`), travel in the `.fitrx` bundle, and
  are passed back to the engine on every reconstruction path.

  The covariance matrix labels them too. The engine packs `block_sigma`
  correlations *last*, after sigma, and `ferx_fit()` counted every
  non-theta/non-sigma coordinate as omega - so a six-coordinate fit came back
  named `TVCL, TVV, ETA_CL, "", PROP_ERR, ADD_ERR` for coordinates that are
  really `..., PROP_ERR, ADD_ERR, rho`, shifting the sigma rows by one.
  `ferx_covariance()` had the same arithmetic and is fixed with it.

- **`check_strictness()` no longer passes a fit it cannot judge, or a gate it
  cannot parse.** A missing boundary verdict - `NA` on a bundle written before
  the predicate existed - was read as "not on a boundary" and quietly passed;
  it is now reported under `skipped`, like the other gates with no input. And
  the switches were read with `isTRUE()`, which treats anything that is not a
  length-1 `TRUE` as "gate off": `reject_on_boundary = "TRUE"` disabled the
  gate, and `max_condition_number = "typo"` coerced to `NA` and disabled that
  one. Both now error. An explicit `NA` threshold still disables its gate - a
  threshold nothing can exceed is not a gate.

- **`ferx_bootstrap()` is interruptible with Ctrl-C** (#315). A 200-replicate run
  held the console until it finished: Ctrl-C did nothing, `ferx_stop()` is
  process-level and there is no `ferx_bootstrap_async()`, so the only way out of
  a run started with the wrong `samples` or the wrong model was killing the
  session. The engine ran on the thread that entered `.Call`, so nothing was free
  to service R interrupts - the fix is the one `ferx_fit()` already uses: the
  replicates fit on a worker thread while the R thread polls for an interrupt
  several times a second and flips the engine's cancellation flag, which the
  base fit and every replicate see.

  A cancelled run **raises** `ferx_bootstrap: cancelled by user` rather than
  returning what it had. The replicates the interrupt aborted come back from the
  engine as *failed* fits, so a returned object would be a normal-looking summary
  computed over however many happened to finish, with nothing on it to say the
  run was cut short. What did finish is not lost when `directory` was set - the
  engine writes each replicate as it lands, so `ferx_bootstrap_summarize(dir)`
  summarises them and `resume = TRUE` picks the run back up - and the raised
  message says so.

- **Compartment-free (`$PRED`-equivalent) structural models now have a bundled
  example.** `ferx_example("emax_timecourse")` fits a synthetic Emax response
  time course whose `[structural_model]` declares named equations ending in
  `y = <expr>`, with no `pk`, `ode`, compartments, doses, or integration. The
  model and its fixed-seed, 30-subject dataset mirror the ferx-core #811
  NONMEM anchor; the corresponding estimates and standard errors agree to
  about 1e-4. See `inst/examples/ex_emax_timecourse.R` for the complete R
  workflow (ferx-r #312).

- **`ferx_bootstrap(resume = TRUE)`: continue an interrupted run**
  ([#317](https://github.com/FeRx-NLME/ferx-r/issues/317)). A 200-replicate
  bootstrap that died partway - a killed session, a full disk, a laptop
  closing - had to be started over from R: the engine has had `resume` since
  ferx-core #1143 and the CLI has exposed it as `--resume`, but the R entry
  point did not. It now does. `resume = TRUE` (which needs `directory`) refits
  only the sample indices that directory's `raw_results.csv` does not already
  carry, and reuses the base fit rather than refitting it.

  A resumed run is not an approximation of the uninterrupted one, it is the same
  run: a replicate's draw is a pure function of `(seed, index)`, so a reused
  replicate is bit-for-bit the one a fresh run would have produced. The engine
  refuses to resume from a directory belonging to a different run - the model
  and data hashes, the parameter names and the settings that shape the
  replicates (`samples`, `seed`, `sample_size`, `stratify_on`,
  `run_base_model`, `update_inits`, `keep_covariance`, `dofv`) are all recorded
  next to the replicates and checked first. All of them are pinned, so a resume
  continues a run rather than extending it: a larger `samples` is an error, not
  a top-up.

  `retry_failed = TRUE` (needs `resume = TRUE`) refits the replicates a previous
  run recorded as *failed* instead of carrying the failure forward. Off by
  default, matching PsN: a fit that failed usually fails again, so this is for a
  transient failure - an out-of-memory kill, a full disk - not a model one.

  ```r
  # Interrupted at replicate 137 of 200
  bs <- ferx_bootstrap(ex$model, ex$data, samples = 200, seed = 1,
                       directory = "warfarin-bootstrap", resume = TRUE)
  ```

- **`ferx_bootstrap(progress = TRUE)`: a progress bar while the replicates fit.**
  A 200-sample bootstrap is minutes to hours behind one call, and until it
  returned there was nothing to say whether it was working or wedged. The engine
  now reports each fit as it completes and R draws it - a cli progress bar when
  the cli package is installed, `utils::txtProgressBar()` otherwise. Default
  `interactive()`, so a script or a knitted document is unaffected.

  The bar reports what the run will actually do: the base model gets a spinner
  of its own (a bar sitting at 0/200 through a single fit reads as stuck),
  `dofv = TRUE` gets a second bar for its second pass over the replicates, and a
  resumed run counts only the replicates still to fit. Fitting happens on a
  worker thread while this R session draws, so nothing in the run waits on the
  bar, and a run watched and the same run unwatched produce the same numbers
  from the same seed. `ferx bootstrap` on the command line grows the same bar
  (`--no-progress` to suppress it).

  ```r
  bs <- ferx_bootstrap(ex$model, ex$data, samples = 200, threads = 8)
  #> Bootstrap replicates [=========>          ]  97/200 | ETA 1m 28s
  ```

- `ferx_gam_screen()`: GAM-based covariate pre-screening. For each ETA x covariate pair
  fits `eta ~ f(cov)` and ranks covariates by AIC improvement over the null model
  (delta_aic = AIC_null - AIC_best). Functional forms tried: linear, natural cubic
  spline (df = 2 and 3 by default), and one-hot categorical. Warns when ETA shrinkage
  exceeds 30%. All numerical work happens in the engine, via
  `ferx_tools::gam::gam_screen()`.

- **`ferx_bootstrap()`: the non-parametric case bootstrap, at PsN's
  `bootstrap` feature parity** ([ferx-core #1144](https://github.com/FeRx-NLME/ferx-core/issues/1144),
  engine side ferx-core #1140). Resample whole subjects with replacement, refit
  the model to each replicate, and get bias, bootstrap standard errors and both
  intervals - the percentile one (`ci_lower` / `ci_upper`) and the
  normal-approximation one built from the bootstrap SE (`ci_lower_normal` /
  `ci_upper_normal`) - side by side, so the disagreement between them is
  visible. Unlike the covariance step it survives a failed or non-positive-
  definite `R^-1`, and it does not assume a symmetric interval.

  ```r
  bs <- ferx_bootstrap(ex$model, ex$data, samples = 200, seed = 12345,
                       threads = 8)
  bs$parameters   # one row per parameter
  bs$raw          # one row per fit, the original dataset first
  bs$diagnostics  # run counts, exclusion tallies, diagnostic means
  plot(bs)        # histogram per parameter (+ the dofv panel when dofv = TRUE)
  ```

  Supports stratified resampling (`stratify_on`), PsN's per-stratum
  `-sample_size` spelled as an R named vector
  (`sample_size = c("1001" = 12, "1002" = 24)`), `dofv`, `keep_covariance`, and
  the four exclusion filters. **`directory` defaults to `NULL`**, where the CLI
  writes `{model}-bootstrap/`: an R user has the data frames in hand and rarely
  wants eight CSVs appearing in the working directory. Set it to get the
  artefacts - and to be able to call `ferx_bootstrap_summarize()` later.

- **`ferx_bootstrap_summarize()`** re-computes a finished run's statistics from
  its `raw_results.csv` under different exclusion criteria - PsN's
  `-summarize`. Refits nothing: it is the recovery path for a run where too
  many replicates were filtered out to resolve a percentile interval.

- **Sample-size-weighted inter-occasion variability is now declared on the
  `kappa` itself** ([ferx-core #1031](https://github.com/FeRx-NLME/ferx-core/issues/1031),
  [ferx-core #1062](https://github.com/FeRx-NLME/ferx-core/pull/1062)).
  Between-treatment-arm variability (BTAV) - the arm-level random effect in
  every published longitudinal MBMA - is distributed
  `kappa_ik ~ N(0, gamma^2 / N_ik)`: a 400-subject arm's mean wanders a quarter
  as far as a 25-subject arm's. Until now the only way to express that in ferx
  was to write the divisor into a structural expression by hand
  (`... + KAPPA_EMAX / sqrt(NARM)`), where `/ NARM` instead of `/ sqrt(NARM)`
  produces a plausible wrong answer rather than an error. It is now declared
  where the rest of the variance structure is:

  ```
  [parameters]
    kappa KAPPA_EMAX ~ 2.0 (sd) weight = NARM

  [individual_parameters]
    LEMAX = LEMAX0 + log(OR_ABATA) * ABATA + ETA_EMAX + KAPPA_EMAX
  ```

  The engine applies the weight by reparameterisation, so the estimate in
  `fit$omega_iov` stays the **unweighted** `gamma^2` - the quantity a published
  analysis reports - and so do the kappa EBEs and their shrinkage. On the R
  side:

  - `print()` on the fit annotates the weighted kappa with the effective
    between-arm SD at a typical arm, `gamma / sqrt(W)`:

    ```
    KAPPA_CL = 1.840240  (CV% = 230.2)  SE = N/A  Shrinkage = 37.4%
                         weight = NARM  ->  SD = 0.0678 at NARM = 400.0000
    ```

  - `ferx_model_inspect()` reports the weight both pre-fit (from the model
    file) and post-fit (from what the engine parsed), as
    `IOV:  KAPPA_CL (weight = NARM)`, and returns it in `$iov_weights`.
  - `ferx_fit()` results carry `kappa_weights` (the weight expression per
    kappa, `NA` where unweighted) and `kappa_weight_typical` (the median
    weight over the dataset's subject-occasions), and both survive a
    `ferx_save_fit()` / `ferx_load_fit()` round-trip.

  Models with no weighted kappa are unaffected in every one of those places:
  both fields are `NULL` and the `.fitrx` bundle is byte-identical to before.

  Three follow-ups closed the gaps where the weight was still invisible:

  - `ferx_model_inspect()` on a **model file** now recognises the modifier by
    the same rules the engine's parser uses (case-insensitive, whole-word, at
    bracket depth 0, on a single `=`). A model written `WEIGHT = NARM` fits
    with the weight applied but was reported pre-fit as unweighted, and a
    weight expression containing a comparison (`weight = NARM * (FLAG == 1)`)
    was truncated to `1)`.
  - `summary()` annotates the weighted kappa on its `IOV:` line, as `print()`
    and `ferx_model_inspect()` already did. All three now share one helper, so
    they cannot disagree about whether a model is weighted.
  - `fit$estimates` gains a `weight` column carrying the weight expression on a
    weighted kappa row and `NA` everywhere else. The `estimate` on such a row
    is the unweighted `gamma^2`, so a reader of the table alone had no way to
    tell it from an ordinary kappa and would take `sqrt(estimate)` for the
    between-occasion SD instead of `sqrt(estimate / W)`.

- **`ferx_model_inspect()` no longer depends on the case of a declaration
  keyword.** The engine's `theta` / `omega` / `sigma` / `kappa` declaration
  regexes are all case-insensitive, so a model written `THETA TVCL(1.0, 0.001,
  100.0)` fits exactly like the lowercase spelling - but the R-side reader
  matched case-sensitively and reported *no* population parameters, no IIV and
  no IOV for it: an entirely blank structure for a model the engine parses
  fine.

  As a guard against the next such drift, a `[parameters]` block that has
  content but not one recognised declaration in it now warns instead of
  silently returning an empty structure. It is keyword-agnostic, so it fires on
  whatever the next divergence turns out to be. No bundled example triggers it.

- **`ferx_simulate()` and `ferx_predict()` now accept a design template whose
  `DV` column is empty** (#286, ferx-core #957). Dosing plus sampling times with
  `DV = "."` / `NA` - the natural way to write a design, and what NONMEM's
  `$SIMULATION` accepts - previously returned **zero rows**: every observation
  record with a missing `DV` was dropped as a forgotten `MDV = 1`, which is the
  right reading only when the `DV` is an input. Simulation and prediction both
  *produce* that column, so such a record is now read as a sampling time whose
  value is about to be generated, and no placeholder number is needed.
  `MDV = 1` still excludes a record, and fitting is unchanged. Applies to
  `ferx_simulate()` (both the default-parameter and the `fit = ` path),
  `ferx_simulate_adaptive()`, `ferx_simulate_with_uncertainty()`, and
  `ferx_predict()`.

  Because the simulate and fit readers now disagree on the same file, a kept
  empty-DV record is **counted and reported**: the returned object carries the
  count in its `simulation_warnings` attribute, and it is re-emitted as an R
  warning. A dataset with an *accidental* missing `DV` (rather than a deliberate
  design) would otherwise silently gain simulated rows at times `ferx_fit()`'s
  `sdtab` has no observation for - biasing a VPC built by overlaying the two.

- **Models with no random effects - fixed-effects-only (naive-pooled) fits**
  (ferx-core #989). A continuous model may now omit every `omega` declaration.
  With `n_eta = 0` there is no inner empirical-Bayes problem and no `log|Omega|`
  term, so FOCE/FOCEI collapse to plain maximum likelihood: every subject shares
  one set of parameters and `sigma` alone carries the spread. `PRED` equals
  `IPRED` and `CWRES` equals `IWRES`. An `[error_model]` and its `sigma` are
  still required - only Omega is optional. New bundled example
  `ferx_example("one_cpt_iv_pooled")`, anchored against a NONMEM 7.6.0 run of
  the same model written as `$OMEGA 0 FIX` (OFV -269.6370, TVCL 4.8408,
  TVV 52.834).

- **`TIME` now works in a `[scaling]` Form C readout**
  ([ferx-core #1028](https://github.com/FeRx-NLME/ferx-core/issues/1028)).
  A `y = <expr>` / `y[CMT=N] = <expr>` readout referencing `TIME` parsed fine but
  was never bound to the observation, so it read `0` at every row and the whole
  time-dependent term vanished — a response-versus-time readout such as
  `y[CMT=1] = EMAX * TIME / (TIME + T50)` therefore fit, converged, and reported
  plausible parameters for a structural model nobody wrote. `TIME` (and the `T`
  alias) now resolves to each observation's own time on both the ODE and
  analytical paths, and to each decision's time in `[adaptive_dosing] observe`.
  The dummy `d/dt(clock) = 1` workaround is no longer needed, and is better
  dropped: `clock` starts at the subject's first record, not at `t = 0`. The
  readout's `TIME` is the raw data-file clock — the one sdtab, `ferx_predict()` /
  `ferx_simulate()` and `[derived]` windows report.

- **New `mstep_damping` setting for SAEM**
  ([ferx-core #1011](https://github.com/FeRx-NLME/ferx-core/issues/1011)).
  SAEM's numerical theta/sigma M-step assigned the maximiser outright,
  re-maximising against a *single* MCMC eta draw each iteration — `argmax` of one
  draw rather than the stochastic-approximation average — a Monte-Carlo bias that
  does not decay with iteration count. It bit only a theta left to the numerical
  M-step without a mu-reference; a log-mu-referenced theta was already exact. The
  M-step result is now blended in as `theta <- theta + gamma * (theta* - theta)`,
  with `gamma` capped at `0.03` during exploration. Pass
  `settings = list(mstep_damping = ...)` to change it; **`1.0` disables the
  damping entirely** and restores the previous behaviour exactly. A fit whose
  every estimated theta is mu-referenced, `FIX`ed or pinned out is bit-identical
  to before — both bundled SAEM examples (`warfarin_saem`, `warfarin_iov_saem`)
  are log-mu-referenced throughout and are unchanged. SAEM also now warns when an
  estimated theta carries no ETA at all, which is the shape the bias was measured
  on; attaching an ETA or holding the parameter `FIX` remains the better fix.

- **The ODE solver `settings` now warn when the model never integrates**
  ([ferx-core #518](https://github.com/FeRx-NLME/ferx-core/issues/518)).
  `ode_reltol` / `ode_abstol` / `ode_max_steps` / `ode_method` /
  `ode_stiff_abort_after` / `ode_auto_switch` on an analytical PK model with no
  `[odes]` block and no closed-form absorption ODE twin were dropped in silence;
  they now come back as an unused-option warning. A model that does integrate —
  including a transit / inverse-Gaussian model reaching its twin — still never
  warns on these keys.

- **`nn_l2` and `nn_smooth` regularization for the covariate NN (DCM)**
  ([ferx-core #1215](https://github.com/FeRx-NLME/ferx-core/issues/1215)).
  Two new `settings` keys, both defaulting to `0.0` (off, a strict no-op), adding
  L2 weight decay and a curvature penalty to a `[covariate_nn]` fit. Only
  available in a build with the `nn` cargo feature enabled, which is off in the
  default package build.

## Bug fixes

- **`ferx_simulate_with_uncertainty()` draws a `logit_probability` theta on
  the logit scale** ([#373](https://github.com/FeRx-NLME/ferx-r/issues/373),
  ferx-core [#1548](https://github.com/FeRx-NLME/ferx-core/issues/1548)). A
  theta used as `inv_logit(logit(THETA) + ETA)` used to be drawn log-normally,
  like any positive theta, so nothing kept it below 1. On the bundled
  `bioavailability` fit, 23% of the `THETA_F` draws landed above 1. With the
  declared upper bound of 0.999 those draws were rejected, which pulled the
  distribution low (median about 0.72 against an estimate of 0.79). With an
  upper bound above 1, or none declared, they were simulated as `F = 1` for
  every subject in the draw. Draws are now logit-normal, centred on the
  estimate, with the delta-method SD behind the natural-scale confidence
  interval `ferx_estimates()` reports. SIR proposals get the same treatment. Asymptotic
  simulations of such models give different numbers for the same seed; other
  models are unchanged.
  ferx-core's magnitude grading**
  ([#395](https://github.com/FeRx-NLME/ferx-r/issues/395), ferx-core
  [#1508](https://github.com/FeRx-NLME/ferx-core/pull/1508)). ferx-core now
  grades the tier on the worst variance inflation the eigenvalue floor caused
  and on `|min eig| / max eig`, and its message says which of the two fired.
  The R guidance no longer restates a mechanism (its severe text, "standard
  errors come from the floor", is false when only the indefiniteness leg
  fired) and gives the action per tier: severe -> `ferx_sir()`, moderate ->
  "worth a look" and a SIR cross-check, minor -> no action, stating the
  measured bound (every SE moved by less than 1%) instead of "usually
  benign". A minor tier from an older, count-graded message (a fit saved
  before the pin moved) is told to check `%RSE` instead, since there it could
  sit above a 4400x-inflated SE. When the message names `[scaling] obs_scale`
  as the clause that declined the exact analytic covariance R-matrix, the
  guidance gives the one-line rewrite (`[scaling] y = central / V`) and says
  whether it alone moves the fit to the analytic route; when it names loose
  ODE tolerances, it points at
  `ferx_fit(settings = list(ode_reltol = 1e-6, ode_abstol = 1e-8))`.
  On ferx-core's hybrid analytic/FD covariance route
  ([ferx-core #1514](https://github.com/FeRx-NLME/ferx-core/issues/1514)) the
  route change is the finite-differenced subjects', not the whole fit's; the
  hybrid off-diagonal-stencil warning is described as a missing
  finite-differenced share rather than zeroed terms; and the
  `W_COV_ANALYTIC_SALVAGE` note gets informational guidance instead of the
  "Standard errors unavailable" fallback.
  `?ferx_fit`'s `ode_reltol` entry gains the matching covariance caveat and
  notes that it also governs the closed-form transit / inverse-Gaussian
  absorption ODE twin.
- **`ferx_get_warnings()` answers every engine warning code, and answers a
  loaded fit the same way as a fresh one**
  ([#308](https://github.com/FeRx-NLME/ferx-r/issues/308)). Ten codes printed
  no remediation line at all: `absorption_twin_declined`, `boundary_estimate`,
  `eps_shrinkage`, `eta_shrinkage`, `experimental`, `flat_parameter`,
  `flip_flop`, `high_correlation`, `inflated_rse` and `simulation`. Each now has
  one, and `flip_flop` tells the auto-rerouted note apart from a model whose
  subjects silently degenerate. `mu_referencing` and `optimizer_config` carry
  two severities each and used to answer both with the informational text; a
  parameter that is not mu-referenced and a global search that failed to start
  now get advice of their own. An invalid `fd_hessian_step` and a singular
  score cross-product (`covariance_method = "s"`) get targeted covariance-step
  guidance instead of the generic "check identifiability" fallback.
  `ferx_load_fit()` does not restore `warnings_structured`, so every row of a
  reloaded fit used to arrive as `general` - with a `warning` severity and no
  guidance, whatever it said. The flat messages are now re-classified by the
  engine's own classifier (a new internal binding,
  `ferx_rust_classify_warnings()`), so a reloaded fit shows the severity,
  category and guidance the fresh fit had - also after `ferx_sir()` or
  `ferx_covariance()` has added rows of its own, which used to hide every older
  warning on a loaded fit, and in the warning tally and STATUS line that
  `print()` shows. The `ferx_fit()` documentation of
  the unused-parameter warning now covers the `[individual_parameters]`
  computed-but-never-used case too.
- **A model that fails to parse is reported as the parse error when `data` is
  omitted, not as "No data supplied"**
  ([#387](https://github.com/FeRx-NLME/ferx-r/issues/387)). With `data = NULL`,
  every entry point asks the model file for its `[data]` block, and a model the
  engine could not parse was taken for one without the block - so
  `ferx_fit()`, `ferx_predict()`, `ferx_predict_survival()`, `ferx_simulate()`,
  `ferx_simulate_adaptive()`, `ferx_inits_from_nca()`, `ferx_check_init()`,
  `ferx_model_to_frem()` and the search tools told the user to add the block
  the file already had, as a plain `simpleError`. They now raise the same
  `ferx_engine_error` (with `code` / `block` / `line` / `suggestion`) that the
  explicit-`data` call raises. "No data supplied" is kept for a model that
  parses and declares no `[data] path`. `ferx_model()` stays lenient: a
  half-written model file still constructs, with `data = NULL`, and the entry
  point it is piped into reports the parse error.
- **`ferx_inits_from_nca()` now reads the data the way `ferx_fit()` does**
  ([#391](https://github.com/FeRx-NLME/ferx-r/issues/391)). It used a bare CSV
  reader that never saw the model's `[data]` column map, so a model mapping
  `time = TAFD` (or `DV`, `AMT`, ...) failed with `Missing TIME column` while
  `ferx_predict()`, `ferx_simulate()` and `ferx_fit()` read it. It now goes
  through the same reader, which also applies the model's `[covariates]` and
  `[data_selection]`: the NCA runs on the rows a fit with `inits_from_nca`
  would see, so on a model with a `[data_selection]` block the suggested
  values can change. A read failure on such a model is also no longer
  labelled with the code of an unrelated validation finding.

- **`ferx_apply_selection()` and `fit$eta_cov` honour the model's `[data]`
  column map** ([#405](https://github.com/FeRx-NLME/ferx-r/pull/405)). Both
  re-read the raw CSV in R and saw the dataset's own headers, not the names
  the engine gives mapped columns. With `time = TAFD`, a preview filter
  `TIME > 24` matched nothing while the fit excluded those rows, and
  `fit$eta_cov` could take a mapped `ID` / `RATE` for a covariate (or pick the
  wrong subject column). `ferx_apply_selection()` gains a `model =` argument
  (a `.ferx` path or `ferx_model`); filters are evaluated on the mapped names,
  and the returned rows keep the dataset's headers. `ferx_apply_selection(fit)`
  uses the fit's model, and `fit$eta_cov` the fitted model's map; a covariate
  rename (`WT = weight`) is reported as `WT`. `fit$eta_cov` also finds a
  lowercase `id` / `rate` header, as the engine does.

- **`ferx_simulate_adaptive()` now raises the engine's refusal as a
  `ferx_engine_error`, like every other entry point**
  ([#390](https://github.com/FeRx-NLME/ferx-r/issues/390)). It already raised an
  R error rather than printing and returning `NULL`, but a plain `simpleError`:
  no class, no `code` / `block` / `line` / `suggestion`. After
  [#386](https://github.com/FeRx-NLME/ferx-r/issues/386), `?ferx_simulate` says
  one `tryCatch(..., ferx_engine_error = )` handler covers every entry point,
  and this was the one simulate-family function that handler missed. Its glue
  call is now wrapped in the same `.ferx_engine_call()` the others use, and
  `?ferx_simulate_adaptive` inherits the "Errors raised by the engine" section.
  A refusal the validation pass cannot name - a model with no
  `[adaptive_dosing]` block, or whatever the controller or the regimen rejects -
  still arrives as an ordinary error carrying the engine's own prose, never
  another finding's code.
- **A `.fitrx` written by `ferx_save_fit()` now loads in ferx-core**
  ([#379](https://github.com/FeRx-NLME/ferx-r/issues/379)). The bundle was
  written with `jsonlite::write_json(..., auto_unbox = TRUE)`, which collapses
  every length-1 vector to a JSON scalar, while ferx-core's reader declares
  those fields as sequences. A fit with one sigma, one warning or a single
  unchained method - which is most fits - therefore produced a bundle the
  engine refused with `invalid type: string "foce", expected a sequence`,
  breaking `ferx summary` and `[priors] from_fit` on any R-written artifact.
  The R -> R round trip was unaffected throughout, which is why it went
  unnoticed: `ferx_load_fit()` reads either shape. Every field the format
  declares as an array is now written as one at any length, from a single
  table of array keys (`.FITRX_ARRAY_KEYS`) applied to the whole wire rather
  than field by field, since the failure is silent until a reader happens to
  be Rust. Bundles written before this fix are unchanged and still load in R;
  re-save them to make them readable by the engine.

- **A `%` in an engine error message was read as a printf conversion: a garbled
  message, or an aborted R session**
  ([#388](https://github.com/FeRx-NLME/ferx-r/issues/388)). The glue handed the
  engine's text to `Rf_error()` as its *format* string, so anything the engine
  quoted back with a `%` in it was consumed as a conversion against arguments
  that do not exist. With `[data_selection] ignore = DV < 5%`, each `%` in the
  message swallowed the few characters after it and printed a number off that
  machine's stack in their place; text carrying `%s` ended the session with
  `An irrecoverable exception occurred`. `%` is
  ordinary text here - `CV%`, `5%`, a `my%20data.csv` path - and it now reaches
  R verbatim from all four places it can enter: the model file, the dataset,
  MFL / `.ferxsearch` text (`ferx_covsearch()`, `ferx_modelsearch()`,
  `ferx_iivsearch()`, `ferx_amd()`, `ferx_globalsearch()`,
  `ferx_search_space()`, `ferx_search_config()`), and an R argument - a
  `settings` key such as `list("bad%skey" = 1)` segfaulted. The same change
  covers the panic path, where extendr raised a panic's text the same way: a
  dataset whose `ID` carried `%s` could abort the session through
  `ferx_predict()`. A message with no `%` in it is unchanged, byte for byte, so
  `tryCatch(..., ferx_engine_error = )` classes exactly what it classed before.

- **Every refused call leaked the parsed model and the population read from the
  dataset** ([#389](https://github.com/FeRx-NLME/ferx-r/issues/389), partly -
  see below).
  `Rf_error()` longjmps out of Rust without unwinding, and the glue raised from
  inside each entry point, so nothing the body was holding was ever dropped -
  about 10 KB per refusal on the bundled examples, more with the size of the
  population. It mattered for exactly the script
  [#385](https://github.com/FeRx-NLME/ferx-r/issues/385) exists to support: a
  loop over candidate models or designs in which refusals are expected. Every
  `#[extendr]` body now returns a `Result` and the error is raised once, after
  that body's frame has returned and its locals are gone. Not the *arguments*:
  extendr protects each argument SEXP in its own frame, outside that body, and
  the raise still jumps over it, so a refusal handed a large vector retains it
  (~32.5 MB over 20 refused calls with 200,000-element `settings` vectors;
  path-sized arguments retain nothing measurable). That was true before this
  change too; it is closed by the next entry.

- **A refused call kept its argument vectors alive for the rest of the
  session** ([#394](https://github.com/FeRx-NLME/ferx-r/issues/394)). extendr
  protects every argument in a frame of its own, outside the glue function, and
  the `Rf_error()` longjmp that raised the refusal skipped the destructors that
  release that protection. A loop that refuses calls while passing large
  vectors - a `settings` list built per candidate, say - grew without bound:
  5-6 MB per refused call with two 200,000-element `settings` vectors,
  measured on R 4.5 / aarch64. The glue now raises by unwinding into extendr's
  wrapper, which drops the arguments before it raises the message, and the same
  loop no longer grows with its arguments. What a refusal still leaves behind
  is extendr's own copy of the message plus a 16-byte payload, which its
  wrapper never frees: about a hundred bytes for a typical refusal, whatever
  the size of the arguments. The message itself is unchanged, `%` and all (#388). No
  extendr upgrade was needed: the `%` escape this relies on is written for
  extendr-api 0.9.0, and `tools/check-glue-raise.sh` fails a lock that moves
  extendr until the escape is revisited (extendr/extendr#1058 changes it).

- **`ferx_predict()`, `ferx_simulate()` and their siblings printed the engine's
  error and returned `NULL` instead of raising it**
  ([#385](https://github.com/FeRx-NLME/ferx-r/issues/385)). A model or dataset
  the engine refused - an unknown block, a malformed `[data_selection]` clause,
  a CSV with no `TIME` column, a joint PK-TTE model simulated without a
  `horizon`, a `fit` that cannot drive the model's `kappa` - produced console
  text that looked like an error and a `NULL` result, so `tryCatch(..., error =
  )` caught nothing and a loop over candidate models or designs dropped the
  refused ones in silence. These now raise an R error, on `ferx_predict()`,
  `ferx_simulate()`, `ferx_simulate_with_uncertainty()`,
  `ferx_predict_survival()`, `ferx_calc_npde()` and `ferx_inits_from_nca()`,
  in both the model + data form and the `fit = ` form. Where the engine's
  validation pass names the finding, the error is the same classed
  `ferx_engine_error` a refused `ferx_fit()` raises, with `code`, `block`,
  `line` and `suggestion`, so one handler covers every entry point; this
  includes a dose the model cannot deliver (`E_DOSE_CMT_NOT_INFUSABLE`), which
  was already an error but carried no code (and still carries none from
  `ferx_calc_npde()`, where the engine words it differently). A failure the
  validation pass does not see - a `fit` that does not fit the model, a
  missing `horizon` - is an ordinary error and is never given the code of some
  other finding in the same data. The engine's prose is unchanged
  and nothing is printed in its place. `ferx_calc_npde()` and
  `ferx_inits_from_nca()` did raise, but with "see the message above" in place
  of the reason; they now carry the reason. A script that tested the result
  with `is.null()` needs a `tryCatch()` instead. This is the error half of
  [#283](https://github.com/FeRx-NLME/ferx-r/issues/283), and it has to be in
  place before the engine reports more of these failures as errors rather than
  panics ([FeRx-NLME/ferx-core#898](https://github.com/FeRx-NLME/ferx-core/issues/898)).

- **The engine's data-reader diagnostics now reach the caller on the simulate
  and predict paths** ([#283](https://github.com/FeRx-NLME/ferx-r/issues/283)).
  `ferx_fit()` has always returned them in `fit$warnings`; `ferx_simulate()`
  passed on only a count re-derived in the R glue, for the one case that count
  was written for (a record kept as a design point because its `DV` was empty),
  and `ferx_predict()` had no warnings channel at all. So a dose that never
  landed (`W_NO_DOSES`, `W_AMT_NOT_DOSED`), an `ADDL` with no `II`, an
  unparseable `OCC` or a covariate with no value for half the subjects was
  diagnosed by the engine and then dropped on the floor - the simulation ran on
  the dataset the engine actually read, with nothing said about how that
  differed from the one the user thought they wrote. All of them now ride the
  `simulation_warnings` attribute and are re-emitted as a single R warning, on
  `ferx_simulate()`, `ferx_simulate_with_uncertainty()`,
  `ferx_simulate_adaptive()` and `ferx_predict()` (both its default-parameter
  and `fit = ` paths). The empty-DV message is now the engine's own
  `W_DESIGN_DV` text rather than the glue's paraphrase. `W_NO_DOSES` is
  suppressed on the `ferx_simulate_adaptive()` path alone, where the controller
  supplies the regimen and a dose-free observation grid is the normal input.

- **`OBSERVED` printed as `NaN` rather than `NA` on every non-event row**
  ([#283](https://github.com/FeRx-NLME/ferx-r/issues/283)). `OBSERVED` carries
  the 1/0 event flag of a time-to-event row and has no value on any other row,
  which is most rows of most runs - but the empty cell was a bare `NaN`, which
  reads as an arithmetic failure inside the model rather than as a column that
  does not apply here. Same for a TTE row's `IPRED` and `DV_SIM`, which have no
  Gaussian prediction. These are now `NA_real_` (`is.na()` was already `TRUE`
  for a `NaN`, so the documented `is.na(OBSERVED)` idiom is unchanged). `?ferx_simulate`
  now documents every returned column, and states that `OBSERVED` is **not** an
  echo of the input `DV` - nothing in the returned frame is, since simulation is
  what produces that column.
- **The cargo feature set can be chosen at install time, so a build can leave
  out Deep Compartment Models**
  ([#288](https://github.com/FeRx-NLME/ferx-r/issues/288)). `src/Makevars` set
  `CARGO_FEATURES` with a plain `=`, which beats the environment (`R CMD
  INSTALL` does not run make with `-e`), so `nn` - the heaviest part of the
  dependency graph, and where the final static-library link dies on a
  memory-constrained machine - could only be dropped by editing a tracked file.
  It is now `?=`, so

  ```bash
  CARGO_FEATURES="--no-default-features --features ci,survival" R CMD INSTALL .
  ```

  builds without it. Left unset, the default is unchanged: `ci,nn,survival`.
  The README documents the opt-out, and the comment claiming `R CMD INSTALL`
  runs make with `-e` - the reason the environment was expected to be
  honoured - is corrected.

- **`fit$cov_matrix` labelled a block omega's rows in a different order than it
  stored them** ([#367](https://github.com/FeRx-NLME/ferx-r/issues/367)). The
  engine packs those rows as the full lower triangle in *column-major* order -
  the packing `se_omega` is documented with - but the dimnames were generated
  row-major, so from a 3x3 block onwards two labels sat on the wrong rows. On
  the bundled `warfarin_block_omega` example (a `block_omega (ETA_CL, ETA_V)`
  beside a diagonal `omega ETA_KA`) the held `(ETA_KA, ETA_CL)` covariance was
  labelled `ETA_V,ETA_V`, so `diag(fit$cov_matrix)` showed an estimated
  variance as exactly `0` while `se_omega` gave it a finite standard error.
  `fit$cor_matrix` inherits the dimnames and moved with it. Both call sites -
  `ferx_fit()` and `ferx_covariance()` - now take the labels from one shared
  helper, and `?ferx_fit` states the ordering.

- **A refused `ferx_fit()` dropped the stable diagnostic code**
  ([#367](https://github.com/FeRx-NLME/ferx-r/issues/367)).
  `ferx_model_validate()` returned `E_UNKNOWN_BLOCK` for a model with an
  unrecognised block header; fitting the same file raised the same prose with
  no code, so a script could branch on the identifier only on the path most
  users reach second. A refused fit now raises a condition of class
  `ferx_engine_error` carrying `code`, `block`, `line` and `suggestion`, with
  the code appended to the message in square brackets. The engine's prose is
  preserved verbatim at the front of the message, so existing `tryCatch()` /
  `expect_error()` matches on it keep working, and a failure that cannot be
  attributed to a single diagnostic is raised unchanged.

- **An eta named in `[output]` is no longer dropped in silence**
  ([#367](https://github.com/FeRx-NLME/ferx-r/issues/367)). sdtab is
  per-observation and an empirical Bayes estimate is one value per subject, so
  the engine ignores an eta listed in `[output]`; its validation pass says so
  with `W_OUTPUT_DUPLICATE`, but `fit()` does not run that pass, so the
  requested column was simply absent with nothing reported - while a theta in
  the same position is a hard error. `ferx_fit()` now compares the declared
  `[output]` names against the delivered `sdtab` and reports any that did not
  arrive as an `output`-category warning, pointing at `fit$ebe_etas` for etas.
  `?ferx_fit` also no longer claims sdtab carries `ETA_*` columns - it has not
  since ferx-core #188, which the package's own tests already guarded.
- **A fit whose objective is `NaN`, infinite, or the divergence sentinel is no
  longer reported as `converged = TRUE`**
  ([ferx-core #1303](https://github.com/FeRx-NLME/ferx-core/issues/1303)). It
  now carries a critical `convergence` warning naming which of the three it was.
  The estimates and per-subject diagnostics are still returned, to help find
  the offending record.

- **A lagged dose arriving exactly on a covariate-changing record no longer
  gives an ODE model an invalid eta gradient**
  ([ferx-core #1068](https://github.com/FeRx-NLME/ferx-core/issues/1068)).

- **`fit$individual_estimates` reported `CL`'s value for an unbound analytical
  parameter, and class-1 values for every subject of a mixture model**
  ([#368](https://github.com/FeRx-NLME/ferx-r/issues/368),
  [ferx-core #1356](https://github.com/FeRx-NLME/ferx-core/issues/1356)). The
  table resolved each parameter's value through the engine's PK-slot map. On an
  analytical (`pk ...`) model a top-level `[individual_parameters]` name that
  the `[structural_model]` line does not bind - an intermediate such as
  `TVCL = THCL * 3`, or a modeled dose `D{n}` / `R{n}` - has no slot of its own
  and carried a placeholder entry pointing at `CL`'s slot, so its column held
  `CL`'s value. On the bundled `tte_exponential` example every subject's
  `LAMBDA` came back as `1` (the FIXed `DUMMY_CL`) instead of
  `TVLAMBDA * exp(ETA_LAMBDA)`. Under the idiomatic `CL = TVCL * exp(ETA_CL)`
  an intermediate equals `CL` at eta = 0, so the wrong read returned the right
  number and the defect rarely showed on inspection. Values now come from
  ferx-core's by-name API. ODE models were never affected.

  The same evaluation ran with the mixture class left at its default, so on a
  `[mixture]` model - `CL = if (MIXNUM == 1) TVCL1 else TVCL2` - every row held
  the class-1 typical value. Each row is now evaluated in that subject's own
  fitted class (the `MIXEST` column of `sdtab`).

  The table is one row per subject, so a parameter that reads the `TIME`
  built-in is evaluated at `TIME = 0`; this is now documented in
  `?ferx_fit`.
- **A `logit_probability` theta was back-transformed a second time on the way
  out of the fit, and its confidence interval was not on a probability scale**
  ([#371](https://github.com/FeRx-NLME/ferx-r/issues/371)).
  `logit_probability` is the one transform label that means "the engine reports
  this theta *already* on (0, 1)" - that is the point of the parameterisation -
  but `.ferx_est_row()` handled it in the same branch as `logit` and applied
  `inv_logit()` to it. The engine was right and correctly labelled throughout;
  only the reporting was wrong. On the bundled `bioavailability` example the
  estimated bioavailability is `0.7923592`, and `fit$estimates` reported
  `estimate_natural` `0.6883377`; the same model written onto a genuine
  logit-scale theta agreed with the engine, so the two parameterisations of one
  model disagreed by 0.104 of a probability. `print()` compounded it, tagging
  the row `[logit scale]` and printing a `(typical)` line of the same
  double-transformed value - on `warfarin_logit_f`, whose typical `F` is
  `0.0126`, it read `0.5032` with a 95 % CI of `[0.3339, 0.6717]`.

  Such a theta is now reported as what it is. `estimate` and
  `estimate_natural` are both the probability. `lower_95` / `upper_95` stay the
  symmetric Wald interval on the reported scale, as for every other transform,
  which on a probability is not constrained to (0, 1). The natural-scale
  interval is formed where the parameter is unbounded instead: the standard
  error is carried to the logit scale by the delta method, `se / (p (1 - p))`,
  and the symmetric interval there is brought back through `inv_logit()`. On
  `bioavailability` that is `[0.16503, 0.98661]`, against a `lower_95` /
  `upper_95` of `[0.30528, 1.27944]` - the upper bound being a bioavailability
  of 128 %. Written on a `logit` theta the identical model reports
  `[0.16547, 0.98657]`, so the two parameterisations now agree on every
  natural-scale column rather than only on the point estimate.

  `print()` emits neither the scale tag nor a `(typical)` line for such a theta
  - the row above already carries the probability - but gains a `(95% CI)` line
  holding the interval above, which the old `(typical)` line's CI was standing
  in for.

  The `+/-1SD` range printed beside a `logit_probability` OMEGA row is fixed
  with it: the eta is on the logit scale but the linked theta is not, so the
  theta is now put on the logit scale before the eta SD is added. On
  `bioavailability` that range moves from `[0.598, 0.766]`, which did not
  contain the estimate, to `[0.720, 0.850]`, which does. Which conversion
  applies is decided by the theta's own `transform` rather than by the eta's
  label, since it is the theta whose scale is in question. A theta outside the
  open interval, where the logit is not finite, prints `SD_logit` alone rather
  than a range.

  **For users:** a script reading `estimate_natural` for a `logit_probability`
  theta previously got `inv_logit(estimate)` and now gets `estimate` itself,
  and `lower_95_natural` / `upper_95_natural` move correspondingly. Nothing was
  added or removed from `fit$estimates`; the values change. The correction also
  reaches existing `.fitrx` files, since `ferx_load_fit()` recomputes the table
  rather than storing it.

  `vignettes/articles/parameter-transforms.Rmd` documented the old behaviour as
  intended and has been rewritten against a real fit.

- **NPDE / NPD now sample the occasion `kappa`**
  ([ferx-core #734](https://github.com/FeRx-NLME/ferx-core/issues/734)). The
  post-fit Monte-Carlo reference distribution held every `kappa` at zero, so for
  an IOV model it carried no between-occasion variability and the scores came
  back over-dispersed - a well-specified IOV model looked mis-specified. The
  reference now draws one independent `kappa ~ N(0, Omega_IOV)` per occasion,
  matching what `ferx_simulate()` already did, anchored row-by-row against
  NONMEM `$TABLE ... NPDE NPD ESAMPLE=`. Non-IOV models are unchanged.

- **A `kappa` model's reported OFV was often far above the value the optimizer
  had actually minimised**
  ([ferx-core #1327](https://github.com/FeRx-NLME/ferx-core/issues/1327)). The
  IOV inner loop discarded a converged-in-all-but-name BFGS solution for a much
  worse Nelder-Mead restart from the cold seed, so every cold-started evaluation
  - the reported final OFV, a `maxiter = 0` re-evaluation, a `.fitrx` reload -
  scored some subjects thousands of -2LL units too high (9,300 on a
  `[covariate_nn]` + IOV busulfan fit). Reported objectives for IOV models move.

- **`floor(x)`, `ceil(x)` and `round(x)` now differentiate to `0`** instead of to
  `x`'s own derivative
  ([ferx-core #1332](https://github.com/FeRx-NLME/ferx-core/issues/1332)). An
  `[individual_parameters]` or `[odes]` expression that rounds - a dose-band
  lookup, an occasion index derived from `TIME` - was feeding a wrong analytic
  gradient to the estimator while its value path was correct.

- **A `threads` budget is now a real ceiling on how many fits run at once** in
  `ferx_bootstrap()`, `ferx_modelsearch()`, `ferx_covsearch()`,
  `ferx_iivsearch()` and `ferx_ruvsearch()`
  ([ferx-core #1329](https://github.com/FeRx-NLME/ferx-core/issues/1329)). Each
  replicate or candidate runs its own fit on a nested thread pool, and a worker
  blocked on that nesting kept taking more work, so a run asked for 4 concurrent
  fits could hold far more - and that many fits' worth of peak memory. Runs
  already inside their budget are unaffected; heavily oversubscribed ones should
  see lower peak memory rather than higher throughput. An unset bootstrap thread
  budget now preserves the ambient Rayon pool width, including
  `RAYON_NUM_THREADS` ([ferx-core #1330](https://github.com/FeRx-NLME/ferx-core/pull/1330)).

- **`print()` of a `ferx_model` and `ferx_model_inspect()` on a model path now
  list etas declared in a `block_omega`** (#358). The structure summary built
  before a fit read IIV names only from `omega NAME ~ ...` lines, so
  `ferx_example("warfarin_block_omega")` printed `IIV: ETA_KA` instead of
  `ETA_CL, ETA_V, ETA_KA`, and every `ferx_model_to_frem()` result, whose etas all
  sit in one block, printed `IIV: none`. `block_kappa` names are now read for
  IOV the same way, with `iov_weights` kept one entry per name and `NA` for
  every name of a `block_kappa`, which cannot carry a `weight =` modifier. A
  block header is read only when it carries the engine's `= [`, so a line the
  engine parses as valid and ignores no longer contributes etas that the fitted
  model does not have. `ferx_model_show()` also highlights `block_kappa` and
  `block_sigma` now. Post-fit output (`fit$model_structure`) was not affected:
  it comes from the engine.

- **`ferx_model_to_frem()` now writes its files to `output_dir`.** Unless
  `output_model` and `output_data` were both given, `output_dir` was created and
  then ignored: the generated `<stem>_frem.ferx` and `<stem>_frem_data.csv` went
  next to the model file. For a `ferx_example()` model that is the installed
  package library, so the call wrote into the library, or failed where the
  library is read-only. The default paths are now built in `output_dir`, as
  `?ferx_model_to_frem` documents. An explicit `output_model` or `output_data`
  still takes precedence for that file, and `output_dir` is neither read nor
  created when both are given. The generated paths are made absolute, so a
  relative `output_dir` no longer returns a `ferx_model` that resolves only
  from the working directory the call was made in. When `data` is omitted, it
  now falls back to the model file's `[data]` block, as in `ferx_fit()`,
  instead of erroring.

- **`print()` of a fit no longer lists uncorrelated random-effect pairs under
  "Correlations"** ([ferx-core #1018](https://github.com/FeRx-NLME/ferx-core/issues/1018)).
  The section opens when any covariance is non-zero, and it then printed every
  pair, so a `block_omega (ETA_CL, ETA_V)` declared beside a diagonal
  `omega ETA_KA` also showed `ETA_KA ~ ETA_CL : cov = 0.000000 ... SE = 0.000000`.
  Pairs with a zero covariance are now skipped, for OMEGA and for OMEGA_IOV,
  with the same threshold the engine's own summary and YAML output use.

- **`fit$individual_estimates` reports the right values for ODE models.** Each
  column was read from PK slot *i* for the *i*-th `[individual_parameters]`
  declaration, but the engine does not store ODE parameters in declaration
  order: canonical names (`CL`, `V`, `KA`, `F`, `LAGTIME`, ...) sit at their
  fixed slot and every other name takes a free slot that is not reserved for
  `F` / `LAGTIME`. Columns therefore showed another parameter's value or an
  unwritten `0` - `KA` and `LAGTIME` were `0` on `warfarin_ode_lagtime`, `KA`
  was `0` on `warfarin_ode`, and `transit_savic` reported the `TVN` estimate
  as `KA`, `0` as `MTT` and the `TVKA` estimate as `NTR`. The table now reads
  each parameter through the engine's per-parameter slot map, the same one the
  ODE right-hand side reads from; on `warfarin_ode_lagtime` and `transit_savic`
  every value equals the model's own formula evaluated at `fit$theta` and
  `fit$ebe_etas`.

  The table also no longer carries columns named `__ferx_ro_*` or
  `__ferx_pktime_*`. The parser adds these internal parameters when a
  `[scaling]` readout refers to a `theta` or `eta` directly, or when
  `pk(...)` binds a parameter to `TIME`, and `ferx_xpose()` listed them as
  parameter columns.

  **Still wrong on analytical models:** a top-level `[individual_parameters]`
  name that is not bound on the `[structural_model]` line (an intermediate such
  as `TVCL`, or `LAMBDA` in the bundled `tte_exponential`) reports CL's value.
  The same wrong value appears in an `[output]` echo of that name. This needs
  an engine change and is tracked in
  [ferx-core #1356](https://github.com/FeRx-NLME/ferx-core/issues/1356).

  Two consumers read this table and were wrong on ODE models for the same
  reason; both are corrected by the same change. `ferx_xpose()` joins it into
  the Xpose data as the parameter columns, and overwrote a correct `[output]`
  echo of the same name, so echoing parameters did not work around the bug
  there. `ferx_cov_screen()` computed its `ebe` column from it: the association
  came out `NA` for a parameter that read as `0` and was computed against
  another parameter's values otherwise, which could also add or drop rows at
  the `threshold`. Its `eta` column and parameter labels were unaffected.

- **`ferx_get_warnings()` no longer recommends solver settings for ODE problems
  they cannot fix** ([ferx-core #1234](https://github.com/FeRx-NLME/ferx-core/issues/1234),
  [ferx-core #1204](https://github.com/FeRx-NLME/ferx-core/issues/1204)). The
  guidance printed under every `ode_solver` warning said to set `ode_method` or
  adjust `ode_abstol` / `ode_reltol` / `ode_max_steps`. Two of the problems that
  warning reports are not solver-setting problems, and the engine's clause for
  each says so. A subject whose timeline could not be ordered (a `NaN` or
  infinite dose time, lagtime, route lag or infusion duration) was never
  integrated. A segment whose analytic sensitivities overflowed was integrated
  without trouble by the stiff method; its derivatives, not its values, were
  too large. The guidance now points at the dose records and any covariate
  model on `ALAG` / `F` / `D` / `R` for the first, and at the model's units and
  scaling for the second. The solver-setting advice is kept for the clamped,
  discarded, unfinished or aborted segments it does apply to, including when
  one warning reports both kinds.

  The engine's structured `details` for this warning (every counter, by name)
  does not reach R, so the guidance tells the clauses apart by message phrases,
  each checked against the engine source at the pinned revision.

- **An ODE-accumulated hazard that reads `TAD` or `TAFD` no longer evaluates to
  `NaN`** ([ferx-core #1261](https://github.com/FeRx-NLME/ferx-core/issues/1261),
  [#1266](https://github.com/FeRx-NLME/ferx-core/issues/1266)). The hazard
  readout re-evaluated the ODE right-hand side with the bare PK parameter array,
  which ends at the last PK parameter and omits the two trailing slots the RHS
  reserves for the dose-time anchors `TAFD` and `TAD`. A `hazard =` expression
  that reads either one - or that depends on a statement which does - therefore
  saw a non-finite hazard, which surfaced much later as a misleading finite
  objective and could reject valid subjects, single-dose ones included. Only the
  hazard is affected: the readout keeps the cumulative-hazard slot alone, so an
  `[odes]` block reading `TAD` beside a `TAD`-free hazard always evaluated
  correctly. The readout now passes the same extended parameters the integrator
  itself uses. This reaches `ferx_predict_survival()` and joint PK-TTE fits whose
  `[event_model]` hazard accumulates on an ODE state. **No bundled example is
  affected**: no TTE model in `inst/examples/models/` reads `TAD` or `TAFD`.

- **A `.tmp` checkpoint from a deterministic stage now holds the best point, not
  a throwaway probe** ([ferx-core #1317](https://github.com/FeRx-NLME/ferx-core/issues/1317)).
  `foce`, `focei`, `laplace`, `gn` and `gn_hybrid` evaluate the objective at every
  point the optimizer probes, so a checkpoint write landing mid-line-search
  recorded a rejected trial point: on a `[covariate_nn]` FOCEI fit plateaued at
  OFV 51786 the checkpoint held OFV 2.76e6. Anything reading the checkpoint as
  "where the fit is" — a resume, a progress monitor, a scorer — saw a point orders
  of magnitude off. A `saem` stage is unchanged: it deliberately saves its
  *latest* state, which is what a correct continuation of the chain resumes from,
  so a consumer comparing checkpoints must read `method_chain` / `stage_idx` first.

- **A `theta` whose declared range cannot be represented no longer aborts the
  fit** ([ferx-core #1251](https://github.com/FeRx-NLME/ferx-core/issues/1251)).
  `theta TVCL(1.0, 5.0, 2.0)` (bounds swapped) and `theta TVCL(1e-12, 1e-13,
  1e-11)` (a range wholly below the engine's internal packing floor) both produce
  an empty optimizer box, and the bound clamp used to panic on it. Both now
  report `E_INIT_BOUNDS_INVERTED`, naming which cause applies, and only the
  affected coordinate is silenced so `ferx_model_validate()` still reports the
  rest of the file in the same pass.

- **A `CMT=0` infusion no longer reports a spurious lag-time gradient**
  ([ferx-core #1077](https://github.com/FeRx-NLME/ferx-core/issues/1077)).
  `CMT=0` is NONMEM's default *bolus* compartment and has no rate channel, but
  when such a dose also carried a lag time the analytic sensitivity walk still
  fired the infusion-end saltation, reporting a finite `d f / d eta_LAG` (+1.89 at
  the first sample past the window end, against a central-difference reference of
  exactly `0.0`) for a subject that receives no drug. Reachable only from a
  hand-built model spec that runs no validation, so no validated fit changes.

- **`W_INIT_OUTSIDE_BOUNDS` for a `sigma` now names the scale its numbers are on**
  ([ferx-core #1251](https://github.com/FeRx-NLME/ferx-core/issues/1251)). The
  engine stores sigma as a standard deviation and square-roots a plain
  `sigma X ~ v` declaration, so the quoted number is an SD that need not appear in
  the model file: `sigma PROP_ERR ~ 1e6` now reads `an SD of 1.000e3` rather than
  `a value of 1.000e3`.

- **A model carrying covariate thetas no longer stalls at its initial
  estimates** ([ferx-core #1290](https://github.com/FeRx-NLME/ferx-core/issues/1290),
  fixed in the engine by anchoring the EBE warm start to the best point seen).
  The pinned `ferx-core` / `ferx-tools` revision moves to `19bf7cf` to pick this
  up. It is what made `ferx_covsearch()` unusable on the bundled example - every
  candidate was rejected as an init stall - so the search now selects on the
  statistics rather than on a numerical failure. The same bump brings
  `ELIMINATION` into the engine's covered feature set
  ([ferx-core #1257](https://github.com/FeRx-NLME/ferx-core/issues/1257)), which
  `ferx_search_coverage()` reports.

- **An infusion into a built-in absorption compartment is no longer delivered
  twice** ([ferx-core #1187](https://github.com/FeRx-NLME/ferx-core/issues/1187)).
  A `RATE > 0` or `RATE = -2` dose into the absorption compartment of an ODE model
  had its rate applied both through the absorption kernel and, a second time, as a
  plain input rate straight into the target compartment - so the dose was double
  counted *and* the second copy bypassed absorption entirely. On a mass-balance
  readout the excess is exactly `2 * F * amt`; on a concentration readout it is
  worst early (214x at t = 0.5 on a transit model) and settles near 1.86x once
  both copies have distributed.

  Six surfaces were affected: ODE `IPRED` and the state columns in `sdtab`, the
  cumulative hazard and `ferx_simulate()` event times of a joint PK-TTE model,
  the CTMM likelihood, and `[derived]` grid integrals. The event-driven path
  returned a correct `IPRED` beside wrong states, so an sdtab row could disagree
  with itself. Bolus dosing, and any model whose infusion targets a central
  compartment, were never affected.

- **`ferx_get_warnings()` now answers a failed covariance step with the advice
  it was written to give.** Every targeted branch of the covariance guidance -
  a non-positive-definite Hessian with its eigenvalue list, ill-conditioned
  Hessian entries naming the parameter, a near-singular omega, a non-finite
  base OFV, and the minor/moderate/severe regularisation tiers - sat behind
  `category == "covariance_step"`. ferx-core does not code those messages that
  way: it codes them `covariance_failed` and `covariance_regularized`, and
  reserves `covariance_step` for an informational note about the step's cost.
  So the whole block was unreachable and a failed covariance step printed no
  guidance at all, while the one message that did reach it - the benign cost
  note - was answered with "Standard errors unavailable. Check identifiability",
  reporting a failure that had not happened.

  Guidance is now selected by the message, which is what those branches were
  always keyed on. Four categories reach it: ferx-core's three, plus the
  `covariance` category `ferx_covariance()` assigns to the same engine messages,
  so the post-hoc covariance step gets guidance too. A covariance message
  arriving under `general` is answered as well, which covers every fit read back
  with `ferx_load_fit()` - it does not restore the structured table, so all its
  warnings arrive under that category. Admission is anchored to messages that
  *begin* with "Covariance step", so SIR's diagnostics, which mention the step
  in passing, keep their own guidance instead of being told to re-run with
  `covariance = FALSE` - the one setting that removes the matrix SIR needs.

  Three messages that were being answered wrongly now have their own advice: an
  off-diagonal FD stencil that could not be evaluated, which ferx-core reports
  on its *success* path (the standard errors exist and are merely
  over-optimistic, not missing); a covariance step cancelled part-way, which
  produced no standard errors but diagnosed nothing about the model; and the
  informational cost note. A near-singular omega now reaches the omega branch
  too - ferx-core picks that descriptor from the sign of the smallest
  eigenvalue, and the guidance had matched only the other one.

- **The unused-parameter warning gets its guidance back.** ferx-core has no
  `unused_parameter` code - its unused-declaration messages classify to
  `general` - so the guidance written for them was unreachable in the same way
  the covariance block was. They are now routed by message. ferx-core's
  flat-theta warning contains the same "computed but never used" phrase and is
  excluded explicitly, so it is not answered with the unused-parameter text.

- `ferx_sir()` now reports the engine's SIR-step warnings instead of dropping
  them (ferx-core #1021). The binding returned only the CIs and the ESS, so the
  proposal diagnostics ferx-core emits - a covariance that is rank-deficient
  beyond its `FIX`ed parameters, or a proposal direction shrunk to keep draws
  inside the parameter bounds - never reached the fit. They now land in
  `fit$warnings` and in `fit$warnings_structured` under the `sir` category, and
  `ferx_get_warnings()` answers them with guidance about the *model* (the named
  parameters are not identified by the data, and their SIR intervals understate
  the uncertainty) rather than the old "raise `sir_samples`" advice, which does
  not help in that case. The same ferx-core release stops those fits from
  failing outright with `All SIR samples had invalid weights` - which is what
  every model-based meta-analysis hit, since fixing the residual variance is the
  inverse-variance weighting scheme and cannot be dropped.

- `ferx_covariance()` and `ferx_sir()` no longer reject a fit that has no random
  effects (#290). Both required a non-empty `fit$ebe_etas`, which a
  fixed-effects-only fit does not have - there are no EBEs to warm-start from -
  so both stopped with "fit$ebe_etas is empty; cannot warm-start the inner
  loop". They now pass an empty warm start through. This matters for
  naive-pooled models in particular: NONMEM's `$COVARIANCE` default is the RSR
  sandwich, and `ferx_covariance(fit, covariance_method = "rsr")` is how you
  reproduce it from R. On such a model the sandwich runs about twice as wide as
  ferx's default `"r"`, because the model ignores within-subject correlation by
  construction.

- `print()` on a fit with no random effects no longer prints an empty `OMEGA`
  section header (#290). An empty header over an empty body reads as an
  estimation that failed rather than one that was never requested.

- **`ferx_simulate(..., fit = f)` works again for models with inter-occasion
  variability** (ferx-core #1019). The fitted IOV covariance (`fit$omega_iov`) was
  never passed to the engine, so any model declaring a `kappa` crashed the R session
  with `omega_iov is present whenever the model declares kappa (n_kappa > 0)` instead
  of simulating. `fit$omega_iov` is now threaded through every from-fit entry point
  (`ferx_simulate()`, `ferx_simulate_with_uncertainty()`, `ferx_calc_npde()`,
  `ferx_predict()`, `ferx_predict_survival()`). `ferx_calc_npde()` simulates
  internally and hit the same crash; `ferx_simulate_with_uncertainty()` silently drew
  around the model file's *initial* IOV variance instead of the fitted one, and now
  uses the fitted value.

- **An adaptive-dosing `dv` monitor no longer floors a negative Form C
  `[scaling]` readout at zero**
  ([ferx-core #1039](https://github.com/FeRx-NLME/ferx-core/issues/1039),
  [ferx-core #1020](https://github.com/FeRx-NLME/ferx-core/issues/1020)). The
  assay floor ("an assay cannot read below zero") was applied unconditionally
  after the residual draw. A Form C
  `y = <expr>` readout is an arbitrary expression — a change from baseline, a
  difference from a comparator, a z-score — so the *same model* read correctly
  under `mode = "ipred"` and came back as exactly `0` under `mode = "dv"` for
  every negative sample, silently: a controller thresholding a
  change-from-baseline signal saw `0` over precisely the region it was written to
  react to, and dosed accordingly. The floor is now gated on the same predicate
  as the prediction path, so it applies only to the bare-state readout and to
  Forms A/B, which keep it.

- **Engine warnings now carry an `absorption_twin_declined` category**
  ([ferx-core #1008](https://github.com/FeRx-NLME/ferx-core/issues/1008)).
  A transit or inverse-Gaussian
  model that cannot build the ODE twin it falls back on now says so at parse time, with its
  own reason, instead of declining silently. It reaches `fit$warnings` and
  `fit$warnings_structured` like any other engine warning. Note
  `ferx_get_warnings()` prints the category but has no remediation text for it
  yet, so it shows without the guidance block other categories get.

- **A dose landing within 1e-12 of a derived break time is no longer applied
  twice** ([ferx-core #1186](https://github.com/FeRx-NLME/ferx-core/issues/1186)).
  A per-route absorption onset (`dose.time + ALAG + lag`) or an infusion end
  (`dose.time + AMT/RATE`) is a multi-term float sum, so it routinely lands an ULP
  or two from another dose's own break and the dose fired at both: a bolus was
  doubled, and a colliding infusion ran at double rate for the whole window. The
  dose / SS-seed / reset match is now one tolerance across every engine — it used
  to be looser on the sdtab, joint PK-TTE hazard, `[derived]`, Markov and
  `ferx_simulate()` paths than on the objective, so the same dataset could double
  a dose in every diagnostic while the reported OFV was correct.

- **A non-finite dose lagtime or bioavailability no longer aborts the fit**
  ([ferx-core #1189](https://github.com/FeRx-NLME/ferx-core/issues/1189)).
  A `NaN` or infinite `ALAG` / `LAGTIME` — typically an exponential covariate model
  on an unscaled covariate — made the subject's integration timeline unorderable and
  the fit died with `called Option::unwrap() on a None value`. Such a subject now
  comes back non-finite, which the estimator already handles as a diverged solve, and
  an `ALAG` or `F` that is non-finite at typical parameter values is rejected before
  the fit starts with `E_DOSE_ATTR_NONFINITE`, naming the subject.

- **`ferx_fit()` now warns when an ODE subject's timeline cannot be ordered**
  ([ferx-core #1234](https://github.com/FeRx-NLME/ferx-core/issues/1234)).
  A `NaN` or infinite dose time, lagtime, route lag or infusion duration makes
  the engine abandon that subject's integration before the solver starts, so
  its predictions are `NaN` by construction - but every counter in the
  `ode_solver` diagnostic read zero, exactly as for a subject with nothing to
  integrate, so the fit could return `ofv = NaN` with no warning naming the
  cause. A fit that hits this at the final estimates now emits an `ode_solver`
  warning counting the abandoned solver walks (walks, not subjects: a subject's
  predictions and its `[odes]` state readout are separate walks) and pointing
  at the dose records and any exponential covariate model on `ALAG` / `F` /
  `D` / `R`. Follows on from ferx-core #1189 above, which stopped such a
  subject aborting the fit.

- **A joint PK-TTE subject whose `TENTRY` falls at or before its first record no
  longer scores the divergence sentinel**
  ([ferx-core #1223](https://github.com/FeRx-NLME/ferx-core/issues/1223)).
  Whether such a subject was repelled or scored depended on which internal engine
  it was admitted to. Both now agree with `ferx_predict_survival()`: `H = 0` and
  `h = h(u0)` there, so a pre-start entry time contributes nothing.

- **A joint PK-TTE / binary / Markov model fed a population read without the model
  is now a hard error**
  ([ferx-core #1199](https://github.com/FeRx-NLME/ferx-core/issues/1199)).
  An unrouted read carried the endpoint's rows as Gaussian observations and no
  event records, so the fit ran the Gaussian half only and reported a plausible,
  finite, wrong objective. `E_ENDPOINT_UNROUTED` now names the CMT instead; the
  guard also covers `ferx_covariance()` and `ferx_sir()`, which previously
  computed on the Gaussian half of a joint likelihood. `ferx_fit()` also rejects a
  routed population whose declared endpoint has no rows at all — typically a missing
  or mis-mapped `CMT` column — with `E_ENDPOINT_NO_RECORDS`; and `ferx_sir()`'s
  re-read of the fit's data now honours `[data]` column renames
  ([ferx-core #730](https://github.com/FeRx-NLME/ferx-core/issues/730)), so a model
  that maps `TIME = TAFD` resolves it the way the fit did instead of failing or
  reading the wrong column (`ferx_covariance()` already did).

- **`ferx_model_to_frem()` now refuses a model with a non-Gaussian endpoint**
  ([ferx-core #1199](https://github.com/FeRx-NLME/ferx-core/issues/1199)).
  A joint PK-TTE / binary / Markov model came back with a FREM dataset built from the
  Gaussian rows alone; it now errors with `E_FREM_NON_GAUSSIAN_ENDPOINT`. Run the FREM
  step on the PK model without the endpoint block.

## Documentation

- **ferx no longer recommends SDE process noise as a remedy for residual
  autocorrelation** ([#384](https://github.com/FeRx-NLME/ferx-r/issues/384),
  [ferx-core #1285](https://github.com/FeRx-NLME/ferx-core/issues/1285),
  [ferx-core #1426](https://github.com/FeRx-NLME/ferx-core/pull/1426)). The
  guidance printed under a positive Durbin-Watson warning by
  `ferx_get_warnings()` appended "For ODE models, also consider SDE process
  noise (`[diffusion]` block)." on every ODE fit that did not already have one -
  exactly the population the hint should not reach. ferx implements the
  covariance half of the EKF only: the state covariance is propagated and
  shrunk at each observation, but the state mean stays the deterministic ODE
  solution and is never corrected by the observed values, so a `[diffusion]`
  term re-weights the fit instead of following a subject's drift. Measured by
  ferx-core on a two-compartment population fitted as one compartment, adding
  `central ~ 0.01` moved the objective by -669 for one parameter, left
  Durbin-Watson below its threshold (0.40 -> 0.77) and moved CL from 0.99 to
  2.49 against a truth of 1.0. The guidance keeps the transit-absorption, extra
  compartment and IOV remedies, matching the engine's message. The same claim
  is gone from `?ferx_fit`'s "Process noise (SDE / diffusion)" section, from
  `inst/examples/models/warfarin_sde.ferx`, and from
  `inst/examples/ex8_warfarin_sde.R`; `?ferx_fit` now also notes that sdtab
  `IWRES` reads over-dispersed on a `[diffusion]` fit. No numerical change.

- **`?ferx_fit` now says how a model declares its name**
  ([#367](https://github.com/FeRx-NLME/ferx-r/issues/367)). The `model_name`
  entry said the field falls back to the file's basename "when the file
  declares no name" without saying how one is declared - and there is no
  `[model]` block to find, so the syntax read as nonexistent. The engine takes
  the name from a bare top-level `model <name>` line (e.g. `model warfarin_pk`),
  which is why it is absent from the block registry and from every bundled
  example.
- **`?ferx_fit`'s `[parameters]` syntax section no longer advertises a `(FIX)`
  that the engine does not accept**
  ([ferx-core #1377](https://github.com/FeRx-NLME/ferx-core/issues/1377)). Four
  of the declarations in that section were never grammar: `theta
  CL(0.134, 0.001, 10.0) (FIX)`, `theta CL (FIX) (0.134, 0.001, 10.0)`, `omega
  ETA_CL ~ 0.07 (FIX)` and `omega ETA_CL (FIX) ~ 0.07`, plus the sentence
  promising the same "flexible placement" for `sigma` and `kappa`. `FIX` is a
  bare keyword - after a theta's closing paren, inside its argument list, or
  after an omega/sigma/kappa value - and is never parenthesised. The section now
  shows the forms that parse, including the `(sd)` scale tag, and says so
  explicitly.

  Measured against the engine before ferx-core #1377 (merge-base `257be39`) and
  after it. Not one of the six was an error before: each did something silent
  and wrong, which is why the help page went uncorrected for so long.

  | documented spelling | before #1377 | after #1377 |
  |---|---|---|
  | `theta CL(0.134, 0.001, 10.0) (FIX)` | parses, **`fixed = false`** | parse error |
  | `omega ETA_CL ~ 0.07 (FIX)` | parses, **`fixed = false`** | parse error |
  | `sigma PROP ~ 0.04 (FIX)` | parses, **`fixed = false`** | parse error |
  | `kappa KAPPA_CL ~ 0.04 (FIX)` | parses, **`fixed = false`** | parse error |
  | `theta CL (FIX) (0.134, 0.001, 10.0)` | **ignored: no theta declared** | parse error |
  | `omega ETA_CL (FIX) ~ 0.07` | **ignored: no omega declared** | parse error |

  Up to 0.3.x a declaration was matched as a *prefix* of its line, so a trailing
  `(FIX)` was dropped and the parameter the user meant to hold fixed was
  estimated instead; a line matching no form at all was dropped whole, declaring
  nothing, while the model still parsed and every reference to that name
  resolved to something else. The file reported VALID either way. From 0.4.0 the line must be
  consumed end to end by exactly one form, so all six are an `E_PARSE` naming
  the offending line - anyone who copied them will now see an error where they
  previously, and silently, got the wrong model.

- **`?ferx_simulate` now says which predictive distribution it produces**
  ([#299](https://github.com/FeRx-NLME/ferx-r/issues/299)). `ferx_simulate()`
  draws a fresh set of random effects for every ID in the data in every
  replicate and never conditions on a subject's own observations, so what the
  spread of `DV_SIM` is a distribution *of* follows from what one ID means in
  the data and at what level the etas were estimated. In individual-level PK an
  ID is a patient and the two coincide; in a model-based meta-analysis a row is
  a trial-arm summary, an ID is a study, the etas are between-study, and each
  replicate is a set of **new studies** - the predictive distribution of the
  next trial's readout, not of the next patient. A new section spells that out,
  separates `IPRED` (drawn random effects, no residual error) from `DV_SIM`
  (plus residual error), and points at `ferx_predict()` for the typical-value
  curve and `ferx_simulate_with_uncertainty()` for parameter uncertainty on top.

- **`cov_inner_tol` / covariance-key docs now match the pinned engine**
  ([ferx-core #956](https://github.com/FeRx-NLME/ferx-core/pull/956)).
  In ferx-core `7f15dba`, `cov_inner_tol` moved to the advertised covariance
  settings set, so the old warning about it being ignored is removed; the key is
  required to be positive and finite, and the five covariance-step keys are inert
  under `method = "bayes"` (which reports posterior credible intervals rather than
  Hessian standard errors). In that mode, the engine warns that each key
  configures a step that does not run and ignores it.

  This documentation update is written against the `7f15dba` behavior, which the
  pinned engine now includes: `7f15dba` is an ancestor of the pinned revision, so
  a build against this repository rejects a non-positive or non-finite
  `cov_inner_tol` outright rather than warning about it.

- **Two smaller corrections in the same area.** `covariance_fallback` and
  `ferx_covariance()` both described the matrix they rectify as the "FD
  Hessian", which stopped being true of the default path when the analytic
  R-matrix landed (`analytic_cov_hessian = TRUE`); the fallback handles a
  non-positive-definite covariance Hessian from either source. And
  `global_maxeval`'s default `0` was described as disabling the global-search
  budget, when it in fact selects an automatic one of `30 * (n_params + 1)`.

  This `7f15dba` change is independent of the existing `0.3.1` -> `0.4.0`
  release-line work already in this repository. It needed no lockfile bump of its
  own: it arrived with the pin move to `944cbf1e`, which already contained it.

## Internal

- **The R layer no longer knows ferx-core's placeholder model name**
  ([#34](https://github.com/FeRx-NLME/ferx-r/issues/34)). ferx-core names a
  model whose file declares no `model NAME` line `"Unnamed"`, and the fit
  formatter compared `$model_name` against that string before substituting
  the file stem. The Rust glue now reports an undeclared name as `""` at the
  one place a fit crosses into R (`fit_result_to_list()`), so the R fallback
  keys on an empty name alone - for `ferx_fit()` and for every search tool's
  final fit. `$model_name` is unchanged for users. The placeholder is still
  spelled once, in the glue, because ferx-core keeps both it and its own
  stem fallback (`set_model_name()`) crate-private.

- **A local build with a sibling `../ferx-core` checkout no longer rewrites
  `src/rust/Cargo.lock`** ([#353](https://github.com/FeRx-NLME/ferx-r/issues/353)).
  The `[patch]` that redirects `ferx-core` and `ferx-tools` to the sibling used
  to be written into the persistent `src/rust/.cargo/config.toml`, so *every*
  later cargo resolve in the checkout rewrote the lock: `R CMD INSTALL`,
  `roxygen2::roxygenize()`, `pkgload::load_all()`, cargo run by hand, an
  editor's rust-analyzer. An applied patch deletes both `source = "git+..."`
  pins - unpinning the crates for CI and for everyone who builds without the
  sibling - and an unused one appends `[[patch.unused]]` tables; `git status`
  shows either as an ordinary modified file. `src/Makevars` now passes the patch
  to its own cargo run with `--config`, through the new
  `tools/sibling-cargo-build.sh`, and `config.toml` holds only `[build]`. So
  plain cargo and rust-analyzer resolve the pinned revision and leave the lock
  alone, and the wrapper snapshots and restores it around the one run that does
  carry a patch - through an interrupt, and through a reader that goes away
  mid-build (`R CMD INSTALL . | head`, which on dash used to skip the cleanup
  entirely), and through a second build in the same checkout: those are
  serialised on a guard under `src/rust/target/`, since two of them would
  otherwise snapshot each other's mid-build locks and the last one to finish
  would leave the checkout unpinned. The wrapper also reports, per crate,
  whether the build came from
  the sibling or from the pin; refuses a build that would take one crate from
  each, before compiling when the manifests predict it; and says so instead of
  claiming a restore when the lock was already unpinned before the build.
  Building against the sibling by hand is `cd src && sh
  ../tools/sibling-cargo-build.sh <cargo args>`. New
  `tools/test-sibling-cargo-build.sh` drives all of this with a stub cargo under
  every shell on the machine, and `R-CMD-check` runs it - CI has no sibling
  checkout, so nothing else exercises that path.

- **The pinned engine revision moves `8694824` -> `8372248c`**, with `ferx-core`
  and `ferx-tools` both staying at `0.4.0` (one repository, one revision, two
  lock entries). The range is 29 commits; the user-visible ones are written up
  under Breaking changes, New features and Bug fixes above. The rest are engine
  performance work with no R-visible contract change: the `laplace` grid-response
  gradient is assembled analytically by default and no longer rebuilds the
  conditional Hessian per parameter
  ([ferx-core #1335](https://github.com/FeRx-NLME/ferx-core/issues/1335)), its
  `1/2 log|H|` sweep walks only the random-effect axes
  ([#1342](https://github.com/FeRx-NLME/ferx-core/issues/1342)) and reuses the
  anchor's sensitivity jet ([#1344](https://github.com/FeRx-NLME/ferx-core/issues/1344)),
  `focei` with `n_agq > 1` contracts the grid response once per subject
  ([#1333](https://github.com/FeRx-NLME/ferx-core/issues/1333)), the post-fit
  diagnostics pass runs in parallel over subjects
  ([#1329](https://github.com/FeRx-NLME/ferx-core/issues/1329)), and SAEM's
  per-occasion `kappa` sampling is parallel and bit-identical. **On ODE models
  the `laplace` optimizer path can change** - the two routes differ at ~1e-10 -
  so a converged estimate may shift within the convergence tolerance; closed-form
  models were unaffected and `focei` is untouched.

  `tools/update-ferx-core-lock.sh` moved no registry crate this time: the diff
  is the two `source = "git+..."` lines and nothing else.

- **The Rust glue gained the three `FitResult` fields ferx-core added for
  priors** (`ofv_data`, `ofv_prior`, `prior_summary`;
  [ferx-core #254](https://github.com/FeRx-NLME/ferx-core/issues/254)). This
  package builds `ferx_core::FitResult` with **exhaustive** struct literals in
  three places - the scaffold behind `ferx_simulate_with_uncertainty()`, and the
  skeletons handed to `run_sir()` and `run_covariance()` - so the added fields
  broke the build with `E0063` until each was filled in. All three carry the
  unpriored values: the whole objective on the data half, `0.0` prior, empty
  summary. Neither `run_sir()` nor `run_covariance()` reads the three fields -
  SIR takes its reference objective as `ofv - ofv_prior` and the covariance step
  re-derives any prior curvature from `model.priors`, not from the fit.

  `FitResult` derives no `Default`, so these literals cannot be spread the way
  the `R-CMD-check` workflow requires every `*Options` literal to be
  (ferx-core #529). Every future ferx-core field addition therefore breaks the
  build here, with no gate to catch it before the bump.

- **The degenerate oracle from [#332](https://github.com/FeRx-NLME/ferx-r/issues/332)
  is now covered for `ferx_covsearch()` and `ferx_allometry()`.** The other four
  search tools each had one; these two shipped without. covsearch has no
  single-point space of its own - a structural feature is refused outright - so
  the degenerate case asserted is a space whose one candidate cannot be
  selected: at an alpha no dOFV can clear, nothing is included, the candidate is
  still a row with its verdict, and the returned fit matches `ferx_fit()` on the
  base model. For `ferx_allometry()` the anchor is the arm every dOFV it reports
  is measured against: `res$base_fit` must be the base model fitted, not a
  second answer to the same question.

- **Dependabot now ignores `ferx-tools` as well as `ferx-core`.** The two
  crates share one git source - the ferx-core repository, pinned at a single
  revision in `src/rust/Cargo.lock` - so a Dependabot update of either one
  moves the pin for both. Only `ferx-core` was on the ignore list, so
  Dependabot's `ferx-tools` bumps advanced the engine pin twice outside
  `tools/update-ferx-core-lock.sh`: #319 (`a861757` -> `eb669c4`) and #340
  (`19bf7cf` -> `909ad38`), neither with a NEWS entry. Both passed the
  `R-CMD-check` pin guard, and its successor `tools/check-ferx-core-pin.sh`
  (#349, below) passes such a bump too - each kept the git source and one
  shared revision - so the ignore list is the only thing that stops this. Of
  what they imported, ferx-core #1234 is the change users see, now written up
  under Bug fixes. The rest needs no entry: the engine's `ferx gam` CLI, review
  fixes to the GAM screen behind `ferx_gam_screen()` (ferx-core #1114; the
  function is new in this development version), a narrow FOCEI
  analytic-gradient speed-up (ferx-core #829) and a test-only fix.

- **The pinned engine revision moves `944cbf1e` -> `8694824`**, with `ferx-core`
  and `ferx-tools` both staying at `0.4.0` (one repository, one revision, two
  lock entries). The range is three commits, all of the ODE-accumulated-hazard
  fix above ([ferx-core #1323](https://github.com/FeRx-NLME/ferx-core/pull/1323)).
  No public Rust API changed in the range, so this package's glue is untouched.
  The bare `cargo update` that `tools/update-ferx-core-lock.sh` runs also carries
  a transitive `toml` `1.1.5` -> `1.1.6` into the lock.

- **One `Cargo.lock` pin check, shared by CI and contributors** (#349). With a
  sibling `../ferx-core` patched in, every cargo resolve rewrites
  `src/rust/Cargo.lock` - `R CMD INSTALL .`, `roxygen2::roxygenize()` and
  `pkgload::load_all()` included: a patch that applies deletes both
  `source = "git+..."` pins, one that goes unused appends `[[patch.unused]]`
  tables, and `git status` shows either as an ordinary modified file. The
  `R-CMD-check` pin guard moved into `tools/check-ferx-core-pin.sh`, which also
  rejects `[[patch.unused]]` tables and says how to repair each case, and a new CI
  step feeds it damaged locks so a deleted check fails the build.
  `tools/update-ferx-core-lock.sh` calls the same check and now runs in a fresh
  clone or worktree without `src/rust/.cargo/config.toml`. `src/Makevars` no
  longer claims "using local ../ferx-core checkout" before cargo has decided
  anything - a `[patch]` applies only at exactly the locked version - and in a
  git worktree with no sibling it says the pinned revision is being built.
  Keeping the lock pinned during local builds is left to a follow-up.

- **The pinned engine crosses a semver-breaking boundary: `ferx-core` /
  `ferx-tools` `0.3.1` -> `0.4.0`** (revision `909ad382` -> `944cbf1e`).
  `ferx_core::types::CovariateForm` gained a `Categorical2` variant and is now
  `#[non_exhaustive]`, and `CovariateRelation` (and `edit::Relation`) gained an
  `op: CovariateOp` field
  ([ferx-core #1312](https://github.com/FeRx-NLME/ferx-core/issues/1312),
  [#1313](https://github.com/FeRx-NLME/ferx-core/issues/1313)).

  **No R-visible API changes and no change to this package's Rust glue.** The
  glue matches `ferx_tools::gam::CovariateForm` — a different, unchanged enum
  used for GAM screening in `ferx_gam_screen()` — and never constructs a
  `CovariateRelation`; `cargo check --no-default-features --features
  ci,nn,survival` against the new revision passes untouched. Anyone with their
  own Rust code matching `ferx_core::CovariateForm` exhaustively must add a `_`
  arm; from here on a new covariate form is genuinely additive.

  One local-development consequence: while the lock still pinned `0.3.1`, the
  `[patch]` in `src/rust/.cargo/config.toml` stopped applying, because the
  sibling checkout had moved to `0.4.0` and cargo uses a `[patch]` only at
  exactly the version the lock pins — so a local build silently built the pinned
  GitHub revision instead of the sibling. Bumping the lock restores it;
  `src/Makevars` regenerates the file with both `[patch]` entries on every
  `R CMD INSTALL`.

- **The engine gained `ferx globalsearch`** — global model search by genetic
  algorithm or exhaustive enumeration, ranked on pyDarwin-style penalized fitness
  ([ferx-core #1185](https://github.com/FeRx-NLME/ferx-core/issues/1185)).
  There is no R binding yet; `ferx_covsearch()` and `ferx_modelsearch()` are
  unaffected. (Unrelated to the existing `settings = list(global_search = TRUE)`
  option on `ferx_fit()`, which is a global *optimizer* phase within one fit.)

- **`ferx-tools` is now a second git dependency**, from the same ferx-core
  repository and the same revision as `ferx-core` - one extra `Cargo.lock`
  entry, no second pin to track. `src/Makevars` writes the matching `[patch]`
  line for it, so a local `../ferx-core` checkout patches *both* crates: with
  only the `ferx-core` entry a local build silently mixed a working-tree
  `ferx-core` with a GitHub-`main` `ferx-tools`. The `R-CMD-check` pin guard
  and `tools/update-ferx-core-lock.sh` now check both crates and that they sit
  on one revision.

- Bumped the pinned ferx-core commit and updated the extendr glue for the
  `mixture` / `pmix` / `mixest` fields added by ferx-core #977/#985 (#291).
- Bumped the pinned ferx-core commit to `25b5f473` for ferx-core #993 (the
  dose-attribute double-use rejection above). No glue change: the new items on
  the Rust side are additive and unused here, so `src/rust/src/lib.rs` is
  untouched.
- Bumped the pinned ferx-core commit to `0f571d83` (#304). Beyond ferx-core
  #1004 above, that range carries #1040, #1028/#1042/#1045, #1039/#1020,
  #1011/#1012, #1006/#1007, #1008, #1019 and #1021 — every user-visible one
  is written up in the sections above. No glue change.

- **The ferx-core `*Options` structs are now spread-constructed in the glue**
  ([ferx-core #529](https://github.com/FeRx-NLME/ferx-core/issues/529), #330).
  `SimulateUncertaintyOptions` and `ferx_tools::gam::GamOptions` were built with
  exhaustive struct literals, so the next field added to either in the engine
  breaks this build with `error[E0063]: missing field` — the cross-repo trap
  `CLAUDE.md`'s sibling-repo note warns about, which already bit us once for
  `SimulateOptions` (ferx-core #522 / #200). Both now carry
  `..Default::default()`, and a new `R-CMD-check` step scans `src/rust/src/*.rs`
  for an options literal without one — one-line and multi-line forms alike — so a
  future entry point cannot reintroduce the shape. Behaviour is unchanged: every field these entry points expose is
  still passed explicitly.

- Bumped the pinned ferx-core commit to `fdef70be` for the `Default` derives
  above. That range also carries ferx-core #1186, #1189, #1223, #1199 (with the
  `E_ENDPOINT_NO_RECORDS`, FREM and `[data]`-rename parts it also fixed) and #518 —
  all written up in the sections above — plus #1178/#1179 (the `ferx-tools` search
  runner and MFL parser, not yet wired to R), ferx-core #1196's shared infusion
  membership rule and #1199's routed `.fitrx` reload (both reachable only from the
  engine's own entry points, not from R), and CI/docs-only work.

# ferx 0.3.0

## Breaking changes

- **`CMT=0` on an ODE dataset now predicts differently** (ferx-core #899). `CMT=0` is
  NONMEM's *default dose compartment* and resolves to compartment 1. The ODE engine
  previously did four different things with it depending on which internal driver a
  subject took — including dropping the dose silently — so the same dataset could
  produce different answers, and a fit could differentiate a different dosing history
  than it predicted. Every site now resolves it to compartment 1, and compartment-indexed
  dose attributes (`F1`, `ALAG1`) are read correctly. **If you have ODE datasets written
  with `CMT=0`, earlier results were wrong and should be regenerated.**
- `method = "agq"` has been removed (ferx-core #251). Adaptive Gauss-Hermite
  quadrature is not a separate estimator — it is the single-point method with more
  nodes, so the node count is now an argument and the method name selects the
  Hessian anchor: `ferx_fit(..., method = "laplace", settings = list(n_agq = N))`
  is the exact-anchor quadrature (`n_agq = 1` is Laplace), and
  `method = "focei"` with `n_agq > 1` is the new Gauss-Newton-anchored quadrature.
  The old `"agq"` / `"gauss_hermite"` tokens now error with a pointer to the
  replacement.

Public functions renamed for verb-clarity and naming consistency (part of the
API cleanup in #223; naming rule + hard-break policy decided in #224). Old
names are removed - no deprecation shims. Update calls as follows:

## Added

- **`?ferx_fit` now documents every fit option the engine accepts** (99 of 101; the
  two exceptions are the FREM structural maps that `ferx_model_to_frem()` writes
  for you, and the help says so). Previously 32 keys were reachable through
  `settings` but documented nowhere, so the only way to find them was to read the
  engine source. Newly documented: `inner_restarts`, `inner_optimizer`,
  `cov_inner_tol`, `parameter_scaling`, `ebe_warm_start`, `checkpoint` /
  `checkpoint_interval_secs`, `iov_column` / `iov_occasion`, `npde_nsim` /
  `npde_seed`, `sir_df` / `sir_keep_samples`, `conddist` and its three companions,
  `imp_auto` / `impmap_auto`, `imp_defensive_alpha`, `iscale_min` / `iscale_max`,
  `frem_rao_blackwell`, `impmap_mceta` and `impmap_sobol`. Two of these change how
  an existing documented option behaves and are worth knowing: `imp_auto` /
  `impmap_auto` default to `TRUE`, which makes `imp_samples` / `impmap_samples` a
  *starting* count that ramps up rather than a fixed one; and the applicability
  headings were wrong — `method = "laplace"` accepts the whole outer-optimizer and
  iteration-cap block, and the inner-loop keys apply to `"imp"`, `"impmap"` and
  `"bayes"` too.
- **Stiff and high-order ODE solvers via `settings = list(ode_method = ...)`** —
  `"rk45"` (default), `"vern7"`, `"rosenbrock23"`, `"rodas4"` and `"rodas5p"`.
  These cover two independent problems that want opposite fixes: a
  *stability*-limited (stiff) model — fast reversible binding / TMDD,
  Michaelis-Menten with `KM` far below observed concentrations, long transit
  chains — takes tiny steps whatever `ode_reltol` asks for, and wants one of the
  linearly implicit Rosenbrock methods; an *accuracy*-limited model accepts
  nearly every step and only slows down as `ode_reltol` tightens, where a stiff
  method buys nothing and `vern7`'s higher order is the lever (~2.3× at `1e-9`
  on ferx-core's transit benchmark, but ~1.4× *slower* at default tolerances).
  Every method is a full peer — analytic sensitivities, time-to-event and
  categorical endpoints, simulation and adaptive dosing work with all of them.
  Also settable in the model file's `[fit_options]` block. Delivered via the
  ferx-core pin bump (ferx-core #952 / #387).

- **Exact analytic covariance R-matrix, on by default** — the covariance step now
  assembles the observed information from third-order sensitivities of the
  closed-form prediction rather than differencing the objective, for models in
  scope (plain analytical Gaussian; no IOV, LTBS, `[scaling]`, M3, FREM or
  non-Gaussian endpoint). Both `method = "focei"` and `method = "foce"` are
  served, from two separate assemblies — the non-interaction one is built on the
  Sheiner–Beal gradient and carries no `log|H~|` term — so neither falls back to
  finite differences (ferx-core #954 pins both end-to-end). This removes the
  `eps/h^2` differencing noise and the
  `fd_hessian_step` tuning knob, and costs `2 * (n_theta + n_eta) + 1`
  sensitivity evaluations per subject instead of roughly `2 * n_free^2` objective
  evaluations that each re-solve every inner loop. Out-of-scope models keep the
  finite-difference stencil unchanged. **Standard errors on in-scope models may
  shift slightly** — they are now exact rather than finite-difference
  approximations; set `settings = list(analytic_cov_hessian = FALSE)` to
  reproduce pre-bump values. Note `fd_hessian_step` is inert on in-scope models
  for the same reason. Delivered via the ferx-core pin bump (ferx-core #953 /
  #436).

- **Adaptive dosing now accepts a pre-scheduled base regimen (loading /
  maintenance dose)** — `ferx_simulate_adaptive()` no longer requires dose-free
  base subjects. Ordinary dose rows in the data (`EVID = 1/4`, with `AMT`, and
  optionally `RATE`, `SS`, `II`) are integrated as a standing prescription and the
  `[adaptive_dosing]` controller augments them, the real therapeutic-drug-monitoring
  / model-informed-precision-dosing workflow. System resets (`EVID = 3/4`) are also
  honored. Note the returned dose ledger and `metrics$CUM_DOSE` count
  controller-issued doses only, so a pre-scheduled base dose is excluded from them
  (it is still reflected in the trajectories, `PCT_TIME_IN_WINDOW`, and the
  `auc_target` metric). New bundled example
  `ferx_example("adaptive_vanco_loading")` — a vancomycin loading-dose +
  maintenance titration — with a runnable `inst/examples/ex_adaptive_vanco_loading.R`.
  Delivered via the ferx-core pin bump (#276; ferx-core #702 / #716 / #929 and
  follow-ups).

- **New bundled examples `ferx_example("ss_absorption")` and
  `ferx_example("infusion_absorption")`** — steady-state dosing (`SS=1`, `II`) and
  infusion (`RATE>0`) into a built-in absorption compartment (`first_order(ka)`
  forcing central), the two dosing routes that ferx-core #719 (gaps 1 and 2)
  added for the pointwise density absorption kernels. Both were previously
  rejected at parse time. Each ships a runnable `inst/examples/ex_*.R` and is
  anchored to NONMEM 7.6.0 (ADVAN2 TRANS2): the dataset `DV` is the NONMEM
  population prediction and `ferx_predict()` reproduces it to < 1e-4. Steady-state
  equilibrates the periodic dosing through the absorption kernel; the infusion
  becomes the zero-order source feeding the kernel.

- **New bundled example `ferx_example("binary_logistic")`** — a fixed-effects
  `[binary_model]` (logistic) endpoint: the 0/1 outcome on CMT 3 is Bernoulli with
  `logit P(DV = 1) = TH0 + THX * X + THT * TIME`, the exact analogue of base-R
  `glm(DV ~ X + TIME, family = binomial)`. Ships with a runnable
  `inst/examples/ex_binary_logistic.R` that fits it and shows `ferx_simulate()`
  returning 0/1 `DV_SIM` on the binary CMT (#271). Delivered via the ferx-core pin
  bump (#900).

- **Per-route absorption lag in model files** — every built-in input-rate function
  now takes an optional `lag=` argument (`first_order(ka=KA, lag=L)`,
  `zero_order(dur=DUR, lag=L)`, `transit`, `igd`, `weibull`), giving each parallel /
  mixed pathway its own onset delay on top of any compartment lagtime — the classic
  immediate-release + delayed-release picture that a single per-dose lagtime cannot
  express (ferx-core #856). New bundled example
  `ferx_example("per_route_lag_absorption")` with a runnable
  `inst/examples/ex_per_route_lag_absorption.R`. Delivered via the ferx-core pin bump.

- **`ferx_xpose()` now populates the estimation-iteration trace**, so
  `xpose::prm_vs_iteration()` (parameter value vs iteration) and
  `xpose::grd_vs_iteration()` (gradient vs iteration) work on the returned
  object (#168). When the fit was run with `optimizer_trace = TRUE`, the
  per-parameter value and gradient trajectories are written into the xpose
  `$files` slot as synthetic NONMEM `.ext` / `.grd` tables. A new
  `iterations` argument (default `TRUE`) gates this; the `.grd` table is only
  emitted for gradient-based methods, and when no trace is present the slot is
  left empty (the iteration plots then raise xpose's usual "no files" message
  while the goodness-of-fit / covariate plots are unaffected). Only the
  `"xpose"` backend is affected. Builds on the ferx-core optimizer trace now
  carrying per-parameter estimates and gradients per iteration (ferx-core #640).

- **Analytic inverse-Gaussian (IG) absorption is now available in model files** -
  `pk one_cpt_ig(cl, v, mat, cv2)` and `pk two_cpt_ig(cl, v1, q, v2, mat, cv2)`
  structural models: Freijer & Post inverse-Gaussian absorption fed straight into
  a one- or two-compartment disposition as an analytic closed form (ferx-core
  #790), with exact FOCE/FOCEI sensitivities that do not depend on any ODE-solver
  tolerance and a uniform pk-line interface matching the analytic transit models.
  It is the closed-form counterpart to the ODE `igd()` input rate
  (`ferx_example("igd_inverse_gaussian")`); `f` and `lagtime` are supported. Outside
  the closed form's convergence domain a plain model transparently reroutes to its
  ODE `igd()` twin (a model that also maps `f`/`lagtime` has no twin and is
  rejected, rather than rerouted). New bundled examples `ferx_example("one_cpt_ig")` and
  `ferx_example("two_cpt_ig")` with runnable `inst/examples/ex_one_cpt_ig.R` /
  `ex_two_cpt_ig.R`.

- **Bundled analytic two-compartment transit example** - a new
  `ferx_example("two_cpt_transit")` for the
  `pk two_cpt_transit(cl, v1, q, v2, n, mtt)` closed form (ferx-core #634): Savic
  transit-compartment absorption superposed bi-exponentially onto a
  two-compartment disposition, the 2-cpt analytic counterpart to
  `one_cpt_transit` and the closed-form counterpart to the ODE `transit_2cpt`.
  Paired with a model-simulated 2-cpt transit-truth dataset (a genuine
  parameter-recovery example, unlike `one_cpt_transit`'s shared anchor) and a
  runnable `inst/examples/ex_two_cpt_transit.R` (closes #251).

- **Inter-occasion variability (IOV) now composes with the analytic absorption
  closed forms** - `pk one_cpt_transit` / `two_cpt_transit` / `one_cpt_ig` /
  `two_cpt_ig` previously rejected a `kappa` random effect at parse time. A
  subject carrying IOV is now transparently rerouted, per subject, to the model's
  exact `transit()` / `igd()` ODE twin, which integrates the cross-occasion dose
  carryover the closed-form superposition cannot express - no switch to a
  hand-written ODE model is needed, just the same `pk ...` line plus a `kappa`
  random effect and `iov_column` (via ferx-core #719). New bundled example
  `ferx_example("one_cpt_transit_iov")` - analytic `one_cpt_transit` with IOV on
  CL, paired with an 8-subject subset of the ferx-core transit+IOV NONMEM anchor
  dataset (simulated from the model, so the fit recovers the data-generating
  parameters) and a runnable `inst/examples/ex_one_cpt_transit_iov.R`. Steady-state
  dosing and infusions
  under IOV on the analytic path remain unsupported (ferx-core #719). Requires the
  bumped ferx-core.

- `ferx_simulate()` now surfaces per-subject simulation diagnostics from
  ferx-core (#762 / #763): a degenerate or pathological hazard that would
  otherwise censor a subject with no event is raised as an R warning and
  attached to the returned data frame as a `simulation_warnings` attribute
  (a character vector, empty for a clean run). Requires the bumped ferx-core
  (`simulate_with_options_diag`).

- New `ferx_covariance(fit)` runs the finite-difference-Hessian covariance step
  against an existing fit without re-estimating (#738), the covariance-step
  analogue of `ferx_sir()`. Add standard errors to a fit produced with
  `covariance = FALSE`, or re-run the step with a different `covariance_method`
  (e.g. the `"rsr"` sandwich), including on a fit loaded from a `.fitrx` bundle.
  It re-reads the model/data from the fit's recorded paths with SHA-256
  integrity checks (refusing stale inputs) and refreshes `cov_matrix`,
  `cor_matrix`, `se_theta`/`se_omega`/`se_sigma`/`se_kappa`,
  `covariance_status`, `eigenvalues`, and `condition_number`. The numerics
  closely match `ferx_fit()`'s inline covariance step (the same engine step; the
  standalone re-reads the data and cold-starts the inner EBE loop, so agreement
  is close but not bit-exact); a step that runs but fails
  (non-PD / unusable Hessian) is non-fatal, reporting
  `covariance_status = "failed"` with a diagnostic warning.

- Model files may now declare a `[data]` block (`path = ...`, resolved relative
  to the model file's directory). When `data` is omitted, `ferx_fit()`,
  `ferx_model()`, `ferx_simulate()`, `ferx_predict()`,
  `ferx_predict_survival()`, `ferx_simulate_adaptive()`, `ferx_check_init()`,
  and `ferx_inits_from_nca()` fall back to the declared dataset; an explicit
  `data` argument still overrides it (#254).

## Fixed

- **`ferx_example("warfarin_scaled")` could not be fitted at all.** Its model file
  carried `gradient = ad` in `[fit_options]`; the Enzyme automatic-differentiation
  path was retired in ferx-core in favour of the analytic `Dual2` sensitivities, so
  the engine now rejects that token outright (`E_AD_RETIRED`) and the bundled
  `ex_warfarin_scaled.R` failed immediately. Now `gradient = auto`.
- **`fit$gradient_used` never reported the analytic gradient.** The internal label
  map still translated the retired `"Enzyme AD"` string and had no case for the
  engine's actual `"analytic (Dual2)"`, so the long string fell through unmapped —
  meaning `fit$gradient_used == "ad"` was permanently `FALSE` and `print()` /
  `summary()` rendered the raw engine string. It now reports `"analytic"`.
- **Documentation corrections found by an audit against the engine.** The
  `[scaling]` help told users that expression (`obs_scale = V`) and Form C
  (`y = <expr>`) readouts force finite-difference gradients and to set
  `gradient = fd`. Both are differentiated exactly under the default
  `gradient = auto` (ferx-core #486), so that advice lost the analytic gradient
  *and* switched the outer optimizer from L-BFGS to BOBYQA; only the per-CMT
  variants fall back, and they do so silently. `bloq_method = "drop"` was described
  as discarding BLOQ rows when it keeps them, fitting each at its limit value.
  Corrected defaults: `inner_tol` (`1e-4` → `1e-5`), `n_mh_steps` (`10` → `20`),
  `impmap_proposal_df` (documented as `"normal"`, actually Student-t `4`), and
  `threads` (documented as one worker per logical CPU, actually cores − 1 capped at
  8). Also: `max_unconverged_frac` rejects an outer step rather than relaxing the
  converged flag; `covariance_method = "s"`/`"rsr"` work under FOCE, not FOCEI only;
  `optimizer = "bfgs"` is a deprecated alias for `nlopt_lbfgs`, not a distinct
  algorithm; `gradient = "ad"` now errors rather than being tolerated; and
  `method = "laplace"` corresponds to NONMEM `LAPLACIAN INTER` (plain `LAPLACIAN`
  differs by ~9 OFV units).
- **ODE-form models fit with `method = "foce"` now match their analytical
  closed-form equivalent's marginal objective** (via ferx-core #378). When a
  subject's per-subject (inner EBE) objective was multimodal, the analytical and
  ODE forms could condition on different modes, so their FOCE marginal OFV
  diverged - by up to ~18 units on some models/platforms (most visibly the
  3-compartment IV `three_cpt_iv` example on Linux). ferx-core now keeps the
  better inner estimate on the analytical path, matching the ODE path, so the two
  forms agree to solver round-off. Delivered via the ferx-core pin bump.

- **Simulated binary / categorical outcomes are no longer `NA`** (#271). With a
  `[binary_model]` endpoint (ferx-core #900), `ferx_simulate()` mapped every
  simulated row through `continuous_value()`, whose categorical arm returns `NaN`,
  so each binary draw came back as `DV_SIM = NA` and was indistinguishable from a
  PK row that failed to predict. The simulate frame now folds a categorical draw
  into `DV_SIM` as its numeric 0/1 outcome (matching how the input CSV codes DV);
  combined with the existing `CMT` column, simulated binary outcomes are now
  usable from R. (TTE `Event` rows are unchanged: `DV_SIM = NA`, event time in
  `TIME`, `OBSERVED` flag set.)

- **`ferx_fit()` on a model with no random effects (`n_eta = 0`)** - e.g. a
  fixed-effects `[binary_model]` logistic regression - no longer errors with
  "missing value where TRUE/FALSE needed" (#271). An eta-less fit returns an empty
  omega; the R post-processing left it as a bare `numeric(0)` instead of a 0x0
  matrix, so `nrow(omega)` was `NULL` and poisoned the eta-metadata guards with
  `NA`. `omega` is now always a matrix, so `n_eta = 0` models fit cleanly.

- **`ferx_save_fit()` / `ferx_load_fit()` round-trip on extension-less paths**
  (#268). Saving to a path with no file extension (e.g.
  `ferx_save_fit(fit, "results/run1_base_diag")`) previously landed at
  `results/run1_base_diag.zip` - because Info-ZIP appends `.zip` to a
  suffix-less archive name - so the mirroring
  `ferx_load_fit("results/run1_base_diag")` failed with "File does not exist".
  `ferx_save_fit()` now appends the conventional `.fitrx` extension when the
  output path has none, and `ferx_load_fit()` falls back to `<path>.fitrx`, so
  the bare-path round-trip works. Explicit extensions are still honoured as
  given.

- **Closed-form transit / inverse-Gaussian absorption under IOV, time-varying
  covariates, or a `TIME` switch now honors a call-time ODE tolerance and
  converges its per-subject estimates correctly** (via ferx-core #814, a #719
  follow-up). These models serve such subjects on an internally generated ODE
  "twin"; before this a `ferx_fit(settings = list(ode_reltol = ...))` (or
  `ode_abstol` / `ode_max_steps`) override was silently dropped on the twin path,
  and an estimate that fell back to the finite-difference inner gradient could
  stop short of convergence. The `one_cpt_transit_iov` example above is the main
  beneficiary. Requires the bumped ferx-core.

# ferx 0.2.0

## Breaking changes

- `ferx_npde()` -> `ferx_calc_npde()`

- `ferx_selection()` -> `ferx_apply_selection()`

- `ferx_to_frem()` -> `ferx_model_to_frem()` (moves into the `ferx_model_*` family)

- `ferx_warnings()` -> `ferx_get_warnings()`

- `ferx_columns()` -> `ferx_get_columns()`

- `ferx_plot_trace(fit)` -> `plot(fit)` (#229). New S3 methods `plot.ferx_fit()`
  and `plot.ferx_job()` replace it; `plot.ferx_job()` plots the trace
  accumulated so far by an in-progress `ferx_fit_async()` job, not just a
  completed fit. FOCE/FOCEI traces now show the running-minimum OFV by
  default (`monotonic = TRUE`), since the raw per-evaluation trace includes
  rejected line-search trial steps that can transiently increase OFV; pass
  `monotonic = FALSE` for the raw trace.

`ferx_selection_excluded()` is removed. To retrieve excluded records, pass
`excluded = TRUE` to `ferx_apply_selection()`, which now also accepts a
`ferx_data` or `ferx_fit` object as its `data` argument:

```r
# before
sel  <- ferx_selection(data, ignore = "DV < 1")
excl <- ferx_selection_excluded(sel)
excl <- ferx_selection_excluded(fit)

# after
excl <- ferx_apply_selection(data, ignore = "DV < 1", excluded = TRUE)
excl <- ferx_apply_selection(fit, excluded = TRUE)
```

`ferx_cor_matrix()`, `ferx_estimates()`, and `ferx_eta_cov()` are removed and
replaced with fields computed automatically at the end of `ferx_fit()` (and
recomputed by `ferx_load_fit()`), part of the fit-accessor cleanup in #226:

- `ferx_cor_matrix(fit)` -> `fit$cor_matrix`

- `ferx_estimates(fit)` -> `fit$estimates`

- `ferx_eta_cov(fit, data)` -> `fit$eta_cov` (no longer takes a `data` argument;
  it is computed from the dataset used to fit the model)

The four section-editing functions collapse into one get/set pair, part of
the API cleanup in #223 (#233; decision recorded on #227). Both accept
either a `ferx_model` object or a plain path:

- `ferx_model_section()`, `ferx_get_section()` -> `ferx_model_get_section()`
  (returns the section's lines; always a data-return, not a pipe passthrough)

- `ferx_set_section()` -> `ferx_model_set_section()` (unchanged behaviour:
  returns `x` for piping, with copy-on-write for bundled package models)

The `ferx_get_section()` mid-pipe peek (printing a section and passing the
`ferx_model` object through unchanged) is gone - there is no replacement that
both prints and continues the pipe. Call `ferx_model_get_section()` on its
own line before the pipe, or use `ferx_model_show()` to peek at the whole
file:

```r
# before
fit <- ferx_model(ex$data, ex$model) |>
  ferx_get_section("parameters") |>
  ferx_fit()

# after
ferx_model_get_section(ex$model, "parameters")
fit <- ferx_model(ex$data, ex$model) |>
  ferx_fit()
```

```r
# before
ferx_cor_matrix(fit)
ferx_estimates(fit)
ferx_eta_cov(fit, read.csv(ex$data))

# after
fit$cor_matrix
fit$estimates
fit$eta_cov
```

## Added

- New `ferx_conddist(fit)` exposes the SAEM conditional-distribution results
  (`settings = list(conddist = TRUE)`) to R (#244): per-subject/per-eta
  conditional mean, SD, and mode (`fit$cond_dist`), with distribution-based
  eta-shrinkage as an attribute. Previously `cond_dist` was computed by
  ferx-core but never reached R, for either in-process fits or `.fitrx`
  bundles; it now survives `ferx_save_fit()` / `ferx_load_fit()` too.

- `ferx_fit(..., optimizer_trace = TRUE)` now stores the per-iteration trace
  on the fit object itself as `fit$trace` (a data frame), not just its temp
  file path (`fit$trace_path`) (#228). `fit$trace` survives
  `ferx_save_fit()` / `ferx_load_fit()`, and `ferx_trace()`,
  `ferx_runlog()`, `ferx_runlog_iters()` all read it directly when present
  instead of re-reading a temp file that may have since been deleted.
  `fit$impmap_trace` is now only ever populated when `impmap_trace = TRUE`
  was actually requested (via `settings =` or `[fit_options]`), guarding
  against it leaking from an intermediate stage of a method chain.
  `ferx_job` handles (from `ferx_fit_async()`) gain a computed
  `trace_path` field alongside the existing `sidecar_path`.

- `ferx_stop()` terminates a background fit started by `ferx_fit_async()`
  without waiting for it to finish (#235). Previously the only way to stop a
  running job was to send a kill signal manually.

- `ferx_model_to_frem()` gains a `fit` argument (#239). Pass a `ferx_fit`
  result from fitting the base model and its theta/omega estimates seed the
  generated FREM model's PK theta inits and PK-PK omega block, so a subsequent
  fit of the FREM model warm-starts from converged parameters instead of the
  base model's declared inits. Optional; `NULL` (default) is unchanged
  behaviour.

- `ferx_model_inspect()` now reports covariate-selected residual error models as
  `covariate-selected (...)` in `model_structure$residual`, matching the new
  `[error_model]` `if/else` selector in ferx-core
  ([ferx-core #658](https://github.com/FeRx-NLME/ferx-core/issues/658)).
`ferx_model_new()` is removed (#231). Scaffolding a new model from a template
is now a mode of the `ferx_model()` constructor, selected by passing
`template =` (or `print = TRUE` to preview a skeleton without writing a file).
Unlike the old function, which returned the file path, scaffold mode returns a
`ferx_model` object, so it pipes straight into `ferx_fit()`. The output path
moves from the first positional argument to the named `path =` argument:

```r
# before
ferx_model_new("m.ferx", template = "1cpt_oral", edit = FALSE)
ferx_model_new(print = TRUE)

# after
ferx_model(template = "1cpt_oral", path = "m.ferx", edit = FALSE)
ferx_model(print = TRUE)

# scaffold + fit in one pipe
ferx_model(template = "1cpt_oral", path = "m.ferx", edit = FALSE) |>
  ferx_fit(data)
```

## Fixed

- Datasets that reuse a subject ID in a non-contiguous block (e.g. a second
  cohort reusing IDs 12/13/14) are now handled correctly by the per-subject
  joins in `ferx_xpose()`, `ferx_save_fit()`, `fit$eta_cov`, and
  `ferx_cov_screen()`. ferx-core (like NONMEM) processes records sequentially,
  so each block is a distinct subject even when two share a textual ID; these
  functions previously keyed their joins on the raw ID, which silently gave the
  second block the first subject's ETAs/parameters (xpose), dropped it and wrote
  an `ebes.csv` that disagreed with `predictions.csv` so the loader rejected the
  bundle (save_fit), or double-weighted the shared covariate row (eta_cov /
  cov_screen). Joins now key on subject order instead (#252, alongside
  ferx-core #743).

# ferx 0.1.6

## Added

- **Analytic Savic transit absorption is now available in model files** — a
  `pk one_cpt_transit(cl, v, n, mtt)` structural model: Savic transit-compartment
  absorption fed straight into a one-compartment disposition as a fast analytical
  closed form (exponential tilting; no ODE solve), with exact FOCE/FOCEI
  sensitivities and a continuous, estimable number of transit compartments `N`
  (via ferx-core #611 / #386). It is the closed-form counterpart to the ODE
  `transit(n, mtt)` input rate (`ferx_example("transit_savic")`) and is much
  faster; with `N = 0` it reduces to first-order oral absorption. New bundled
  example `ferx_example("one_cpt_transit")` with a runnable
  `inst/examples/ex_one_cpt_transit.R`.

- **State-reactive (adaptive / feedback) dosing simulation** — `ferx_simulate_adaptive()`
  runs a forward simulation whose dosing regimen is decided at run time by the
  model file's `[adaptive_dosing]` block: a declarative first-matching-rule
  controller that titrates the next dose from the simulated (optionally
  assay-noised) trough at each decision time (via ferx-core #585, epic #391). The
  base subjects are dose-free — the controller supplies every dose. Returns the
  concentration trajectories, the realized dose ledger, the per-decision log
  (including holds), and per-subject outcome metrics — cumulative dose,
  realized dose-change counts, holds, discontinuation, the observed-signal
  summary, and the fraction of monitored values inside the model's
  `target_window` when one is declared (metrics via ferx-core #605); the
  frozen-schedule replay verifier runs on every replicate. New bundled example
  `ferx_example("adaptive_tdm")` (a vancomycin-style TDM trough titration) with a
  runnable `inst/examples/ex_adaptive_tdm.R`.
- **Joint PK-TTE (drug-driven hazard) is now available in model files** — an
  `[event_model] hazard = <expr>` that references the ODE PK state (e.g.
  `H0 * exp(BETA * (central / V))`) is accumulated as a cumulative-hazard ODE
  compartment and estimated jointly with the PK by FOCEI/SAEM, with shared random
  effects (via ferx-core #564). Mutually exclusive with the analytic `family`
  hazard; requires an ODE model. Validated three-way (ferx vs NONMEM vs nlmixr2).
  New bundled example `ferx_example("pktte_joint")` with a runnable
  `inst/examples/ex_pktte_joint.R` (`ferx_fit()` + `ferx_predict_survival()`).
- **Joint PK-TTE event-time simulation** — `ferx_simulate()` gains a `horizon`
  argument and now samples drug-driven (ODE-accumulated) time-to-event endpoints
  (via ferx-core #564, Slice 2.2). With a finite `horizon`, a joint PK-TTE model
  yields, per subject, its continuous PK rows plus a TTE row on the event CMT
  carrying the sampled event/censor `TIME` and an `OBSERVED` flag (1 = event
  before the horizon, 0 = right-censored at it; `NA` for continuous rows). The
  simulation output gains `CMT` and `OBSERVED` columns.
- **Zero-order absorption is now available in model files** — the built-in
  `zero_order(dur)` `[odes]` input rate (a constant-rate / modeled-duration input,
  NONMEM `RATE=-2`/`D1`), via the ferx-core update (ferx-core #504). Two new
  bundled examples: `ferx_example("zero_order_absorption")` (constant-rate input
  into central) and `ferx_example("sequential_absorption")` (zero-order fill of a
  depot, then first-order `ka` to central).
- **Biphasic / parallel absorption in model files** — an `[odes]` input-rate term
  can now be scaled by a declared pathway fraction (`FR*igd(...)`) and more than one
  term can feed a compartment, so the Freijer & Post biphasic inverse-Gaussian model
  is `d/dt(central) = FR1*igd(...) + FR2*igd(...)` (via ferx-core #388). New bundled
  example `ferx_example("biphasic_igd_absorption")`. Validated against a NONMEM
  `$DES` biphasic run (ferx FOCEI objective vs `#OBJV` to ~1e-5).
- **Parallel / mixed dual-pathway absorption in model files** — the new built-in
  `first_order(ka)` `[odes]` input rate (classic first-order / Bateman absorption,
  exposed as a composable input rate) plus a pathway fraction on `zero_order(...)`
  let two absorption pathways be split by a dose fraction: `parallel`
  (`FR1*first_order(ka=KA1) + FR2*first_order(ka=KA2)`) and `mixed`
  (`FZO1*first_order(ka=KA) + FZO*zero_order(dur=DUR)`) (via ferx-core #505). Two
  new bundled examples: `ferx_example("parallel_absorption")` and
  `ferx_example("mixed_absorption")`. Validated against NONMEM `$DES` runs (ferx
  FOCEI objective vs `#OBJV` to ~1e-5 parallel / ~1e-4 mixed).
- **`ferx_predict_survival()`** — survival-function predictions (`S(t)`, `H(t)`,
  `h(t)`, plus median and mean survival) on a user-supplied time grid for
  `[event_model]` (time-to-event) endpoints, for every subject and TTE CMT.
  Mirrors `ferx_predict()`; optionally uses a `fit`'s estimated `theta`. For
  competing risks (multiple TTE CMTs) it also returns the cause-specific
  cumulative incidence `cif` and all-cause survival `survival_all`, with
  `sum(cif) + survival_all = 1` (ferx-core #501).
- **Time-to-event support is now compiled into the package.** The Rust backend
  enables ferx-core's `survival` feature by default, so `[event_model]` blocks
  and the TTE datareader routing are active in shipped builds (previously the
  feature was off, making that routing a no-op).
- **Bundled examples for time-to-event and Savic transit absorption.** New
  `ferx_example()` models, each with a runnable `inst/examples/ex_*.R` script:
  `tte_exponential`, `tte_weibull`, `tte_gompertz`, and `tte_competing_risks`
  (standalone `[event_model]` TTE, paired with `ferx_predict_survival()`), plus
  `transit_savic` (Savic transit-compartment absorption via the built-in
  `transit(n, mtt)` input rate).
- **New `outer_xtol` / `outer_ftol` fit settings** — expose the derivative-free
  `bobyqa` outer optimizer's step / objective stop tolerances (NLopt
  `xtol_rel` / `ftol_rel`), settable via `ferx_fit(settings = list(...))` or the
  model file's `[fit_options]`. `outer_ftol` defaults to an automatic per-model
  value (tighter for time-to-event, where the objective is exact). See
  `?ferx_fit` (ferx-core #469).

## Breaking changes

- **Importance-sampling result/settings names use the `imp_*` prefix.**
  `fit$is_seed` is now `fit$imp_seed`, and IMP settings now use
  `imp_samples`, `imp_proposal_df`, `imp_seed`, and
  `imp_low_ess_threshold`. The short-lived `is_*` names are no longer accepted,
  matching ferx-core (FeRx-NLME/ferx-core#422).

## Fixed

- **Time-to-event frailty variance now matches NONMEM / nlmixr2.** A
  weakly-identified `omega^2` on a *nonlinear* hazard parameter (e.g. a Weibull
  shape frailty) previously read high because the derivative-free outer optimizer
  stopped short on the near-flat objective ridge. It now converges onto the
  NONMEM LAPLACIAN / nlmixr2 FOCEI consensus (the reference Weibull dataset moves
  `omega^2` 0.204 → 0.176). Automatic for `[event_model]` fits — no model change
  needed (ferx-core #469).
- **`ferx_fit()` no longer overrides model-file `[fit_options]` with accepted
  defaults.** `covariance`, `verbose`, `mu_referencing`, `sir`, and `gradient`
  now default to `NULL`, meaning "use the model file's value" (falling back to
  the engine default when the model file is silent). Previously their non-`NULL`
  R defaults (e.g. `covariance = TRUE`) silently overrode a model file that set
  the opposite — so a model with `covariance = false` still ran the covariance
  step. Pass the argument explicitly to override the model file
  (FeRx-NLME/ferx-core#558).
- **`ferx_fit()` no longer overrides the model file's estimation method.**
  `method` now defaults to `NULL`, meaning "use the `[fit_options] method` from
  the model file" (falling back to FOCEI only when the model file sets none).
  Previously the R-side default `method = "focei"` silently overrode a model
  file that specified e.g. `method = saem`. Pass `method` explicitly to override
  the model file as before (FeRx-NLME/ferx-core#558).
- **`ferx_selection()` preview recognizes the bare `ignore = C` shorthand**
  (NONMEM `IGNORE=C`). The pure-R preview parser previously returned no match for
  an operator-less clause, so the preview reported zero exclusions while the Rust
  fit dropped the flagged comment rows. A lone column name now expands to
  `C == C` (case preserved on the value to match the raw cell), `Inf`/`-Inf`
  now join `NaN` in being treated as label strings rather than numeric values,
  and an ordered comparison against a non-numeric value (e.g. `BW < abc`) yields
  no exclusion instead of a lexical string compare - all matching ferx-core
  (FeRx-NLME/ferx-core#536).

- **`ferx_to_frem()` now warns about estimated parameters with no random effect**
  and carries the base model's scaling over to the FREM model. A non-fixed
  parameter without an `ETA` is estimated poorly by IMP/IMPMAP (the
  importance-weighted M-step is biased for weakly-identified fixed effects), so
  `ferx_to_frem()` now emits a warning at conversion time recommending an `ETA` be
  added (ferx mu-references automatically), the parameter be held fixed, or FOCEI
  be used. The base model's `[scaling]`/`[odes]` blocks (e.g. `obs_scale`) are also
  now transferred to the generated FREM model instead of being dropped — dropping
  `obs_scale` rescaled every prediction and collapsed a PK typical value during
  FREM fits. Requires ferx-core with these fixes
  (FeRx-NLME/ferx-core#406, #407).
  
## Changed

- **`optimizer` now defaults to `"auto"`** (FeRx-NLME/ferx-core#490). The new
  `"auto"` choice picks the population optimizer per model: `"nlopt_lbfgs"` when
  the exact analytic FOCE/FOCEI gradient is available, and `"bobyqa"` when only
  finite differences are. Pass `settings = list(optimizer = "auto")` (or omit it)
  to get the automatic choice; the fit reports the resolved optimizer as
  `"auto (<resolved>)"`. Set `optimizer = "bobyqa"` for the previous fixed
  default.
- **No special Rust toolchain is needed to build.** ferx-core now uses
  hand-rolled analytic sensitivities (FeRx-NLME/ferx-core#381), so the package
  builds with the stable Rust toolchain. The former custom-toolchain build
  switches and preflight check are gone. The legacy build-mode probe is retained
  but now always returns `FALSE`. Gradients are unchanged (exact analytic
  sensitivities). Also bumps the bundled `nalgebra` to 0.35 to match ferx-core.

- **`method = "imp"` is now an estimator by default** (NONMEM `METHOD=IMP`): it
  updates the population parameters by importance-sampling Monte-Carlo EM instead
  of only evaluating the marginal `-2 log L` at fixed parameters. **Breaking:**
  calls that used `method = "imp"` (or `c("focei", "imp")`) purely to *score* a
  fit now re-estimate — pass `settings = list(imp_eval_only = TRUE)` (NONMEM
  `EONLY=1`) to recover the old evaluation-only behaviour. New `settings`:
  `imp_iterations`, `imp_averaging`, `imp_eval_only`; `imp_proposal_df` now also
  accepts `"normal"`/`"mvn"`. The estimating `"imp"` may lead or sit mid-chain;
  the evaluation-only `"imp"` must still be terminal. Plain `"imp"` is fragile on
  rich data (warm-start with `c("focei", "imp")`, or use `"impmap"`). Requires
  ferx-core with the `METHOD=IMP` estimator (FeRx-NLME/ferx-core#402). (#181)

## Performance

- **`ferx_fit()` no longer pays a ~100 ms per-call latency floor.** The R-interrupt
  poll loop in the Rust binding slept a fixed 100 ms between checks, so any fit
  that finished in between (single-subject MAP/posthoc, small datasets, quick
  refits) still took ~0.1 s of wall time regardless of the engine's actual
  runtime. The worker now signals completion on a channel, so the call returns
  the instant the fit finishes; `POLL_MS` bounds only Ctrl-C latency. A
  single-subject fixed-parameter MAP fit drops from ~0.118 s to ~0.005–0.009 s
  (~13–24×); estimates and interrupt behaviour are unchanged. (#178)

## New features

- **Laplace estimator (`method = "laplace"`)**: alias `"laplacian"`. The Laplace
  approximation with the **exact** Hessian — NONMEM `$EST METHOD=1 LAPLACIAN`,
  which it reproduces to six significant figures. This is *not* the same estimator
  as `"focei"`, which builds its Gaussian from the Gauss-Newton Hessian and reports
  a different OFV. Internally it is `"agq"` with the node count pinned to 1 (a
  bit-identical OFV), making it the cheapest member of that family — on warfarin it
  converges *faster than FOCEI*. It supports IOV at any occasion count.
  (ferx-core #251)
- **AGQ and `laplace` now support inter-occasion variability (`[iov]`)**: the
  integral runs over the stacked `(eta, kappa_1..kappa_K)` vector. AGQ's grid grows
  with the occasion count (`n_agq^(n_eta + K*n_kappa)`) and is capped; `laplace` is a
  single node regardless, so it is always tractable under IOV. (ferx-core #251)
- **Adaptive Gaussian quadrature (`method = "agq"`)**: `ferx_fit(..., method =
  "agq")` (aliases `"aghq"`, `"gauss_hermite"`) selects the new AGQ estimator,
  with `settings = list(n_agq = 3)` setting the Gauss-Hermite nodes per random
  effect. AGQ generalises Laplace — instead of a single Gaussian at each
  subject's empirical-Bayes mode it evaluates the *exact* conditional likelihood
  on a Gauss-Hermite grid around that mode, so `n_agq = 1` reproduces Laplace
  identically and more nodes refine the marginal. Because it makes no
  Gaussian-residual assumption it covers non-Gaussian endpoints (time-to-event,
  categorical) that FOCE/FOCEI structurally cannot, and unlike SAEM/IMP its
  objective is deterministic (the OFV is bit-identical run to run). It carries an
  exact analytic outer gradient, so a converged warfarin fit is *faster* than
  FOCEI. Validated against NONMEM `$EST METHOD=1 LAPLACIAN`, which `n_agq = 1`
  reproduces to six significant figures. Cost is `n_agq^n_eta` per subject per
  iteration, so it suits models with few random effects. IOV is supported (see
  above).
  (ferx-core #251)
- **Weibull absorption — `weibull(td, beta)`**: a new built-in absorption input
  rate for `[odes]` models, alongside `transit(...)` and `igd(...)`. It adds a
  Weibull absorption-time distribution — scale `Td`, shape `beta` — fed straight
  into the central compartment, modelling the entire absorption delay in one term
  (no first-order `ka`). The shape selects the profile: `beta > 1` a delayed
  interior peak, `beta = 1` first-order absorption (`ka = 1/Td`), `beta < 1` fast
  early uptake. The dose feeds the density over time (∫ R_in dt = F·Dose), not as a
  bolus, exactly like `transit(...)`/`igd(...)`, and drives exact analytic
  FOCE/FOCEI/Bayes gradients. New example `weibull_absorption`. Anchored against a
  NONMEM `$DES` Weibull run (ferx FOCEI matches NONMEM `#OBJV` to ~1e-6). Requires
  ferx-core with FeRx-NLME/ferx-core#497.
- **IIV on residual error** (`iiv_on_ruv`): a `.ferx` model can now place a random
  effect on the residual error, matching NONMEM `Y = IPRED + EPS*EXP(ETA)`. Declare
  an `omega` and reference it from `[error_model]` with `iiv_on_ruv = NAME`; each
  subject then gets a log-normally scaled residual SD. Supported under FOCEI, IMP,
  IMPMAP, and SAEM. Validated against NONMEM 7.5.1 (ΔOFV 0.017). Requires ferx-core
  with this feature (FeRx-NLME/ferx-core#409).
- **M3 LOQ censoring supports upper limits**: datasets may now use
  `CENS = -1` to mark observations censored above an upper limit of
  quantification, with `DV` carrying the ULOQ value. Existing `CENS = 1`
  lower-limit handling is unchanged. Requires ferx-core with
  FeRx-NLME/ferx-core#416.
- **Inverse-Gaussian (Freijer & Post) absorption — `igd(mat, cv2)`**: a new
  built-in absorption input rate for `[odes]` models, alongside `transit(...)`.
  It adds an inverse-Gaussian absorption-time distribution — mean absorption time
  `MAT`, relative dispersion `CV2` (= Var/mean²) — fed straight into the central
  compartment, modelling the entire absorption delay in one term (no first-order
  `ka`). The dose feeds the density over time (∫ R_in dt = F·Dose), not as a
  bolus, exactly like `transit(...)`. New example `igd_inverse_gaussian`. Anchored
  against a NONMEM `$DES` inverse-Gaussian run. (Requires ferx-core with
  FeRx-NLME/ferx-core#347; the biphasic Freijer sum-of-two is a planned follow-up,
  FeRx-NLME/ferx-core#388.)

- **FREM covariate analysis** (`ferx_to_frem()`): transforms a base model and
  dataset into a Full Random Effects Model (FREM) that treats covariates as
  additional dependent variables. The extended omega block captures
  covariate-parameter relationships in a single fit, avoiding stepwise search.
  Covariates (and their continuous/categorical kind) are taken from the model's
  `[covariates]` block; the `covariates` argument is an optional subset filter
  to FREM only some of them. Returns a `ferx_model` referencing the generated
  model and data files, so it composes directly: `ferx_fit(ferx_to_frem(...))`.
  (#194)

- **IMPMAP estimator**: `ferx_fit(..., method = "impmap")` (alias
  `"importance_sampling_map"`) runs the NONMEM `METHOD=IMPMAP` Monte-Carlo EM
  estimator — importance sampling assisted by mode-a-posteriori re-centering.
  Runs standalone or as a chain stage (`c("focei", "impmap")`). Tuned via
  `settings` keys `impmap_iterations`, `impmap_samples`, `impmap_proposal_df`
  (`"normal"` for the MVN proposal, or a Student-t DoF), `impmap_averaging`,
  `impmap_seed`, `impmap_low_ess_threshold`. Requires a mu-referenced
  parameterization; IOV is not yet supported. Needs a ferx-core that provides
  the `impmap` method (separate `Cargo.lock` bump). (ferx-core #270)
- **Modeled infusion duration (`RATE = -2`)**: a NONMEM
  `RATE = -2` dose now infuses `AMT` over a *modeled* duration — declare an
  individual parameter `D{n}` for the dose compartment `n` and ferx infuses at
  rate `AMT / D{n}`, resolved per iteration and occasion (so it carries
  covariate and IOV effects), on **both** the analytical `pk(...)` engine and
  `ode(...)` models. Composes with `F{n}` and `ALAG{n}`, steady state,
  multi-dose, and system resets. A `RATE = -2` dose with no matching `D{n}`
  parameter is a clear error rather than a silent
  bolus, and a `D{n}` that is non-positive at the initial estimate is flagged.
  Handled entirely in the data reader and model parser, so no R-side change is
  needed. (Requires ferx-core with FeRx-NLME/ferx-core#384.)

- **Modeled infusion rate (`RATE = -1`)**: a NONMEM `RATE = -1` dose now infuses
  `AMT` at a *modeled* rate — declare an individual parameter `R{n}` for the dose
  compartment `n` and ferx infuses at rate `R{n}` (duration `AMT / R{n}`),
  resolved per iteration and occasion (so it carries covariate and IOV effects).
  The mirror of the modeled-duration `RATE = -2`, supported on **both** the
  analytical `pk(...)` engine and `ode(...)` models. Composes with `F{n}` and
  `ALAG{n}`, steady state, multi-dose, and system resets. A `RATE = -1` dose with
  no matching `R{n}` parameter is a clear error rather than a silent bolus, and an
  `R{n}` that is non-positive at the initial estimate is flagged. Handled entirely
  in the data reader and model parser, so no R-side change is needed. (Requires
  ferx-core with FeRx-NLME/ferx-core#418.)

- **`ferx_npde(fit, nsim, seed)`**: compute simulation-based NPDE (Normalized
  Prediction Distribution Errors, decorrelated within subject) and NPD
  (Normalized Prediction Discrepancies) post-hoc from an existing fit, without
  re-running `ferx_fit()`. Useful when a model was fitted without
  `[fit_options] npde_nsim`. Returns the `fit` with `NPDE`/`NPD` columns added
  to `fit$sdtab`, so `ferx_xpose()` and goodness-of-fit plots pick them up
  automatically; model/data default to the paths recorded on the fit.
  (ferx-r #172, requires ferx-core #377)
  
- **Bayesian estimation (`method = "bayes"`)**: full MCMC posterior sampling
  (Gibbs-within-HMC, NONMEM `METHOD=BAYES` parity). Returns posterior means
  with 95% credible intervals and convergence diagnostics (split-R-hat, ESS) on
  `fit$bayes` instead of a point estimate; `print()` shows a posterior-summary
  table. Tuning via `settings = list(bayes_warmup=, bayes_iters=, bayes_chains=,
  bayes_thin=, bayes_seed=)`. Supports BSV and zero-mean inter-occasion
  variability (per-occasion `kappa`; the IOV variance posterior appears as
  `OMEGA_IOV(...)`). Validated against FOCEI and NONMEM `METHOD=BAYES` on
  warfarin (ferx-core #380).

- **`ode_template` — generate the disposition ODE**: `ode_template NAME(...)`
  in `[structural_model]` writes the standard disposition ODE for a named model
  (`one`/`two`/`three_cpt` `iv`/`oral`) for you — the same states, micro-constant
  RHS, and `obs_scale` the analytical `pk NAME(...)` uses, but as an explicit ODE
  you can extend. It takes the same parameters as `pk NAME(...)` (including `ka`
  for oral routes). Re-declaring a `d/dt(X)` in `[odes]` **overrides** the
  generated equation for compartment `X` (undeclared compartments keep theirs) —
  the standard way to attach a built-in absorption input such as `transit(...)`.
  Combining an ODE-only absorption function with an analytical `pk NAME(...)` is
  now a clear error pointing at `ode_template`, never a silent conversion. New
  example `two_cpt_oral_cov_ode_template` (verified identical to its analytical
  and hand-ODE siblings in `test-ode-analytical-equivalence.R`). (Requires
  ferx-core with FeRx-NLME/ferx-core#363.)

- **Xpose interoperability**: `ferx_xpose(fit)` turns a fit into a ready-to-use
  Xpose object in memory (no NONMEM table files written to disk), so all
  downstream Xpose goodness-of-fit, covariate, and parameter diagnostics work
  out-of-the-box. Supports both the modern tidyverse `xpose` package
  (`backend = "xpose"`, default) and the classic S4 `xpose4`
  (`backend = "xpose4"`). Continuous vs categorical covariates are split using
  the model's `[covariates]` types, overridable via the `continuous` /
  `categorical` arguments. `RES`/`IRES` are derived and `WRES` is `NA` (ferx
  does not compute the FO-weighted residual). The estimation-iteration trace is
  not populated, so `xpose::prm_vs_iteration()` / `grd_vs_iteration()` are not
  supported (pending an engine change); use `ferx_plot_trace()` for OFV over
  iterations. When the fit carries simulation-based `NPDE`/`NPD` columns (from
  `[fit_options] npde_nsim > 0`), they are mapped to the Xpose residual role, so
  residual diagnostics (e.g. `xpose::res_vs_idv(xpdb, res = "NPDE")`) work on
  them out-of-the-box. (ferx-r #165)

- **Configurable ODE solver tolerance**: ODE models accept `ode_reltol`
  (default `1e-4`), `ode_abstol` (default `1e-6`), and `ode_max_steps`
  (default `10000`) in the model file's `[fit_options]` block or via
  `ferx_fit(settings = list(ode_reltol = ...))`. Defaults are unchanged, so
  existing fits are unaffected. PRED reproduces the analytical closed form to
  about `1e-4`, but the FOCE objective amplifies solver error, so the OFV of an
  ODE-form model could differ from its analytical equivalent by several units;
  a tighter `ode_reltol` lets the two agree. The shipped `*_ode` examples now
  set `ode_reltol = 1e-10`, and `test-ode-analytical-equivalence.R` checks the
  OFV agrees within a tolerance band in addition to PRED. (Requires ferx-core
  with FeRx-NLME/ferx-core#334.)

- **Standard PK models in ODE form**: every standard analytical model
  (`one_cpt_iv`, one-compartment oral = `warfarin`, `two_cpt_iv`,
  `two_cpt_oral_cov`, `three_cpt_iv`, `three_cpt_oral`) now ships an ODE-form
  example alongside its analytical counterpart (`*_ode`, plus new analytical
  `one_cpt_iv` / `three_cpt_oral` examples and datasets). The ODE forms use an
  amount-based convention (states are amounts; observed concentration via
  `[scaling] obs_scale = V`/`V1`), with bioavailability `F` and lag time
  applied by the engine at the dose rather than baked into the `[odes]` RHS.
  A new test (`test-ode-analytical-equivalence.R`) asserts each shipped pair
  gives identical predictions; the exhaustive cross-check across all dosing
  modes (bolus, infusion, multi-dose, steady state, lag, F) lives in
  ferx-core (`tests/analytical_ode_equivalence.rs`). Also fixes
  `bioavailability_ode`, which double-counted `F` (it was both declared as an
  individual parameter -- applied at the dose by the engine -- and baked into
  the absorption flux). (#127)

- **Propensity-score-matched simulation**: `ferx_simulate(..., match = ...)`
  reassigns each replicate's drawn etas to subjects by Mahalanobis matching
  (under the model omega) against the subjects' fitted (posthoc) etas, so a
  subject's observed dosing/sampling design is paired with a similar drawn eta.
  This corrects VPC bias from treatment adaptation in real-world data (e.g.
  longer dosing intervals for high-clearance patients). `match` accepts
  `FALSE`/`"none"` (off), `"optimal"` (or `TRUE`; global linear-assignment
  minimum, best on average and recommended), `"nearest"` (greedy
  nearest-neighbour), or `"rank"` (pair by Mahalanobis-norm rank). Requires
  observed data; the posthoc etas use the fitted parameters when a `fit` is
  supplied. Needs a ferx-core that provides `simulate_with_options` with the
  `match_method` option (separate `Cargo.lock` bump). (ferx-core #288, #396)

- **Standalone importance sampling**: `ferx_fit(..., method = "imp")` now runs
  without a preceding estimator, scoring the model's initial parameters
  (`fit$importance_sampling` is populated, `fit$method_chain` is `"IMP"`). The
  R-side guard that rejected a lone `"imp"` has been removed; the at-most-once
  and must-be-terminal checks remain. Needs a ferx-core that allows standalone
  IMP (separate `Cargo.lock` bump). (ferx-core #269)

- **Covariance estimator & non-PD fallback options**, forwarded via `settings`:
  `covariance_method` (`"r"` inverse-Hessian / `"s"` score cross-product /
  `"rsr"` Huber-White sandwich standard errors) and `covariance_fallback`
  (`"sir"` runs SIR with an absolute-eigenvalue-rectified proposal when the
  finite-difference Hessian is not positive definite). `fit$covariance_status`
  can now be `"sir_fallback"`, which is documented and labelled. Needs a
  ferx-core that provides these options (separate `Cargo.lock` bump).
  (ferx-core #245, #248)

- `ferx_model_show()` now **syntax-highlights** `.ferx` files in colour-capable
  consoles: section headers (`[parameters]`, ...) in bold yellow, declaration
  keywords (`theta`, `omega`, `sigma`, `kappa`, ...) in cyan, and comments
  dimmed -- via the optional `cli` package. Non-colour contexts (files, pipes,
  `NO_COLOR`, or no `cli` installed) print the raw text unchanged. (#4)

- **Covariate screen** (`ferx_cov_screen()`): a quick, informal screen that
  correlates each declared covariate (from `fit$covtab`) with every
  parameter that has IIV -- against both the subject's individual parameter
  estimate and its ETA. Covariates are aggregated to one value per subject
  first (median for continuous, most-frequent level for categorical), and
  associations are reported as a signed Pearson correlation (continuous) or a
  correlation ratio (categorical), keeping only pairs above a threshold
  (default `|r| >= 0.2`). Intended to flag what is worth a formal covariate
  search, not as a covariate test itself.

- **Data-selection filtering** (`[data_selection]` block, `ferx_fit(ignore=)`,
  `ferx_selection()`): records can now be excluded from the analysis dataset at
  read time without modifying the CSV -- equivalent to NONMEM `$DATA IGNORE=` /
  `ACCEPT=`. Three entry points:

  - `[data_selection]` block in `.ferx` model files (keys `ignore`, `accept`,
    `ignore_subjects`).
  - `ferx_fit(model, data, ignore = "DV < 1.0", accept = ..., ignore_ids = ...)`
    passes conditions directly from R; conditions from both the model file and
    the R call are merged and deduplicated.
  - `ferx_selection(data, ignore = ..., accept = ..., ignore_ids = ...)` is a
    pure-R preview that returns a `ferx_data` S3 object you can inspect before
    fitting, or pass directly to `ferx_fit()` as the `data` argument.

  Exclusion counts are exposed on `fit$exclusions` (a list with
  `n_records_total`, `n_obs_excluded`, `n_dose_excluded`, `n_other_excluded`,
  `excluded_subject_ids`, `fired_ignore`, `fired_accept`).
  `print.ferx_fit()` shows a **DATA SELECTION** block when rules fired.
  `ferx_runlog()` includes an exclusion count line in the data summary.
  Exclusions survive `ferx_save_fit()` / `ferx_load_fit()` round-trips.
  The bundled `warfarin_data_selection` example demonstrates the feature.

- `ferx_selection_excluded(x)` is a new generic: called on a `ferx_data`
  object it returns the excluded rows (with a `.exclude_reason` column);
  called on a `ferx_fit` it re-reads the data file and marks records from
  excluded subjects.

- `ferx_columns(data)` prints the column headers of a NONMEM CSV dataset,
  grouped into required NONMEM columns (`ID`, `TIME`, `DV`, `EVID`, `AMT`,
  `CMT`), optional NONMEM columns (`RATE`, `MDV`, `II`, `SS`, `CENS`, `OCC`),
  and covariates / user-defined columns. Accepts a file path, a `ferx_fit`
  object (uses `fit$data_path`), or a `ferx_example()` list. Returns the
  column name vector invisibly.

- `ferx_runlog(fit)` produces a NONMEM-style `.lst` run summary: model file
  content, data summary (subject / observation counts, time range), INITIAL vs
  FINAL parameter table with SE and %RSE for every theta/omega/sigma, estimation
  settings (optimizer, max iterations, BLOQ method, NCA warm-start, random
  seeds, covariate columns present in the data), OFV / AIC / BIC with
  convergence flag, covariance-step condition number and eigenvalues, ETA/EPS
  shrinkage, Durbin-Watson autocorrelation, Shapiro-Wilk ETA normality, and
  final gradient with a convergence threshold check. Pass `verbose = FALSE` to
  capture the output as a character string.

- `ferx_runlog(fit, show_iterations = TRUE)` gains an **Iteration history**
  section when `optimizer_trace = TRUE` was used: per-iteration OFV, delta-OFV,
  and method-specific convergence metrics (GRAD_NORM / STEP_NORM for
  FOCE/FOCEI/BFGS; LM_LAMBDA + ACC for Gauss-Newton; COND_NLL + GAMMA +
  MH_ACCEPT for SAEM). Runs with more than 30 iterations are truncated to the
  first 10 and last 10. Set `show_iterations = FALSE` to suppress the section.

- `ferx_runlog_iters(fit)` is a new function that prints the complete
  untruncated per-iteration table. Accepts a `ferx_fit` object or a path to a
  trace CSV.

- `print.ferx_job(handle)` now shows a live trace snapshot (last 5 iterations)
  when the rstudio-backend handle is printed during a running fit.

- `fit$sdtab` gains a `CMT` column for multi-endpoint models (present whenever
  any observation row has `CMT != 1`). Use this column to split GOF plots by
  endpoint without rejoining the original dataset.

- `fit$sdtab` now carries the actual subject ID from the data (parsed as
  numeric where possible). Previously the ID column was a 1-based loop index
  that broke downstream joins when IDs were non-consecutive or non-numeric.
  Non-numeric IDs now trigger a `warning`-severity message.

- `ferx_fit` objects from file-based fits now carry `fit$model_text` (verbatim
  `.ferx` source), `fit$theta_init` / `fit$omega_init` / `fit$sigma_init`
  (optimizer starting values), `fit$obs_time_range`, `fit$final_gradient`,
  `fit$optimizer_label`, `fit$bloq_method_label`, `fit$n_starts`,
  `fit$inits_from_nca`, `fit$covariate_names`, and several reproducibility
  seed fields. These fields power `ferx_runlog()` and are preserved in
  `.fitrx` bundles.

## Bug fixes

- Oral models with a depot-bypassing infusion (`RATE > 0` into the central
  compartment) now return correct concentrations for subjects fit through the
  event-driven analytical path (those with time-varying covariates, reset
  records, or IOV); the infusion input was previously dropped, giving ~0
  predictions for those subjects while no-covariate subjects were unaffected.
  Delivered by bumping the ferx-core pin; no wrapper change (ferx-core#351).

- A `[structural_model]` PK parameter that maps to a name not defined in
  `[individual_parameters]` (e.g. `pk one_cpt_oral(cl=CL, ...)` with no `CL`)
  is now a clear parse error instead of silently fitting a structurally broken
  model (every prediction floored, 100% shrinkage). An unrecognized PK-parameter
  key (a typo such as `clx=`) is likewise rejected, and a numeric-literal value
  (e.g. `ka=1.0`) is honored as a constant rather than silently zeroed. Delivered
  by bumping the ferx-core pin; no wrapper change (ferx-core#261).

- Datasets without an `EVID` column no longer silently fit a dose-free model.
  ferx now infers a dose from a nonzero `AMT` when `EVID` is absent (matching
  NONMEM), so a NONMEM dataset that marks doses only by `AMT`/`MDV=1` administers
  correctly instead of dropping every dose. The reader also warns when `AMT != 0`
  rows are not treated as doses, or when a population parses zero doses despite
  having observations. Delivered by bumping the ferx-core pin; no wrapper change
  (ferx-core#262).

- IOV models: the `sdtab` diagnostic table (`fit$sdtab`) now reports each
  observation's **occasion** individual parameters -- `CL`, `V`, `KA`, any
  `[derived]`/`[output]` column, and `TAD` -- instead of silently using
  `kappa = 0` for every row, so a parameter with inter-occasion variability no
  longer looks identical across occasions. `TAD` additionally shifts each dose
  by its own occasion (and covariate) absorption lag. Delivered by bumping the
  ferx-core pin; no wrapper change (ferx-core#238).

- Shapiro-Wilk ETA-normality flags now fold into a single warning that lists
  every flagged ETA (with its p-value) instead of firing one warning per ETA.
  Both `fit$warnings` and the structured `eta_normality` warning shown by
  `ferx_warnings()` are affected (ferx-core#163).

- `ferx_runlog()`: theta names now resolve via `names(fit$theta)` (where
  `R/fit.R` stores them) instead of `fit$theta_names` (which is `NULL` by
  design after the R post-processing step). Fall-back chain:
  `names(fit$theta)` → `fit$theta_names` → `fit$model_structure$theta_names`
  → `THETA(i)`.

- `ferx_runlog()`: `model_text`, `inits_from_nca`, and seed fields
  (`multi_start_seed`, `saem_seed`, `sir_seed_used`, `imp_seed`) now guard
  against `NA_character_` / `NA_real_` values that extendr emits for Rust
  `Option<T>::None`, preventing spurious "NA" entries in the run log.

- `ferx_runlog()`: gradient-tolerance line suppressed for derivative-free
  optimizers (BOBYQA, GN, SAEM) where a gradient tolerance is not applicable.

- `ferx_rust_fit()` (internal): `fit$model_text` was `NA` for file-based fits
  because the R binding's provenance block set `model_path` / `model_hash` but
  did not set `model_text`. Fixed by reading the model file in the same block.

# ferx 0.1.5

## Documentation

- `?ferx_fit`: the `settings` parameter block is restructured into labelled
  sections, one per estimation method (Shared, FOCE/FOCEI/GN-hybrid, Trust-region,
  SAEM, Gauss-Newton, Importance Sampling, SIR, Multi-start). Each key now lists
  its default value and which methods accept it.

## New features

- `ferx_fit_async(model, data, ...)` now returns a `ferx_job` handle
  immediately so the R session stays free. Call `ferx_collect(handle)` to
  block-wait with live optimizer-trace progress; pass `verbose = FALSE` to
  suppress the display and just block until the result is ready. In RStudio
  the fit appears in the Jobs pane; elsewhere a `callr::r_bg()` background
  process is used. The returned `ferx_fit` object is identical to what
  `ferx_fit()` produces. **Breaking change from #91**: `ferx_fit_async()`
  previously blocked and returned the fit directly; it now returns a handle
  that must be passed to `ferx_collect()`.

- `print(fit)` has a new compact layout: a prominent `STATUS: CONVERGED` /
  `NOT CONVERGED` line with iteration count and wall time immediately after the
  header; OFV / AIC / BIC on one line; bold section headers with thin rules
  instead of `--- THETA Estimates ---` banners; shrinkage as a single line with
  inline `[!]` for values > 30%; a diagnostics line consolidating covariance
  status, condition number, and Durbin-Watson; and a colour-coded warning-count
  footer pointing at `ferx_warnings(fit)`. Programmatic access (`fit$theta`,
  `ferx_estimates()`, `summary()`) is unchanged.

- `ferx_warnings(fit)` pretty-prints fit warnings grouped by severity
  (critical / warning / info) with per-category remediation guidance.
  `ferx_warnings(fit, as_df = TRUE)` returns the underlying
  `fit$warnings_structured` data frame (columns: `severity`, `category`,
  `message`, `source_method`). Durbin-Watson autocorrelation guidance is
  direction-aware (positive vs negative DW) and suppresses the SDE hint
  when the model already uses a `[diffusion]` block.

- Default outer optimizer for FOCE / FOCEI changed from `slsqp` to `bobyqa`.
  BOBYQA is derivative-free (a quadratic trust-region) and re-evaluates the
  per-subject EBEs at every trial point, so it avoids the fixed-EBE FD gradient
  bias that drives SLSQP to local minima hundreds of OFV units above the true
  optimum on ODE / PD models, sparse data, and Emax-Hill identifiability
  problems. The default also flows to the FOCEI polish stage of
  `method = "gn_hybrid"` and to the polish stage of any
  `method = c(..., "focei")` chain. Pure SAEM and pure `gn` continue to ignore
  the optimizer setting. To restore the previous behaviour, pass
  `settings = list(optimizer = "slsqp")`. Requires a ferx-core build that
  includes the change.

- Log-transform-both-sides (LTBS) residual error: fit on the log scale with
  additive error, the equivalent of NONMEM's `Y = LOG(F) + EPS(1)`. Write the
  `[error_model]` block as either form:

  ```
  log(DV) ~ additive(ADD_LOG)   # DV on the natural scale; engine logs it
  DV ~ log_additive(ADD_LOG)    # DV already log-transformed in the data
  ```

  Under LTBS the fit output (`IPRED`, `PRED`, `CWRES`, `IWRES` in `sdtab`, and
  `DV_SIM` from `ferx_simulate()`) is on the log scale. `ferx_model_inspect()`
  reports the residual type as `additive (log-transformed)`. Requires a
  ferx-core build that includes the feature.

- `settings = list(reconverge_gradient_interval = N)` controls how often the
  FOCE/FOCEI population gradient re-solves each subject's inner EBE loop instead
  of holding it fixed. `0` (default) keeps the cheap fixed-EBE gradient; `1`
  reconverges every gradient evaluation; `N` reconverges every `N`-th. The
  fixed-EBE gradient can stall `slsqp` above the derivative-free (`bobyqa`)
  optimum on ill-conditioned non-IOV fits; reconverging recovers the full
  surface at ~5-6x the per-gradient cost. IOV models always reconverge and
  ignore the setting. Requires a ferx-core build that includes the option.

- Multi-endpoint (per-CMT) residual error models for simultaneous PK/PD
  fitting. A single `[error_model]` block can now assign a distinct error
  model to each observed compartment, dispatched by the dataset `CMT` column:

  ```
  [error_model]
    CMT=2: DV ~ proportional(PROP_ERR_PK)
    CMT=3: DV ~ additive(ADD_ERR_PD)
  ```

  Both endpoints contribute to one joint FOCEI/GN likelihood. ODE models only;
  supported with FOCE/FOCEI, Gauss-Newton, and SAEM.
  `ferx_model_inspect()` reports the per-CMT residual structure. New bundled
  example: `ferx_example("emax_pkpd")`.

- `[scaling]` block in `.ferx` model files for unit conversion. Form A
  (`obs_scale = <number>`) divides every model prediction by a scalar before
  residuals are computed. Form B
  (`obs_scale = <expression>`) and Form C (`y = <expr>` for ODE readout)
  support parameter and state-variable expressions but require
  `gradient = fd` in `[fit_options]`. Per-compartment variants
  (`obs_scale[CMT=N] = ...`, `y[CMT=N] = ...`) are also supported.
  New bundled example: `ferx_example("warfarin_scaled")`.

- Steady-state dosing via `SS` and `II` columns in the NONMEM CSV. Set
  `SS = 1` on a dose row and supply the dosing interval `II` (same time
  units as TIME). The engine resolves steady-state initial conditions
  analytically for 1/2/3-cpt models and via pulse expansion for ODE models.
  `SS = 2` adds the steady-state concentration to the current compartment
  state (superposition). No model-file changes are required.
  New bundled example: `ferx_example("warfarin_ss")`.

- SAEM HMC proposals: pass `settings = list(n_leapfrog = <int>)` to
  `ferx_fit()` to use Hamiltonian Monte Carlo proposals in the SAEM E-step.
  New output field `fit$saem_n_subjects_hmc` reports the number of subjects
  that used HMC proposals; `NULL` for MH-only or non-SAEM fits.

- SAEM fully supports inter-occasion variability (IOV / kappa) models.
  New bundled example: `ferx_example("warfarin_iov_saem")`.

- New bundled example `ferx_example("transit_2cpt")`: two-compartment ODE
  model with 3-transit-compartment absorption and allometric scaling.

- `ferx_fit()` accepts `"imp"` as a chained method
  (e.g. `method = c("focei", "imp")` or `method = c("saem", "imp")`).
  The terminal IMP stage runs an importance-sampling estimate of the
  marginal `-2 log L`, exposed on `fit$importance_sampling` (a list with
  `minus2_log_likelihood`, `mc_standard_error`, `n_samples`,
  `proposal_df`, `ess_min`/`ess_median`, `kappa_treatment`, and
  parallel `low_ess_subject_ids`/`low_ess_subject_frac` vectors).
  `print(fit)` and `summary(fit)` render the new block. New
  IMP-specific settings keys are recognized by `ferx_fit(settings = ...)`:
  `imp_samples`, `imp_proposal_df`, `imp_seed`, `imp_low_ess_threshold`.
  Requires ferx-core with importance-sampling support merged
  (FeRx-NLME/ferx-core IMP PR).

- New `stagnation_guard` key recognized by `ferx_fit(settings = ...)`.
  Pass `settings = list(stagnation_guard = FALSE)` to disable the NLopt
  outer-loop stagnation guard so SLSQP / L-BFGS run to their own xtol /
  ftol or to `maxiter` instead of short-circuiting on a numerically-flat
  OFV plateau. Useful for debugging or for problems with very slow but
  real OFV improvements below the guard's 1e-3 threshold. Consumed by
  FOCE / FOCEI / GN-hybrid only. Requires ferx-core with PR
  FeRx-NLME/ferx-core#62 merged.

## Bug fixes

- SAEM no longer collapses the random-effect variances (Omega) on sparsely
  sampled data. Previously, with few observations per subject, the
  between-subject variability could shrink toward zero during the first
  iterations while the residual error absorbed it (tiny `omega`, inflated
  additive `sigma`). A burn-in now holds Omega fixed while the MH sampler warms
  up, tunable via `settings = list(omega_burnin = <int>)` (default 20; `0`
  restores the previous behaviour). Requires the matching ferx-core update that
  adds
  the SAEM Omega burn-in.

- SIR confidence intervals now work correctly for models with `FIX`-ed
  parameters. Previously, any fixed parameter caused the proposal covariance
  to be singular, and SIR returned "All SIR samples had invalid weights".
  Sampling is now restricted to the free-parameter subspace and fixed
  parameters are held at their estimated values throughout. Requires
  ferx-core >= 0.1.0 (commit 47b48b5, ferx-core#64).

- All output functions now display the declared variable name (`ETA_CL`,
  `EPS_PROP`) rather than wrapping it in `OMEGA()`/`SIGMA()`. Affected
  surfaces: `print(fit)` OMEGA section and shrinkage, `ferx_estimates()`,
  `ferx_cor_matrix()` (via `fit$cov_matrix` dimnames), `fit$omega`
  row/column names, `fit$sir_ci_omega`, `fit$sir_ci_sigma`, and
  `summary(fit)` shrinkage. When names are absent the fallback remains
  the conventional numbered form: `OMEGA(1,1)`, `SIGMA(1)`. (#19)

## New features

- IWRES autocorrelation diagnostic: `fit$dw_statistic` (pooled Durbin-Watson)
  and `fit$iwres_lag1_r` (pooled lag-1 Pearson r) are now returned by
  `ferx_fit()`. A `--- Diagnostics ---` block is printed by `print(fit)` when
  the values are available; an actionable `message()` is emitted when DW < 1.5
  or DW > 2.5. The new `check_diagnostics(fit)` function returns a structured
  list with an `$autocorrelation` data frame and a tidy `$shrinkage` data frame
  covering both ETA and EPS components. Both fields round-trip through
  `ferx_save`/`ferx_load`; old `.fitrx` files deserialize with `NA`. Requires
  ferx-core ≥ 0.1.0 (commit 5653ddae, ferx-core#20). (#6)

- SDE support via Extended Kalman Filter: models with a `[diffusion]` block
  in the `.ferx` file now run through the EKF likelihood. `fit$uses_sde` is
  `TRUE` for these fits; diffusion variance parameters appear in `fit$theta`
  as `DIFF_<STATE>` (e.g. `DIFF_CENTRAL`). Autodiff is automatically forced
  to finite differences for SDE models; SAEM is not supported and raises a
  hard error. Requires ferx-core ≥ 0.1.0 (commit 03332951).

- Lag time parameter (`lagtime=` on the structural_model line, NONMEM-
  style `alag=` accepted as an alias) is now supported in `.ferx`
  models. Delays the effective start of every dose record by the
  parameter's value; defaults to `0.0` when omitted so existing models
  are unaffected. Random effects on lag time work the same as on any
  other PK parameter (`LAGTIME = TVLAGTIME * exp(ETA_LAGTIME)` for
  log-normal, or the additive form covered in the
  `parameter-transforms` vignette). Pairs with ferx-core#12.

- `ferx_sir(fit)` — run SIR (Sampling Importance Resampling) as a
  standalone post-fit step, without having to set `sir = TRUE` at fit
  time. Useful for expensive fits where you want to add SIR-based
  uncertainty after the fact, or when working with a fit loaded via
  `ferx_load_fit()`. `ferx_fit()` now records `model_path` /
  `data_path` and SHA-256 `model_hash` / `data_hash` on the fit; the
  hashes round-trip through `.fitrx` save/load and `ferx_sir()`
  refuses to run when either file has changed since the fit.

- `ferx_simulate_with_uncertainty()` — simulate observations while
  propagating population parameter uncertainty in addition to the usual
  between-subject (eta) and residual (eps) variability. For each
  parameter set drawn from the uncertainty distribution
  (`method = "asymptotic"` uses `fit$cov_matrix`; `method = "sir"`
  reuses SIR resamples) the standard simulator runs `n_sim_per_draw`
  replicates. Output is a long data frame with a leading `DRAW` column
  so downstream code can compute uncertainty-aware prediction bands.
  Requires `covariance = TRUE` for asymptotic mode; SIR mode requires
  `sir = TRUE` and `sir_keep_samples = TRUE` (passed via `settings`)
  at fit time. `ferx_fit()` now also exposes `sir_resamples`,
  `sir_resamples_n`, and `sir_resamples_dim` for downstream consumers.
  Pairs with ferx-core#7.

- `ferx_simulate()` output now includes a leading `DRAW` column
  (always `1` for non-uncertainty paths) for forward compatibility with
  `ferx_simulate_with_uncertainty()`. Downstream code that uses
  `subset(sim, ...)` or column selection by name is unaffected.

- `ferx_fit()` now returns `$gradient_used` — the inner-loop gradient
  method the engine actually used (`"ad"`, `"fd"`, or `"N/A"`). When
  `gradient = "auto"` it shows which branch resolved at fit time. The raw
  engine labels are also exposed as
  `$gradient_method_inner` / `$gradient_method_outer`. `print()` shows
  both requested and used; `summary()` formats them as `auto
  (requested) -> ad (used)` (ferx-core#1).

## Breaking changes

- `ferx_fit()` no longer has dedicated `max_unconverged_frac` and
  `min_obs_for_convergence_check` arguments. These are estimation knobs and
  now flow through `settings`, like the other low-level fit options
  (#51):

  ```r
  # before
  ferx_fit(m, d, max_unconverged_frac = 0.1, min_obs_for_convergence_check = 2L)
  # after
  ferx_fit(m, d, settings = list(
    max_unconverged_frac = 0.1, min_obs_for_convergence_check = 2L
  ))
  ```

- `ferx_model()` argument order is now `ferx_model(data, model)` (data
  first). This enables the natural data-first pipe entry point
  `ex$data |> ferx_model(ex$model) |> ferx_fit()` (#81).

  Old-style positional calls (`ferx_model("pk.ferx")` or
  `ferx_model("pk.ferx", "data.csv")`) are detected by the `.ferx`
  extension on what is now the `data` argument and auto-corrected with a
  deprecation warning. The compatibility shim will be removed in a
  future release. Calls that pass `data` by name
  (`ferx_model("pk.ferx", data = "data.csv")`) keep working unchanged
  because R matches `data =` by name first and the remaining positional
  argument falls into the `model` slot.

## Bug fixes

- Bundled example `warfarin_additive_eta.ferx` used `tlag=TLAG` on its
  structural_model line. `tlag` was never a recognized PK parameter
  key in the engine, so the parser silently interpreted the value as
  the `cl=` parameter, overwriting the clearance value and producing
  incorrect fits. Updated to `lagtime=TLAG`. If you derived a local
  model from this example, change `tlag=` to `lagtime=` (or `alag=`).
  Pairs with ferx-core#12.

- `ferx_model_validate()` no longer flags `[initial_values]` as a missing
  required section. The block was removed from the engine in
  [ferx-core e5e934d](https://github.com/FeRx-NLME/ferx-core/commit/e5e934d)
  — theta / omega / sigma initial values are read from `[parameters]` and
  the parser silently ignores any leftover `[initial_values]` block. The
  R-side validator and `ferx_model_new()` templates hadn't been updated.
  Now: validator's `required_sections` drops `initial_values`, all five
  `ferx_model_new()` templates and every bundled `.ferx` example file
  emit the trimmed shape, and a regression test guards against the
  block creeping back into templates (#16).

- `ferx_set_section()` now applies copy-on-write when the underlying
  `ferx_model` points at a file inside the installed `ferx` package
  directory (e.g. a model returned by `ferx_example()`). The file is
  copied to `tempdir()` before editing and the returned `ferx_model`'s
  `$model` field is updated to the copy, preventing accidental
  modification of bundled examples. Plain-path callers are unaffected —
  passing a path string still edits in place (#80).

- `ferx_check_init()` now accepts a `ferx_model` as its first argument
  (in addition to a plain path), so it can be placed directly in a pipe:
  `ex$data |> ferx_model(ex$model) |> ferx_check_init()`. When a
  `ferx_model` is supplied and `data` is not, the data path on the
  object is used (#79).

## Documentation

- New vignette *"Editing ferx model files programmatically"* covering
  `ferx_model_new()`, `ferx_model_section()`, and `ferx_model_set_section()`:
  skeleton creation, section inspection, read-modify-write patterns, a
  console-only fit workflow, and overwrite-guard behaviour.

# ferx 0.1.2

## New features

- New `ferx_model_validate(path)` checks a `.ferx` file for syntax errors and
  missing required sections without running the optimizer. Prints a section
  presence report and returns `TRUE`/`FALSE` invisibly. Required sections are
  `[parameters]`, `[individual_parameters]`, `[structural_model]`,
  `[error_model]`, and `[initial_values]`; `[odes]` and `[fit_options]` are
  optional.

- `ferx_fit()` now returns `$eigenvalues` (sorted descending) and
  `$condition_number` (ratio of largest to smallest eigenvalue) for the
  covariance correlation matrix. Both are `NULL` when the covariance step was
  not run or failed. `condition_number = Inf` signals a non-positive eigenvalue.
  A warning is appended when `condition_number > 1000`. The condition number is
  shown on the `Covariance:` line in `print()` and `summary()` output.

- `ferx_model_inspect(path)` parses a `.ferx` file without fitting and prints
  a compact structural summary (model type, IIV, IOV, residual error). Pass a
  `ferx_fit` object instead of a path to inspect the structure post-fit without
  re-supplying the file.

- `ferx_fit()` now attaches `$model_structure` to every result: a named list
  with fields `theta_names`, `model_type`, `iiv`, `iov`, and `residual`.
  The same summary is shown in `print()` and `summary()` output.

- `ferx_model_section(path, section)` — extract and print the body of a named
  section from a `.ferx` model file; returns lines invisibly for scripted use.

- `ferx_model_set_section(path, section, lines)` — replace the body of a named
  section in-place; the write complement to `ferx_model_section()`.

## Documentation

- New vignette **"Model workflow: inspect, edit, fit"** (`vignette("model-workflow", package = "ferx")`)
  demonstrates the pre-fit inspection workflow: `ferx_model_inspect()` before
  `ferx_fit()` to catch structural mistakes cheaply, and re-inspecting the
  fitted result via `ferx_model_inspect(fit)` (closes #57).

## Changes to existing functions

- `ferx_fit()` now returns `$sigma_names` and `$sigma_types` (parallel to
  `$sigma`), and `print()` displays each sigma with its declared name, the
  derived variance (`sigma^2`), and — for proportional components — the
  CV% (`sigma * 100`). Sigma is on the standard-deviation scale for both
  proportional and additive components, matching the new YAML output added
  in ferx-core#57. Closes #59.

- `result$model_structure` is now sourced from the Rust engine (built from the
  parsed `CompiledModel`) instead of an R-side regex re-parse of the `.ferx`
  file (closes ferx-core#49). The shape is unchanged — `theta_names`,
  `model_type`, `iiv`, `iov`, `residual` — so `ferx_model_inspect()` callers
  see the same fields. `model_type` now distinguishes IV bolus from infusion
  (e.g. `"1-cpt IV infusion"`) and adds 3-cpt variants; the pre-fit
  `ferx_model_inspect(path)` parser was updated to the same label set so both
  the file-based and fit-based inspection paths report identical strings.

- `ferx_model_edit()` gains `overwrite = FALSE`. Previously the function
  silently skipped the file copy when the destination already existed; it now
  errors with a clear message. Callers that relied on the silent-skip must add
  `overwrite = TRUE`.

- `ferx_model_new()` gains `print = FALSE`. When `print = TRUE` the skeleton
  is printed to the console without writing any file or opening an editor;
  `path` becomes optional in that mode. Five templates are available:
  `"1cpt_oral"` (default), `"1cpt_iv"`, `"2cpt_oral"`, `"2cpt_iv"`, `"ode"`.

## Bug fixes

- `print.ferx_fit()` now uses the exact coefficient of variation formula for
  `EXP(OMEGA)` log-normal parameters: `sqrt(exp(omega) - 1) * 100` instead of
  the approximation `sqrt(omega) * 100` (doi:10.1002/psp4.12507). Applied only
  when `eta_param_types == "log_normal"` (defaults to log-normal when the field
  is absent). Display for logit, additive, and custom ETA types is deferred to
  #53.

- `ferx_model_section()`: fixed a descending-index bug where an empty section
  body (header immediately followed by another header) returned lines in reverse
  instead of `character(0)`.

- `ferx_model_set_section()`: fixed a last-section splice bug where
  `seq.int(end+1, length)` produced a descending sequence and appended `NA`
  plus a duplicate line when replacing the last section in a file.

- `ferx_estimates()`: `estimate_natural` is now `NA` when SE is unavailable,
  matching the documented contract that all natural-scale columns are `NA`
  when the covariance step was not run. Previously the back-transform was
  always populated for `log` and `logit` thetas regardless of SE.

- `.ferx_model_type()` (used by `ferx_model_inspect()`): now returns
  `"X-cpt IV infusion"` for `*_infusion` PK models, matching the label the
  Rust engine attaches post-fit. Previously the pre-fit label dropped the
  `IV` token.

- `print.ferx_fit()`: the logit-ETA `+/-1SD` summary line is now ASCII; the
  previous `±` rendered as `<U+00B1>` under non-UTF-8 locales.
