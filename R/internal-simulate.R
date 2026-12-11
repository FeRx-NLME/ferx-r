# Internal: pull theta/omega/sigma/omega_iov out of a ferx_fit result for FFI.
# Flattens the matrices row-major for the Rust side.
validate_fit_for_params <- function(fit) {
  if (!is.list(fit) || is.null(fit$theta) || is.null(fit$omega) || is.null(fit$sigma)) {
    stop("`fit` must be a ferx_fit result with theta, omega, and sigma components.")
  }
  theta <- as.numeric(fit$theta)
  sigma <- as.numeric(fit$sigma)
  omega <- fit$omega
  if (!is.matrix(omega) || nrow(omega) != ncol(omega)) {
    stop("`fit$omega` must be a square matrix.")
  }
  c(list(
    theta = theta,
    omega_flat = as.numeric(t(omega)),  # row-major
    omega_dim = as.integer(nrow(omega)),
    sigma = sigma
  ), .ferx_omega_iov_args(fit), list(
    # Fitted `block_sigma` residual correlations with their sigma pairs. A
    # plain (non-FIX) block estimates rho, so passing them is what keeps the
    # engine from rebuilding this fit at the model file's declared correlation.
    # The engine matches each row on its pair, not its position (#486). Empty
    # when the fit carries none: the engine accepts that only when every
    # correlation is FIX, and refuses an estimated one (#480).
    residual_rho = .ferx_residual_rho_vec(fit),
    residual_rho_pairs = .ferx_residual_rho_pairs(fit),
    # A [mixture] fit's fitted per-class Omega/Sigma override values
    # (numeric(0) when none). The engine rebuilds every class from the fitted
    # base Omega/Sigma plus these; without them a from-fit simulation drew each
    # class at the model file's values (#672).
    mixture_overrides = as.numeric(fit$mixture_overrides %||% numeric()),
    # The optimizer's packed estimate (numeric(0) when none). The engine reads
    # it only for a [mixture] fit that records no `mixture_overrides` (a
    # .fitrx saved before #655), whose override values it holds - as
    # ferx_sir() / ferx_covariance() read it from the bytes (#675).
    packed_estimate = as.numeric(fit$packed_estimate %||% numeric()),
    # The IOV occasion rule the fit derived its occasions with, so a rule
    # passed only through `ferx_fit(settings = )` reaches predict / simulate /
    # npde, as it reaches ferx_sir() / ferx_covariance() (#512, #523). "" for a
    # fit that records none: the engine then takes the model file's.
    iov_occasion = as.character(fit$iov_occasion %||% "")
  ), .ferx_fit_binding_args(fit))
}

# Fitted IOV (kappa) covariance, flattened row-major for the FFI. A `kappa` model
# needs it downstream: the engine draws (simulate) or conditions on (predict /
# npde) one kappa vector per occasion from it, and dropping it panicked
# ferx-core's simulate path (#1019), and the engine would rebuild the SIR and
# covariance skeletons at the model file's *initial* kappa without it, so the
# glue refuses a kappa fit that lacks it (#465, #473). NULL for a non-IOV fit,
# which maps to an empty vector + dim 0 ("no IOV") on the Rust side. The one
# source of these two arguments for every from-fit entry point.
.ferx_omega_iov_args <- function(fit) {
  omega_iov <- fit$omega_iov
  if (!is.null(omega_iov) &&
      (!is.matrix(omega_iov) || nrow(omega_iov) != ncol(omega_iov))) {
    stop("`fit$omega_iov` must be a square matrix (or NULL for a model without IOV).")
  }
  list(
    omega_iov_flat = if (is.null(omega_iov)) numeric(0) else as.numeric(t(omega_iov)),
    omega_iov_dim = if (is.null(omega_iov)) 0L else as.integer(nrow(omega_iov))
  )
}

# The data-derived bindings the fit was made with, as the one `fit_bindings`
# list the glue decodes into core's `DataBindings` (#412): the theta level-block
# layout (`fit$theta_levels`, #370) and the `[covariate_model]` statistics
# (`fit$covariate_stats`), flattened column by column. Both halves travel
# together so neither can be dropped on its way to the engine. Empty for a
# model that declares nothing data-derived - and for a fit that predates a
# field, which the engine refuses on a model that needs it. The one source of
# this argument for every from-fit entry point (predict / simulate / npde via
# `validate_fit_for_params()`, `ferx_sir()`, `ferx_covariance()`), so the
# paths cannot drift apart.
#
# A fit loaded from a bundle whose level layout the engine could not make
# (`fit$unavailable_theta_levels`, #531) is refused here, with the reason
# `ferx_load_fit()` warned about, rather than reaching the engine with no
# layout and being told it was saved before ferx recorded one.
.ferx_fit_binding_args <- function(fit) {
  .ferx_refuse_unavailable_levels(fit)
  tl <- fit$theta_levels
  cs <- fit$covariate_stats
  list(fit_bindings = list(
    level_block = as.character(tl$block),
    level_index = as.integer(tl$index),
    level_label = as.character(tl$label),
    level_group = as.integer(tl$group),
    level_contrast = as.character(tl$contrast),
    # The blocks the fit solved for rather than searched (ferx-core #1065);
    # the glue sets them on the SIR / covariance skeleton and its level rows.
    profiled_blocks = as.character(fit$profiled_blocks %||% character(0)),
    # The profiled levels the fit held on their bound (ferx-core #2112), by
    # name: the glue gives them no level `se` and sets them on the skeleton.
    profiled_levels_at_bound = as.character(fit$profiled_levels_at_bound %||% character(0)),
    # Every coordinate the step held (ferx-core #2797), as `fit$held_at_bound`'s
    # columns: the glue gives them to the uncertainty draws, which keep each on
    # its value (#737 review, finding 3).
    held_parameter = as.character(fit$held_at_bound$parameter),
    held_kind = as.character(fit$held_at_bound$kind),
    held_index = as.integer(fit$held_at_bound$index),
    held_reason = as.character(fit$held_at_bound$reason),
    # A `[mixture]` per-class override's class (ferx-core #2809), NA for a
    # base parameter; a fit object made before the column has only base rows.
    held_class = as.integer(fit$held_at_bound$class %||%
      rep(NA_integer_, length(fit$held_at_bound$parameter))),
    stat_covariate = as.character(cs$covariate),
    stat_median = as.numeric(cs$median),
    stat_mean = as.numeric(cs$mean),
    stat_min = as.numeric(cs$min),
    stat_max = as.numeric(cs$max),
    stat_mode = as.numeric(cs$mode),
    stat_levels = lapply(cs$levels, as.numeric)
  ))
}

# Refuse a fit whose level layout `ferx_load_fit()` could not make (#531), with
# the reason it warned about. Called by `.ferx_fit_binding_args()`, and first
# thing by `ferx_sir()` / `ferx_covariance()`, whose model-file checks would
# otherwise refuse a bundle without a model file for that reason instead.
.ferx_refuse_unavailable_levels <- function(fit) {
  why <- fit$unavailable_theta_levels
  if (is.null(why)) return(invisible())
  code <- why$code %||% NA_character_
  stop(errorCondition(
    paste0(
      "this fit has no theta level layout (fit$theta_levels): ",
      "ferx_load_fit() could not lay the bundle's level bindings out on its ",
      "model file. ", .ferx_levels_unavailable_reason(why),
      " Load the bundle with a ferx whose engine accepts its model, or ",
      "refit with ferx_fit()."
    ),
    class = c("ferx_levels_unavailable_error",
              if (!is.na(code)) "ferx_engine_error"),
    code = code, call = NULL
  ))
}

# The one wording of why a loaded fit has no level layout (#531), shared by the
# load warning and the from-fit refusal so the two name the same cause. A coded
# message already ends in `[CODE]` (`.ferx_engine_message()`).
.ferx_levels_unavailable_reason <- function(why) {
  code <- why$code %||% NA_character_
  paste0(
    if (is.na(code)) "Engine (no diagnostic code): " else "Engine: ",
    why$message
  )
}

# The fit's subject IDs, verbatim and in fit order, for the skeleton FitResult
# that `ferx_sir()` / `ferx_covariance()` hand the engine, which checks them by
# position against the population it re-reads from the data (#468). Read from
# `fit$ebe_etas` - the rows the EBE matrix is built from, so the two agree by
# construction - and, on a fit without random effects (no EBE rows), from
# `fit$subject_ids`, which the engine fills for every fit (#550). A fit made
# before that field falls back to `fit$individual_estimates`, then to one ID
# per `fit$sdtab` subject block. That last one is the engine's number for the
# ID (a text ID becomes its position) and misses a subject without
# observations, so it is right only for numeric IDs; the engine's own check
# refuses it otherwise, and `.ferx_sdtab_ids_hint()` says why (#555).
.ferx_fit_subject_ids <- function(fit, caller) {
  .ferx_fit_subject_id_set(fit, caller)$ids
}

# `.ferx_fit_subject_ids()` with the field the IDs were read from (`source`,
# e.g. "fit$sdtab$ID"), for a caller whose refusal depends on it (#555).
.ferx_fit_subject_id_set <- function(fit, caller) {
  ids <- NULL
  source <- NULL
  if (!is.null(fit$ebe_etas) && nrow(fit$ebe_etas) > 0L) {
    # EBE rows are what the warm-start is built from, so their IDs are the only
    # ones known to be in the same order; never borrow another table's.
    if (is.null(fit$ebe_etas$ID)) {
      stop(
        caller, ": fit$ebe_etas has no ID column, so its rows cannot be ",
        "matched to the data's subjects.",
        call. = FALSE
      )
    }
    ids <- fit$ebe_etas$ID
    source <- "fit$ebe_etas$ID"
  } else if (length(fit$subject_ids) > 0L) {
    ids <- fit$subject_ids
    source <- "fit$subject_ids"
  } else if (length(fit$individual_estimates$ID) > 0L) {
    ids <- fit$individual_estimates$ID
    source <- "fit$individual_estimates$ID"
  } else if (length(fit$sdtab$ID) > 0L) {
    first <- !duplicated(.ferx_subject_index(fit$sdtab$ID))
    ids <- fit$sdtab$ID[first]
    # A fit made before #786 holds the engine's number here; one since, the
    # subject's text, taken as it is.
    if (is.numeric(ids)) {
      ids <- vapply(ids, format, character(1),
                    scientific = FALSE, digits = 15L, trim = TRUE,
                    USE.NAMES = FALSE)
    }
    source <- "fit$sdtab$ID"
  }
  if (is.null(ids)) {
    stop(
      caller, ": the fit carries no subject IDs (none of fit$ebe_etas$ID, ",
      "fit$subject_ids, fit$individual_estimates$ID or fit$sdtab$ID), so it ",
      "cannot be matched to the data. A fit from ferx_fit() in this ",
      "version carries fit$subject_ids.",
      call. = FALSE
    )
  }
  n_na <- sum(is.na(ids))
  if (n_na > 0L) {
    stop(
      caller, ": ", n_na, " of the ", length(ids), " subject IDs in ", source,
      " are NA. The IDs are matched to the data subject by subject, so every ",
      "one must be present.",
      call. = FALSE
    )
  }
  list(ids = as.character(ids), source = source)
}

# The fit's reader settings and population fingerprint (#462), as the JSON
# strings the glue reads back; "" for a fit that records neither. The one
# source of these arguments for `ferx_sir()` and `ferx_covariance()`;
# `ferx_calc_npde()` passes the settings alone (the engine cannot verify a
# fingerprint outside its own post-hoc steps).
.ferx_fit_reader_args <- function(fit) {
  list(
    reader_settings = as.character(fit$reader_settings %||% ""),
    population_fingerprint = as.character(fit$population_fingerprint %||% "")
  )
}

# The `selection` argument of a from-fit reader (#793), checked: "all" (the
# default, every record in `data`) or "fit" (the data as the fit read it),
# which needs a fit to read them as.
.ferx_selection_arg <- function(selection, fit, caller) {
  selection <- match.arg(selection, c("all", "fit"))
  if (identical(selection, "fit") && is.null(fit)) {
    stop(caller, ": selection = \"fit\" needs `fit`: it reads the data as ",
         "that fit read them.", call. = FALSE)
  }
  selection
}

# How a from-fit step reads its data (#793), the `fit_reading` list every
# from-fit glue entry point takes. Under `selection = "all"` the step reads
# every record in `data`, as it always has, and nothing else is read from the
# fit. Under "fit" it reads them as the fit read them: `fit$reader_settings`
# replayed (whole on the fit's own model file, the selection alone on another;
# `model_is_fits`), with the fit's missing-DV skip, and, when the model and
# data are the fit's own, checked against `fit$population_fingerprint`
# (ferx-core #1814): a data file edited since the fit is refused with
# E_POPULATION_MISMATCH. A fit that records no reader settings is refused when
# it was read with settings its model file does not state
# (`.ferx_refuse_unrecorded_selection()`); `remedy` is the caller's way out.
# Under either selection the list carries `fit$scoring_settings`, whose ODE
# settings the step integrates at (#853): the `ode_abstol` ferx-core scaled
# to the fit's data and any `ferx_fit(settings =)` tolerance, which the model
# file does not state. NULL, a fit that records none, keeps the file's, as
# ferx_covariance() and ferx_sir() keep it on such a fit, an explicit
# argument included: that goes to the engine as an option, not into a
# synthesised default record (`.ferx_fit_record_args()`, ferx-core #3579).
#
# `model_path` / `data_path` are the files the step reads; `model` / `data`
# the caller's overrides, NULL when the step reads the fit's own. An override
# naming the fit's file is still the fit's own; so is a model file whose bytes
# hash to the fit's `model_hash` (the engine's SHA-256), such as the original
# of a fit `ferx_load_fit()` staged elsewhere (#797 review 1), and a frame
# whose CSV text is the fit's `data_source` (#419). Another data file is
# another file even with the fit's bytes (#530): `ferx_load_fit()` keeps the
# fit's data path when the file is still there.
.ferx_fit_reading <- function(fit, selection, caller, remedy,
                              model_path, data_path,
                              model = NULL, data = NULL) {
  if (identical(selection, "all")) {
    return(list(fit_rows = FALSE, reader_settings = "", model_is_fits = FALSE,
                population_fingerprint = "",
                scoring_settings = fit$scoring_settings))
  }
  # A `model =` override keeps its own reader settings and has no recorded
  # hash; only the fit's selection is replayed on it (#526 review 3, 4).
  model_is_fits <- is.null(model) ||
    identical(normalizePath(model, mustWork = FALSE),
              normalizePath(fit$model_path %||% "", mustWork = FALSE)) ||
    .ferx_file_has_hash(model, fit$model_hash)
  data_is_fits <- is.null(data) ||
    identical(normalizePath(data, mustWork = FALSE),
              normalizePath(fit$data_path %||% "", mustWork = FALSE)) ||
    (!is.null(fit$data_source) && file.exists(data) &&
       identical(.ferx_read_data_text(data), fit$data_source))
  # Another model or data file is not the fit's population by construction,
  # so only the fit's own are checked against its fingerprint.
  reader_args <- .ferx_fit_reader_args(fit)
  fingerprint <- if (model_is_fits && data_is_fits) {
    reader_args$population_fingerprint
  } else {
    ""
  }
  .ferx_refuse_unrecorded_selection(
    fit, caller, remedy,
    model_path = model_path,
    model_hash = if (model_is_fits) fit$model_hash else "",
    data = data,
    data_path = data_path,
    fingerprint = fingerprint
  )
  list(fit_rows = TRUE, reader_settings = reader_args$reader_settings,
       model_is_fits = model_is_fits, population_fingerprint = fingerprint,
       scoring_settings = fit$scoring_settings)
}

# TRUE when the file at `path` hashes to `hash` (a fit's `model_hash`, the
# engine's SHA-256 of the bytes it read); FALSE for a fit that records no
# hash or a file that is not there.
.ferx_file_has_hash <- function(path, hash) {
  hash <- .ferx_hash_arg(hash)
  if (length(hash) != 1L || !nzchar(hash) || !file.exists(path)) return(FALSE)
  identical(ferx_rust_sha256_raw(.fitrx_read_bytes(path)), tolower(hash))
}

# How the fit was scored (#511, #472): `fit$scoring_settings` and
# `fit$sir_settings` (the record lists, NULL when the fit carries none),
# `fit$packed_estimate` and a [mixture] fit's `fit$mixture_overrides`
# (ferx-core #1765; numeric(0) when none). The glue puts them on the
# skeleton both `ferx_sir()` and `ferx_covariance()` build, so with no
# arguments those steps score what the fit scored.
#
# `scoring` / `sir` are the caller's explicit arguments, named as the record
# names them. On a fit with a record they are written into it, never passed
# as engine options: the engine takes a recorded value wherever an option
# equals its default, so an explicit default passed as an option would lose
# to the record. A fit with no scoring record gets the SIR record's scoring
# half, which `run_covariance` falls back to (a bundle written between
# ferx-core #1758 and #426 carries only that), and a fit with no SIR record
# the default SIR record scored under the fit's stage record. A fit with
# neither record has nothing to edit: its arguments go to the engine as
# options (`engine_options`, `[fit_options]` keys), which no record can
# override (ferx-core #3579). A record written for it instead would be the
# engine's default record, and the default `ode_abstol` a record carries
# overrides the model file's. With no explicit argument a fit keeps what it
# has, and a fit with no record runs as it always did.
.ferx_fit_record_args <- function(fit, scoring = list(), sir = list()) {
  engine_options <- list()
  edit <- function(record, fallback, values, option_prefix) {
    if (length(values) == 0L) return(record)
    record <- record %||% fallback
    if (is.null(record)) {
      names(values) <- paste0(option_prefix, names(values))
      engine_options <<- c(engine_options, values)
      return(NULL)
    }
    record[names(values)] <- values
    record
  }
  # A fit with no SIR record gets one whose scoring half is the fit's own
  # stage record: `run_sir` scores under the SIR record's scoring half before
  # `fit$scoring_settings`, so the engine default there would re-score the
  # draws under settings the fit did not run - its inner budget, and the
  # covariate-NN penalty strengths (ferx-core #1352) - where ferx_sir(fit)
  # with no argument scores them under the stage's.
  sir_fallback <- NULL
  if (is.null(fit$sir_settings) && !is.null(fit$scoring_settings)) {
    sir_fallback <- .ferx_default_settings("sir_settings")
    sir_fallback$scoring <- fit$scoring_settings
  }
  scoring_settings <- edit(fit$scoring_settings, fit$sir_settings$scoring,
                           scoring, "")
  sir_settings <- edit(fit$sir_settings, sir_fallback, sir, "sir_")
  list(
    scoring_settings = scoring_settings,
    sir_settings = sir_settings,
    engine_options = .ferx_settings_to_strings(engine_options),
    packed_estimate = as.numeric(fit$packed_estimate %||% numeric()),
    # A [mixture] fit's fitted per-class Omega/Sigma overrides (numeric(0)
    # when none), which the engine reads ahead of `packed_estimate`: an SAEM
    # mixture fit carries no packed estimate (ferx-core #1765).
    mixture_overrides = as.numeric(fit$mixture_overrides %||% numeric()),
    # The LOQ method the fit scored ("drop" / "m3"), which the post-hoc steps
    # score too (ferx-core #1824); "" leaves the model file's.
    bloq_method = .ferx_fit_bloq_label(fit)
  )
}

.ferx_fit_bloq_label <- function(fit) {
  label <- fit$bloq_method_label
  if (is.character(label) && length(label) == 1L && !is.na(label)) label else ""
}

# The engine's default `scoring_settings` / `sir_settings` record: the
# settings of a run that changed nothing (ferx-core `ScoringSettings::default()`
# / `SirSettings::default()`), in the fit's layout.
.ferx_default_settings <- function(kind) {
  ferx_rust_settings_record(kind, NULL, "", "")
}

# Refuse a post-hoc step on a fit that records no reader settings when it was
# read with settings its model file does not state (#462 / #416).
#
# A fit made before `fit$reader_settings` existed is re-read with the model
# file's reader settings only, so a selection passed through `ferx_fit(ignore =,
# accept =, ignore_ids =)`, or an `iov_column` passed through `settings =`,
# would be silently lost and the step would score other data than the fit.
# `fit$exclusions` names every clause that removed a row and
# `fit$call_settings` the call's `iov_column`; the glue subtracts what the
# model file states, labelled through the engine's own parse. A fit with no
# record of either shows nothing to check and runs as before.
#
# `model_path` / `model_hash` are the file the step reads and the hash it must
# have: the fit's own (`fit$model_path`, `fit$model_hash`), or a `model =`
# override with no hash to check. The glue reads that file once and refuses an
# edited, unreadable or unparseable one with core's own text, so the comparison
# is never made against the wrong file - `ferx_calc_npde()` has no hash check of
# its own to say so (#526 review 1). `data` names a `data =` override, which
# cannot be checked against the fit's selection from here. `remedy` is the entry
# point's own way to get the step from a fresh fit.
#
# A clause is credited to the first one that matches its row, so a clause the
# file does not state can be named although it removed nothing the file would
# not (#530). When the step reads the fit's own model and data, `data_path` and
# `fingerprint` (the fit's `population_fingerprint`) let the glue read the data
# the way the step will and compare it with the fit's population: the same
# population runs. A fit that records neither field has nothing to compare
# against, and its named clauses are refused as before.
#
# Every fit ferx writes today records its reader settings, so this guard is
# reached only by a fit whose bytes leave them out (a bundle written by another
# writer, or a hand edit): a `.fitrx` older than format version 2 does not load
# at all, and an engine-written one carries `reader_settings`, the fingerprint
# and `exclusions` like an R one (ferx-core #2695).
.ferx_refuse_unrecorded_selection <- function(fit, caller, remedy,
                                              model_path = fit$model_path,
                                              model_hash = fit$model_hash,
                                              data = NULL,
                                              data_path = .ferx_fit_data_path(fit),
                                              fingerprint = fit$population_fingerprint) {
  if (!is.null(fit$reader_settings)) {
    return(invisible(NULL))
  }
  fired_ignore <- as.character(fit$exclusions$fired_ignore %||% character())
  fired_accept <- as.character(fit$exclusions$fired_accept %||% character())
  call_iov <- fit$call_settings$iov_column
  call_iov <- if (is.character(call_iov) && length(call_iov) == 1L && !is.na(call_iov)) {
    call_iov
  } else {
    ""
  }
  if (length(fired_ignore) + length(fired_accept) == 0L && !nzchar(call_iov)) {
    return(invisible(NULL))
  }
  if (is.null(model_path) || is.na(model_path) || !nzchar(model_path)) {
    return(invisible(NULL))
  }
  model_path <- normalizePath(model_path, mustWork = FALSE)
  one_string <- function(x) {
    if (is.character(x) && length(x) == 1L && !is.na(x)) x else ""
  }
  fingerprint <- one_string(fingerprint)
  data_path <- one_string(data_path)
  if (nzchar(data_path)) data_path <- normalizePath(data_path, mustWork = FALSE)
  unstated <- .ferx_engine_call(
    ferx_rust_unstated_selection(
      entry_point = caller,
      model_path = model_path,
      model_hash = .ferx_hash_arg(model_hash),
      fired_ignore = fired_ignore,
      fired_accept = fired_accept,
      call_iov_column = call_iov,
      data_path = if (nzchar(fingerprint)) data_path else "",
      population_fingerprint = fingerprint,
      # Bound onto the re-read data before the comparison: a level-block fit's
      # fingerprint holds the level index columns binding writes (#530 review 1).
      fit_bindings = if (nzchar(fingerprint)) {
        .ferx_fit_binding_args(fit)$fit_bindings
      } else {
        list()
      }
    ),
    model_path, data %||% fit$data_path
  )
  if (length(unstated) == 0L) {
    return(invisible(NULL))
  }
  subject_prefix <- "ignore_subjects: "
  iov_prefix <- "iov_column: "
  is_subject <- startsWith(unstated, subject_prefix)
  is_iov <- startsWith(unstated, iov_prefix)
  is_clause <- !is_subject & !is_iov
  parts <- character()
  if (any(is_clause)) {
    parts <- c(parts, paste0("`", unstated[is_clause], "`"))
  }
  if (any(is_subject)) {
    ids <- substring(unstated[is_subject], nchar(subject_prefix) + 1L)
    parts <- c(parts, paste0(
      "subject(s) ", paste(ids, collapse = ", "),
      " (from `ignore_ids` / `ignore_subjects`)"
    ))
  }
  if (any(is_iov)) {
    col <- substring(unstated[is_iov], nchar(iov_prefix) + 1L)
    parts <- c(parts, paste0("`settings = list(iov_column = \"", col, "\")`"))
  }
  data_note <- if (!is.null(data)) {
    paste0(
      " `data = \"", data, "\"` cannot be checked against the fit's selection ",
      "from here either."
    )
  } else {
    ""
  }
  stop(
    caller, ": this fit predates the record of the data selection it was ",
    "read with, and it was read with reader settings its model file does not ",
    "state: ", paste(parts, collapse = "; "), ". Re-reading the data with the ",
    "model file's settings only would not reproduce the data the fit was ",
    "scored on.", data_note, " ", remedy,
    call. = FALSE
  )
}

# The one constructor of `fit$theta_levels` (#370), shared by `ferx_fit()` and
# `ferx_load_fit()` so a fresh fit and a reloaded one are `identical()`. Takes
# the columns as plain vectors; a NULL column reads as zero rows. `value` (#430)
# is the engine's fitted value per level; NULL there on a non-empty table (a
# bundle saved before ferx recorded it) reads as NA, unknown, never 0. `se`,
# `sir_lo` and `sir_hi` (#528) are the engine's uncertainty per level, NULL
# read as NA the same way.
.ferx_theta_levels_frame <- function(block = NULL, index = NULL, label = NULL,
                                     group = NULL, contrast = NULL,
                                     theta_name = NULL, value = NULL,
                                     se = NULL, sir_lo = NULL, sir_hi = NULL,
                                     profiled = NULL) {
  na <- function(x) if (is.null(x)) rep(NA_real_, length(block)) else x
  # `profiled` (ferx-core #1065) is last in the signature, so the positional
  # callers above stay as they are, but sits beside `contrast` in the frame: it
  # is a property of the block. Absent means no level was profiled, which every
  # fit made before the profile solve is.
  if (is.null(profiled)) profiled <- rep(FALSE, length(block))
  data.frame(
    block = as.character(block),
    index = as.integer(index),
    label = as.character(label),
    group = as.integer(group),
    contrast = as.character(contrast),
    profiled = as.logical(profiled),
    theta_name = as.character(theta_name),
    value = as.numeric(na(value)),
    se = as.numeric(na(se)),
    sir_lo = as.numeric(na(sir_lo)),
    sir_hi = as.numeric(na(sir_hi)),
    stringsAsFactors = FALSE
  )
}

# The one constructor of `fit$covariate_stats` (#412), shared by `ferx_fit()`
# and `ferx_load_fit()` so a fresh fit and a reloaded one are `identical()`:
# one row per covariate a `[covariate_model]` relation reads, with the
# statistics the fit's symbolic centres resolved against, and `levels` a list
# column of the distinct values (`levels = auto`). A NULL column reads as zero
# rows.
.ferx_covariate_stats_frame <- function(covariate = NULL, median = NULL,
                                        mean = NULL, min = NULL, max = NULL,
                                        mode = NULL, levels = NULL) {
  out <- data.frame(
    covariate = as.character(covariate),
    median = as.numeric(median),
    mean = as.numeric(mean),
    min = as.numeric(min),
    max = as.numeric(max),
    mode = as.numeric(mode),
    stringsAsFactors = FALSE
  )
  out$levels <- lapply(unname(as.list(levels)), as.numeric)
  out
}

# The fitted residual correlations as a bare numeric vector for the FFI.
# Reads the tidy frame ferx_fit() builds, and stays empty when the fit carries
# none (NULL or zero rows). The engine decides what empty means, because only it
# has the model's FIX flags: declared values when every correlation is FIX, a
# refusal naming the estimated ones otherwise (#480).
.ferx_residual_rho_vec <- function(fit) {
  rc <- fit$residual_correlations
  if (is.data.frame(rc) && nrow(rc) > 0L) return(as.numeric(rc$rho))
  numeric(0)
}

# The 1-based (sigma_i, sigma_j) pair of each entry of
# .ferx_residual_rho_vec(), flattened i1, j1, i2, j2, ... for the FFI. The
# engine matches every rho to the model's correlation on this pair rather than
# by row position, so a reordered frame keeps each block at its own rho (#486).
# A frame without the two columns sends no pairs, which the engine refuses.
.ferx_residual_rho_pairs <- function(fit) {
  rc <- fit$residual_correlations
  if (!is.data.frame(rc) || nrow(rc) == 0L) return(integer(0))
  if (is.null(rc$sigma_i) || is.null(rc$sigma_j)) return(integer(0))
  i <- suppressWarnings(as.integer(rc$sigma_i))
  j <- suppressWarnings(as.integer(rc$sigma_j))
  as.vector(rbind(i, j))
}

# The prior half of a fit's objective, for the FFI.
#
# `fit$ofv` is the *penalized* total once the model declares a `prior(...)`
# (ferx-core #254). Both the SIR and the standalone covariance binding rebuild a
# skeleton FitResult from the primitives flattened out of the fit, and SIR takes
# its reference objective as `ofv - ofv_prior` - so handing it a penalized `ofv`
# with a zero prior half counts the penalty twice (ferx-r #366).
#
# Returns 0 for an unpriored fit, and for one that predates the field (an older
# .fitrx bundle), which is the truth in both cases: no prior was applied, so
# `ofv` is already the data half.
.ferx_ofv_prior <- function(fit) {
  v <- suppressWarnings(as.numeric(fit$ofv_prior %||% 0))
  if (length(v) != 1L || !is.finite(v)) 0 else v
}
