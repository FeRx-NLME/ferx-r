# Without a fit, the simulate / predict / VPC entry points read the records the
# model file's own `[data_selection]` keeps, doses included, as ferx_fit() does
# (#905). They used to read every record in `data`.
#
# The oracle, besides the fit's own rows, is the same call on the model without
# the block and on data filtered by hand: the two must agree bit for bit, seed
# included.

nfs_quiet <- function(expr) suppressWarnings(expr)

# `model` with a `[data_selection]` block of `lines` appended.
nfs_with_block <- function(model, lines, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".ferx", .local_envir = env)
  writeLines(c(readLines(model), "", "[data_selection]", paste0("  ", lines)), path)
  path
}

nfs_write <- function(rows, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".csv", .local_envir = env)
  utils::write.csv(rows, path, row.names = FALSE, quote = FALSE, na = ".")
  path
}

# A result without its data-reader warnings, which quote the records read, and
# without what names the files it came from (ferx-core #948).
nfs_bare <- function(x) {
  attr(x, "simulation_warnings") <- NULL
  attr(x, "verification") <- attr(x, "resolved_spec") <- NULL
  x
}

# `res`, a run on the rows `keep` of a data file, with `ROW` (the record number
# in the file read) counted in the whole file.
nfs_whole_file_row <- function(res, keep) {
  if (!is.null(res$ROW)) res$ROW <- which(keep)[res$ROW]
  res
}

# A one-compartment ODE model with a controller, and three subjects with a base
# dose each, observed out to 48 h.
.nfs_adaptive_model <- function(env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".ferx", .local_envir = env)
  writeLines(c(
    "[parameters]",
    "  theta TVCL(3.0, 0.5, 20.0)",
    "  theta TVV(15.0, 5.0, 200.0)",
    "  omega ETA_CL ~ 0.09",
    "  sigma PROP ~ 0.10 (sd)",
    "[individual_parameters]",
    "  CL = TVCL * exp(ETA_CL)",
    "  V  = TVV",
    "[structural_model]",
    "  ode(states=[central])",
    "[odes]",
    "  d/dt(central) = -(CL / V) * central",
    "[scaling]",
    "  y = central / V",
    "[error_model]",
    "  DV ~ proportional(PROP)",
    "[fit_options]",
    "  maxiter = 2",
    "  covariance = false",
    "[adaptive_dosing]",
    "  observe     = central / V",
    "  at          = every 12 from 12 to 36",
    "  start_dose  = 100",
    "  route       = bolus(cmt=1)",
    "  dose_bounds = [0, 400]",
    "  confirm     = 1",
    "  when signal < 2 : increase 25%"
  ), path)
  path
}

.nfs_adaptive_rows <- function() {
  times <- c(0, 1, 4, 12, 24, 36, 48)
  dv <- c(NA, 5.9, 3.5, 1.2, NA, NA, NA)
  do.call(rbind, lapply(1:3, function(id) data.frame(
    ID = id, TIME = times, DV = dv * (1 + id / 20),
    EVID = as.integer(times == 0), AMT = ifelse(times == 0, 100, NA),
    CMT = 1L, MDV = as.integer(times == 0)
  )))
}

test_that("ferx_predict() and ferx_simulate() without a fit read the fit's rows (#905)", {
  ex <- ferx_example("warfarin_data_selection")
  sdtab <- warfarin_sel_fit()$sdtab
  expect_identical(nrow(sdtab), 108L)
  for (res in list(
    nfs_quiet(ferx_predict(ex$model, ex$data)),
    nfs_quiet(ferx_simulate(ex$model, ex$data, n_sim = 1L))
  )) {
    expect_identical(res$ID, as.character(sdtab$ID))
    expect_identical(res$TIME, as.numeric(sdtab$TIME))
  }
})

test_that("the block removes doses too, as filtering the data by hand does (#905)", {
  ex <- ferx_example("warfarin_iov")
  rows <- utils::read.csv(ex$data, na.strings = ".")
  keep <- !(rows$EVID == 1 & rows$TIME == 120)
  expect_gt(sum(!keep), 0L)
  model <- nfs_with_block(ex$model, "ignore = EVID == 1 && TIME == 120")
  by_hand <- nfs_write(rows[keep, ])

  pred <- nfs_quiet(ferx_predict(model, ex$data))
  expect_identical(nfs_bare(pred), nfs_bare(nfs_quiet(ferx_predict(ex$model, by_hand))))
  # The dose matters: every record gives other predictions.
  expect_false(isTRUE(all.equal(
    pred$PRED, nfs_quiet(ferx_predict(ex$model, ex$data))$PRED
  )))

  sim <- function(m, d) nfs_quiet(ferx_simulate(m, d, n_sim = 2L, seed = 11L))
  res <- nfs_bare(sim(model, ex$data))
  expect_false(is.null(res$ROW))
  expect_identical(res, nfs_whole_file_row(nfs_bare(sim(ex$model, by_hand)), keep))
})

test_that("`accept` and `ignore_subjects` apply without a fit (#905)", {
  ex <- ferx_example("warfarin")
  model <- nfs_with_block(ex$model, c("accept = TIME < 100", "ignore_subjects = [2]"))
  pred <- nfs_quiet(ferx_predict(model, ex$data))
  expect_false("2" %in% pred$ID)
  expect_true("1" %in% pred$ID)
  expect_lt(max(pred$TIME), 100)
})

test_that("ferx_simulate_adaptive() applies the block without a fit only (#905)", {
  model <- .nfs_adaptive_model()
  selecting <- nfs_with_block(model, c("ignore = TIME == 48",
                                       "ignore = EVID == 1 && ID == 2"))
  rows <- .nfs_adaptive_rows()
  data <- nfs_write(rows)
  keep <- rows$TIME != 48 & !(rows$EVID == 1 & rows$ID == 2)
  by_hand <- nfs_write(rows[keep, ])
  run <- function(m, d, fit = NULL) {
    nfs_bare(nfs_quiet(ferx_simulate_adaptive(m, d, n_sim = 2L, seed = 7L, fit = fit)))
  }
  res <- run(selecting, data)
  expect_identical(max(res$trajectories$TIME), 36)
  hand <- run(model, by_hand)
  hand$trajectories <- nfs_whole_file_row(hand$trajectories, keep)
  expect_identical(res, hand)

  # With a fit it reads every record in `data`, as before.
  fit <- nfs_quiet(ferx_fit(selecting, data, verbose = FALSE))
  expect_identical(fit$exclusions$n_dose_excluded, 1L)
  expect_identical(run(selecting, data, fit), run(model, data, fit))
  expect_identical(max(run(selecting, data, fit)$trajectories$TIME), 48)
})

# The TTE case of the issue: a flagged row the reader cannot place (a DV = 2 row
# with no DV = 0 row before it), which the block removes.
nfs_flagged_tte <- function(env = parent.frame()) {
  ex <- ferx_example("tte_weibull")
  rows <- utils::read.csv(ex$data)
  rows$FLAG <- 0L
  bad <- rows[1L, ]
  bad$TIME <- 0
  bad$DV <- 2
  bad$FLAG <- 1L
  list(
    model = nfs_with_block(ex$model, "ignore = FLAG == 1", env),
    data = nfs_write(rbind(bad, rows), env),
    plain_model = ex$model,
    plain_data = ex$data
  )
}

test_that("ferx_predict_survival() without a fit skips the rows the block removes (#905)", {
  tte <- nfs_flagged_tte()
  surv <- function(...) nfs_quiet(ferx_predict_survival(..., times = c(1, 10)))
  res <- surv(tte$model, tte$data)
  expect_identical(nfs_bare(res), nfs_bare(surv(tte$plain_model, tte$plain_data)))

  fit <- nfs_quiet(ferx_fit(tte$model, tte$data, verbose = FALSE, covariance = FALSE,
                            settings = list(maxiter = 2L)))
  # The same subjects as the fit's.
  expect_identical(unique(res$ID),
                   unique(surv(tte$model, tte$data, fit = fit, selection = "fit")$ID))
  # `selection = "all"` still reads every record, the flagged row included.
  expect_error(surv(tte$model, tte$data, fit = fit), "not preceded by a DV=0 row",
               fixed = TRUE)
})

test_that("a TTE VPC without a fit is drawn on the rows the block keeps (#905)", {
  tte <- nfs_flagged_tte()
  vpc <- function(m, d) nfs_quiet(ferx_vpc_tte(m, d, n_sim = 20L, seed = 3L))
  a <- vpc(tte$model, tte$data)
  b <- vpc(tte$plain_model, tte$plain_data)
  expect_identical(a$observed, b$observed)
  expect_identical(a$band, b$band)
})

test_that("with a fit, selection = \"all\" reads every record (#905)", {
  ex <- ferx_example("warfarin_data_selection")
  fit <- warfarin_sel_fit()
  expect_identical(nrow(nfs_quiet(ferx_predict(ex$model, ex$data, fit = fit))), 110L)
  expect_identical(
    nrow(nfs_quiet(ferx_simulate(ex$model, ex$data, n_sim = 1L, fit = fit))), 110L
  )
})

test_that("a design template keeps its DV = . rows under `ignore = DV < 1` (#905)", {
  # A missing DV matches no comparison, so `ignore` cannot fire on it; the doses,
  # whose DV is missing too, stay as well.
  ex <- ferx_example("warfarin_data_selection")
  plain <- ferx_example("warfarin")
  template <- data.frame(
    ID = rep(1:2, each = 4L), TIME = rep(c(0, 0.5, 4, 24), 2L), DV = NA,
    EVID = rep(c(1L, 0L, 0L, 0L), 2L), AMT = rep(c(100, NA, NA, NA), 2L),
    CMT = rep(c(1L, 2L, 2L, 2L), 2L), MDV = rep(c(1L, 0L, 0L, 0L), 2L)
  )
  data <- nfs_write(template)
  pred <- nfs_quiet(ferx_predict(ex$model, data))
  expect_identical(pred$TIME, rep(c(0.5, 4, 24), 2L))
  expect_true(all(pred$PRED > 0))
  expect_identical(pred, nfs_quiet(ferx_predict(plain$model, data)))
  sim <- function(m) nfs_quiet(ferx_simulate(m, data, n_sim = 1L, seed = 1L))
  expect_identical(nrow(sim(ex$model)), 6L)
  expect_identical(sim(ex$model), sim(plain$model))

  model <- .nfs_adaptive_model()
  rows <- .nfs_adaptive_rows()
  rows$DV <- NA
  adaptive <- nfs_write(rows)
  run <- function(m) {
    nfs_bare(nfs_quiet(ferx_simulate_adaptive(m, adaptive, n_sim = 1L, seed = 1L)))
  }
  expect_identical(run(nfs_with_block(model, "ignore = DV < 1.0")), run(model))
})

nfs_expect_empty_refused <- function(expr) {
  probe <- engine_error_probe(expr)
  expect_coded_refusal(probe, "leaves nothing to simulate or predict",
                       "E_NO_SCORED_OBSERVATIONS")
  expect_match(conditionMessage(probe$cond),
               "An empty `DV` fails an `accept` condition on `DV`", fixed = TRUE)
}

test_that("a block that leaves nothing is refused, not an empty table (#905)", {
  warfarin <- ferx_example("warfarin")
  no_dv <- utils::read.csv(warfarin$data, na.strings = ".")
  no_dv$DV <- NA
  # The doses stay; every sampling row goes.
  no_obs <- nfs_with_block(warfarin$model, "ignore = EVID == 0")
  # A missing DV fails an `accept` condition, on doses too.
  accept <- nfs_with_block(warfarin$model, "accept = DV >= 1")
  template <- nfs_write(no_dv)
  nfs_expect_empty_refused(ferx_predict(no_obs, warfarin$data))
  nfs_expect_empty_refused(ferx_simulate(no_obs, warfarin$data, n_sim = 1L))
  nfs_expect_empty_refused(ferx_predict(accept, template))
  nfs_expect_empty_refused(ferx_simulate(accept, template, n_sim = 1L))

  tte <- ferx_example("tte_weibull")
  no_tte <- nfs_with_block(tte$model, "ignore = EVID == 0")
  nfs_expect_empty_refused(ferx_predict_survival(no_tte, tte$data, times = 1))
  nfs_expect_empty_refused(ferx_vpc_tte(no_tte, tte$data, n_sim = 20L))
})

# A template of doses alone, for the steps that need no observation: survival
# curves and an adaptive run.
nfs_doses_only <- function(rows, env = parent.frame()) {
  doses <- rows[rows$EVID == 1, ]
  doses$DV <- NA
  nfs_write(doses, env)
}

test_that("a block that removes every dose of a doses-only template is refused (#905)", {
  # No row is an observation here, so only the lost subjects show it (#906
  # review, F1). The joint model has two validation errors on these data, so
  # the code cannot come from the single-error fallback (F3).
  joint <- ferx_example("pktte_joint")
  doses <- nfs_doses_only(utils::read.csv(joint$data, na.strings = "."))
  nfs_expect_empty_refused(ferx_predict_survival(
    nfs_with_block(joint$model, "accept = DV >= 1"), doses, times = 1
  ))
  nfs_expect_empty_refused(ferx_simulate(
    nfs_with_block(joint$model, "ignore = EVID == 0"), joint$data, n_sim = 1L,
    horizon = 10
  ))
  nfs_expect_empty_refused(ferx_simulate_adaptive(
    nfs_with_block(.nfs_adaptive_model(), "accept = DV >= 1"),
    nfs_doses_only(.nfs_adaptive_rows()), n_sim = 1L
  ))
})

test_that("survival and adaptive runs need no observation under a block (#905)", {
  # #906 review, F2: the block removes every observation and the doses stay, or
  # it removes nothing from a doses-only template.
  joint <- ferx_example("pktte_joint")
  doses <- nfs_doses_only(utils::read.csv(joint$data, na.strings = "."))
  surv <- function(m, d) nfs_bare(nfs_quiet(ferx_predict_survival(m, d, times = c(1, 5))))
  by_hand <- surv(joint$model, doses)
  expect_gt(nrow(by_hand), 0L)
  expect_identical(surv(nfs_with_block(joint$model, "ignore = EVID == 0"), joint$data),
                   by_hand)
  expect_identical(surv(nfs_with_block(joint$model, "ignore = DV < 0"), doses), by_hand)

  model <- .nfs_adaptive_model()
  rows <- .nfs_adaptive_rows()
  run <- function(m, d) {
    nfs_bare(nfs_quiet(ferx_simulate_adaptive(m, d, n_sim = 1L, seed = 2L)))
  }
  by_hand <- run(model, nfs_doses_only(rows))
  expect_gt(nrow(by_hand$doses), 0L)
  expect_identical(run(nfs_with_block(model, "ignore = EVID == 0"), nfs_write(rows)),
                   by_hand)

  # A doses-only template is an empty prediction, block or not: the block that
  # removes nothing is not to blame.
  warfarin <- ferx_example("warfarin")
  wdoses <- nfs_doses_only(utils::read.csv(warfarin$data, na.strings = "."))
  expect_identical(
    nrow(nfs_quiet(ferx_predict(nfs_with_block(warfarin$model, "ignore = DV < 0"), wdoses))),
    0L
  )
})

nfs_sim_warnings <- function(x) attr(x, "simulation_warnings", exact = TRUE)

test_that("a subject the selection removes whole is named (#906 review, F5)", {
  ex <- ferx_example("warfarin_data_selection")
  rows <- utils::read.csv(ex$data, na.strings = ".")
  low <- rows[rows$ID == 1, ]
  low$ID <- 99
  low$DV <- 0
  data <- nfs_write(rbind(rows, low))
  fit <- warfarin_sel_fit()
  note <- paste0("W_SELECTION_SUBJECTS_REMOVED: the data selection removed every ",
                 "record of 1 subject(s) (99)")
  for (res in list(
    nfs_quiet(ferx_predict(ex$model, data)),
    nfs_quiet(ferx_simulate(ex$model, data, n_sim = 1L)),
    nfs_quiet(ferx_predict(ex$model, data, fit = fit, selection = "fit"))
  )) {
    expect_false("99" %in% res$ID)
    expect_identical(sum(startsWith(nfs_sim_warnings(res), note)), 1L)
  }
  # Nothing to say on the bundled data, for a subject `ignore_subjects` names,
  # or when every record is read.
  plain <- ferx_example("warfarin")
  quiet <- list(
    nfs_quiet(ferx_predict(ex$model, ex$data)),
    nfs_quiet(ferx_predict(nfs_with_block(plain$model, "ignore_subjects = [2]"),
                           plain$data)),
    nfs_quiet(ferx_predict(ex$model, data, fit = fit))
  )
  for (res in quiet) {
    expect_false(any(grepl("W_SELECTION_SUBJECTS_REMOVED", nfs_sim_warnings(res))))
  }
})

test_that("ferx_predict() says why it returns no rows (#906 review, F6)", {
  joint <- ferx_example("pktte_joint")
  # The continuous endpoint is CMT 2; the event records stay.
  res <- nfs_quiet(ferx_predict(nfs_with_block(joint$model, "ignore = CMT == 2"),
                                joint$data))
  expect_identical(nrow(res), 0L)
  expect_true(any(startsWith(nfs_sim_warnings(res), "W_NOTHING_TO_PREDICT")))
  full <- nfs_quiet(ferx_predict(joint$model, joint$data))
  expect_gt(nrow(full), 0L)
  expect_false(any(startsWith(nfs_sim_warnings(full), "W_NOTHING_TO_PREDICT")))
})

test_that("selection = \"fit\" on data it empties is refused too (#906 review, F9)", {
  ex <- ferx_example("warfarin_data_selection")
  rows <- utils::read.csv(ex$data, na.strings = ".")
  rows$DV[rows$EVID == 0] <- 0
  data <- nfs_write(rows)
  fit <- warfarin_sel_fit()
  nfs_expect_empty_refused(ferx_predict(ex$model, data, fit = fit, selection = "fit"))
  nfs_expect_empty_refused(ferx_simulate(ex$model, data, n_sim = 1L, fit = fit,
                                         selection = "fit"))
  # Every record is still there under "all".
  expect_identical(nrow(nfs_quiet(ferx_predict(ex$model, data, fit = fit))), 110L)
})

test_that("a simulation without observations says why it is empty (#906 review, N2)", {
  # The whole text: advice to add records at each time would be wrong for a
  # time to event, and under `selection = "fit"` (round 3, R1 and R2).
  note <- paste0("W_NOTHING_TO_SIMULATE: no observation record was read from the ",
                 "data, so the simulation returns no rows.")
  warned <- function(x) note %in% nfs_sim_warnings(x)
  joint <- ferx_example("pktte_joint")
  jrows <- utils::read.csv(joint$data, na.strings = ".")
  ex <- ferx_example("warfarin_data_selection")
  doses <- nfs_doses_only(utils::read.csv(ex$data, na.strings = "."))
  fit <- warfarin_sel_fit()
  for (res in list(
    # `horizon` samples event times, but only at event records.
    nfs_quiet(ferx_simulate(joint$model, nfs_doses_only(jrows), n_sim = 1L,
                            horizon = 10)),
    nfs_quiet(ferx_simulate(ex$model, doses, n_sim = 1L, fit = fit)),
    nfs_quiet(ferx_simulate_with_uncertainty(ex$model, doses, fit = fit,
                                             n_uncertainty_draws = 2L,
                                             n_sim_per_draw = 1L))
  )) {
    expect_identical(nrow(res), 0L)
    expect_true(warned(res))
  }

  # Rows came back, so there is nothing to say, event-only data included.
  events <- nfs_write(jrows[jrows$EVID != 0 | jrows$CMT == 3, ])
  for (res in list(
    nfs_quiet(ferx_simulate(ex$model, ex$data, n_sim = 1L)),
    nfs_quiet(ferx_simulate(joint$model, events, n_sim = 1L, horizon = 10))
  )) {
    expect_gt(nrow(res), 0L)
    expect_false(any(grepl("W_NOTHING_TO_SIMULATE", nfs_sim_warnings(res))))
  }
})
