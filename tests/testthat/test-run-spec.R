# The `.ferxsim` run spec (ferx-core #948): `spec =`, the verification table and
# ferx_spec_resolved().

.spec_files <- function() {
  dir <- tempfile("spec")
  dir.create(dir)
  ex <- ferx_example("adaptive_tdm")
  lines <- readLines(ex$model)
  at <- grep("^\\[adaptive_dosing\\]", lines)
  end <- c(grep("^\\[", lines), length(lines) + 1L)
  end <- min(end[end > at]) - 1L
  run <- c("", "[simulation]", "  seed = 11", "  n_sim = 3", "  n_reps = 2", "")
  data <- file.path(dir, "d.csv")
  file.copy(ex$data, data)
  one <- file.path(dir, "one.ferx")
  writeLines(c(lines, run), one)
  dir.create(file.path(dir, "runs"))
  model <- file.path(dir, "model.ferx")
  writeLines(lines[-(at:end)], model)
  spec <- file.path(dir, "runs", "run.ferxsim")
  writeLines(c("[model]", "  path = ../model.ferx", "", "[data]", "  path = ../d.csv", "",
               lines[at:end], run), spec)
  list(dir = dir, one = one, model = model, spec = spec, data = data)
}

# A static spec of `f`'s model and data; `run` holds more of its blocks.
.static_spec <- function(f, run = character(0), name = "static_run.ferxsim") {
  path <- file.path(f$dir, name)
  writeLines(c("[model]", "  path = model.ferx", "[data]", "  path = d.csv", run), path)
  path
}

# The numbers of a result, without what names the files it came from.
.bare <- function(x) {
  attr(x, "verification") <- attr(x, "resolved_spec") <- NULL
  x
}

.checks <- function(x) attr(x, "verification")$CHECK

test_that("an adaptive run spec gives the all-in-one file's run, bit for bit", {
  f <- .spec_files()
  one <- ferx_simulate_adaptive(f$one, f$data)
  split <- ferx_simulate_adaptive(spec = f$spec)
  expect_identical(.bare(split), .bare(one))
  expect_identical(max(split$metrics$SIM), 3L)
  expect_identical(max(split$metrics$REP), 2L)
  expect_identical(.checks(split), c("spec_hash", "model_hash"))
  v <- attr(split, "verification")
  expect_identical(basename(v$SOURCE_FILE), c("run.ferxsim", "model.ferx"))
  expect_match(v$FOUND, "^[0-9a-f]{64}$")
  skip_if_not(exists("sha256sum", asNamespace("tools")))
  expect_identical(v$FOUND, unname(tools::sha256sum(c(f$spec, f$model))))
})

test_that("an argument wins over the spec, is a row, and is in the resolved spec", {
  f <- .spec_files()
  res <- ferx_simulate_adaptive(spec = f$spec, seed = 5L, n_reps = 1L, verify = FALSE,
                                max_decisions = 500L)
  v <- attr(res, "verification")
  expect_identical(v$CHECK, c("spec_hash", "model_hash", "override:seed", "override:n_reps",
                              "override:verify", "override:max_decisions"))
  expect_identical(v$EXPECTED[3:6], c("11", "2", NA, NA))
  expect_identical(v$FOUND[3:6], c("5", "1", "false", "500"))
  # The same numbers as the options written in the file.
  expect_identical(.bare(res), .bare(ferx_simulate_adaptive(
    f$one, f$data, seed = 5L, n_reps = 1L, verify = FALSE, max_decisions = 500L
  )))
  again <- file.path(f$dir, "again.ferxsim")
  expect_identical(ferx_spec_resolved(res, again), again)
  rerun <- ferx_simulate_adaptive(spec = again)
  expect_identical(.bare(rerun), .bare(res))
  expect_identical(.checks(rerun), c("spec_hash", "model_hash"))
  expect_error(ferx_spec_resolved(res, file.path(f$dir, "again.ferx")), "must end in .ferxsim")
})

test_that("the resolved spec repeats the simulation, the summary arguments its tables", {
  f <- .spec_files()
  probs <- c(0.25, 0.5, 0.75)
  res <- ferx_simulate_adaptive(spec = f$spec, summary_probs = probs)
  path <- file.path(f$dir, "again.ferxsim")
  ferx_spec_resolved(res, path)
  again <- ferx_simulate_adaptive(spec = path)
  expect_identical(again$trajectories, res$trajectories)
  expect_false(identical(again$prediction_intervals, res$prediction_intervals))
  expect_identical(.bare(ferx_simulate_adaptive(spec = path, summary_probs = probs)), .bare(res))
})

test_that("a model file's own [simulation] block steers an adaptive run", {
  f <- .spec_files()
  res <- ferx_simulate_adaptive(f$one, f$data)
  expect_identical(.bare(res), .bare(ferx_simulate_adaptive(
    f$one, f$data, seed = 11L, n_sim = 3L, n_reps = 2L
  )))
  expect_false(identical(.bare(res), .bare(ferx_simulate_adaptive(f$one, f$data, seed = 42L))))
  # Its text is a complete model file, which only a .ferx name fits.
  path <- file.path(f$dir, "full.ferx")
  expect_error(ferx_spec_resolved(res, sub("ferx$", "ferxsim", path)), "must end in .ferx:")
  ferx_spec_resolved(res, path)
  expect_identical(.bare(ferx_simulate_adaptive(path)), .bare(res))
})

test_that("the reference arm of a spec is the `reference` argument's", {
  f <- .spec_files()
  arg <- ferx_simulate_adaptive(spec = f$spec, reference = "fixed",
                                arm_labels = c(reference = "flat", adaptive = "titrated"))
  expect_identical(arg$arm_labels, c(adaptive = "titrated", reference = "flat"))
  expect_true(all(c("override:reference", "override:arm_labels") %in% .checks(arg)))
  path <- file.path(f$dir, "arms.ferxsim")
  ferx_spec_resolved(arg, path)
  expect_identical(.bare(ferx_simulate_adaptive(spec = path)), .bare(arg))
  # The labels alone go in the file.
  expect_warning(ferx_simulate_adaptive(spec = path, arm_labels = c(adaptive = "a", reference = "b")),
                 "set `arm_labels` there")
  # Policy has one source.
  err <- tryCatch(ferx_simulate_adaptive(spec = path, reference = "fixed"),
                  error = identity)
  expect_match(conditionMessage(err), "has a reference arm")
  expect_identical(err$code, "E_ADAPTIVE_OPTIONS")
})

test_that("ferx_simulate() runs a static spec as it runs the arguments", {
  f <- .spec_files()
  spec <- file.path(f$dir, "static.ferxsim")
  writeLines(c("[model]", "  path = model.ferx", "[data]", "  path = d.csv",
               "[simulation]", "  seed = 9", "  n_sim = 2"), spec)
  dosed <- utils::read.csv(f$data)
  dosed <- rbind(transform(dosed[!duplicated(dosed$ID), ], TIME = 0, EVID = 1, AMT = 500), dosed)
  utils::write.csv(dosed[order(dosed$ID, dosed$TIME, -dosed$EVID), ], f$data, row.names = FALSE,
                   quote = FALSE, na = ".")
  by_args <- ferx_simulate(f$model, f$data, n_sim = 2L, seed = 9L)
  by_spec <- ferx_simulate(spec = spec)
  expect_identical(.bare(by_spec), .bare(by_args))
  expect_null(attr(by_args, "verification"))
  over <- ferx_simulate(spec = spec, seed = 10L)
  expect_identical(.checks(over), c("spec_hash", "model_hash", "override:seed"))
  expect_identical(.bare(over), .bare(ferx_simulate(f$model, f$data, n_sim = 2L, seed = 10L)))
  path <- file.path(f$dir, "again.ferxsim")
  ferx_spec_resolved(over, path)
  expect_identical(.bare(ferx_simulate(spec = path)), .bare(over))
  # A policy is never left out in silence.
  expect_error(ferx_simulate(spec = f$spec), "run it as an adaptive simulation")
})

test_that("the solver settings of a spec reach the engine", {
  f <- .spec_files()
  # `rk45`: the linear model's default solver is exact at any tolerance.
  rk45 <- c("  seed = 11", "  ode_method = rk45")
  ferx_model_set_section(f$spec, "simulation", c(rk45, "  ode_reltol = 1e-2"))
  coarse <- ferx_simulate_adaptive(spec = f$spec)
  ferx_model_set_section(f$spec, "simulation", c(rk45, "  ode_reltol = 1e-10"))
  fine <- ferx_simulate_adaptive(spec = f$spec)
  expect_false(identical(coarse$trajectories$IPRED, fine$trajectories$IPRED))
  expect_equal(coarse$trajectories$IPRED, fine$trajectories$IPRED, tolerance = 0.05)
})

test_that("the solver settings of a static spec reach the engine", {
  f <- .spec_files()
  dosed <- utils::read.csv(f$data)
  dosed <- rbind(transform(dosed[!duplicated(dosed$ID), ], TIME = 0, EVID = 1, AMT = 500), dosed)
  dosed <- dosed[order(dosed$ID, dosed$TIME, -dosed$EVID), ]
  ipred <- function(reltol) {
    run <- c("[simulation]", "  ode_method = rk45", paste("  ode_reltol =", reltol))
    suppressWarnings(ferx_simulate(spec = .static_spec(f, run), data = dosed))$IPRED
  }
  coarse <- ipred("1e-2")
  expect_true(any(coarse > 0))
  expect_false(identical(coarse, ipred("1e-10")))
})

test_that("a seed or cap that is no single integer is refused", {
  f <- .spec_files()
  for (bad in list(c(1, 2), NA_integer_, 3e9, "x", integer(0))) {
    expect_error(ferx_simulate_adaptive(f$one, f$data, seed = bad), "`seed` must be a single")
    expect_error(ferx_simulate_adaptive(spec = f$spec, max_decisions = bad),
                 "`max_decisions` must be a single")
    expect_error(ferx_simulate(spec = .static_spec(f), seed = bad), "`seed` must be a single")
  }
  # 0 keeps the file's cap.
  expect_identical(.bare(ferx_simulate_adaptive(spec = f$spec, max_decisions = 0)),
                   .bare(ferx_simulate_adaptive(spec = f$spec)))
})

test_that("a static run left without options has one replicate at seed 42", {
  f <- .spec_files()
  sim <- function(...) .bare(suppressWarnings(ferx_simulate(...)))
  want <- sim(f$model, f$data, n_sim = 1L, seed = 42L)
  expect_identical(sim(f$model, f$data), want)
  expect_identical(sim(spec = .static_spec(f)), want)
})

test_that("a spec of a model with a level block binds the text of both files", {
  ex <- ferx_example("mbma_placebo")
  dir <- withr::local_tempdir()
  file.copy(c(ex$model, ex$data), file.path(dir, c("m.ferx", "d.csv")))
  spec <- file.path(dir, "s.ferxsim")
  writeLines(c("[model]", "  path = m.ferx", "[data]", "  path = d.csv"), spec)
  sim <- function(...) .bare(suppressWarnings(ferx_simulate(...)))
  expect_identical(sim(spec = spec), sim(ex$model, file.path(dir, "d.csv")))
})

test_that("a scenario built with ferx_model_set_section() on a spec runs", {
  f <- .spec_files()
  base <- ferx_simulate_adaptive(spec = f$spec)
  policy <- ferx_model_get_section(f$spec, "adaptive_dosing")
  ferx_model_set_section(f$spec, "adaptive_dosing",
                         sub("(start_dose *= *)[^ ]+", "\\1300", policy))
  low <- ferx_simulate_adaptive(spec = f$spec)
  first <- function(x) x$doses$AMT[x$doses$DECISION == min(x$doses$DECISION)]
  expect_true(all(first(low) < first(base)))
})

test_that("a run no file can state has a table and no resolved spec", {
  f <- .spec_files()
  res <- ferx_simulate_adaptive(spec = f$spec, data = utils::read.csv(f$data))
  expect_true("override:data" %in% .checks(res))
  expect_error(ferx_spec_resolved(res, file.path(f$dir, "x.ferxsim")), "no resolved spec")
  expect_error(ferx_spec_resolved(data.frame(), "x.ferxsim"),
               "for ferx_simulate\\(\\), from `spec`")
  spec <- .static_spec(f)
  resolved <- function(...) attr(suppressWarnings(ferx_simulate(spec = spec, ...)), "resolved_spec")
  expect_type(resolved(), "character")
  expect_null(resolved(data = utils::read.csv(f$data)))
  expect_null(resolved(horizon = 100))
  expect_null(resolved(match = TRUE))
  # `ferx_simulate(model = )` does not read a model file's `[simulation]`.
  cat("", "[simulation]", "  seed = 77", "  n_sim = 2", "", file = f$model, sep = "\n",
      append = TRUE)
  res <- suppressWarnings(ferx_simulate(spec = spec))
  expect_identical(max(res$SIM), 2L)
  expect_error(ferx_spec_resolved(res, file.path(f$dir, "x.ferx")),
               "a model file with a \\[simulation\\] block")
})

test_that("only a run spec is told that its resolved spec cannot be written", {
  f <- .spec_files()
  odd <- file.path(f$dir, "a#b.csv")
  file.copy(f$data, odd)
  expect_no_warning(res <- ferx_simulate_adaptive(f$one, odd))
  expect_error(ferx_spec_resolved(res, file.path(f$dir, "x.ferx")), "no resolved spec")
  expect_warning(ferx_simulate_adaptive(spec = f$spec, data = odd), "no resolved spec: `path")
})

test_that("a spec's names ignore case and its paths the working directory", {
  f <- .spec_files()
  spec <- file.path(f$dir, "UPPER.FERXSIM")
  writeLines(sub("[model]", "[Model]", readLines(.static_spec(f)), fixed = TRUE), spec)
  other <- file.path(f$dir, "other.csv")
  file.copy(f$data, other)
  res <- withr::with_dir(f$dir, suppressWarnings(ferx_simulate(spec = spec, data = "other.csv")))
  v <- attr(res, "verification")
  expect_identical(v$FOUND[v$CHECK == "override:data"], normalizePath(other))
  path <- file.path(f$dir, "again.ferxsim")
  ferx_spec_resolved(res, path)
  expect_identical(.bare(suppressWarnings(ferx_simulate(spec = path))), .bare(res))
})

test_that("a refusal says which argument or line is wrong", {
  f <- .spec_files()
  expect_error(ferx_simulate_adaptive(f$model, spec = f$spec), "`model` or `spec`, not both")
  expect_error(ferx_simulate(f$model, spec = f$spec), "`model` or `spec`, not both")
  expect_error(ferx_simulate_adaptive(), "pass `model` or `spec`")
  expect_error(ferx_simulate_adaptive(f$spec), "pass it as `spec`")
  # A wrapper that passes both on: the one that is NULL is left out.
  expect_error(ferx_simulate(NULL), "pass `model` or `spec`")
  expect_s3_class(suppressWarnings(ferx_simulate(NULL, f$data, spec = .static_spec(f))), "data.frame")
  expect_error(ferx_simulate(spec = f$model), "must be a .ferxsim file")
  expect_error(ferx_simulate(spec = "nope.ferxsim"), "`spec`: there is no file nope.ferxsim")
  expect_error(ferx_simulate("nope.ferx", f$data), "`model`: there is no file nope.ferx")
  expect_error(ferx_simulate(spec = f$spec, data = "nope.csv"), "`data`: there is no file nope.csv")
  for (arg in c("fit", "etas", "kappas")) {
    expect_error(do.call(ferx_simulate, c(list(spec = f$spec), stats::setNames(list(1), arg))),
                 paste0("`", arg, "` does not go with `spec`"))
  }
  expect_error(ferx_simulate_adaptive(spec = f$spec, fit = list(1)),
               "`fit` does not go with `spec`")
  expect_error(ferx_simulate_adaptive(spec = f$spec, etas = data.frame(ID = 1)),
               "`etas` does not go with `spec`")
  expect_error(ferx_simulate_adaptive(spec = f$spec, uncertainty = list(n_draws = 2)),
               "`uncertainty` does not go with `spec`")
  no_data <- file.path(f$dir, "nodata.ferxsim")
  writeLines(c("[model]", "  path = model.ferx"), no_data)
  expect_error(ferx_simulate(spec = no_data), "No data supplied")
  # The spec's own dataset, which R has not seen.
  for (from in list(list(ferx_simulate, .static_spec(f)), list(ferx_simulate_adaptive, f$spec))) {
    gone <- file.path(dirname(from[[2L]]), "gone.ferxsim")
    writeLines(sub("d.csv", "none.csv", readLines(from[[2L]]), fixed = TRUE), gone)
    expect_error(from[[1L]](spec = gone), "dataset of .*gone\\.ferxsim is missing: .*none\\.csv")
  }
  writeLines(c("[model]", "  path = model.ferx", "[fit_options]", "  maxiter = 1"), no_data)
  err <- tryCatch(ferx_simulate(spec = no_data, data = f$data), error = identity)
  expect_match(conditionMessage(err), "nodata.ferxsim:3: a run spec cannot hold `\\[fit_options\\]`")
  expect_identical(err$code, "E_RUN_SPEC")
})

test_that("the model's data rules do not follow it to another dataset", {
  f <- .spec_files()
  block <- c("[data]", "  path = d.csv", "[data_selection]", "  ignore_subjects = [1]")
  cat("", block, "", file = f$model, sep = "\n", append = TRUE)
  other <- file.path(f$dir, "other.csv")
  file.copy(f$data, other)
  spec <- file.path(f$dir, "rules.ferxsim")
  run <- "[simulation]\n  seed = 9"
  writeLines(c("[model]", "  path = model.ferx", run), spec)
  ids <- function(...) unique(as.character(suppressWarnings(ferx_simulate(spec = spec, ...))$ID))
  # On the model's own data its rule holds; on another dataset subject 1 is another person.
  expect_false("1" %in% ids())
  expect_true("1" %in% ids(data = other))
  expect_warning(ferx_simulate(spec = spec, data = other), "ignore_subjects = \\[1\\]")

  policy <- ferx_model_get_section(f$spec, "adaptive_dosing")
  cat("[adaptive_dosing]", policy, file = spec, sep = "\n", append = TRUE)
  adaptive <- function(...) {
    res <- suppressWarnings(ferx_simulate_adaptive(spec = spec, ...))
    unique(as.character(res$doses$ID))
  }
  expect_false("1" %in% adaptive())
  expect_true("1" %in% adaptive(data = other))
})

test_that("printing an adaptive result leaves the run record out", {
  ex <- ferx_example("adaptive_tdm")
  res <- ferx_simulate_adaptive(ex$model, ex$data)
  expect_type(res, "list")
  expect_true(inherits(res, "list"))
  expect_identical(jsonlite::toJSON(res), jsonlite::toJSON(unclass(res)))
  expect_false(is.null(attr(res, "resolved_spec")))
  shown <- paste(capture.output(back <- withVisible(print(res))), collapse = "\n")
  expect_match(shown, "$trajectories", fixed = TRUE)
  expect_match(shown, "$metrics", fixed = TRUE)
  for (hidden in c("model_hash", "[adaptive_dosing]", "ferx_adaptive_simulation")) {
    expect_no_match(shown, hidden, fixed = TRUE)
  }
  expect_match(shown, "attr(x, \"verification\") and ferx_spec_resolved(x, path)", fixed = TRUE)
  expect_false(back$visible)
  expect_identical(back$value, res)
  # A run no file can state has no text to write.
  attr(res, "resolved_spec") <- NULL
  expect_no_match(paste(capture.output(print(res)), collapse = ""), "ferx_spec_resolved")
})
