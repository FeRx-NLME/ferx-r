# ferx_contrast_vpc() (#297): the VPC of the within-study treatment contrast.

mbma_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) {
      ex <- ferx_example("mbma_placebo")
      fit <<- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE))
    }
    fit
  }
})

mbma_rows <- function() {
  utils::read.csv(ferx_example("mbma_placebo")$data, stringsAsFactors = FALSE)
}

write_rows <- function(d) {
  p <- tempfile(fileext = ".csv")
  utils::write.csv(d, p, row.names = FALSE)
  p
}

# Every warning a call raises, and its value.
collect_warnings <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = msgs)
}

test_that("(a) pairs every active arm with its own study's reference arm at the same time", {
  fit <- mbma_fit()
  d <- mbma_rows()
  # Two studies, rows reversed so the reference arm comes last: pairing is by
  # (study, TIME), not by position in the file.
  small <- d[d$ID %in% c(1, 2), ]
  small <- small[rev(seq_len(nrow(small))), ]
  cv <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L,
                          data = write_rows(small))

  act <- small[small$DOSE != 0, ]
  ref <- small[small$DOSE == 0, c("ID", "TIME", "DV")]
  names(ref)[3L] <- "DV_REF"
  want <- merge(act, ref, by = c("ID", "TIME"))
  want$CONTRAST <- want$DV - want$DV_REF
  got <- merge(cv$pairs, want, by = c("ID", "TIME", "DOSE"),
               suffixes = c("", ".want"))
  expect_identical(nrow(got), nrow(act))
  expect_identical(nrow(cv$pairs), nrow(act))
  expect_equal(got$CONTRAST, got$CONTRAST.want, tolerance = 1e-12)
  expect_equal(got$DV_REF, got$DV_REF.want, tolerance = 1e-12)
  expect_equal(got$DV_ACTIVE, got$DV, tolerance = 1e-12)
  # The arm is named by its `by` value when no `arm` column is given.
  expect_identical(as.character(cv$pairs$ARM), as.character(cv$pairs$DOSE))
  # At week 0 the drug effect is 0: every simulated contrast median is
  # centred near 0, while later weeks are pulled below it by EMAX.
  expect_lt(max(abs(cv$pairs$SIM_MED[cv$pairs$TIME == 0])), 1)
  expect_true(all(cv$pairs$SIM_LO <= cv$pairs$SIM_MED &
                    cv$pairs$SIM_MED <= cv$pairs$SIM_HI))
})

test_that("(a) `arm =` tells apart two arms sharing a `by` value", {
  fit <- mbma_fit()
  d <- mbma_rows()
  small <- d[d$ID == 1, ]
  # Study 1's 200 mg arm relabelled 50 mg: two arms at one dose.
  small$DOSE[small$DOSE == 200] <- 50
  expect_error(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L,
                      data = write_rows(small)),
    "repeat an arm at the same ID and TIME.*pass `arm =`"
  )
  cv <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, arm = "OCC", n_sim = 5L,
                          data = write_rows(small))
  expect_identical(nrow(cv$pairs), sum(small$DOSE != 0))
  expect_setequal(cv$pairs$ARM, c(2L, 3L, 4L))
})

test_that("a study with two reference arms is refused, not guessed between", {
  fit <- mbma_fit()
  d <- mbma_rows()
  small <- d[d$ID == 1, ]
  small$DOSE[small$OCC == 2] <- 0
  # Without `arm` the two placebo arms are one `by` value at one time...
  expect_error(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L,
                      data = write_rows(small)),
    "pass `arm =`"
  )
  # ... with it, they are two reference arms.
  err <- expect_error(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, arm = "OCC", n_sim = 5L,
                      data = write_rows(small)),
    "1 ID level has more than one reference arm \\(DOSE == 0\\): 1\\."
  )
  expect_match(conditionMessage(err),
               "exactly one reference per study; drop or merge", fixed = FALSE)
})

test_that("`ref` must be a value of `by`; argument checks", {
  fit <- mbma_fit()
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 7, n_sim = 5L),
               "No observation record has DOSE == 7")
  expect_error(ferx_contrast_vpc(fit, by = "NOPE", ref = 0, n_sim = 5L),
               "Column not found in the data: NOPE")
  expect_error(ferx_contrast_vpc(fit, by = "ID", ref = 0, within = "ID"),
               "must name different columns")
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, time = "DOSE"),
               "must name different columns")
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, cmt = c(1, 2)),
               "`cmt` must be a single CMT value")
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, probs = c(0.5, 0.05, 0.95)),
               "three increasing probabilities")
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, scale = "sqrt"),
               "should be one of")
  expect_error(ferx_contrast_vpc(list(), by = "DOSE", ref = 0), "ferx_fit object")
})

test_that("a `ref` or `cmt` no data record has is refused before simulating (#873 review round 2)", {
  # Mutation: either check left only after the simulation (the mocked
  # simulation's error comes first).
  fit <- mbma_fit()
  local_mocked_bindings(ferx_simulate = function(...) stop("simulated"))
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 7, n_sim = 5L),
               paste0("No observation record has DOSE == 7; `ref` must be a ",
                      "value of the `by` column \\(found: 0, "))
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, cmt = 9, n_sim = 5L),
               "`cmt = 9` matches no observation record \\(observed CMT: 1\\)\\.")
  # A valid call reaches the simulation.
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L), "simulated")
})

test_that("(b) study-level random effects cancel: a 100x study omega widens the arm VPC, not the contrast", {
  ex <- ferx_example("mbma_placebo")
  fit <- mbma_fit()
  big <- fit
  big <- unsealed_fit(big)
  big$omega <- fit$omega * 100   # ETA_E0 SD x 10
  n_sim <- 500L

  cv0 <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = n_sim, seed = 3L)
  cv1 <- ferx_contrast_vpc(big, by = "DOSE", ref = 0, n_sim = n_sim, seed = 3L)
  w0 <- cv0$pairs$SIM_HI - cv0$pairs$SIM_LO
  w1 <- cv1$pairs$SIM_HI - cv1$pairs$SIM_LO
  # Measured at 594151d: the simulated contrasts agree to 3.6e-14 (the eta
  # cancels up to rounding), band-width ratio exactly 1 on every pair.
  expect_lt(max(abs(cv0$sim$CONTRAST - cv1$sim$CONTRAST)), 1e-9)
  expect_equal(w1 / w0, rep(1, length(w0)), tolerance = 1e-9)

  # The arm-level 90% band of the same simulation: measured width ratio
  # median 8.69, range 6.65 - 9.75.
  arm_width <- function(f) {
    s <- ferx_simulate(ex$model, ex$data, n_sim = n_sim, seed = 3L, fit = f)
    m <- matrix(s$DV_SIM, ncol = n_sim)
    apply(m, 1L, function(x) diff(stats::quantile(x, c(0.05, 0.95))))
  }
  r_arm <- arm_width(big) / arm_width(fit)
  expect_gt(min(r_arm), 5)
  expect_gt(stats::median(r_arm), 7)
})

test_that("(c) single-arm studies and missing reference times: one warning, excluded", {
  fit <- mbma_fit()
  d <- mbma_rows()
  # Study 2: a single active arm (placebo and the other arms dropped).
  # Study 3: active arms only. Study 1: no placebo record at week 2.
  first_active_2 <- min(d$OCC[d$ID == 2 & d$DOSE != 0])
  keep <- !(d$ID == 2 & d$OCC != first_active_2) &
    !(d$ID == 3 & d$DOSE == 0) &
    !(d$ID == 1 & d$DOSE == 0 & d$TIME == 2)
  dd <- d[keep, ]
  n_cells <- length(unique(paste(dd$ID, dd$TIME)[dd$ID %in% c(2, 3)])) + 1L

  res <- collect_warnings(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L,
                      data = write_rows(dd))
  )
  expect_length(res$warnings, 1L)
  w <- res$warnings
  expect_match(w, paste0(n_cells, " ID x TIME cells have no reference arm ",
                         "\\(DOSE == 0\\) and contribute no contrast"))
  expect_match(w, "2 ID levels have no reference arm at all \\(2, 3\\)")
  expect_match(w, "1 more lacks one at some times \\(1\\)")

  cv <- res$value
  expect_setequal(cv$excluded, c("1", "2", "3"))
  expect_true(any(grepl("no reference arm (excluded): 1, 2, 3",
                        capture.output(print(cv)), fixed = TRUE)))
  expect_false(any(cv$pairs$ID %in% c(2, 3)))
  expect_false(any(cv$pairs$ID == 1 & cv$pairs$TIME == 2))
  # Study 1's other weeks still contribute.
  expect_setequal(unique(cv$pairs$TIME[cv$pairs$ID == 1]),
                  setdiff(unique(d$TIME[d$ID == 1]), 2))
})

test_that("(c) no reference arm anywhere is an error, not an empty result", {
  fit <- mbma_fit()
  d <- mbma_rows()
  expect_error(
    suppressWarnings(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L,
                                       data = write_rows(d[d$DOSE != 0, ]))),
    "No observation record has DOSE == 0"
  )
  only_ref_t0 <- d[!(d$DOSE == 0 & d$TIME > 0) & !(d$DOSE != 0 & d$TIME == 0), ]
  expect_error(
    suppressWarnings(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L,
                                       data = write_rows(only_ref_t0))),
    "No study has both a reference arm \\(DOSE == 0\\) and an active arm"
  )
})

test_that("(d) one row per study, time and active arm; the VPC table per dose and time", {
  fit <- mbma_fit()
  d <- mbma_rows()
  cv <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 50L)
  expect_s3_class(cv, "ferx_contrast_vpc")
  expect_identical(nrow(cv$pairs), sum(d$DOSE != 0))
  expect_false(anyDuplicated(cv$pairs[, c("ID", "TIME", "ARM")]) > 0L)
  expect_identical(
    names(cv$pairs),
    c("ID", "TIME", "ARM", "DOSE", "DV_REF", "DV_ACTIVE", "CONTRAST",
      "SIM_LO", "SIM_MED", "SIM_HI", "PCTL")
  )
  expect_true(all(cv$pairs$PCTL >= 0 & cv$pairs$PCTL <= 1))
  expect_identical(nrow(cv$sim), 50L * nrow(cv$pairs))
  expect_length(cv$excluded, 0L)
  expect_false(cv$sim_exponentiated)

  cells <- unique(d[d$DOSE != 0, c("DOSE", "TIME")])
  expect_identical(nrow(cv$vpc), nrow(cells))
  expect_identical(sum(cv$vpc$N), nrow(cv$pairs))
  i <- which(cv$vpc$DOSE == 50 & cv$vpc$TIME == 12)
  expect_equal(cv$vpc$OBS_MED[i],
               stats::median(cv$pairs$CONTRAST[cv$pairs$DOSE == 50 &
                                                 cv$pairs$TIME == 12]))
  expect_true(all(cv$vpc$SIM_LO <= cv$vpc$SIM_MED &
                    cv$vpc$SIM_MED <= cv$vpc$SIM_HI))

  # The band is the quantiles, across replicates, of the median over the
  # cell's pairs - recomputed here from the returned simulations.
  in_cell <- cv$sim$DOSE == 50 & cv$sim$TIME == 12
  med <- tapply(cv$sim$CONTRAST[in_cell], cv$sim$SIM[in_cell], stats::median)
  expect_equal(unname(unlist(cv$vpc[i, c("SIM_LO", "SIM_MED", "SIM_HI")])),
               unname(stats::quantile(med, c(0.05, 0.5, 0.95))))
  # PCTL is the fraction of a pair's simulated contrasts below the observed.
  j <- which.max(abs(cv$pairs$PCTL - 0.5))
  s <- cv$sim$CONTRAST[cv$sim$ID == cv$pairs$ID[j] & cv$sim$TIME == cv$pairs$TIME[j] &
                         cv$sim$ARM == cv$pairs$ARM[j]]
  expect_length(s, 50L)
  expect_equal(cv$pairs$PCTL[j], mean(s < cv$pairs$CONTRAST[j]))
  expect_equal(cv$pairs$SIM_MED[j], stats::median(s))
})

test_that("an arm repeated at one time, and an observed contrast off the scale's domain, are refused", {
  fit <- mbma_fit()
  d <- mbma_rows()
  small <- d[d$ID == 1, ]
  expect_error(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, arm = "OCC", n_sim = 5L,
                      data = write_rows(rbind(small, small[2L, ]))),
    "1 observation record\\(s\\) repeat an arm at the same ID and TIME \\(first: ID 1, TIME 2, arm 1\\)\\. Each arm must have one record per TIME\\."
  )
  small$DV[small$DOSE == 25 & small$TIME == 8] <- -1
  expect_error(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 5L, scale = "log",
                      data = write_rows(small)),
    "1 observed contrast is missing or non-finite on scale = \"log\" \\(a missing DV, or a DV outside the transform's domain\\)\\. Drop those records, or choose another `scale`\\."
  )
})

test_that("the observed records are the rows ferx_simulate() returns: no doses, no MDV = 1", {
  rows <- function(d) {
    p <- tempfile(fileext = ".csv")
    utils::write.csv(d, p, row.names = FALSE, na = ".")
    ferx:::.ferx_data_obs_rows(p, NULL)
  }
  # EVID without MDV: the dose records go on EVID alone.
  d <- data.frame(ID = 1, TIME = 0:3, DV = c(NA, 1, 2, 3), EVID = c(1, 0, 0, 0),
                  AMT = c(100, NA, NA, NA))
  expect_identical(rows(d)$TIME, 1:3)
  # No EVID column: a record with an AMT is a dose.
  expect_identical(rows(d[, c("ID", "TIME", "DV", "AMT")])$TIME, 1:3)
  # MDV = 1 is excluded even on an EVID = 0 record.
  d$MDV <- c(1, 0, 1, 0)
  expect_identical(rows(d)$TIME, c(1L, 3L))
  # The record columns in lower case, as the engine reads them (#872): the
  # dose and the MDV = 1 record still go. Mutation: EVID/AMT/MDV looked up by
  # exact upper-case name (every row kept).
  lower <- d
  names(lower) <- c("ID", "TIME", "DV", "evid", "amt", "mdv")
  expect_identical(rows(lower)$TIME, c(1L, 3L))
  expect_identical(rows(lower[, c("ID", "TIME", "DV", "amt")])$TIME, 1:3)
  # The ID stays text, trimmed as the engine trims it.
  d$ID <- c(" 01", "01 ", "01", "01")
  expect_identical(rows(d)$ID, c("01", "01"))
})

test_that("the records are the simulation's, each read from its data record by key (#872, #873 review 3)", {
  # Mutations: the records read from the data file in its order, or the
  # simulated values paired by position; each pairing refusal removed.
  data <- data.frame(ID = c("1", "1", "2", "3"), TIME = c(0, 1, 0, 0),
                     DV = c(10, 11, 12, 13), ARM = c("a", "b", "c", "d"))
  # Replicate 1 holds subject 2 first; replicate 2 another order. Subject 3
  # is not simulated (a data selection), and the last row is a time-to-event
  # row (OBSERVED set, sampled TIME).
  sim <- data.frame(SIM = c(rep(1:2, each = 3L), 1L),
                    ID = c("2", "1", "1", "1", "2", "1", "1"),
                    TIME = c(0, 0, 1, 1, 0, 0, 5), CMT = 1,
                    DV_SIM = c(3, 1, 2, 5, 6, 4, 99),
                    OBSERVED = c(rep(NA, 6L), 1))
  rec <- ferx:::.ferx_cvpc_records(sim, data, 2L)
  expect_identical(rec$obs$ARM, c("c", "a", "b"))
  expect_identical(rec$obs$DV, c(12, 10, 11))
  expect_identical(dim(rec$y_sim), c(3L, 2L))
  expect_identical(rec$y_sim[, 1L], c(3, 1, 2))
  expect_identical(rec$y_sim[, 2L], c(6, 4, 5))
  refusal <- function(expr, text) {
    e <- tryCatch(expr, error = function(e) e)
    expect_s3_class(e, "ferx_vpc_error")
    msg <- conditionMessage(e)
    expect_match(msg, paste0(
      "ferx_contrast_vpc() could not pair the simulation with the fit's ",
      "observations by (CMT, ID, TIME, occurrence): ", text,
      ". This is a ferx bug"), fixed = TRUE)
    for (no in c("ferx_vpc()", "by position", "binary or time-to-event")) {
      expect_no_match(msg, no, fixed = TRUE)
    }
  }
  refusal(ferx:::.ferx_cvpc_records(sim, data[-3L, ], 2L), paste0(
    "1 of replicate 1's 3 records have no observation record in the data ",
    "(first: ID 2, CMT 1, TIME 0)"))
  refusal(ferx:::.ferx_cvpc_records(sim[-5L, ], data, 2L),
          "replicate 2 matches 2 of the fit's 3 observations")
})

# Every simulated contrast of `cv` (within STUDY, by ARM, ref 0, the default
# seed) equals the hand pairing of the same ferx_simulate() call: the active
# arm's DV_SIM minus the reference arm's, looked up by (SIM, ID, TIME) on
# endpoint `cmt`. `d` is the data (all columns character); `...` goes to
# ferx_simulate() as it went to ferx_contrast_vpc().
expect_cv_hand_paired <- function(cv, fit, d, cmt, ...) {
  sim <- suppressWarnings(ferx_simulate(fit$model_path, fit$data_path,
                                        n_sim = cv$n_sim, seed = 42L,
                                        fit = fit, ...))
  s <- sim[sim$CMT == cmt & is.na(sim$OBSERVED), ]
  subj <- unique(d[, c("ID", "STUDY", "ARM")])
  id_of <- function(arm) {
    subj$ID[match(paste(cv$sim$STUDY, arm), paste(subj$STUDY, subj$ARM))]
  }
  val <- function(id) {
    s$DV_SIM[match(paste(cv$sim$SIM, id, cv$sim$TIME),
                   paste(s$SIM, s$ID, s$TIME))]
  }
  want <- val(id_of(1)) - val(id_of(0))
  expect_false(anyNA(want))
  expect_equal(cv$sim$CONTRAST, want)
}

# `d` (all columns character) with ARM = subject index mod 2 and STUDY =
# subject index / 2 rounded up, written to a CSV; its path.
with_study_arms <- function(d) {
  i <- match(d$ID, unique(d$ID))
  d$ARM <- as.character(i %% 2L)
  d$STUDY <- as.character(ceiling(i / 2))
  p <- tempfile(fileext = ".csv")
  utils::write.csv(d, p, row.names = FALSE, quote = FALSE)
  p
}

test_that("a joint PK-TTE fit: the continuous records pair, the event records are left out (#873 review 3)", {
  # Mutation: the records read from the data file, whose EVID 0 event
  # records have no simulated partner (refused as a ferx bug).
  ex <- ferx_example("pktte_joint")
  data <- with_study_arms(utils::read.csv(ex$data, colClasses = "character"))
  fit <- suppressWarnings(ferx_fit(ex$model, data, verbose = FALSE,
                                   covariance = FALSE,
                                   settings = list(maxiter = 30L)))
  cv <- suppressWarnings(ferx_contrast_vpc(fit, within = "STUDY", by = "ARM",
                                           ref = 0, cmt = 2, n_sim = 20L,
                                           horizon = 200))
  expect_identical(nrow(cv$pairs), 6L)
  expect_setequal(cv$pairs$TIME, c(2, 8))
  d <- utils::read.csv(data, colClasses = "character")
  expect_cv_hand_paired(cv, fit, d, cmt = 2, horizon = 200)
})

test_that("a data selection the simulation applies: the contrast pairs the records it simulates (#873 review 2, 3)", {
  # Mutations: the records read from the data file (110 data records against
  # 108 simulated: refused as a ferx bug); a missing CMT cell keyed as NA
  # (every record refused).
  ex <- ferx_example("warfarin_data_selection")
  w <- utils::read.csv(ex$data, colClasses = "character")
  w$CMT[w$EVID == "0"] <- "."
  data <- with_study_arms(w)
  fit <- suppressWarnings(ferx_fit(ex$model, data, verbose = FALSE,
                                   covariance = FALSE,
                                   settings = list(maxiter = 30L)))
  cv <- suppressWarnings(ferx_contrast_vpc(fit, within = "STUDY", by = "ARM",
                                           ref = 0, n_sim = 20L,
                                           selection = "fit"))
  # Subjects 7 and 8 (study 4) lose their TIME 120 record to the selection.
  expect_identical(nrow(cv$pairs), 54L)
  expect_false(any(cv$pairs$STUDY == 4 & cv$pairs$TIME == 120))
  d <- utils::read.csv(data, colClasses = "character")
  expect_cv_hand_paired(cv, fit, d, cmt = 1, selection = "fit")
})

test_that("a joint continuous + discrete fit: each record pairs with its own simulated rows (#872)", {
  # Mutations: positional pairing (refused: the engine emits a subject's PK
  # rows before its binary and count rows); the pairing key at 17 digits
  # (refused on the 17-digit TIME where R parses it apart from the engine).
  check <- function(fit, d) {
    cv <- suppressWarnings(ferx_contrast_vpc(fit, within = "STUDY", by = "ARM",
                                             ref = 0, cmt = 4, n_sim = 20L))
    expect_identical(nrow(cv$pairs), 15L)
    expect_setequal(cv$pairs$STUDY, 1:5)
    expect_cv_hand_paired(cv, fit, d, cmt = 4)
    cv
  }
  cv <- check(vpc_joint_fit(), vpc_joint_data())
  expect_setequal(cv$pairs$TIME, c(24, 48, 72))
  t17 <- "48.001711645206508"
  edit <- function(x) {
    x$TIME[x$STUDY == "1" & x$CMT == "4" & x$TIME == "48"] <- t17
    x
  }
  fit <- vpc_joint_fit(edit = edit, tag = "t17-study")
  cv <- check(fit, edit(vpc_joint_data()))
  expect_true(any(cv$pairs$TIME == as.numeric(t17)))
  # Only where R parses this TIME apart from the engine (no long double
  # strtod, arm64 macOS) can this leg catch the 17-digit mutation; the key
  # itself is checked on every platform in test-ferx_vpc.R (#873 review,
  # finding 1).
})

test_that("print() and plot() describe and draw the contrast", {
  fit <- mbma_fit()
  cv <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L)
  out <- capture.output(print(cv))
  expect_match(out[2L], "contrast: each DOSE vs DOSE == 0, within ID, on the observed DV scale",
               fixed = TRUE)
  expect_match(out[3L], "64 pairs from 6 ID levels; 20 replicates; band 5-95%",
               fixed = TRUE)
  n_out <- sum(cv$vpc$OBS_MED < cv$vpc$SIM_LO | cv$vpc$OBS_MED > cv$vpc$SIM_HI)
  expect_identical(out[4L], paste0("  observed median outside the band in ",
                                   n_out, " of 24 DOSE x TIME cells"))
  expect_length(out, 4L)
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(cv), cv)
  expect_identical(plot(cv, facet = "none"), cv)
})

test_that("a log(DV) readout: DV_SIM is put back on the data's scale before the contrast", {
  # warfarin_ltbs simulates on the log scale while the data hold DV on the
  # natural scale. Paired subjects (same sampling times) stand in for the
  # two arms of a study.
  ex <- ferx_example("warfarin_ltbs")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, covariance = FALSE,
                                   verbose = FALSE))
  d <- utils::read.csv(ex$data, na.strings = c(".", "NA"))
  d$STUDY <- ceiling(d$ID / 2)
  d$TRT <- (d$ID + 1) %% 2
  p <- tempfile(fileext = ".csv")
  utils::write.csv(d, p, row.names = FALSE, na = ".")
  covered <- function(cv) {
    mean(cv$pairs$CONTRAST >= cv$pairs$SIM_LO & cv$pairs$CONTRAST <= cv$pairs$SIM_HI)
  }

  obs <- ferx_contrast_vpc(fit, by = "TRT", ref = 0, within = "STUDY",
                           n_sim = 200L, data = p)
  expect_true(obs$sim_exponentiated)
  expect_equal(obs$pairs$CONTRAST, obs$pairs$DV_ACTIVE - obs$pairs$DV_REF)
  # Measured at 594151d: 52 of 55 observed contrasts (0.945) inside the 90%
  # band; without the back-transform 0.29 on this scale.
  expect_gt(covered(obs), 0.85)

  lg <- ferx_contrast_vpc(fit, by = "TRT", ref = 0, within = "STUDY",
                          n_sim = 200L, data = p, scale = "log")
  expect_equal(lg$pairs$CONTRAST, log(lg$pairs$DV_ACTIVE / lg$pairs$DV_REF))
  # Measured: 0.945; without the back-transform 0.745.
  expect_gt(covered(lg), 0.85)
  expect_match(capture.output(print(lg))[2L], "on the log scale (log ratio",
               fixed = TRUE)
})

test_that("two endpoints: refused without `cmt`, one contrast per endpoint with it (#569 review 1)", {
  # emax_pkpd as three two-arm studies. Asymmetric: the reference arm keeps
  # its PK records (CMT 2), the active arm its PD records (CMT 3); pairing on
  # study and time alone used to difference PD minus PK without a word.
  ex <- ferx_example("emax_pkpd")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, covariance = FALSE,
                                   verbose = FALSE))
  d <- utils::read.csv(ex$data, na.strings = ".")
  d <- d[d$ID <= 6, ]
  d$STUDY <- ceiling(d$ID / 2)
  d$DOSE <- ifelse(d$ID %% 2 == 1, 0, 1)
  write_na <- function(x) {
    p <- tempfile(fileext = ".csv")
    utils::write.csv(x, p, row.names = FALSE, na = ".")
    p
  }
  asym <- d[d$EVID == 1 | (d$DOSE == 0 & d$CMT == 2) | (d$DOSE == 1 & d$CMT == 3), ]
  msg <- paste0("The observation records span 2 compartments \\(CMT 2, 3\\)\\. ",
                "ferx_contrast_vpc\\(\\) pairs arms on STUDY and TIME only, so it ",
                "would difference one endpoint against another\\. Pass `cmt =` ",
                "naming the endpoint to contrast\\.")
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, within = "STUDY",
                                 n_sim = 5L, data = write_na(asym)), msg)
  # Both endpoints on both arms: the same refusal, not "pass `arm =`".
  p_both <- write_na(d)
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, within = "STUDY",
                                 n_sim = 5L, data = p_both), msg)

  # `cmt =` pairs that endpoint's records only, PD with PD, while the whole
  # file is simulated: the same contrasts as a file holding PD alone.
  obs <- d[d$EVID == 0, ]
  for (k in c(2L, 3L)) {
    cv <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, within = "STUDY",
                            cmt = k, n_sim = 20L, data = p_both)
    ref <- obs[obs$CMT == k & obs$DOSE == 0, c("STUDY", "TIME", "DV")]
    act <- obs[obs$CMT == k & obs$DOSE == 1, c("STUDY", "TIME", "DV")]
    want <- merge(act, ref, by = c("STUDY", "TIME"))
    got <- merge(cv$pairs, want, by = c("STUDY", "TIME"))
    expect_identical(nrow(cv$pairs), nrow(want), info = k)
    expect_equal(got$CONTRAST, got$DV.x - got$DV.y, info = k)
    expect_identical(cv$cmt, k)
  }
  expect_error(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, within = "STUDY",
                                 cmt = 9L, n_sim = 5L, data = p_both),
               "`cmt = 9` matches no observation record \\(observed CMT: 2, 3\\)\\.")
  # The asymmetric file: PK has no active arm, PD no reference.
  expect_error(
    suppressWarnings(ferx_contrast_vpc(fit, by = "DOSE", ref = 0, within = "STUDY",
                                       cmt = 3L, n_sim = 5L, data = write_na(asym))),
    "No observation record has DOSE == 0"
  )
})

test_that("a crossover pairs on time since period start via `time =` (#569 review 4)", {
  # warfarin_ltbs subjects paired into two-period "studies": the active
  # period runs a week (168 h) after the reference one, so the arms never
  # share a clock TIME. PTIME is the time since the period's dose.
  ex <- ferx_example("warfarin_ltbs")
  fit <- suppressWarnings(ferx_fit(ex$model, ex$data, covariance = FALSE,
                                   verbose = FALSE))
  d <- utils::read.csv(ex$data, na.strings = c(".", "NA"))
  d$STUDY <- ceiling(d$ID / 2)
  d$TRT <- (d$ID + 1) %% 2
  d$PTIME <- d$TIME
  write_na <- function(x) {
    p <- tempfile(fileext = ".csv")
    utils::write.csv(x, p, row.names = FALSE, na = ".")
    p
  }
  same_clock <- ferx_contrast_vpc(fit, by = "TRT", ref = 0, within = "STUDY",
                                  n_sim = 50L, seed = 9L, data = write_na(d))
  shifted <- d
  shifted$TIME[shifted$TRT == 1] <- shifted$TIME[shifted$TRT == 1] + 168
  p <- write_na(shifted)
  # On clock TIME nothing pairs (every cell also lacks a reference: warned).
  expect_error(
    suppressWarnings(ferx_contrast_vpc(fit, by = "TRT", ref = 0, within = "STUDY",
                                       n_sim = 5L, data = p)),
    "No study has both a reference arm \\(TRT == 0\\) and an active arm at the same TIME"
  )
  cv <- ferx_contrast_vpc(fit, by = "TRT", ref = 0, within = "STUDY",
                          time = "PTIME", n_sim = 50L, seed = 9L, data = p)
  expect_identical(nrow(cv$pairs), nrow(same_clock$pairs))
  expect_identical(cv$pairs$TIME, same_clock$pairs$TIME)
  expect_equal(cv$pairs$CONTRAST, same_clock$pairs$CONTRAST)
  # The shifted period is the same single-dose design a week later, so the
  # simulated contrasts agree too.
  expect_equal(cv$pairs$SIM_MED, same_clock$pairs$SIM_MED, tolerance = 1e-6)
  expect_identical(cv$time, "PTIME")
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(cv, facet = "none"), cv)
})

test_that("censored records (CENS != 0) are left out, in one warning (#569 review 5)", {
  fit <- mbma_fit()
  d <- mbma_rows()
  d$CENS <- 0L
  # One active record, and the reference record of another cell.
  d$CENS[d$ID == 1 & d$DOSE == 25 & d$TIME == 8] <- 1L
  d$CENS[d$ID == 2 & d$DOSE == 0 & d$TIME == 2] <- 1L
  res <- collect_warnings(
    ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L,
                      data = write_rows(d))
  )
  cens_w <- grep("censored", res$warnings, value = TRUE)
  expect_identical(cens_w, paste0(
    "ferx_contrast_vpc: 2 censored observation records (CENS != 0) are left ",
    "out of the contrast: a censored DV is a limit, not a measurement, and ",
    "the simulation does not censor."
  ))
  # The cell whose reference was censored has no reference left.
  expect_true(any(grepl("lacks one at some times \\(2\\)", res$warnings)))
  cv <- res$value
  expect_false(any(cv$pairs$ID == "1" & cv$pairs$DOSE == 25 & cv$pairs$TIME == 8))
  expect_false(any(cv$pairs$ID == "2" & cv$pairs$TIME == 2))
  n_act_2_t2 <- sum(d$ID == 2 & d$DOSE != 0 & d$TIME == 2)
  expect_identical(nrow(cv$pairs), sum(d$DOSE != 0) - 1L - n_act_2_t2)
})

test_that("an ID spelled with leading zeros pairs like the plain one (#569 review 3)", {
  fit <- mbma_fit()
  d <- utils::read.csv(ferx_example("mbma_placebo")$data,
                       colClasses = c(ID = "character"))
  plain <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L, seed = 5L)
  d$ID <- sprintf("%03d", as.integer(d$ID))
  p <- tempfile(fileext = ".csv")
  utils::write.csv(d, p, row.names = FALSE, quote = FALSE)
  padded <- ferx_contrast_vpc(fit, by = "DOSE", ref = 0, n_sim = 20L, seed = 5L,
                              data = p)
  expect_identical(unique(padded$pairs$ID), sprintf("%03d", 1:6))
  expect_equal(padded$pairs$CONTRAST, plain$pairs$CONTRAST)
  expect_identical(nrow(padded$pairs), nrow(plain$pairs))
})

test_that("only `log(DV) ~` is a readout the engine simulates off the data's scale", {
  detect <- function(lines) {
    m <- tempfile(fileext = ".ferx")
    writeLines(c("[error_model]", lines), m)
    ferx:::.ferx_cvpc_log_dv_readout(m)
  }
  expect_true(detect("  log(DV) ~ additive(ADD_LOG)"))
  expect_true(detect("  LOG( DV )~additive(ADD_LOG)"))
  expect_true(detect("  CMT=2: log(DV) ~ additive(ADD_LOG)"))
  expect_false(detect("  DV ~ log_additive(ADD_LOG)"))
  expect_false(detect("  DV ~ additive(ADD_ERR) weight = SE"))
  expect_false(detect("  # log(DV) ~ additive(ADD_LOG)"))
})

test_that("scale = 'expit' and 'logit' transform both sides alike", {
  f <- ferx:::.ferx_cvpc_transform
  expect_equal(f("expit")(0), 0.5)
  expect_equal(f("logit")(0.5), 0)
  expect_identical(f("observed")(c(1, -2)), c(1, -2))
  expect_true(is.nan(f("log")(-1)))
})

test_that("the records pair with their data records by ROW when the simulation carries it (ferx-core #3591)", {
  # Two data records share (ID, CMT, TIME) and a data selection simulates only
  # the second (data-file row 5). By key, occurrence 1 reads the first twin's
  # columns; ROW reads its own. Mutations: ROW left out of replicate 1's
  # columns, or the ROW branch of .ferx_data_record_match() removed (ARM "a").
  data <- data.frame(ID = c("1", "1", "1"), TIME = c(0, 1, 1),
                     DV = c(10, 11, 12), ARM = c("x", "a", "b"))
  attr(data, "data_row") <- c(2L, 4L, 5L)
  sim <- data.frame(SIM = rep(1:2, each = 2L), ID = "1", TIME = c(0, 1, 0, 1),
                    CMT = 1, DV_SIM = c(1, 2, 3, 4), OBSERVED = NA,
                    ROW = c(2L, 5L, 2L, 5L))
  rec <- ferx:::.ferx_cvpc_records(sim, data, 2L)
  expect_identical(rec$obs$ARM, c("x", "b"))
  expect_identical(rec$y_sim[, 2L], c(3, 4))
  # The same simulation without ROW (a ferx before it) falls back to the key.
  rec <- ferx:::.ferx_cvpc_records(sim[names(sim) != "ROW"], data, 2L)
  expect_identical(rec$obs$ARM, c("x", "a"))
  # Neither ROW nor the key finds a record: refused, naming the key.
  e <- tryCatch(ferx:::.ferx_cvpc_records(transform(sim, ROW = ROW + 10L,
                                                    TIME = TIME + 10),
                                          data, 2L),
                error = function(e) e)
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e),
               "observations by (CMT, ID, TIME, occurrence): 2 of replicate 1's 2",
               fixed = TRUE)
})
