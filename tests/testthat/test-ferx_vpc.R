# Tests for ferx_vpc() (#787): the continuous VPC / pcVPC adapter over
# vpc::vpc(). Each block names the mutation of R/ferx_vpc.R it must catch.

skip_if_not_installed("vpc")

# A fit of a bundled example, cached per (example, ID style, data edit).
# `ids = "text"` rewrites every subject ID to "S<id>", so each row is also
# checked on IDs that are not numbers (#786: an ID is the subject's text).
# `edit` is a function of the data frame (all columns character) returning
# the edited data; `tag` names it in the cache.
vpc_fit <- local({
  cache <- list()
  function(name, ids = c("numeric", "text"), edit = NULL, tag = "",
           bloq_method = NULL) {
    ids <- match.arg(ids)
    key <- paste(name, ids, tag, bloq_method %||% "", sep = "/")
    if (is.null(cache[[key]])) {
      ex <- ferx_example(name)
      data <- ex$data
      if (ids == "text" || !is.null(edit)) {
        d <- utils::read.csv(ex$data, colClasses = "character",
                             check.names = FALSE)
        if (ids == "text") d$ID <- paste0("S", d$ID)
        if (!is.null(edit)) d <- edit(d)
        data <- tempfile(fileext = ".csv")
        utils::write.csv(d, data, row.names = FALSE, quote = FALSE)
      }
      args <- list(ex$model, data, verbose = FALSE, covariance = FALSE,
                   settings = list(maxiter = 30L))
      if (!is.null(bloq_method)) args$bloq_method <- bloq_method
      cache[[key]] <<- suppressWarnings(do.call(ferx_fit, args))
    }
    cache[[key]]
  }
})

# The Gaussian rows of a fit's sdtab, as ferx_vpc() reads them.
vpc_obs <- function(fit) {
  fit$sdtab[.fitrx_sdtab_blocks(fit)$gaussian, , drop = FALSE]
}

vpc_err <- function(expr) {
  tryCatch({
    expr
    NULL
  }, error = function(e) e)
}

for (ids in c("numeric", "text")) {

  test_that(paste0("plain VPC: every replicate simulates exactly the fit's observations (", ids, " IDs)"), {
    # Mutation: the match replaced by a positional rep() of the sim rows.
    fit <- vpc_fit("warfarin", ids)
    obs <- vpc_obs(fit)
    db <- ferx_vpc(fit, n_sim = 20L, vpcdb = TRUE)
    expect_equal(nrow(db$obs), nrow(obs))
    expect_equal(nrow(db$sim), 20L * nrow(obs))
    expect_type(db$sim$id, "character")
    expect_false(anyNA(db$sim$id))
    for (r in c(1L, 7L, 20L)) {
      s <- db$sim[db$sim$sim == r, ]
      expect_identical(as.character(s$id), as.character(obs$ID))
      expect_equal(s$idv, obs$TIME)
    }
    if (ids == "text") expect_true(all(startsWith(db$obs$id, "S")))
  })

  test_that(paste0("data selection: the rows the fit ignored are not simulated (", ids, " IDs)"), {
    # Mutations: a positional join; the occurrence index dropped from the key
    # (see the duplicate-time block below for the latter).
    fit <- vpc_fit("warfarin_data_selection", ids)
    obs <- vpc_obs(fit)
    expect_equal(nrow(obs), 108L)
    db <- ferx_vpc(fit, n_sim = 10L, vpcdb = TRUE)
    expect_equal(nrow(db$sim), 10L * 108L)
    pre <- if (ids == "text") "S" else ""
    ignored <- paste0(pre, c("7", "8"), "|", 120)
    expect_false(any(paste(db$sim$id, db$sim$idv, sep = "|") %in% ignored))
    s <- db$sim[db$sim$sim == 3L, ]
    expect_identical(as.character(s$id), as.character(obs$ID))
    expect_equal(s$idv, obs$TIME)
  })

  test_that(paste0("repeated times pair by occurrence, each sim row used once (", ids, " IDs)"), {
    # Mutation: the occurrence index dropped from the key - both observations
    # at the repeated time then pair with the first simulated row.
    dup <- function(d) {
      i <- which(d$ID %in% c("1", "S1") & d$EVID == "0")[[3L]]
      extra <- d[i, ]
      extra$DV <- format(as.numeric(d$DV[i]) * 1.1)
      rbind(d[seq_len(i), ], extra, d[-seq_len(i), ])
    }
    fit <- vpc_fit("warfarin", ids, edit = dup, tag = "dup")
    obs <- vpc_obs(fit)
    k <- paste(obs$ID, obs$TIME)
    rows <- which(k %in% k[duplicated(k)])
    expect_length(rows, 2L)
    db <- ferx_vpc(fit, n_sim = 5L, vpcdb = TRUE)
    for (r in 1:5) {
      v <- db$sim$dv[db$sim$sim == r][rows]
      expect_false(isTRUE(all.equal(v[[1L]], v[[2L]])))
    }
  })

  test_that(paste0("pcVPC: each sim row carries its observation's PRED, and vpc corrects by the closed form (", ids, " IDs)"), {
    # Mutations: PRED attached in obs order to sim rows that are not; PRED
    # taken from IPRED.
    fit <- vpc_fit("warfarin", ids)
    obs <- vpc_obs(fit)
    key_obs <- paste(obs$ID, obs$TIME)
    for (lb in c(0, 0.5)) {
      db <- ferx_vpc(fit, n_sim = 20L, pred_corr = TRUE,
                     pred_corr_lower_bnd = lb, vpcdb = TRUE)
      m <- match(paste(db$sim$id, db$sim$idv), key_obs)
      expect_false(anyNA(m))
      expect_equal(db$sim$pred, obs$PRED[m])
      o <- db$obs
      i <- o$bin == 1
      expect_gt(sum(i), 5L)
      mo <- match(paste(o$id[i], o$idv[i]), key_obs)
      pred <- obs$PRED[mo]
      pred_bin <- stats::median(pred)
      hand <- lb + (obs$DV[mo] - lb) * (pred_bin - lb) / (pred - lb)
      expect_equal(o$dv[i], hand, tolerance = 1e-12)
    }
  })

  test_that(paste0("censoring: CENS = 1 observations are coded below the LLOQ, which comes from them (", ids, " IDs)"), {
    # Mutations: the censoring code removed (the 10 rows come back at DV = 2,
    # which vpc does not count as censored); the code put back to NA, which
    # vpc >= 1.3.5 drops (#824).
    for (bm in list(NULL, "drop")) {
      fit <- vpc_fit("warfarin_bloq", ids, bloq_method = bm)
      obs <- vpc_obs(fit)
      cens <- obs$CENS %in% 1
      expect_equal(sum(cens), 10L)
      # What ferx_vpc() hands to vpc: every row, censored ones finite and
      # strictly below the limit.
      fr <- .ferx_vpc_frames(fit, n_sim = 2L, seed = 1L, cmt = NULL,
                             stratify = NULL, lloq = NULL, uloq = NULL,
                             horizon = NULL)
      expect_equal(nrow(fr$obs), nrow(obs))
      expect_equal(fr$lloq, 2)
      expect_null(fr$uloq)
      expect_equal(fr$obs$DV[cens], rep(-1, 10L))
      expect_equal(fr$obs$DV[!cens], obs$DV[!cens])
      # What vpc made of it: the same rows, the censored ones its own censored
      # code (NA in vpc 1.2.4, -Inf in 1.3.x), the rest observed values.
      db <- ferx_vpc(fit, n_sim = 5L, vpcdb = TRUE)
      expect_equal(nrow(db$obs), nrow(obs))
      expect_false(any(is.finite(db$obs$dv[cens])))
      expect_true(all(is.finite(db$obs$dv[!cens])))
      expect_equal(db$lloq, 2)
    }
  })

  test_that(paste0("censoring: the observed percentiles count the censored rows (", ids, " IDs)"), {
    # #824's reproduction. In the last bin (96-121 h) the observed median is
    # below the LLOQ, so vpc reports it as censored (NA). Mutation: censored
    # rows coded NA - vpc >= 1.3.5 drops them and reports obs50 = 2.705.
    fit <- vpc_fit("warfarin_bloq", ids)
    db <- suppressWarnings(ferx_vpc(
      fit, n_sim = 20L, seed = 1L, vpcdb = TRUE,
      bins = c(0, 2, 6, 12, 24, 48, 72, 96, 121)
    ))
    aggr <- as.data.frame(db$aggr_obs)
    expect_equal(nrow(aggr), 8L)
    expect_true(is.na(aggr$obs5[[8L]]))
    expect_true(is.na(aggr$obs50[[8L]]))
    expect_equal(aggr$obs95[[8L]], 3.431, tolerance = 1e-3)
  })

  test_that(paste0("pcVPC with a limit is refused before simulating on vpc < 1.2.9, naming it (", ids, " IDs)"), {
    # Mutations: the refusal removed (vpc 1.2.4 then fails in quantile());
    # the version gate removed (1.2.9 refused); the gate's boundary moved.
    fit <- vpc_fit("warfarin_bloq", ids)
    local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
    local({
      local_mocked_bindings(.ferx_vpc_version = function() package_version("1.2.8"))
      e <- vpc_err(ferx_vpc(fit, n_sim = 5L, pred_corr = TRUE))
      expect_s3_class(e, "ferx_vpc_error")
      expect_match(conditionMessage(e), "^vpc 1\\.2\\.8 cannot draw a prediction-corrected VPC")
      expect_match(conditionMessage(e),
                   "(lloq = 2, taken from the fit's censored observations):",
                   fixed = TRUE)
      expect_match(conditionMessage(e), "vpc 1.2.9 and later handle it", fixed = TRUE)
      expect_match(conditionMessage(e), "pred_corr = FALSE", fixed = TRUE)
      e <- vpc_err(ferx_vpc(vpc_fit("warfarin", ids), n_sim = 5L,
                            pred_corr = TRUE, uloq = 20))
      expect_s3_class(e, "ferx_vpc_error")
      expect_match(conditionMessage(e), "(uloq = 20):", fixed = TRUE)
    })
    # From 1.2.9 on there is no refusal: the call gets as far as simulating.
    for (v in c("1.2.9", "1.3.8")) {
      local_mocked_bindings(.ferx_vpc_version = function() package_version(v))
      e <- vpc_err(ferx_vpc(fit, n_sim = 5L, pred_corr = TRUE))
      expect_false(inherits(e, "ferx_vpc_error"))
      expect_identical(conditionMessage(e), "simulated")
    }
  })

  test_that(paste0("pcVPC with a limit runs on vpc >= 1.2.9 (", ids, " IDs)"), {
    skip_if(utils::packageVersion("vpc") < "1.2.9", "needs vpc >= 1.2.9")
    fit <- vpc_fit("warfarin_bloq", ids)
    db <- suppressWarnings(ferx_vpc(fit, n_sim = 20L, pred_corr = TRUE,
                                    vpcdb = TRUE))
    obs <- vpc_obs(fit)
    expect_equal(nrow(db$obs), nrow(obs))
    expect_false(any(is.finite(db$obs$dv[obs$CENS %in% 1])))
  })

  test_that(paste0("several LLOQ values are refused unless lloq is given (", ids, " IDs)"), {
    # Mutation: the default silently takes one of the values.
    two_lloq <- function(d) {
      i <- d$CENS == "1" & d$ID %in% unique(d$ID[d$CENS == "1"])[[1L]]
      d$DV[i] <- "1.5"
      d
    }
    fit <- vpc_fit("warfarin_bloq", ids, edit = two_lloq, tag = "two_lloq")
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), "values (1.5, 2),", fixed = TRUE)
    expect_match(conditionMessage(e), "single `lloq`", fixed = TRUE)
    expect_match(conditionMessage(e), "`lloq =`", fixed = TRUE)
    db <- ferx_vpc(fit, n_sim = 5L, lloq = 2, vpcdb = TRUE)
    expect_equal(db$lloq, 2)
    expect_false(any(is.finite(db$obs$dv[vpc_obs(fit)$CENS %in% 1])))
  })

  test_that(paste0("ULOQ: CENS = -1 observations are coded above the ULOQ, which comes from them (", ids, " IDs)"), {
    # Mutation: CENS = -1 never marked as censored (review round 1, #1).
    above_only <- function(d) {
      d$CENS[d$CENS == "1"] <- "0"
      i <- which(d$EVID == "0" & d$CENS == "0")[c(2L, 3L, 13L)]
      d$CENS[i] <- "-1"
      d$DV[i] <- "15"
      d
    }
    fit <- vpc_fit("warfarin_bloq", ids, edit = above_only, tag = "uloq")
    obs <- vpc_obs(fit)
    above <- obs$CENS %in% -1
    expect_equal(sum(above), 3L)
    expect_false(any(obs$CENS %in% 1))
    fr <- .ferx_vpc_frames(fit, n_sim = 2L, seed = 1L, cmt = NULL,
                           stratify = NULL, lloq = NULL, uloq = NULL,
                           horizon = NULL)
    expect_equal(nrow(fr$obs), nrow(obs))
    expect_equal(fr$obs$DV[above], rep(31, 3L))
    db <- ferx_vpc(fit, n_sim = 5L, vpcdb = TRUE)
    expect_equal(nrow(db$obs), nrow(obs))
    expect_false(any(is.finite(db$obs$dv[above])))
    expect_true(all(is.finite(db$obs$dv[!above])))
    expect_equal(db$uloq, 15)
    expect_null(db$lloq)
  })

  test_that(paste0("censored on both sides: refused, whatever limit is given (", ids, " IDs)"), {
    # Review round 2, 2a: one limit counts the other side's censored rows on
    # the wrong side of vpc's percentiles. Mutation: the both-sides refusal
    # removed (lloq = 2 then runs, and no refusal is raised).
    both <- function(d) {
      i <- which(d$EVID == "0" & d$CENS == "0")[c(2L, 3L, 13L)]
      d$CENS[i] <- "-1"
      d$DV[i] <- "15"
      d
    }
    fit <- vpc_fit("warfarin_bloq", ids, edit = both, tag = "both")
    expect_equal(sum(vpc_obs(fit)$CENS %in% c(1, -1)), 13L)
    local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
    for (args in list(list(), list(lloq = 2), list(uloq = 15))) {
      e <- vpc_err(do.call(ferx_vpc, c(list(fit, n_sim = 5L), args)))
      expect_s3_class(e, "ferx_vpc_error")
      expect_match(conditionMessage(e),
                   "(DV 2 with CENS = 1, DV 15 with CENS = -1)", fixed = TRUE)
      expect_match(conditionMessage(e), "cannot draw a VPC of this fit", fixed = TRUE)
    }
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, lloq = 2, uloq = 15))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), "not both", fixed = TRUE)
  })

  test_that(paste0("a limit on the other side from the fit's censoring is refused (", ids, " IDs)"), {
    # Review round 2, 2a (the mirror case). Mutations: either opposite-side
    # refusal removed.
    above_only <- function(d) {
      d$CENS[d$CENS == "1"] <- "0"
      i <- which(d$EVID == "0" & d$CENS == "0")[c(2L, 3L, 13L)]
      d$CENS[i] <- "-1"
      d$DV[i] <- "15"
      d
    }
    below <- vpc_fit("warfarin_bloq", ids)
    above <- vpc_fit("warfarin_bloq", ids, edit = above_only, tag = "uloq")
    local({
      local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
      e <- vpc_err(ferx_vpc(below, n_sim = 5L, uloq = 15))
      expect_s3_class(e, "ferx_vpc_error")
      expect_match(conditionMessage(e), "below the LLOQ (CENS = 1)", fixed = TRUE)
      expect_match(conditionMessage(e), "Pass `lloq =` instead", fixed = TRUE)
      e <- vpc_err(ferx_vpc(above, n_sim = 5L, lloq = 2))
      expect_s3_class(e, "ferx_vpc_error")
      expect_match(conditionMessage(e), "above the ULOQ (CENS = -1)", fixed = TRUE)
      expect_match(conditionMessage(e), "Pass `uloq =` instead", fixed = TRUE)
    })
    # The limit on the fit's own side runs.
    db <- ferx_vpc(above, n_sim = 5L, uloq = 15, vpcdb = TRUE)
    expect_equal(db$uloq, 15)
    expect_false(any(is.finite(db$obs$dv[vpc_obs(above)$CENS %in% -1])))
  })

  test_that(paste0("several endpoints: cmt = NULL refused, cmt picks one in obs and sim (", ids, " IDs)"), {
    # Mutation: CMT dropped from the key (PK and PD share times, so CMT 3
    # observations then pair with CMT 2 simulations).
    fit <- vpc_fit("emax_pkpd", ids)
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), "CMT 2, 3", fixed = TRUE)
    expect_match(conditionMessage(e), "`cmt =`", fixed = TRUE)
    expect_no_match(conditionMessage(e), "invalid")
    for (c in c(2, 3)) {
      db <- ferx_vpc(fit, n_sim = 5L, cmt = c, vpcdb = TRUE)
      n <- sum(vpc_obs(fit)$CMT == c)
      expect_equal(nrow(db$obs), n)
      expect_equal(nrow(db$sim), 5L * n)
      expect_true(all(db$obs$CMT == c))
      expect_true(all(db$sim$CMT == c))
    }
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 7))
    expect_match(conditionMessage(e), "its continuous endpoints are CMT 2, 3.",
                 fixed = TRUE)
  })

  test_that(paste0("stratify = \"CMT\" with no cmt shows every continuous endpoint (", ids, " IDs)"), {
    # Mutation: the CMT filter applied regardless of stratify (review round 1, #3).
    fit <- vpc_fit("emax_pkpd", ids)
    obs <- vpc_obs(fit)
    db <- ferx_vpc(fit, n_sim = 5L, stratify = "CMT", vpcdb = TRUE)
    expect_equal(nrow(db$obs), nrow(obs))
    expect_equal(nrow(db$sim), 5L * nrow(obs))
    expect_equal(as.numeric(table(db$obs$CMT)[c("2", "3")]), c(15, 12))
    expect_setequal(as.character(unique(db$obs$strat)), c("2", "3"))
    expect_identical(as.character(db$sim$strat), rep(as.character(db$obs$strat), 5L))
  })

  test_that(paste0("joint PK-TTE: horizon is required and named; with it the continuous rows match (", ids, " IDs)"), {
    # Mutation: the E_SIMULATE_HORIZON rewrite removed (the engine's message
    # names `[simulation] horizon`, not ferx_vpc()'s argument).
    fit <- vpc_fit("pktte_joint", ids)
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
    expect_s3_class(e, "ferx_vpc_error")
    # Still the engine's refusal for a `ferx_engine_error` handler (#893
    # review 2). Mutation: "ferx_engine_error" dropped from
    # .ferx_vpc_engine_stop()'s classes.
    expect_s3_class(e, "ferx_engine_error")
    expect_identical(e$code, "E_SIMULATE_HORIZON")
    expect_match(conditionMessage(e), "`horizon =`", fixed = TRUE)
    expect_match(conditionMessage(e), "ferx_vpc()", fixed = TRUE)
    expect_no_match(conditionMessage(e), "ferx_vpc_tte", fixed = TRUE)
    expect_match(conditionMessage(e),
                 "The VPC still shows the endpoint `cmt` picks, not the time-to-event one.",
                 fixed = TRUE)
    db <- ferx_vpc(fit, n_sim = 5L, horizon = 200, vpcdb = TRUE)
    obs <- vpc_obs(fit)
    expect_equal(nrow(db$obs), 12L)
    expect_equal(nrow(db$sim), 5L * 12L)
    expect_true(all(db$sim$CMT == 2))
    # The TTE endpoint is refused as a `cmt`, pointing at ferx_vpc_tte().
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, horizon = 200, cmt = 3))
    expect_match(conditionMessage(e), "CMT 2", fixed = TRUE)
    expect_match(conditionMessage(e), "ferx_vpc_tte()", fixed = TRUE)
  })

  test_that(paste0("stratify: a data column reaches obs and sim, an MDV = 1 record included (", ids, " IDs)"), {
    # Mutation: the column attached to obs only.
    strat <- function(d) {
      d$WT_GROUP <- ifelse(as.integer(sub("^S", "", d$ID)) %% 2L == 0L,
                           "even", "odd")
      i <- which(d$ID %in% c("2", "S2") & d$EVID == "0")[[2L]]
      extra <- d[i, ]
      extra$TIME <- format(as.numeric(d$TIME[i]) + 0.25)
      extra$DV <- "."
      extra$MDV <- "1"
      extra$WT_GROUP <- "mdv"
      rbind(d[seq_len(i), ], extra, d[-seq_len(i), ])
    }
    fit <- vpc_fit("warfarin", ids, edit = strat, tag = "strat")
    db <- ferx_vpc(fit, n_sim = 5L, stratify = "WT_GROUP", vpcdb = TRUE)
    want <- ifelse(as.integer(sub("^S", "", db$obs$id)) %% 2L == 0L,
                   "even", "odd")
    expect_identical(db$obs$WT_GROUP, want)
    want_sim <- ifelse(as.integer(sub("^S", "", db$sim$id)) %% 2L == 0L,
                       "even", "odd")
    expect_identical(db$sim$WT_GROUP, want_sim)
    expect_false("mdv" %in% c(db$obs$WT_GROUP, db$sim$WT_GROUP))
    expect_setequal(unique(db$obs$strat), c("even", "odd"))
  })

  # -- idv: the x axis (#826). warfarin_iov doses at 0 and 120 h, so TAD and
  # TIME differ on every second-occasion row. --

  test_that(paste0("idv = \"TAD\": obs and every replicate sit at the observation's sdtab TAD (", ids, " IDs)"), {
    # Mutations: idv not passed to vpc (x stays TIME); the sim rows' x taken
    # from their own TIME instead of the matched observation's TAD.
    fit <- vpc_fit("warfarin_iov", ids)
    obs <- vpc_obs(fit)
    expect_true(sum(abs(obs$TAD - obs$TIME) > 1) > 50L)
    db <- ferx_vpc(fit, n_sim = 10L, idv = "TAD", vpcdb = TRUE)
    expect_equal(db$xlab, "TAD")
    expect_equal(nrow(db$obs), nrow(obs))
    expect_equal(db$obs$idv, obs$TAD)
    expect_identical(as.character(db$obs$id), as.character(obs$ID))
    for (r in c(1L, 4L, 10L)) {
      s <- db$sim[db$sim$sim == r, ]
      expect_identical(as.character(s$id), as.character(obs$ID))
      expect_equal(s$idv, obs$TAD)
      expect_equal(s$TIME, obs$TIME)
    }
    expect_lte(max(db$bins), max(obs$TAD) + 1e-8)
    # The default is still TIME.
    db0 <- ferx_vpc(fit, n_sim = 2L, vpcdb = TRUE)
    expect_equal(db0$obs$idv, obs$TIME)
    expect_equal(db0$xlab, "TIME")
  })

  test_that(paste0("idv = \"TAD\" with stratify = \"OCC\" and pred_corr: one panel per occasion, PRED per row (", ids, " IDs)"), {
    # Mutations: the stratum or PRED attached out of step with the x value.
    fit <- vpc_fit("warfarin_iov", ids)
    obs <- vpc_obs(fit)
    db <- ferx_vpc(fit, n_sim = 5L, idv = "TAD", stratify = "OCC",
                   pred_corr = TRUE, vpcdb = TRUE)
    expect_equal(as.numeric(db$obs$OCC), as.numeric(obs$OCC))
    expect_setequal(unique(as.character(db$obs$strat)), c("1", "2"))
    for (r in c(1L, 5L)) {
      s <- db$sim[db$sim$sim == r, ]
      expect_equal(as.numeric(s$OCC), as.numeric(obs$OCC))
      expect_equal(s$idv, obs$TAD)
      expect_equal(s$pred, obs$PRED)
    }
  })

  test_that(paste0("idv = \"TAD\" on a censored fit: the coding and the limit are unchanged (", ids, " IDs)"), {
    # warfarin_iov with every DV below 2 censored at 2 (CENS = 1), so the
    # censored rows include second-occasion troughs whose TAD is not their
    # TIME. Mutations: the x taken from TIME; the coding lost under idv.
    bloq <- function(d) {
      low <- d$EVID == "0" & suppressWarnings(as.numeric(d$DV)) < 2
      d$CENS <- ifelse(low, "1", "0")
      d$DV[low] <- "2"
      d
    }
    fit <- vpc_fit("warfarin_iov", ids, edit = bloq, tag = "bloq")
    obs <- vpc_obs(fit)
    cens <- obs$CENS %in% 1
    expect_gt(sum(cens & abs(obs$TAD - obs$TIME) > 1), 10L)
    fr <- .ferx_vpc_frames(fit, n_sim = 2L, seed = 1L, cmt = NULL,
                           stratify = NULL, lloq = NULL, uloq = NULL,
                           horizon = NULL, idv = "TAD")
    expect_equal(fr$lloq, 2)
    expect_equal(fr$obs$DV[cens], rep(-1, sum(cens)))
    expect_equal(fr$obs$TAD, obs$TAD)
    expect_equal(fr$sim$TAD, rep(obs$TAD, 2L))
    db <- ferx_vpc(fit, n_sim = 5L, idv = "TAD", vpcdb = TRUE)
    expect_false(any(is.finite(db$obs$dv[cens])))
    expect_equal(db$lloq, 2)
  })

  test_that(paste0("idv = \"TAD\": an observation before the first dose is left out of obs and sim, with a warning (", ids, " IDs)"), {
    # Subject 1's first dose moved from 0 h to 0.75 h, after its 0.5 h
    # sample, which then has no TAD (NaN). Mutations: the rows kept (vpc gets
    # an NA x); dropped from obs only (sim out of step).
    late <- function(d) {
      s1 <- which(d$ID %in% c("1", "S1"))
      dose <- s1[d$EVID[s1] == "1"][[1L]]
      first_obs <- s1[d$EVID[s1] == "0"][[1L]]
      d$TIME[dose] <- "0.75"
      d[c(setdiff(seq_len(first_obs), dose), dose,
          setdiff(seq_len(nrow(d)), seq_len(first_obs))), ]
    }
    fit <- vpc_fit("warfarin_iov", ids, edit = late, tag = "late")
    obs <- vpc_obs(fit)
    gone <- !is.finite(obs$TAD)
    expect_equal(sum(gone), 1L)
    expect_equal(obs$TIME[gone], 0.5)
    w <- NULL
    db <- withCallingHandlers(
      ferx_vpc(fit, n_sim = 4L, idv = "TAD", vpcdb = TRUE),
      ferx_vpc_idv_dropped = function(c) {
        w <<- c
        invokeRestart("muffleWarning")
      }
    )
    expect_s3_class(w, "ferx_vpc_idv_dropped")
    expect_match(conditionMessage(w), paste0("left out 1 of ", nrow(obs)),
                 fixed = TRUE)
    expect_match(conditionMessage(w), "first dose", fixed = TRUE)
    expect_equal(nrow(db$obs), nrow(obs) - 1L)
    expect_equal(db$obs$idv, obs$TAD[!gone])
    for (r in 1:4) {
      s <- db$sim[db$sim$sim == r, ]
      expect_identical(as.character(s$id), as.character(obs$ID[!gone]))
      expect_equal(s$idv, obs$TAD[!gone])
    }
    # Against TIME nothing is left out, and nothing is said.
    expect_no_warning(db0 <- ferx_vpc(fit, n_sim = 2L, vpcdb = TRUE))
    expect_equal(nrow(db0$obs), nrow(obs))
  })
}

test_that("idv refusals: shape, reserved columns, stratify overlap, unknown or non-numeric column (#826)", {
  # Mutation: each check removed. All refused before simulating.
  fit <- vpc_fit("warfarin_iov")
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  for (bad in list(3, c("TIME", "TAD"), NA_character_, "")) {
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, idv = bad))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), "single column name of fit$sdtab",
                 fixed = TRUE)
  }
  for (bad in c("ID", "DV", "PRED")) {
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, idv = bad))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), "already built from", fixed = TRUE)
  }
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, idv = "OCC", stratify = "OCC"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "also in `stratify`", fixed = TRUE)
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, idv = "TSLD"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "`idv = \"TSLD\"` is not a column of fit$sdtab",
               fixed = TRUE)
  expect_match(conditionMessage(e), "TAD", fixed = TRUE)
  expect_no_match(conditionMessage(e), "simulated", fixed = TRUE)
  e <- vpc_err(.ferx_vpc_idv_values(data.frame(GRP = "a"), "GRP"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "not numeric", fixed = TRUE)
})

test_that("a fit loaded from .fitrx gives the live fit's VPC data", {
  fit <- vpc_fit("warfarin")
  p <- tempfile(fileext = ".fitrx")
  ferx_save_fit(fit, p)
  loaded <- suppressWarnings(ferx_load_fit(p))
  a <- ferx_vpc(fit, n_sim = 5L, pred_corr = TRUE, vpcdb = TRUE)
  b <- ferx_vpc(loaded, n_sim = 5L, pred_corr = TRUE, vpcdb = TRUE)
  expect_equal(as.data.frame(b$obs), as.data.frame(a$obs))
  expect_equal(as.data.frame(b$sim), as.data.frame(a$sim))
})

test_that("the default plot is vpc's ggplot", {
  p <- ferx_vpc(vpc_fit("warfarin"), n_sim = 5L)
  expect_true(inherits(p, "ggplot"))
})

# -- User-facing text, one row per input class --

test_that("vpc not installed: the message names the package and how to install it", {
  # Mutation: the vpc check removed.
  local_mocked_bindings(.ferx_has_vpc = function() FALSE)
  e <- vpc_err(ferx_vpc("not a fit"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "needs the vpc package", fixed = TRUE)
  expect_match(conditionMessage(e), "install.packages(\"vpc\")", fixed = TRUE)
  expect_no_match(conditionMessage(e), "fit", fixed = TRUE)
})

test_that("not a ferx_fit: the message names ferx_fit() / ferx_load_fit()", {
  # Mutation: the inherits() check removed.
  e <- vpc_err(ferx_vpc(ferx_example("warfarin")$model))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "ferx_fit() or ferx_load_fit()", fixed = TRUE)
  expect_no_match(conditionMessage(e), "path")
})

test_that("no drawable rows: a TTE fit is pointed at the TTE VPCs (#865)", {
  # Mutation: the no-rows refusal removed, or its TTE sentence.
  fit <- vpc_fit("tte_weibull")
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "no endpoint ferx_vpc() can draw (a continuous, binary or count endpoint)",
               fixed = TRUE)
  expect_match(conditionMessage(e), "CMT 2 is a time-to-event endpoint: use ferx_vpc_tte() or ferx_vpc_cif()",
               fixed = TRUE)
  expect_no_match(conditionMessage(e), "vpc_cat", fixed = TRUE)
  expect_no_match(conditionMessage(e), "Markov", fixed = TRUE)
  expect_no_match(conditionMessage(e), "continuous observations", fixed = TRUE)
})

test_that("a DTMM fit is pointed at ferx_simulate(), a CTMM fit is refused as not simulable (#865, #870)", {
  # Mutations: the Markov sentences removed, the "time-to-event" branch taken,
  # or the DTMM and CTMM wordings swapped or merged.
  dtmm <- paste0("CMT 5 is a discrete-time Markov endpoint: ferx_simulate() draws ",
                 "its states (DV_SIM on CMT 5), but ferx_vpc() has no VPC for it yet.")
  fit <- vpc_fit("dtmm_2state")
  expect_equal(nrow(fit$sdtab), 0L)
  for (c in list(NULL, 5)) {
    e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = c))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), dtmm, fixed = TRUE)
    expect_no_match(conditionMessage(e), "cannot simulate", fixed = TRUE)
    expect_no_match(conditionMessage(e), "vpc_cat", fixed = TRUE)
    expect_no_match(conditionMessage(e), "has none", fixed = TRUE)
    expect_no_match(conditionMessage(e), "time-to-event", fixed = TRUE)
  }
  # The DTMM sentence's claim: ferx_simulate() gives state codes on that CMT.
  sim <- ferx_simulate(fit$model_path, fit$data_path, n_sim = 1L, seed = 1L, fit = fit)
  expect_true(nrow(sim[sim$CMT == 5, ]) > 0L)
  expect_true(all(sim$DV_SIM[sim$CMT == 5] %in% c(0, 1)))

  fit <- vpc_fit("ctmm_2state")
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "is a continuous-time Markov endpoint, which ferx cannot simulate yet, so it has no VPC.",
               fixed = TRUE)
  expect_no_match(conditionMessage(e), "ferx_simulate()", fixed = TRUE)
})

test_that("ferx_rust_model_endpoints() gives each declared endpoint's CMT and kind (#865)", {
  # Mutation: an endpoint_kind() arm mapped to another kind.
  ends <- function(name) {
    ferx:::ferx_rust_model_endpoints(normalizePath(ferx_example(name)$model))
  }
  expect_identical(ends("binary_logistic"), list(cmt = 3L, kind = "binary"))
  expect_identical(ends("count_poisson"), list(cmt = 1L, kind = "count"))
  expect_identical(ends("count_negbin")$kind, "count")
  expect_identical(ends("tte_weibull"), list(cmt = 2L, kind = "tte"))
  expect_identical(ends("rtte_exponential")$kind, "rtte")
  expect_identical(ends("dtmm_2state"), list(cmt = 5L, kind = "dtmm"))
  expect_identical(ends("ctmm_2state"), list(cmt = 5L, kind = "ctmm"))
  expect_identical(ends("warfarin"), list(cmt = integer(0), kind = character(0)))
  expect_identical(ferx:::ferx_rust_model_endpoints(vpc_joint_model()),
                   list(cmt = c(3L, 4L), kind = c("binary", "count")))
  # The labels model_type is built from share the match.
  structure_of <- function(name) {
    ferx:::ferx_rust_model_structure(normalizePath(ferx_example(name)$model))
  }
  expect_match(structure_of("binary_logistic")$model_type, "binary_model", fixed = TRUE)
  expect_match(structure_of("count_negbin")$model_type, "count_model negbin", fixed = TRUE)
})

test_that("an adapter-owned argument in ... is refused with its replacement", {
  # Mutation: the ... guard removed.
  fit <- vpc_fit("warfarin")
  e <- vpc_err(ferx_vpc(fit, obs = data.frame()))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "`obs`", fixed = TRUE)
  expect_match(conditionMessage(e), "`fit =`", fixed = TRUE)
  e <- vpc_err(ferx_vpc(fit, sim = data.frame()))
  expect_match(conditionMessage(e), "`n_sim =`", fixed = TRUE)
  e <- vpc_err(ferx_vpc(fit, sim_cols = list()))
  expect_match(conditionMessage(e), "`sim_cols`", fixed = TRUE)
  e <- vpc_err(ferx_vpc(fit, 5L, 1L, FALSE, NULL, NULL, NULL, NULL, NULL,
                        "TIME", 3))
  expect_match(conditionMessage(e), "must be named", fixed = TRUE)
})

test_that("a replicate that does not match is reported as a ferx bug with the counts and key", {
  # Mutation: the anyNA(idx) refusal removed (match returns NA rows).
  obs <- data.frame(ID = c("1", "1", "2"), TIME = c(1, 2, 1), CMT = 1)
  sim <- data.frame(SIM = rep(1:2, each = 3), ID = c("1", "1", "2", "1", "2", "2"),
                    TIME = c(1, 2, 1, 1, 1, 2), CMT = 1)
  e <- vpc_err(.ferx_vpc_match(obs, sim, 2L))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), "replicate 2 matches 2 of the fit's 3 observations",
               fixed = TRUE)
  expect_match(conditionMessage(e), "(CMT, ID, TIME, occurrence)", fixed = TRUE)
  expect_match(conditionMessage(e), "ferx bug", fixed = TRUE)
  expect_no_match(conditionMessage(e), "change your data")
  # The same frames with replicate 2 complete match row for row.
  sim$ID[5:6] <- c("1", "2"); sim$TIME[5:6] <- c(2, 1)
  expect_identical(.ferx_vpc_match(obs, sim, 2L), 1:6)
})

test_that("a replicate holding the records in another order pairs by key, not by replicate 1's positions", {
  # Mutations: replicate 1's positions reused without the structure check; a
  # differing replicate refused instead of keyed on its own.
  obs <- data.frame(ID = c("1", "1", "2"), TIME = c(1, 2, 1), CMT = 1)
  sim <- data.frame(SIM = rep(1:2, each = 3), ID = c("1", "1", "2", "2", "1", "1"),
                    TIME = c(1, 2, 1, 1, 1, 2), CMT = 1)
  expect_identical(.ferx_vpc_match(obs, sim, 2L), c(1L, 2L, 3L, 5L, 6L, 4L))
})

test_that("the pairing equals a per-row key match on a randomized simulation", {
  # Reference: every row keyed by (SIM, CMT, ID, TIME, occurrence), as before
  # #796 finding 6. Replicates differ in length (dropped rows), order and
  # repeated times, so both branches of .ferx_vpc_match() run.
  set.seed(796)
  n <- 60L
  base <- data.frame(CMT = sample(2:3, n, TRUE), ID = as.character(sample(1:8, n, TRUE)),
                     TIME = sample(c(0.5, 1, 2, 4), n, TRUE))
  keep <- !duplicated(base) | seq_len(n) %% 7L == 0L
  base <- base[keep, ]
  obs <- base[sample(nrow(base), nrow(base) - 5L), ]
  obs <- obs[order(as.integer(rownames(obs))), ]
  sim <- do.call(rbind, lapply(1:6, function(r) {
    b <- base
    if (r %in% c(2L, 5L)) b <- b[sample(nrow(b)), ]
    if (r == 4L) b <- rbind(b, base[1:3, ])
    cbind(SIM = r, b)
  }))
  ref_key <- function(sim_, cmt, id, time) {
    k <- paste(sim_, cmt, id, sprintf("%.17g", time), sep = "|")
    paste(k, stats::ave(seq_along(k), k, FUN = seq_along), sep = "#")
  }
  k_sim <- ref_key(sim$SIM, sim$CMT, sim$ID, sim$TIME)
  k_obs <- unlist(lapply(1:6, function(r) ref_key(rep(r, nrow(obs)), obs$CMT, obs$ID, obs$TIME)))
  expect_identical(.ferx_vpc_match(obs, sim, 6L), match(k_obs, k_sim))
})

test_that("censored rows are coded strictly past the limit in use, at any magnitude (#824)", {
  # Mutations: the offset dropped to a constant 1 (lloq = 1e20 then codes at
  # the limit itself, which vpc does not count as censored); the code taken
  # from the CENS rows' DV instead of the limit passed as `lloq =`.
  for (lim in c(2, 0.001, 0, -5, 1e20)) {
    lo <- .ferx_vpc_past(lim, "below")
    hi <- .ferx_vpc_past(lim, "above")
    expect_true(is.finite(lo) && lo < lim)
    expect_true(is.finite(hi) && hi > lim)
  }
  # A limit on its own side of zero codes at -1 / 1 at any magnitude (the
  # offset cancels it). Past ~9e307 on the far side the offset overflows to
  # -Inf / Inf: still strictly past the limit, and every vpc version counts
  # an infinite DV as censored.
  expect_identical(.ferx_vpc_past(1e308, "below"), -1)
  expect_identical(.ferx_vpc_past(-1e308, "above"), 1)
  expect_identical(.ferx_vpc_past(-1e308, "below"), -Inf)
  expect_identical(.ferx_vpc_past(1e308, "above"), Inf)
  obs <- data.frame(DV = c(5, 2, 7, 2), CENS = c(0, 1, 0, 1))
  # A negative limit, so the code from `lloq =` (-3 - 3 - 1) differs from
  # one taken from the rows' DV (2 - 2 - 1).
  cens <- .ferx_vpc_censor(obs, lloq = -3, uloq = NULL)
  expect_equal(cens$lloq, -3)
  expect_equal(cens$obs$DV, c(5, -7, 7, -7))
  cens <- .ferx_vpc_censor(obs, lloq = NULL, uloq = NULL)
  expect_equal(cens$obs$DV, c(5, -1, 7, -1))
  obs$CENS <- c(0, -1, 0, -1)
  obs$DV[c(2, 4)] <- 9
  cens <- .ferx_vpc_censor(obs, lloq = NULL, uloq = 8)
  expect_equal(cens$obs$DV, c(5, 17, 7, 17))
})

# -- Binary and count endpoints (#865) --

test_that("binary: vpc_cat's observed proportions are the data's, the simulated ones the closed form (#865)", {
  # Mutations: binary routed to vpc::vpc(); the simulated dv taken from IPRED
  # (p, never exactly 1); the observed dv taken from PRED.
  fit <- vpc_fit("binary_logistic")
  db <- ferx_vpc(fit, n_sim = 500L, seed = 42L, vpcdb = TRUE)
  expect_s3_class(db, "vpcdb_categorical")
  d <- utils::read.csv(ferx_example("binary_logistic")$data)
  obs1 <- db$aggr_obs[db$aggr_obs$strat == "1", ]
  obs1 <- obs1[order(obs1$bin_mid), ]
  expect_equal(obs1$bin_mid, c(0, 1, 2))
  expect_equal(obs1$obs50, as.numeric(tapply(d$DV, d$TIME, mean)), tolerance = 1e-12)
  # The GLM intercept score: the fitted mean probability is the observed one.
  expect_equal(mean(as.character(db$obs$dv) == "1"), mean(fit$sdtab$PRED),
               tolerance = 1e-8)
  # Each replicate's proportion of 1s per TIME against the model's own mean
  # probability, plogis(TH0 + THX * X + THT * TIME) averaged over subjects.
  expect_true(all(as.character(db$sim$dv) %in% c("0", "1")))
  th <- fit$theta
  p <- stats::plogis(th[["TH0"]] + th[["THX"]] * d$X + th[["THT"]] * d$TIME)
  closed <- tapply(p, d$TIME, mean)
  for (t in c(0, 1, 2)) {
    s <- db$sim[db$sim$idv == t, ]
    per_rep <- tapply(as.character(s$dv) == "1", s$sim, mean)
    expect_length(per_rep, 500L)
    se <- stats::sd(per_rep) / sqrt(length(per_rep))
    expect_lt(abs(mean(per_rep) - closed[[as.character(t)]]), 4 * se)
  }
})

test_that("count: vpc::vpc() percentiles are the Poisson-lognormal mixture's quantiles (#865)", {
  # Mutations: count routed to vpc::vpc_cat(); the simulated dv taken from
  # IPRED (lambda) instead of DV_SIM.
  fit <- vpc_fit("count_poisson")
  db <- ferx_vpc(fit, n_sim = 500L, seed = 42L, vpcdb = TRUE,
                 bins = c(-3.5, 3.5, 10.5, 17.5, 24.5, 31.5, 38.5))
  expect_s3_class(db, "vpcdb_continuous")
  expect_true(all(db$sim$dv == round(db$sim$dv)))
  d <- utils::read.csv(ferx_example("count_poisson")$data)
  th <- fit$theta
  sd_eta <- sqrt(fit$omega[1, 1])
  loglam <- log(th[["BASE"]]) + th[["BETA"]] * (d$WT / 70 - 1) + th[["GAM"]] * d$TRT
  # The marginal CDF of the count at each record, pooled over a TIME's records.
  cdf <- function(y, ll) {
    mean(vapply(ll, function(l) {
      stats::integrate(function(e) stats::ppois(y, exp(l + e)) * stats::dnorm(e, 0, sd_eta),
                       -8 * sd_eta, 8 * sd_eta)$value
    }, numeric(1)))
  }
  quant <- function(prob, ll) {
    y <- 0
    while (cdf(y, ll) < prob) y <- y + 1
    y
  }
  vd <- as.data.frame(db$vpc_dat)
  vd <- vd[order(vd$bin), ]
  times <- sort(unique(d$TIME))
  expect_equal(nrow(vd), length(times))
  for (i in seq_along(times)) {
    ll <- loglam[d$TIME == times[[i]]]
    sim_q <- c(vd$q5.med[[i]], vd$q50.med[[i]], vd$q95.med[[i]])
    mix_q <- c(quant(0.05, ll), quant(0.5, ll), quant(0.95, ll))
    expect_lt(max(abs(sim_q - mix_q)), 0.1)
  }
})

test_that("joint Gaussian + binary + count: cmt picks the endpoint and its vpc function (#865)", {
  # Mutations: the kind read from the DV values (or from the sdtab block)
  # instead of the model; `cmt` ignored for a discrete endpoint.
  fit <- vpc_joint_fit()
  sd <- fit$sdtab
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), paste0(
    "This fit has 3 endpoints ferx_vpc() can draw: its continuous endpoint is ",
    "CMT 2, its binary endpoint is CMT 3 and its count endpoint is CMT 4. ",
    "Pass `cmt =` to choose the one to show."), fixed = TRUE)
  db1 <- ferx_vpc(fit, n_sim = 5L, cmt = 2, vpcdb = TRUE)
  expect_s3_class(db1, "vpcdb_continuous")
  g <- sd[.fitrx_sdtab_blocks(fit)$gaussian, ]
  expect_equal(nrow(db1$obs), nrow(g))
  expect_equal(db1$obs$dv, g$DV)
  db3 <- ferx_vpc(fit, n_sim = 5L, cmt = 3, vpcdb = TRUE)
  expect_s3_class(db3, "vpcdb_categorical")
  expect_equal(nrow(db3$obs), 30L)
  expect_setequal(as.character(unique(db3$aggr_obs$strat)), c("0", "1"))
  expect_equal(as.numeric(as.character(db3$obs$dv)), sd$DV[sd$CMT == 3])
  db4 <- ferx_vpc(fit, n_sim = 5L, cmt = 4, vpcdb = TRUE)
  expect_s3_class(db4, "vpcdb_continuous")
  expect_equal(db4$obs$dv, sd$DV[sd$CMT == 4])
  expect_equal(nrow(db4$sim), 5L * 30L)
  expect_true(all(db4$sim$CMT == 4))
  # stratify = "CMT": every vpc::vpc() endpoint, never the binary one.
  dbs <- ferx_vpc(fit, n_sim = 5L, stratify = "CMT", vpcdb = TRUE)
  expect_setequal(unique(dbs$obs$CMT), c(2, 4))
  expect_equal(nrow(dbs$obs), nrow(g) + 30L)
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 1))
  expect_match(conditionMessage(e), "`cmt = 1` is not an endpoint ferx_vpc() can draw; its continuous",
               fixed = TRUE)
})

test_that("binary: vpc::vpc() arguments vpc_cat() lacks are refused by name, before simulating (#865)", {
  # Mutations: each refusal removed (pred_corr, stratify, lloq, uloq, the
  # formals check on `...`).
  fit <- vpc_fit("binary_logistic")
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  args <- list(list(pred_corr = TRUE), list(stratify = "X"), list(lloq = 0),
               list(uloq = 1), list(pi = c(0.1, 0.9)), list(log_y = TRUE))
  for (a in args) {
    e <- vpc_err(do.call(ferx_vpc, c(list(fit, n_sim = 5L), a)))
    expect_s3_class(e, "ferx_vpc_error")
    why <- if (names(a) %in% c("lloq", "uloq")) {
      "a quantification limit does not apply to a 0/1 outcome."
    } else {
      paste0("ferx_vpc() draws it with vpc::vpc_cat(), which has no `",
             names(a), "` argument.")
    }
    expect_match(conditionMessage(e), paste0(
      "`", names(a), "` cannot be used here: CMT 3 is a binary endpoint, and ",
      why), fixed = TRUE)
  }
  # vpc_cat() does take lloq / uloq: the limit's reason must not claim
  # otherwise (#868 review, finding 2).
  expect_true(all(c("lloq", "uloq") %in% names(formals(vpc::vpc_cat))))
  # vpc_cat()'s own arguments pass.
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, n_bins = 3, ci = c(0.1, 0.9)))
  expect_identical(conditionMessage(e), "simulated")
})

test_that("an endpoint the model declares and the fit has no rows of is a pairing bug (#865)", {
  # Mutation: the zero-row check removed (vpc_cat then gets empty frames).
  fit <- vpc_fit("binary_logistic")
  local_mocked_bindings(
    ferx_rust_model_endpoints = function(...) list(cmt = c(3L, 7L), kind = c("binary", "count")),
    .ferx_vpc_simulate = function(...) stop("simulated")
  )
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 7))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), paste0(
    "the model declares a count endpoint on CMT 7 and the fit has no ",
    "observations on it. This is a ferx bug"), fixed = TRUE)
})

test_that("binary: the x axis is the idv column, in obs and sim (#868 review, finding 5)", {
  # Mutation: vpc_cat's sim_cols / obs_cols idv hard-coded to "TIME".
  fit <- vpc_fit("binary_logistic")
  db <- ferx_vpc(fit, n_sim = 3L, idv = "IPRED", n_bins = 3, vpcdb = TRUE)
  expect_equal(db$obs$idv, fit$sdtab$IPRED)
  expect_equal(db$sim$idv, rep(fit$sdtab$IPRED, 3L))
})

test_that("binary and count rows carry TAD, so idv = \"TAD\" draws them (ferx-core #3586)", {
  # Before #3586 every binary and count row's TAD was NaN, and ferx_vpc()
  # stopped with "all NaN". The joint fit doses before its binary (CMT 3) and
  # count (CMT 4) records.
  fit <- vpc_joint_fit()
  for (cmt in c(3L, 4L)) {
    tad <- fit$sdtab$TAD[fit$sdtab$CMT == cmt]
    expect_true(length(tad) > 0L && all(is.finite(tad)), info = cmt)
    db <- ferx_vpc(fit, n_sim = 3L, cmt = cmt, idv = "TAD", n_bins = 3,
                   vpcdb = TRUE)
    expect_equal(db$obs$idv, tad, info = cmt)
  }
})

test_that("stratify = \"CMT\" refuses a limit that would censor a count stratum (#868 review, finding 3)", {
  # Mutation: the count-limit check removed (count values below a PK lloq are
  # then counted as censored, silently).
  fit <- vpc_joint_fit()
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  for (a in list(list(lloq = 0.5), list(uloq = 50))) {
    e <- vpc_err(do.call(ferx_vpc, c(list(fit, n_sim = 5L, stratify = "CMT"), a)))
    expect_s3_class(e, "ferx_vpc_error")
    expect_match(conditionMessage(e), paste0(
      "`", names(a), " = ", a[[1]], "` would apply to every stratum of ",
      "`stratify = \"CMT\"`, and vpc::vpc() would count the values of the ",
      "count endpoint (CMT 4) past it as censored. Pass `cmt =` to draw each ",
      "endpoint on its own."), fixed = TRUE)
  }
  # One endpoint at a time, the limit is the user's to set.
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 4, lloq = 0.5))
  expect_identical(conditionMessage(e), "simulated")
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 2, lloq = 0.5))
  expect_identical(conditionMessage(e), "simulated")
  # A limit taken from the fit's CENS = 1 rows is refused too, and the message
  # says where it came from (#868 review round 2); the user passed none.
  # Mutations: the from-clause dropped, or added when the user gave the limit.
  cfit <- vpc_joint_fit(cens = TRUE)
  e <- vpc_err(ferx_vpc(cfit, n_sim = 5L, stratify = "CMT"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), paste0(
    "`lloq = 2`, taken from the fit's censored observations, would apply to ",
    "every stratum of `stratify = \"CMT\"`"), fixed = TRUE)
  e <- vpc_err(ferx_vpc(cfit, n_sim = 5L, stratify = "CMT", lloq = 2))
  expect_match(conditionMessage(e), "`lloq = 2` would apply to every stratum",
               fixed = TRUE)
  # The binary endpoint's rows carry no CENS (core leaves the cell blank), so
  # the PK censoring never recodes its 0/1 outcomes.
  e <- vpc_err(ferx_vpc(cfit, n_sim = 5L, cmt = 3))
  expect_identical(conditionMessage(e), "simulated")
  expect_true(all(is.na(cfit$sdtab$CENS[cfit$sdtab$CMT == 3])))
})

test_that("a Markov or TTE cmt among drawable endpoints is named with what it has instead (#868 review, findings 9, 10)", {
  # Mutations: the Markov sentence dropped from the pick_cmt route; the plural
  # forms replaced by the singular.
  fit <- vpc_fit("emax_pkpd")
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  local_mocked_bindings(ferx_rust_model_endpoints = function(...) list(cmt = 5L, kind = "dtmm"))
  e <- vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 5))
  expect_s3_class(e, "ferx_vpc_error")
  expect_identical(conditionMessage(e), paste0(
    "`cmt = 5` is not an endpoint ferx_vpc() can draw; its continuous ",
    "endpoints are CMT 2, 3. CMT 5 is a discrete-time Markov endpoint: ",
    "ferx_simulate() draws its states (DV_SIM on CMT 5), but ferx_vpc() has ",
    "no VPC for it yet."))
  kinds <- c("5" = "dtmm", "6" = "ctmm", "7" = "tte", "8" = "rtte")
  expect_identical(.ferx_vpc_elsewhere(kinds), c(
    "CMT 7, 8 are time-to-event endpoints: use ferx_vpc_tte() or ferx_vpc_cif() for their VPCs.",
    paste0("CMT 5 is a discrete-time Markov endpoint: ferx_simulate() draws its states ",
           "(DV_SIM on CMT 5), but ferx_vpc() has no VPC for it yet."),
    "CMT 6 is a continuous-time Markov endpoint, which ferx cannot simulate yet, so it has no VPC."))
  kinds <- c("5" = "dtmm", "6" = "dtmm", "7" = "ctmm", "8" = "ctmm")
  expect_identical(.ferx_vpc_elsewhere(kinds), c(
    paste0("CMT 5, 6 are discrete-time Markov endpoints: ferx_simulate() draws their states ",
           "(DV_SIM on CMT 5, 6), but ferx_vpc() has no VPC for them yet."),
    "CMT 7, 8 are continuous-time Markov endpoints, which ferx cannot simulate yet, so they have no VPC."))
})

# -- stratify by record key (#872). The joint fit's data interleave its PK,
# binary and count records; the engine emits each subject's PK rows first,
# then its binary and count rows, so only a key finds each row's record. --

# The REC of the data record (all columns character) at each (ID, CMT, TIME);
# those keys are unique in the data this is used on.
joint_rec <- function(d, id, cmt, time) {
  o <- d[d$EVID == "0", ]
  k <- paste(o$ID, o$CMT, as.numeric(o$TIME))
  stopifnot(!anyDuplicated(k))
  o$REC[match(paste(id, cmt, as.numeric(time)), k)]
}

# ferx_vpc()'s observation and simulation frames, before vpc sees them.
joint_frames <- function(fit, cmt, stratify, n_sim = 3L, ...) {
  .ferx_vpc_frames(fit, n_sim = n_sim, seed = 1L, cmt = cmt,
                   stratify = stratify, lloq = NULL, uloq = NULL,
                   horizon = NULL, ...)
}

# Every observation and every simulated row carries the REC of the record at
# its own (ID, CMT, TIME).
expect_joint_rec <- function(fr, d) {
  expect_false(anyNA(fr$obs$REC))
  expect_identical(as.character(fr$obs$REC),
                   joint_rec(d, fr$obs$ID, fr$obs$CMT, fr$obs$TIME))
  expect_identical(as.character(fr$sim$REC),
                   joint_rec(d, fr$sim$ID, fr$sim$CMT, fr$sim$TIME))
}

joint_arm <- function(d, id) as.character(match(id, unique(d$ID)) %% 2L)

test_that("stratify on a joint fit reads each count record's own columns (#872)", {
  # Mutations: the positional attach (refuses); CMT dropped from the strata
  # key (a count observation then reads the PK record at its ID and TIME).
  fit <- vpc_joint_fit()
  d <- vpc_joint_data()
  db <- ferx_vpc(fit, n_sim = 5L, cmt = 4, stratify = "ARM", vpcdb = TRUE)
  expect_setequal(as.character(unique(db$obs$strat)), c("0", "1"))
  expect_identical(as.character(db$obs$ARM), joint_arm(d, db$obs$id))
  expect_identical(as.character(db$sim$ARM), joint_arm(d, db$sim$id))
  expect_setequal(as.character(db$obs$ARM[db$obs$id %in% c("1", "2")]), c("0", "1"))
  fr <- joint_frames(fit, 4, "REC")
  expect_equal(nrow(fr$obs), 30L)
  expect_true(all(fr$obs$CMT == 4))
  expect_joint_rec(fr, d)
})

test_that("stratify on a joint fit reads each continuous record's own columns (#872)", {
  # Mutation: the positional attach (refused on the PK endpoint too).
  fit <- vpc_joint_fit()
  d <- vpc_joint_data()
  db <- ferx_vpc(fit, n_sim = 5L, cmt = 2, stratify = "ARM", vpcdb = TRUE)
  expect_setequal(as.character(unique(db$obs$strat)), c("0", "1"))
  expect_identical(as.character(db$sim$ARM), joint_arm(d, db$sim$id))
  fr <- joint_frames(fit, 2, "REC")
  expect_equal(nrow(fr$obs), length(.fitrx_sdtab_blocks(fit)$gaussian))
  expect_joint_rec(fr, d)
})

test_that("the strata key reads ID and TIME as the engine does: any case, a [data] map (#872)", {
  # Mutation: the data's ID / TIME looked up by exact name (before #872 the
  # check then passed on NULL and attached by position: silent wrong strata).
  d <- vpc_joint_data()
  lower <- vpc_joint_fit(edit = function(x) {
    names(x)[match(c("ID", "TIME"), names(x))] <- c("id", "time")
    x
  }, tag = "lower")
  expect_joint_rec(joint_frames(lower, 4, "REC"), d)
  m <- readLines(vpc_joint_model())
  mapped_model <- tempfile(fileext = ".ferx")
  writeLines(c(m, "", "[data]", "  ID = SUBJ"), mapped_model)
  mapped <- vpc_joint_fit(edit = function(x) {
    names(x)[names(x) == "ID"] <- "SUBJ"
    x
  }, tag = "mapped", model = mapped_model)
  expect_joint_rec(joint_frames(mapped, 4, "REC"), d)
  # A record column is reserved in any case (#873 review, finding 5).
  # Mutation: the reserved names compared in upper case only.
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  e <- vpc_err(ferx_vpc(lower, n_sim = 3L, cmt = 4, stratify = "time"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e),
               "`stratify` cannot use the column `time`, which the VPC itself is built from.",
               fixed = TRUE)
})

test_that("a 17-digit TIME R may parse apart from the engine still finds its record (#872)", {
  # Mutation: the strata key at 17 digits (the unit check at the end fails
  # on every platform; the fit leg too where R's parse differs).
  t17 <- "48.001711645206508"
  edit <- function(x) {
    x$TIME[x$ID == "1" & x$CMT == "4" & x$TIME == "48"] <- t17
    x
  }
  fit <- vpc_joint_fit(edit = edit, tag = "t17")
  sd <- fit$sdtab
  et <- sd$TIME[sd$CMT == 4 & as.character(sd$ID) == "1"][[2L]]
  expect_equal(et, as.numeric(t17), tolerance = 1e-14)
  fr <- joint_frames(fit, 4, "REC")
  expect_true(any(fr$obs$TIME == et))
  expect_joint_rec(fr, edit(vpc_joint_data()))
  # R parses this TIME apart from the engine where its strtod has no long
  # double (arm64 macOS) and alike where it has (x86_64 Linux), so the fit
  # leg above can catch the 17-digit mutation only on the former (#873
  # review, finding 1). On every platform: an engine TIME one ulp from R's
  # parse of the same text still finds its record.
  rows <- data.frame(CMT = 4, ID = "1",
                     TIME = as.numeric(t17) * (1 + .Machine$double.eps))
  expect_false(rows$TIME == as.numeric(t17))
  expect_identical(
    .ferx_data_record_match(rows, data.frame(ID = "1", TIME = as.numeric(t17), CMT = 4L)),
    1L
  )
})

test_that("two records at one (ID, CMT, TIME) keep their own columns, by occurrence (#872)", {
  # Mutation: the occurrence dropped from the strata key (both read the first).
  dup <- function(x) {
    i <- which(x$ID == "2" & x$CMT == "4" & x$TIME == "48")
    extra <- x[i, ]
    extra$DV <- as.character(1 - as.numeric(x$DV[i]))
    extra$REC <- "999"
    rbind(x[seq_len(i), ], extra, x[-seq_len(i), ])
  }
  fit <- vpc_joint_fit(edit = dup, tag = "dup")
  fr <- joint_frames(fit, 4, "REC")
  rec <- vpc_joint_data()$REC[vpc_joint_data()$ID == "2" &
                                vpc_joint_data()$CMT == "4" &
                                vpc_joint_data()$TIME == "48"]
  at <- as.character(fr$obs$ID) == "2" & fr$obs$TIME == 48
  expect_identical(as.character(fr$obs$REC[at]), c(rec, "999"))
})

test_that("an observation with no data record refuses before simulating, naming its key (#872)", {
  # Mutation: the refusal removed (an NA stratum reaches vpc).
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  check <- function(e, n, of, first) {
    expect_s3_class(e, "ferx_vpc_error")
    msg <- conditionMessage(e)
    expect_match(msg, paste0(
      "ferx_vpc() could not read `stratify` for ", n, " of the fit's ", of,
      " observations: the fit's data has no observation record at their ",
      first), fixed = TRUE)
    expect_match(msg, paste0(
      "The data may have changed since the fit. Stratify on \"CMT\", or call ",
      "vpc::vpc() directly with your own columns."), fixed = TRUE)
    for (no in c("line up", "order", "simulat", ".csv")) {
      expect_no_match(msg, no, fixed = TRUE)
    }
    msg
  }
  # A count record deleted after the fit.
  fit <- vpc_joint_fit(tag = "gone")
  d <- vpc_joint_data()
  utils::write.csv(d[!(d$ID == "1" & d$CMT == "4" & d$TIME == "24"), ],
                   fit$data_path, row.names = FALSE, quote = FALSE)
  check(vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 4, stratify = "ARM")), 1, 30,
        "ID, CMT and TIME (first: ID 1, CMT 4, TIME 24).")
  # A PK TIME moved after the fit.
  fit <- vpc_joint_fit(tag = "moved")
  d$TIME[d$ID == "3" & d$CMT == "2" & d$EVID == "0" & d$TIME == "0.5"] <- "0.75"
  utils::write.csv(d, fit$data_path, row.names = FALSE, quote = FALSE)
  n_pk <- length(.fitrx_sdtab_blocks(fit)$gaussian)
  check(vpc_err(ferx_vpc(fit, n_sim = 5L, cmt = 2, stratify = "ARM")), 1, n_pk,
        "ID, CMT and TIME (first: ID 3, CMT 2, TIME 0.5).")
  # One endpoint: the sdtab has no CMT, and neither does the key. The engine
  # writes a CMT column only when some observation is off CMT 1, and the
  # bundled warfarin data observe on CMT 2 (ferx-core 0.5.0, #3621), so the
  # observations go back on CMT 1 here.
  arm <- function(x) {
    x$ARM <- as.character(match(x$ID, unique(x$ID)) %% 2L)
    x$CMT[x$EVID == "0"] <- "1"
    x
  }
  fit <- vpc_fit("warfarin", edit = arm, tag = "arm-moved")
  w <- arm(utils::read.csv(ferx_example("warfarin")$data, colClasses = "character"))
  w$TIME[w$ID == "3" & w$EVID == "0" & w$TIME == "0.5"] <- "0.75"
  utils::write.csv(w, fit$data_path, row.names = FALSE, quote = FALSE)
  msg <- check(vpc_err(ferx_vpc(fit, n_sim = 5L, stratify = "ARM")), 1,
               nrow(vpc_obs(fit)), "ID and TIME (first: ID 3, TIME 0.5).")
  expect_no_match(msg, "CMT 1", fixed = TRUE)
})

test_that("stratify = c(\"CMT\", ...) with no cmt: every endpoint's rows read their own records (#872)", {
  # Mutation: the strata read before the CMT filter, with its row indices.
  fit <- vpc_joint_fit()
  d <- vpc_joint_data()
  fr <- joint_frames(fit, NULL, c("CMT", "REC"))
  expect_setequal(unique(fr$obs$CMT), c(2, 4))
  expect_joint_rec(fr, d)
  db <- ferx_vpc(fit, n_sim = 3L, stratify = c("CMT", "ARM"), vpcdb = TRUE)
  expect_identical(as.character(db$obs$ARM), joint_arm(d, db$obs$id))
  expect_identical(as.character(db$sim$ARM), joint_arm(d, db$sim$id))
})

test_that("joint PK-TTE: a per-subject stratum reaches obs and sim (#872, control)", {
  grp <- function(x) {
    x$GRP <- as.character(match(x$ID, unique(x$ID)) %% 2L)
    x
  }
  fit <- vpc_fit("pktte_joint", edit = grp, tag = "grp")
  d <- grp(utils::read.csv(ferx_example("pktte_joint")$data, colClasses = "character"))
  db <- ferx_vpc(fit, n_sim = 3L, horizon = 200, stratify = "GRP", vpcdb = TRUE)
  expect_setequal(as.character(unique(db$obs$strat)), c("0", "1"))
  expect_identical(as.character(db$obs$GRP), joint_arm(d, db$obs$id))
  expect_identical(as.character(db$sim$GRP), joint_arm(d, db$sim$id))
})

test_that("a count fit whose data give no CMT keys its records at CMT 1, as the engine reads them (#872)", {
  # Mutations: an absent data CMT not read as 1; a missing or unreadable CMT
  # cell keyed as NA (#873 review, finding 2). Each refuses: the sdtab's
  # count rows carry CMT 1.
  arm <- function(x) {
    x$ARM <- as.character(match(x$ID, unique(x$ID)) %% 2L)
    x
  }
  edits <- list(
    nocmt = function(x) {
      x$CMT <- NULL
      arm(x)
    },
    # A missing cell, a blank one and one the reader cannot parse.
    dotcmt = function(x) {
      obs <- which(x$EVID == "0")
      x$CMT[obs] <- rep_len(c(".", "", "x"), length(obs))
      arm(x)
    }
  )
  # The reading itself, an integer like the engine's CMT (a double 1e5 keys
  # as `1e+05`). Mutation: the CMT returned as double.
  expect_identical(
    .ferx_record_col(data.frame(CMT = c("100000", ".", "", "x", "2.0", "1.5")), "CMT"),
    c(100000L, 1L, 1L, 1L, 2L, 1L)
  )
  for (tag in names(edits)) {
    fit <- vpc_fit("count_poisson", edit = edits[[tag]], tag = tag)
    expect_true(all(fit$sdtab$CMT[.fitrx_sdtab_blocks(fit)$discrete] == 1))
    d <- edits[[tag]](utils::read.csv(ferx_example("count_poisson")$data,
                                      colClasses = "character"))
    db <- ferx_vpc(fit, n_sim = 3L, stratify = "ARM", vpcdb = TRUE)
    expect_setequal(as.character(unique(db$obs$strat)), c("0", "1"))
    expect_identical(as.character(db$obs$ARM), joint_arm(d, db$obs$id))
    expect_identical(as.character(db$sim$ARM), joint_arm(d, db$sim$id))
  }
})

test_that("the replicates pair with the observations by ROW when both carry it (ferx-core #3591)", {
  # Two observations share (CMT, ID, TIME); replicate 1 holds them in the
  # other order. By key they pair by occurrence (1, 2); by ROW each with its
  # own record (2, 1). Mutation: the key used whenever ROW is there.
  obs <- data.frame(ID = "1", TIME = c(1, 1, 2), CMT = 1, ROW = c(5L, 6L, 7L))
  sim <- data.frame(SIM = rep(1:2, each = 3L), ID = "1",
                    TIME = c(1, 1, 2, 1, 1, 2), CMT = 1,
                    ROW = c(6L, 5L, 7L, 5L, 6L, 7L))
  expect_identical(.ferx_vpc_match(obs, sim, 2L), c(2L, 1L, 3L, 4L, 5L, 6L))
  # Replicate 2 has the same CMT, ID and TIME at every position as replicate 1
  # but its rows in another order: the fast path compares ROW too. Mutation:
  # it compares CMT, ID and TIME only (replicate 2 then takes 6, 5, 7).
  sim$ROW[4:5] <- c(5L, 6L)
  expect_identical(.ferx_vpc_match(obs, sim, 2L)[4:6], c(4L, 5L, 6L))
  # Either side without ROW (a fit or bundle from a ferx before it): the key.
  expect_identical(.ferx_vpc_match(obs[-4], sim, 2L), 1:6)
  expect_identical(.ferx_vpc_match(obs, sim[names(sim) != "ROW"], 2L), 1:6)
  # A ROW no replicate row has: the key pairs.
  obs$ROW[[3L]] <- 99L
  expect_identical(.ferx_vpc_match(obs, sim, 2L), 1:6)
})

test_that("a ROW that pairs rows of another CMT, ID or TIME does not decide (#874 review 1, findings 1-2)", {
  # The observations' ROW numbers the data file as fitted, the simulation's
  # the file as it is now: two records swapped since the fit (or a bundle
  # whose `[output] ROW` echoed a data column) give ROWs that pair TIME 0.5
  # with TIME 1. The key pairs them. Mutation: ROW pairing taken unchecked
  # (2, 1, 3 in each replicate: silently wrong PRED and strata).
  obs <- data.frame(ID = "1", TIME = c(0.5, 1, 2), CMT = 1, ROW = c(2L, 3L, 4L))
  sim <- data.frame(SIM = rep(1:2, each = 3L), ID = "1",
                    TIME = rep(c(0.5, 1, 2), 2L), CMT = 1,
                    ROW = rep(c(3L, 2L, 4L), 2L))
  expect_identical(.ferx_vpc_match(obs, sim, 2L), 1:6)
  # A ROW two observations share (an echoed `[output] ROW` column): the key.
  # Mutation: the ROW pairing taken without checking each observation has a
  # row of its own (both take simulated row 1; #874 review 2, N2).
  dup <- data.frame(ID = "1", TIME = c(1, 1), CMT = 1, ROW = c(2L, 2L))
  sim2 <- data.frame(SIM = 1L, ID = "1", TIME = c(1, 1), CMT = 1, ROW = c(2L, 3L))
  expect_identical(.ferx_vpc_match(dup, sim2, 1L), 1:2)
  # Neither ROW nor the key pairs: refused, naming the key.
  sim$TIME[sim$SIM == 1L & sim$TIME == 2] <- 3
  e <- vpc_err(.ferx_vpc_match(obs, sim, 2L))
  expect_match(conditionMessage(e), paste0(
    "observations by (CMT, ID, TIME, occurrence): replicate 1 matches 2 of ",
    "the fit's 3 observations"), fixed = TRUE)
})

test_that("ferx_vpc() refuses a data file whose records changed since the fit (#892)", {
  # The simulation reads the data as the fit read them (selection = "fit"),
  # so a VPC is drawn on the fit's population or not at all: two records
  # swapped since the fit are refused, not re-paired by key (#874 review 1,
  # finding 1, paired them). Mutations: `selection = "fit"` removed from
  # .ferx_vpc_simulate(); the engine error caught and replaced by a
  # selection = "all" simulation.
  # `edit` gives the fit a data file of its own, which the test may change.
  fit <- vpc_fit("warfarin", edit = identity, tag = "swap-after-fit")
  expect_false(identical(normalizePath(fit$data_path),
                         normalizePath(ferx_example("warfarin")$data)))
  lines <- readLines(fit$data_path)
  # Data rows 2 and 3: subject 1's observations at TIME 0.5 and 1.
  t <- vapply(strsplit(lines[3:4], ",", fixed = TRUE), `[`, "", 2L)
  expect_identical(as.numeric(t), c(0.5, 1))
  lines[3:4] <- lines[4:3]
  writeLines(lines, fit$data_path)
  e <- vpc_err(suppressWarnings(ferx_vpc(fit, n_sim = 2L, vpcdb = TRUE)))
  # Worded for ferx_vpc() (#893 review 1, finding 3): its data file, the
  # step that read it, the remedy, and the engine's reason. Mutation: the
  # E_POPULATION_MISMATCH branch of .ferx_vpc_simulate() removed (the
  # engine's ferx_simulate error then arrives unwrapped).
  expect_s3_class(e, "ferx_vpc_error")
  # Still the engine's refusal for a `ferx_engine_error` handler (#893
  # review 2). Mutation: "ferx_engine_error" dropped from
  # .ferx_vpc_engine_stop()'s classes.
  expect_s3_class(e, "ferx_engine_error")
  expect_identical(e$code, "E_POPULATION_MISMATCH")
  msg <- conditionMessage(e)
  expect_match(msg, paste0("The data file ", fit$data_path,
                           " no longer holds the population"), fixed = TRUE)
  expect_match(msg, "Refit the model to draw a VPC on the new data.",
               fixed = TRUE)
  expect_match(msg, "(this population is not the one the fit was given",
               fixed = TRUE)
  expect_false(grepl("ferx_simulate", msg, fixed = TRUE))
})

test_that("a fit that predates the record of its selection is refused in ferx_vpc()'s words (#893 review 1, finding 2)", {
  # A fit made with a call-level `ignore =` before #462 recorded its reader
  # settings: its population cannot be re-read, so no VPC. ferx_vpc() has no
  # `selection` argument, so the remedy is to refit, not ferx_simulate()'s
  # `selection = "all"`. Mutation: the .ferx_refuse_unrecorded_selection()
  # call removed from .ferx_vpc_simulate() (ferx_simulate()'s wording then
  # names itself and `selection`).
  ex <- ferx_example("warfarin")
  base <- suppressWarnings(ferx_fit(ex$model, ex$data, verbose = FALSE,
                                    covariance = FALSE, ignore = rs_ignore,
                                    settings = list(maxiter = 3L)))
  for (fit in list(rs_legacy(base), rs_fingerprint_only(base))) {
    e <- vpc_err(suppressWarnings(ferx_vpc(fit, n_sim = 2L, vpcdb = TRUE)))
    expect_s3_class(e, "error")
    msg <- conditionMessage(e)
    expect_true(startsWith(msg, "ferx_vpc: this fit predates the record"))
    expect_match(msg, paste0("`ignore: ", rs_ignore, "`"), fixed = TRUE)
    expect_match(msg, "Refit the model to draw its VPC.", fixed = TRUE)
    expect_false(grepl("selection = \"all\"", msg, fixed = TRUE))
    expect_false(grepl("ferx_simulate", msg, fixed = TRUE))
  }
  # Control: the same fit with its record intact draws its VPC.
  expect_s3_class(suppressWarnings(ferx_vpc(base, n_sim = 2L, vpcdb = TRUE)),
                  "vpcdb_continuous")
})

test_that("an engine row finds its data record by ROW, before any selection (ferx-core #3591)", {
  # `data_row` holds each kept record's row in the file; a ROW reads it, a row
  # without one falls back to the key. Mutations: the ROW branch removed (the
  # key pairs occurrence 1 with the first twin, row 1); `data_row` counted
  # after the dose filter (no record has row 3).
  path <- tempfile(fileext = ".csv")
  writeLines(c("ID,TIME,DV,EVID,AMT,CMT,MDV,REC",
               "1,0,.,1,100,1,1,a",
               "1,1,5,0,0,1,0,b",
               "1,1,6,0,0,1,0,c"), path)
  model <- ferx_example("warfarin")$model
  data <- .ferx_data_obs_rows(path, model)
  expect_identical(attr(data, "data_row"), c(2L, 3L))
  rows <- data.frame(CMT = 1L, ID = "1", TIME = 1, ROW = 3L)
  expect_identical(data$REC[.ferx_data_record_match(rows, data)], "c")
  expect_identical(data$REC[.ferx_data_record_match(rows[-4], data)], "b")
  # A ROW whose record is not at the row's CMT, ID and TIME (the data changed
  # since the fit) does not decide: the key does, and a record the data no
  # longer has stays NA. Mutation: ROW taken unchecked ("c", "c").
  moved <- data.frame(CMT = 1L, ID = "1", TIME = c(1, 2), ROW = c(4L, 3L))
  expect_identical(.ferx_data_record_match(moved, data), c(1L, NA))
})

test_that("the data rows count as the engine counts them: long lines, blank EVID and MDV (#874 review 1, finding 9)", {
  # A line with more fields than the header (the engine keeps the header's
  # columns) and blank EVID / MDV cells (the engine reads 0). Mutations:
  # read.csv() left to size the columns (the long line wraps into a row of
  # its own, and every later row shifts); blank EVID or MDV dropped as NA.
  path <- tempfile(fileext = ".csv")
  writeLines(c("ID,TIME,DV,EVID,AMT,CMT,MDV,REC",
               "1,0,.,1,100,1,1,a",
               "1,1,5,0,0,1,0,b",
               "1,2,6,0,0,1,0,c",
               "1,3,7,0,0,1,0,d",
               "1,4,8,0,0,1,0,e",
               "1,5,9,0,0,1,0,f,99,98",
               "1,6,10,,0,1,,g"), path)
  data <- .ferx_data_obs_rows(path, ferx_example("warfarin")$model)
  expect_identical(names(data), c("ID", "TIME", "DV", "EVID", "AMT", "CMT", "MDV", "REC"))
  expect_identical(data$REC, c("b", "c", "d", "e", "f", "g"))
  expect_identical(attr(data, "data_row"), 2:7)
  expect_true(is.numeric(data$TIME))
  # Blank lines before the header: the engine skips them, and so does this
  # read. Mutation: `skip = 1L` (the header line becomes data row 1, its
  # `EVID` cell reads as 0, and every column turns character; #874 review 2,
  # N1).
  writeLines(c("", "", readLines(path)), path)
  blank <- .ferx_data_obs_rows(path, ferx_example("warfarin")$model)
  expect_identical(blank, data)
})

test_that("stratify refuses ROW, the sdtab's own column, and only that spelling (ferx-core #3591)", {
  # Mutations: ROW left out of the reserved names (the data's ROW column would
  # overwrite the sdtab's on the observations); ROW reserved in any case (a
  # data column `row` does not collide, #874 review 1, finding 8).
  local_mocked_bindings(.ferx_vpc_simulate = function(...) stop("simulated"))
  d <- vpc_joint_data()
  fit <- vpc_joint_fit(edit = function(x) {
    x$ROW <- x$REC
    x$row <- x$REC
    x
  }, tag = "row_col")
  e <- vpc_err(ferx_vpc(fit, n_sim = 3L, cmt = 4, stratify = "ROW"))
  expect_s3_class(e, "ferx_vpc_error")
  expect_match(conditionMessage(e), paste0(
    "`stratify` cannot use the column `ROW`, which the VPC itself is built ",
    "from."), fixed = TRUE)
  # `row` passes the check and reaches the simulation (mocked to stop).
  e <- tryCatch(ferx_vpc(fit, n_sim = 3L, cmt = 4, stratify = "row"),
                error = function(e) e)
  expect_identical(conditionMessage(e), "simulated")
})

test_that("a data selection that drops one of two twin records leaves the kept one its own columns (ferx-core #3591)", {
  # Two count records at ID 2, CMT 4, TIME 48; the selection drops the first.
  # By (CMT, ID, TIME, occurrence) the kept twin read the dropped one's REC;
  # by ROW it reads its own, "999". Mutation: the ROW branch of
  # .ferx_data_record_match() removed.
  d <- vpc_joint_data()
  i <- which(d$ID == "2" & d$CMT == "4" & d$TIME == "48")
  dup <- function(x) {
    extra <- x[i, ]
    extra$REC <- "999"
    rbind(x[seq_len(i), ], extra, x[-seq_len(i), ])
  }
  model <- tempfile(fileext = ".ferx")
  writeLines(c(readLines(vpc_joint_model()), "", "[data_selection]",
               paste0("  ignore = REC == ", d$REC[[i]])), model)
  fit <- vpc_joint_fit(edit = dup, tag = "twin_selection", model = model)
  # The kept twin's sdtab row carries its own file row, the one after the
  # dropped twin's.
  sd <- fit$sdtab
  expect_false(anyNA(sd$ROW))
  expect_identical(sd$ROW[as.character(sd$ID) == "2" & sd$CMT == 4 & sd$TIME == 48],
                   i + 1)
  fr <- joint_frames(fit, 4, "REC")
  at <- as.character(fr$obs$ID) == "2" & fr$obs$TIME == 48
  expect_identical(as.character(fr$obs$REC[at]), "999")
  expect_false("999" %in% as.character(fr$obs$REC[!at]))
})

test_that("the simulation reads the data as the fit did: no row or warning for a compartment the selection dropped (#892)", {
  # Warfarin with its observations moved to CMT 2 and two scores per subject
  # added on CMT 3, which `[data_selection] accept = CMT <= 2` drops. Under
  # selection = "all" the simulation held the CMT 3 rows and the engine
  # (ferx-core #3627) warned W_OBS_CMT_UNREAD, advising a `[data_selection]`
  # the model already has. Mutation: `selection = "fit"` removed from
  # .ferx_vpc_simulate().
  ex <- ferx_example("warfarin")
  d <- utils::read.csv(ex$data, colClasses = "character", check.names = FALSE)
  d$CMT[d$EVID == "0"] <- "2"
  ids <- unique(d$ID)
  score <- d[rep(1L, 2L * length(ids)), , drop = FALSE]
  score$ID <- rep(ids, each = 2L)
  score$TIME <- rep(c("24", "48"), length(ids))
  score$DV <- "1"
  score$EVID <- "0"
  score$AMT <- "."
  score$CMT <- "3"
  score$RATE <- "0"
  score$MDV <- "0"
  d <- rbind(d, score)
  d <- d[order(match(d$ID, ids), as.numeric(d$TIME), seq_len(nrow(d))), ]
  data <- tempfile(fileext = ".csv")
  utils::write.csv(d, data, row.names = FALSE, quote = FALSE)
  model <- tempfile(fileext = ".ferx")
  writeLines(c(readLines(ex$model), "", "[data_selection]",
               "  accept = CMT <= 2"), model)
  fit <- suppressWarnings(ferx_fit(model, data, verbose = FALSE,
                                   covariance = FALSE,
                                   settings = list(maxiter = 5L)))
  obs <- vpc_obs(fit)
  expect_true(all(obs$CMT == 2))

  # The simulated rows are the fit's: none on CMT 3.
  sim <- .ferx_vpc_simulate(fit, 3L, 42L, NULL)
  expect_true(all(sim$CMT == 2))
  expect_equal(nrow(sim), 3L * nrow(obs))

  # And the VPC raises no W_OBS_CMT_UNREAD. Only an engine with ferx-core
  # #3627 raises it at all, so on an older engine this assertion cannot fail
  # and the two above carry the test; the row count below holds either way,
  # since the pairing drops unmatched rows (#893 review 1, finding 4).
  msgs <- character(0)
  db <- withCallingHandlers(
    ferx_vpc(fit, n_sim = 3L, vpcdb = TRUE),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(any(grepl("W_OBS_CMT_UNREAD", msgs, fixed = TRUE)))
  expect_equal(nrow(db$sim), 3L * nrow(obs))
})
