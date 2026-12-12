# The joint Gaussian + binary + count fit of the VPC tests (#865), shared by
# test-ferx_vpc.R and test-ferx_contrast_vpc.R (#872).

# The model: warfarin's PK on CMT 1, a binary endpoint on CMT 3 (logit TH0)
# and a Poisson count on CMT 4 (log mean LBASE).
vpc_joint_model <- local({
  path <- NULL
  function() {
    if (is.null(path)) {
      m <- readLines(ferx_example("warfarin")$model)
      at <- grep("theta TVKA", m, fixed = TRUE)
      m <- append(m, c("  theta TH0(0.0, -10.0, 10.0)",
                       "  theta LBASE(1.0, -10.0, 10.0)"), after = at)
      m <- c(m, "", "[binary_model]", "  cmt   = 3", "  logit = TH0", "",
             "[count_model]", "  cmt        = 4", "  type       = poisson",
             "  log_lambda = LBASE")
      path <<- tempfile(fileext = ".ferx")
      writeLines(m, path)
    }
    path
  }
})

# The joint model's data: warfarin's plus three binary and three count records
# per subject, at TIME 24, 48 and 72, sorted by subject and TIME so the
# endpoints interleave. Columns the model does not read: `ARM` (subject index
# mod 2), `STUDY` (subject index / 2, rounded up: subjects 1 and 2 are study
# 1) and `REC` (the row number), which names each record (#872). `cens = TRUE`
# censors the first ten PK observations below an LLOQ of 2 (CENS = 1,
# DV = 2). All columns are character.
vpc_joint_data <- function(cens = FALSE) {
  d <- utils::read.csv(ferx_example("warfarin")$data, colClasses = "character",
                       check.names = FALSE)
  ids <- unique(d$ID)
  n <- 3L * length(ids)
  set.seed(865)
  extra <- function(cmt, dv) {
    x <- d[rep(1L, n), , drop = FALSE]
    x[] <- lapply(x, function(v) rep(".", n))
    x$ID <- rep(ids, each = 3L)
    x$TIME <- rep(c("24", "48", "72"), length(ids))
    x$DV <- as.character(dv)
    x$CMT <- as.character(cmt)
    x$EVID <- "0"
    x$MDV <- "0"
    x$RATE <- "0"
    x
  }
  # The counts are 0/1 too, so their DV cannot tell the two endpoints
  # apart: only the model can.
  d <- rbind(d, extra(3, stats::rbinom(n, 1, 0.4)), extra(4, stats::rbinom(n, 1, 0.5)))
  d <- d[order(match(d$ID, ids), as.numeric(d$TIME), seq_len(nrow(d))), ]
  rownames(d) <- NULL
  if (cens) {
    d$CENS <- "0"
    pk <- which(d$CMT == "1" & d$EVID == "0")[1:10]
    d$CENS[pk] <- "1"
    d$DV[pk] <- "2"
  }
  i <- match(d$ID, ids)
  d$ARM <- as.character(i %% 2L)
  d$STUDY <- as.character(ceiling(i / 2))
  d$REC <- as.character(seq_len(nrow(d)))
  d
}

# Its fit, cached per (cens, tag). `edit` is a function of the data frame
# returning the edited data, `model` the model file; `tag` names them in the
# cache. The data file is the fit's own: a test may overwrite it to edit the
# data after the fit.
vpc_joint_fit <- local({
  cache <- list()
  function(cens = FALSE, edit = NULL, tag = "", model = vpc_joint_model()) {
    key <- paste(if (cens) "cens" else "plain", tag, sep = "/")
    if (is.null(cache[[key]])) {
      d <- vpc_joint_data(cens)
      if (!is.null(edit)) d <- edit(d)
      data <- tempfile(fileext = ".csv")
      utils::write.csv(d, data, row.names = FALSE, quote = FALSE)
      cache[[key]] <<- suppressWarnings(ferx_fit(model, data, verbose = FALSE,
                                                 covariance = FALSE,
                                                 settings = list(maxiter = 30L)))
    }
    cache[[key]]
  }
})
