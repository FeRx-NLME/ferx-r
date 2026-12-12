# -- A data.frame wherever `data` is accepted (#419) --------------------------
#
# The engine reads a NONMEM CSV from a path, and stays that way: a data.frame
# is written once, by `.ferx_data_arg()`, to a CSV the engine then reads like
# any other. The file is content-addressed (`ferx-data/data-<md5>.csv` under
# the session's `tempdir()`), so writing the same frame twice gives one file,
# and the same bytes always land at the same name.
#
# A fit read from such a file carries the file's text as `fit$data_source`
# (as `fit$model_source` carries the model's), set by `.ferx_fit_from_raw()`.
# Every step that re-reads a fit's data finds it through
# `.ferx_fit_data_path()`, which writes the text back when the file has gone -
# after `tempdir()` was cleaned, or in a later session - so the bytes, and the
# `data_hash` the engine checks them against, are the ones the fit read.

# The session's cache of written data files.
.ferx_data_cache_dir <- function() file.path(tempdir(), "ferx-data")

# `data` as the engine takes it: a path stays a path (each caller keeps its
# own checks on it), NULL stays NULL, and a data.frame - a tibble, a
# `ferx_mbma_data()` table, a `ferx_data` (its retained rows) - becomes the
# path of the CSV written from it. Anything else is refused here, naming
# `arg`, before a caller's `file.exists()` would fail on it.
.ferx_data_arg <- function(data, arg = "data") {
  if (is.null(data) || is.character(data)) return(data)
  if (is.data.frame(data)) return(.ferx_write_data_text(.ferx_data_csv_text(data, arg)))
  stop(sprintf(
    "`%s` must be a path to a NONMEM-format CSV file or a data.frame, not %s.",
    arg, paste(class(data), collapse = "/")
  ), call. = FALSE)
}

# The CSV text the engine reads for `df`: a header and one line per row,
# "\n"-terminated, UTF-8.
#  - A double is written as the shortest decimal that reads back as exactly
#    that double (`.fitrx_double_text()`, at most 17 significant digits), so
#    a fit of the frame equals a fit of the CSV it was read from.
#  - A missing value (NA, NaN) is `.`, the NONMEM spelling the reader takes as
#    missing in every column.
#  - A factor is its labels, a logical 1/0, a Date its `format()`, a
#    date-time its `format()` in UTC (so the bytes, and the fit's
#    `data_hash`, do not depend on the session's time zone), a
#    `bit64::integer64` its digits. Text is written verbatim - an ID `007`
#    stays `007` - and quoted, with `"` doubled, when it holds a comma, a
#    quote or a line break. (The engine reads the text `NA` as missing in
#    every column but ID, as it does in any CSV.)
#  - Every column is written, under its own name, in its own order: the
#    engine decides which columns it reads.
#  - A 1-d array column (`tapply()`/`table()` output assigned with `$<-`) is
#    the vector it holds (#722).
# A column of any other type (a list, a matrix, complex) is refused, naming
# it, and so are duplicate or empty column names.
.ferx_data_csv_text <- function(df, arg = "data") {
  df <- as.data.frame(df, stringsAsFactors = FALSE, optional = TRUE)
  # A 1-d array column (`d$N <- tapply(...)[as.character(d$ID)]`, or a
  # dplyr::mutate() of one) is a plain vector with a `dim` of length 1:
  # as.data.frame() keeps that dim, data.frame() drops it. Drop it here too,
  # so it is written as the vector it is (#722). `dim<-` NULL also drops the
  # dimnames but keeps every other attribute, so a factor keeps its class and
  # levels. A matrix column (a dim of length 2) is left for the check below.
  for (j in which(vapply(df, function(v) length(dim(v)) == 1L, logical(1)))) {
    dim(df[[j]]) <- NULL
  }
  nms <- names(df)
  if (length(nms) == 0L) {
    stop(sprintf("`%s` has no columns.", arg), call. = FALSE)
  }
  if (anyNA(nms) || !all(nzchar(nms))) {
    stop(sprintf("`%s` has a column without a name.", arg), call. = FALSE)
  }
  dup <- unique(nms[duplicated(nms)])
  if (length(dup) > 0L) {
    stop(sprintf(
      "`%s` has more than one column named %s; the engine would read only one of them.",
      arg, paste0("`", dup, "`", collapse = ", ")
    ), call. = FALSE)
  }
  bad <- !vapply(df, .ferx_data_column_ok, logical(1))
  if (any(bad)) {
    stop(sprintf(
      "`%s` column(s) %s cannot be written as CSV: give each a number, text, factor, logical or date.",
      arg, paste0("`", nms[bad], "`", collapse = ", ")
    ), call. = FALSE)
  }
  cells <- lapply(df, .ferx_data_column_text)
  lines <- c(
    paste(.ferx_data_csv_quote(enc2utf8(nms)), collapse = ","),
    if (nrow(df) > 0L) do.call(paste, c(unname(cells), sep = ","))
  )
  text <- paste0(paste(lines, collapse = "\n"), "\n")
  Encoding(text) <- "UTF-8"
  text
}

# A `bit64::integer64` is stored as a double holding the integer's bits, so
# it is written through bit64's own methods; without bit64 it is refused
# rather than written as the bits' meaningless double value.
.ferx_data_column_ok <- function(v) {
  if (inherits(v, "integer64")) return(requireNamespace("bit64", quietly = TRUE))
  # Checked before is.list(): a POSIXlt is a list.
  if (inherits(v, c("Date", "POSIXt"))) return(TRUE)
  is.null(dim(v)) && !is.list(v) &&
    (is.numeric(v) || is.character(v) || is.factor(v) || is.logical(v))
}

.ferx_data_column_text <- function(v) {
  out <- if (inherits(v, "integer64")) {
    as.character(v)
  } else if (inherits(v, "POSIXt")) {
    .ferx_data_csv_quote(format(v, tz = "UTC", usetz = TRUE))
  } else if (is.factor(v) || inherits(v, "Date")) {
    .ferx_data_csv_quote(enc2utf8(as.character(if (is.factor(v)) v else format(v))))
  } else if (is.logical(v)) {
    ifelse(v, "1", "0")
  } else if (is.integer(v)) {
    as.character(v)
  } else if (is.double(v)) {
    .fitrx_double_text(v)
  } else {
    .ferx_data_csv_quote(enc2utf8(v))
  }
  out[is.na(v) | is.na(out)] <- "."
  out
}

# Quote a text cell when the CSV reader would otherwise split or misread it.
.ferx_data_csv_quote <- function(x) {
  hit <- !is.na(x) & grepl("[,\"\r\n]", x)
  x[hit] <- paste0("\"", gsub("\"", "\"\"", x[hit], fixed = TRUE), "\"")
  x
}

# Write `text` to the session cache under its md5 and return the path. A file
# already there with that md5 is reused; any other is (re)written, through a
# temporary name so a reader never sees half a file.
.ferx_write_data_text <- function(text) {
  dir <- .ferx_data_cache_dir()
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  bytes <- charToRaw(text)
  tmp <- tempfile("partial-", tmpdir = dir, fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(bytes, tmp)
  md5 <- unname(tools::md5sum(tmp))
  path <- file.path(dir, paste0("data-", md5, ".csv"))
  if (!(file.exists(path) && identical(unname(tools::md5sum(path)), md5))) {
    if (!file.rename(tmp, path)) {
      stop("Could not write the data.frame to ", path, call. = FALSE)
    }
  }
  normalizePath(path)
}

# The text of a session-cache data file, for `fit$data_source`; NULL for any
# other path, so a fit of a user's own CSV does not copy the file into the fit.
.ferx_data_cache_text <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
      !file.exists(path)) {
    return(NULL)
  }
  dir <- normalizePath(.ferx_data_cache_dir(), mustWork = FALSE)
  if (!identical(normalizePath(dirname(path), mustWork = FALSE), dir) ||
      is.null(.ferx_data_cache_md5(path))) {
    return(NULL)
  }
  .ferx_read_data_text(path)
}

# The md5 a data file written from a data.frame carries in its name
# (`ferx-data/data-<md5>.csv`, in any session's tempdir()); NULL for any other
# path. `ferx_load_fit()` uses it to tell a bundle's data that came from a
# data.frame - which exists nowhere else - from a copy of the user's own CSV.
.ferx_data_cache_md5 <- function(path) {
  if (is.null(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
      basename(dirname(path)) != "ferx-data") {
    return(NULL)
  }
  m <- regmatches(basename(path),
                  regexec("^data-([0-9a-f]{32})\\.csv$", basename(path)))[[1L]]
  if (length(m) == 2L) m[[2L]] else NULL
}

.ferx_read_data_text <- function(path) {
  text <- rawToChar(readBin(path, "raw", file.size(path)))
  Encoding(text) <- "UTF-8"
  text
}

# `data` left out of a call that takes `fit =` (ferx_simulate(), ferx_predict(),
# ferx_predict_survival(), ferx_simulate_adaptive()): the data that fit was fitted to, when it can still
# be found - its file, or its `data_source` written back - so a fit of a
# data.frame simulates its own design; otherwise, as before, the model file's
# `[data]` block.
.ferx_default_data <- function(model, fit = NULL) {
  if (inherits(fit, "ferx_fit")) {
    path <- .ferx_fit_data_path(fit)
    if (!is.null(path) && length(path) == 1L && !is.na(path) && nzchar(path) &&
        file.exists(path)) {
      return(path)
    }
  }
  .ferx_model_data_path(model)
}

# The data file a fit was read from, for a step that reads it again. The
# recorded path when it is still there; otherwise, for a fit that carries its
# data (`fit$data_source`), the path that text is written back to. Any other
# fit gets its recorded path back unchanged, and the caller reports it missing
# as before.
.ferx_fit_data_path <- function(fit) {
  path <- fit$data_path
  if (!is.null(path) && length(path) == 1L && !is.na(path) && nzchar(path) &&
      file.exists(path)) {
    return(path)
  }
  src <- fit$data_source
  if (is.character(src) && length(src) == 1L && !is.na(src)) {
    return(.ferx_write_data_text(src))
  }
  path
}

# -- A data file's observation records ----------------------------------------

# The data rows ferx_simulate() returns a record for, in file order: not a
# dose and not MDV = 1. The headers stay as written (after the model's
# `[data]` map), so a caller's column arguments name them; the record columns
# the filter and a key read are resolved by the engine's own rule,
# `.ferx_record_col()`. The ID stays text, spelled as in the file (`001`) and
# trimmed as the engine trims it, as ferx_simulate() returns it; every other
# column is typed as read.csv() would type it. Attribute `data_row` holds each
# kept record's 1-based row among the file's data records, header excluded:
# the engine's `ROW` (ferx-core #3591), counted as its reader counts. As in
# the engine's reader, a line with more fields than the header keeps only the
# header's columns: read.csv() sizes its columns from the first lines and
# would wrap a longer one into an extra row (#874 review 1, finding 9). The
# file is read without a header and its first row, the header line (blank
# lines before it skipped, as the header read skips them), dropped: a `skip`
# counts lines, blank ones too (#874 review 2, N1).
.ferx_data_obs_rows <- function(data, model) {
  header <- names(utils::read.csv(data, nrows = 1L, check.names = FALSE,
                                  colClasses = "character"))
  width <- max(utils::count.fields(data, sep = ",", quote = "\"",
                                   comment.char = ""), na.rm = TRUE)
  d <- utils::read.csv(data, header = FALSE, stringsAsFactors = FALSE,
                       check.names = FALSE, na.strings = c("NA", ".", ""),
                       colClasses = "character",
                       col.names = c(header, rep("", max(0L, width - length(header)))))
  d <- d[-1L, seq_along(header), drop = FALSE]
  d <- .ferx_apply_column_map(d, .ferx_model_column_map(model))
  id <- ferx_rust_record_column(names(d), "ID")
  for (j in setdiff(seq_along(d), id)) {
    d[[j]] <- utils::type.convert(d[[j]], as.is = TRUE)
  }
  if (!is.na(id)) d[[id]] <- .ferx_trim_id(d[[id]])
  keep <- .ferx_missing_as_zero(.ferx_record_col(d, "EVID")) == 0 &
    .ferx_missing_as_zero(.ferx_record_col(d, "MDV")) != 1
  d <- d[keep, , drop = FALSE]
  rownames(d) <- NULL
  attr(d, "data_row") <- which(keep)
  d
}

# `x` as numbers, a missing cell 0: the engine's reader takes a blank EVID or
# MDV cell as 0 (#874 review 1, finding 9).
.ferx_missing_as_zero <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.na(x)] <- 0
  x
}

# The column of `d` the engine's reader takes as the record column `role`
# (`columns::record_column`: any case, case twins refused), or for an absent
# one the value the reader gives it (`CMT` 1, `MDV` 0, `EVID` from `AMT`;
# NULL for `ID` and `TIME`). A `CMT` cell the reader cannot read as a
# compartment number - missing (`.`, blank, `NA`) or not a whole number - is
# compartment 1, as the reader makes it (`resolve_row_cmt`, W_CMT_DEFAULTED;
# a negative CMT on an observation is refused there, E_NEGATIVE_CMT).
.ferx_record_col <- function(d, role) {
  i <- ferx_rust_record_column(names(d), role)
  if (is.na(i)) return(.ferx_absent_standard_column(role, d))
  if (toupper(role) != "CMT") return(d[[i]])
  cmt <- suppressWarnings(as.numeric(d[[i]]))
  cmt[!is.finite(cmt) | cmt < 0 | cmt != round(cmt)] <- 1
  # Integer, as the engine's CMT is: a double 1e5 would key as `1e+05`.
  as.integer(cmt)
}

# For each engine row of `rows` (an sdtab or a simulation row), the row of
# `data` (.ferx_data_obs_rows()) that is its record, or NA - never by row
# order: the engine emits a subject's Gaussian rows first, then its
# time-to-event, binary and count rows (#872). The key is CMT (left out with
# `cmt = FALSE`), ID, TIME and the occurrence among records sharing those:
# the data's record columns read as the engine reads them
# (.ferx_record_col()), TIME keyed at 12 digits (.ferx_vpc_key()).
# Occurrence is counted among `rows` and among the data's records, so where a
# data selection drops the first of two records sharing a key, the kept one
# would read the dropped one's columns. A row carrying `ROW`, its data-file
# row (ferx-core #3591), takes that record instead, exactly, when it has the
# row's CMT, ID and TIME; when it does not (rows added or removed since the
# fit) the key decides, so a record the data no longer has is still NA.
.ferx_data_record_match <- function(rows, data, cmt = TRUE) {
  rc <- if (cmt) rows$CMT else 1
  dc <- if (cmt) .ferx_record_col(data, "CMT") else rep(1, nrow(data))
  did <- .ferx_record_col(data, "ID")
  dt <- .ferx_record_col(data, "TIME")
  m <- match(.ferx_vpc_key(rc, rows$ID, rows$TIME, 12L),
             .ferx_vpc_key(dc, did, dt, 12L))
  if (!.ferx_has_row(rows)) return(m)
  r <- match(rows$ROW, attr(data, "data_row"))
  same <- .ferx_record_key(rc, rows$ID, rows$TIME, 12L) ==
    .ferx_record_key(dc[r], did[r], dt[r], 12L)
  ifelse(same %in% TRUE, r, m)
}
