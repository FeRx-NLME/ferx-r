# The engine's block-header grammar (ferx-core `extract_blocks`), the one
# header parser in R: `[type]` or `[type INSTANCE]`, e.g.
# `[event_model cause_a]` or `[covariate_nn TYPICAL_PK]`. `line` is matched
# after the engine's own preprocessing - a trailing `#` / `//` comment
# stripped, surrounding whitespace trimmed - and anchored on the whole line,
# so `states=[central]` or a `[0.1, 0.2]` row of a block matrix is not a
# header. Returns NULL for a non-header line, otherwise a list with `type`
# (lowercased, as the engine keys it) and `instance` (as written - the engine
# keeps its case - or NA_character_ for an unnamed block).
.ferx_parse_block_header <- function(line) {
  stripped <- trimws(sub("(#|//).*$", "", line))
  m <- regmatches(stripped, regexec("^\\[(\\w+)(?:\\s+(\\w+))?\\]$", stripped,
                                    perl = TRUE))[[1L]]
  if (length(m) == 0L) return(NULL)
  list(type = tolower(m[[2L]]), instance = if (nzchar(m[[3L]])) m[[3L]] else NA_character_)
}

# Parse section header positions from a character vector of file lines, with
# `.ferx_parse_block_header()`. Returns a list with $positions (integer
# indices), $types (lowercased block types), $instances (instance names, NA
# for an unnamed block) and $names (the display label: `type` or
# `type instance`), all parallel.
ferx_section_headers <- function(lines) {
  parsed    <- lapply(lines, .ferx_parse_block_header)
  pos       <- which(!vapply(parsed, is.null, logical(1L)))
  types     <- vapply(parsed[pos], `[[`, character(1L), "type")
  instances <- vapply(parsed[pos], `[[`, character(1L), "instance")
  names     <- types
  named     <- !is.na(instances)
  names[named] <- paste(types[named], instances[named])
  list(positions = pos, types = types, instances = instances, names = names)
}

# Shared validation for ferx_model_get_section()/ferx_model_set_section():
# `path` must exist and have a .ferx extension. Used by both so the two
# functions can't drift on what counts as a valid model file.
.ferx_validate_ferx_path <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  if (tolower(tools::file_ext(path)) != "ferx") stop("'path' must be a .ferx file")
}

# Locate a named section's header index within already-parsed `hdr`
# (from ferx_section_headers()). Shared by ferx_model_get_section() and
# ferx_model_set_section() so the addressing and its errors can't drift
# between the two (#445).
#
# `section` is a block type, optionally followed by an instance name, as in
# the header without its brackets: `"parameters"`, `"event_model cause_a"`.
# The type matches case-insensitively and the instance exactly, as the engine
# reads them. A bare type addresses the unnamed header of that type when
# there is one - also beside named instances of it, which the engine accepts
# for `event_model`, `binary_model` and `markov_model` - so every header has
# exactly one spelling. With no unnamed header, a bare type addresses the
# type's one instance (`"covariate_nn"` in `warfarin_dcm`); with several
# (`[event_model cause_a]` and `[event_model cause_b]`) the call is refused
# with the instances to choose from, since neither reading nor replacing
# "every instance" round-trips through one body.
.ferx_section_index <- function(hdr, section) {
  if (!is.character(section) || length(section) != 1L || is.na(section)) {
    stop("'section' must be a single string, e.g. \"parameters\" or ",
         "\"event_model cause_a\"")
  }
  m <- regmatches(section, regexec("^\\s*(\\w+)(?:\\s+(\\w+))?\\s*$", section,
                                   perl = TRUE))[[1L]]
  not_found <- function() {
    stop(
      "Section '", section, "' not found. ",
      "Available sections: ", paste(hdr$names, collapse = ", "),
      call. = FALSE
    )
  }
  if (length(m) == 0L) not_found()
  type     <- tolower(m[[2L]])
  instance <- m[[3L]]

  idx <- which(hdr$types == type)
  if (nzchar(instance)) {
    idx <- idx[!is.na(hdr$instances[idx]) & hdr$instances[idx] == instance]
  } else if (any(is.na(hdr$instances[idx]))) {
    # The unnamed header of a type the engine accepts in both forms
    # (`[event_model]` beside `[event_model cause_a]`): the bare type is its
    # only spelling, so it means that header and never an instance.
    idx <- idx[is.na(hdr$instances[idx])]
  }
  if (length(idx) == 0L) not_found()
  if (length(idx) > 1L) {
    if (nzchar(instance) || anyNA(hdr$instances[idx])) {
      stop("Section '", section, "' has ", length(idx), " headers in the ",
           "model file. Remove the duplicate header before addressing it.",
           call. = FALSE)
    }
    named <- hdr$instances[idx]
    stop(
      "Section '", section, "' is ambiguous: the model declares ",
      length(idx), " instances (", paste(named, collapse = ", "), "). ",
      "Address one by name, e.g. section = \"", type, " ", named[[1L]], "\".",
      call. = FALSE
    )
  }
  idx
}


# Extract all named [section] blocks from a .ferx file.
# Returns a named list: section name -> character vector of (comment-stripped, trimmed) lines.
.ferx_extract_blocks <- function(path) {
  .ferx_extract_blocks_from_lines(readLines(path, warn = FALSE))
}

# As `.ferx_extract_blocks()`, but over model text already in memory - a fit
# carries the file verbatim in `fit$model_text`, so a post-fit check can read
# the declared blocks without going back to disk (the file may have moved, and
# an in-memory fit never had one).
.ferx_extract_blocks_from_lines <- function(raw) {
  blocks  <- list()
  current <- NULL
  for (line in raw) {
    stripped <- trimws(sub("(#|//).*$", "", line))
    if (!nzchar(stripped)) next
    # The instance form `[type INSTANCE]` must be recognised as a header: a
    # bare `\w+` used to miss it, so the header and its whole body were
    # appended to the block before it (#306). Every instance is keyed on its
    # type; whether a type takes an instance name is the engine's check, not
    # this one.
    h <- .ferx_parse_block_header(stripped)
    if (!is.null(h)) {
      current <- h$type
      if (is.null(blocks[[current]])) blocks[[current]] <- character(0)
      next
    }
    if (!is.null(current)) blocks[[current]] <- c(blocks[[current]], stripped)
  }
  blocks
}

# Detect an unambiguous model-type label from [structural_model] lines.
# Returns a short string ("1-cpt oral", "ODE", "compartment-free", etc.) or
# NULL when unrecognised.
# Labels and the recognised function names are kept in sync with the Rust
# parser (ferx-core src/parser/model_parser.rs `pk_func_name` match arms) so
# pre-fit `ferx_model_inspect(path)` reports the same string the engine would
# attach to a fitted result.
# Format a pk function name (snake_case) into a readable label.
# e.g. "one_cpt_oral" -> "1-cpt oral", "two_cpt_iv" -> "2-cpt IV".
#
# ferx-core #176 retired the split `*_iv_bolus` / `*_infusion` names -
# the bolus-vs-infusion choice is now per dose from RATE, so `*_iv`
# covers both. Retired names are passed through here so pre-fit
# `ferx_model_inspect()` on a stale `.ferx` file can still produce a
# best-effort label; the engine itself will then reject the parse with
# a migration error.
.ferx_fmt_pk_name <- function(fn) {
  label <- fn
  label <- sub("^one_",   "1_",   label)
  label <- sub("^two_",   "2_",   label)
  label <- sub("^three_", "3_",   label)
  label <- sub("_cpt_",   "-cpt ", label, fixed = TRUE)
  label <- sub("_cpt$",   "-cpt", label)
  label <- gsub("_", " ", label, fixed = TRUE)
  label <- gsub("(?<![a-z])iv(?![a-z])", "IV", label, perl = TRUE)
  # `*_iv_bolus` (retired) - the lone "IV" is already capitalised above;
  # nothing extra to inject here.
  # `*_infusion` (retired) - the bare function name has no `iv` token,
  # so inject "IV " to keep the R-side label intelligible. The Rust
  # label for these retired forms is unreachable (parser errors first).
  label <- sub("\\binfusion\\b", "IV infusion", label, perl = TRUE)
  label
}

.ferx_model_type <- function(lines) {
  s <- paste(lines, collapse = " ")
  if (grepl("\\bode\\(", s, perl = TRUE)) return("ODE")

  m <- regmatches(s, regexpr("\\bpk\\s+([A-Za-z_][A-Za-z_0-9]*)\\s*\\(",
                             s, perl = TRUE))
  if (length(m) == 0L) {
    # A compartment-free structural model declares the prediction directly.
    # The engine requires a y assignment and rejects mixing this form with a
    # pk/ode declaration, so y is the unambiguous marker on this pre-fit path.
    y_re <- "^\\s*y(?:\\s*\\[\\s*CMT\\s*=\\s*\\d+\\s*\\])?\\s*="
    if (any(grepl(y_re, lines, ignore.case = TRUE, perl = TRUE))) {
      return("compartment-free")
    }
    return(NULL)
  }
  fn <- sub("^pk\\s+([A-Za-z_][A-Za-z_0-9]*)\\s*\\(.*", "\\1", m, perl = TRUE)

  # Long `*_compartment_*` aliases collapse to their `*_cpt_*` equivalents.
  fn <- sub("_compartment_", "_cpt_", fn, fixed = TRUE)

  .ferx_fmt_pk_name(fn)
}

# Peel an optional trailing `weight = <expr>` modifier off a `[parameters]`
# kappa declaration (ferx-core #1031), returning the weight expression or
# NA_character_ when the line carries none.
#
# This deliberately mirrors ferx-core's `split_weight_modifier()`
# (parser/model_parser.rs) rather than approximating it with a regex, because
# the two are read side by side: this one feeds ferx_model_inspect() pre-fit
# while the engine's feeds model_structure post-fit, and any divergence shows
# up as inspect() calling a weighted model unweighted. The engine's matching
# rules, all reproduced here:
#   * case-insensitive, so `WEIGHT =` is the modifier;
#   * whole word, so `WEIGHTED` and `X_weight` are not;
#   * only at bracket depth 0, so a covariate named `weight` inside a
#     magnitude expression is not mistaken for the modifier;
#   * followed by a single `=`, so a `==` comparison is skipped;
#   * first match wins.
# The engine rejects an empty right-hand side and a modifier with no statement
# in front of it; here both report "no weight", since such a file fails to
# parse at fit time anyway and inspect() must not invent a label for it.
.ferx_split_weight_modifier <- function(line) {
  none <- NA_character_
  ch <- strsplit(line, "", fixed = TRUE)[[1L]]
  n  <- length(ch)
  kw <- c("w", "e", "i", "g", "h", "t")
  k  <- length(kw)
  if (n < k) return(none)
  is_ident <- function(c) grepl("^[A-Za-z0-9_]$", c)
  depth <- 0L
  for (i in seq_len(n)) {
    c_i <- ch[i]
    if (c_i == "(" || c_i == "[") {
      depth <- depth + 1L
      next
    }
    if (c_i == ")" || c_i == "]") {
      depth <- depth - 1L
      next
    }
    if (depth != 0L || i + k - 1L > n) next
    if (!identical(tolower(ch[i:(i + k - 1L)]), kw)) next
    # Whole-word match on both sides.
    if (i > 1L && is_ident(ch[i - 1L])) next
    j <- i + k
    if (j <= n && is_ident(ch[j])) next
    # Skip whitespace, then require a single `=` (not `==`).
    while (j <= n && grepl("^[ \t]$", ch[j])) j <- j + 1L
    if (j > n || ch[j] != "=") next
    if (j + 1L <= n && ch[j + 1L] == "=") next
    expr <- trimws(paste(ch[seq_len(n) > j], collapse = ""))
    stmt <- trimws(paste(ch[seq_len(i - 1L)], collapse = ""))
    if (!nzchar(expr) || !nzchar(stmt)) return(none)
    return(expr)
  }
  none
}

# The declaration keywords a `[parameters]` block may open a line with, as the
# engine's regexes spell them (model_parser.rs: theta_re, omega_re, sigma_re,
# kappa_re and the three block_* forms). One definition, so the structure
# parser's safety net below and ferx_model_show()'s highlighter cannot drift
# from each other - the highlighter had already lost `block_kappa` and
# `block_sigma`.
.ferx_decl_keywords <- function() {
  c("theta", "omega", "sigma", "kappa",
    "block_omega", "block_sigma", "block_kappa")
}

# Is this `[parameters]` line a `block_<keyword>` declaration? Parallel to
# `lines`. The block form differs from the diagonal one in what it may carry:
# no `weight =` modifier, which the engine rejects outright on a block.
.ferx_is_block_decl <- function(lines, keyword) {
  grepl(sprintf("^block_%s\\s*\\(", keyword), lines, ignore.case = TRUE)
}

# Names declared on each `[parameters]` line by `<keyword> NAME ~ ...` or
# `block_<keyword> (NAME1, NAME2, ...) = [...]`: a list parallel to `lines`,
# character(0) for a line that declares none. Mirrors the engine's
# omega_re / block_omega_re (and the kappa pair): case-insensitive, and a
# block's names are its parenthesised, comma-separated list.
#
# The `= [` is required, as it is in the engine's regex. Without it, a header
# line whose values start on the *next* line - which `join_bracketed_lines()`
# does not rejoin, since that line carries no `[` - would be read here as a
# declaration the engine does not accept, and this function would report etas
# for a model that has none. Up to ferx-core 0.3.x the engine dropped such a
# line silently; from 0.4.0 it rejects it as an unrecognized `[parameters]`
# line (ferx-core #1377). A genuinely multi-line block keeps `= [` on its
# header line, which is what makes that line self-describing.
#
# An empty name (a trailing comma) is dropped rather than reported. The engine
# rejects such a file outright - the value count no longer matches the name
# count - so this only shapes the summary printed for a model that cannot fit.
.ferx_declared_names <- function(lines, keyword) {
  diag_re  <- sprintf("^%s\\s+(\\w+).*", keyword)
  block_re <- sprintf("^block_%s\\s*\\(([^)]+)\\)\\s*=\\s*\\[.*", keyword)
  lapply(lines, function(line) {
    if (grepl(diag_re, line, ignore.case = TRUE)) {
      sub(diag_re, "\\1", line, ignore.case = TRUE)
    } else if (grepl(block_re, line, ignore.case = TRUE)) {
      nm <- trimws(strsplit(sub(block_re, "\\1", line, ignore.case = TRUE),
                            ",", fixed = TRUE)[[1L]])
      nm[nzchar(nm)]
    } else {
      character(0)
    }
  })
}

# One logical line per declaration, as ferx-core's join_bracketed_lines()
# reads [parameters]: a line that opens more `[` than it closes takes the
# lines after it up to the closing `]`, and a bare `FIX` line joins the block
# declaration before it.
.ferx_join_bracketed_lines <- function(lines) {
  count <- function(s, ch) lengths(regmatches(s, gregexpr(ch, s, fixed = TRUE)))
  out <- character(0)
  depth <- 0L
  for (l in lines) {
    fix_line <- length(out) > 0L && grepl("^fix$", trimws(l), ignore.case = TRUE) &&
      grepl("^block_", out[length(out)], ignore.case = TRUE)
    if (depth > 0L || fix_line) {
      out[length(out)] <- paste(out[length(out)], l)
    } else {
      out <- c(out, l)
    }
    depth <- max(0L, depth + count(l, "[") - count(l, "]"))
  }
  out
}

# The `~ 0 FIX` placeholders ferx-core's apply_zero_fix_etas() takes out of a
# model (#3150, #3201, #3381), read from the blocks `b` of
# .ferx_extract_blocks(): each zero `FIX` omega or kappa, and each all-zero
# `FIX` block whole, whose declaration is its one mention in [parameters],
# that carries no prior, and that is mentioned elsewhere only in an
# expression block (ZERO_ETA_EXPRESSION_BLOCKS). No kappa goes when it would
# leave none, and no eta goes when it would leave none unless
# .ferx_may_drop_every_eta() holds.
.ferx_zero_fix_dropped <- function(b) {
  params <- .ferx_join_bracketed_lines(b[["parameters"]] %||% character(0))
  expression_blocks <- c("individual_parameters", "odes", "scaling", "derived",
                         "event_model", "binary_model", "count_model",
                         "markov_model")
  others <- unlist(b[setdiff(names(b), c("parameters", expression_blocks))],
                   use.names = FALSE)
  mentions <- function(nm, lines) {
    grepl(sprintf("\\b%s\\b", nm), lines, ignore.case = TRUE, perl = TRUE)
  }
  goes <- function(nm) sum(mentions(nm, params)) == 1L && !any(mentions(nm, others))
  zero <- function(values) {
    v <- suppressWarnings(as.numeric(trimws(strsplit(values, ",", fixed = TRUE)[[1L]])))
    length(v) > 0L && !anyNA(v) && all(v == 0)
  }
  diag_re  <- "^(omega|kappa)\\s+(\\w+)\\s*~\\s*([0-9eE.+-]+)(.*)$"
  block_re <- "^block_(omega|kappa)\\s*\\(([^)]+)\\)\\s*=\\s*\\[([^]]+)\\](.*)$"
  declared <- c(omega = 0L, kappa = 0L)
  zero_fix <- list(omega = character(0), kappa = character(0))
  for (l in params) {
    re <- if (grepl(diag_re, l, ignore.case = TRUE)) diag_re else
      if (grepl(block_re, l, ignore.case = TRUE)) block_re else next
    part <- function(i) sub(re, sprintf("\\%d", i), l, ignore.case = TRUE)
    kind <- tolower(part(1L))
    nms <- trimws(strsplit(part(2L), ",", fixed = TRUE)[[1L]])
    declared[[kind]] <- declared[[kind]] + length(nms)
    if (zero(part(3L)) && grepl("\\bFIX\\b", part(4L), ignore.case = TRUE) &&
          !grepl("prior\\s*\\(", l, ignore.case = TRUE) &&
          all(vapply(nms, goes, logical(1L)))) {
      zero_fix[[kind]] <- c(zero_fix[[kind]], nms)
    }
  }
  every <- function(kind) length(zero_fix[[kind]]) >= declared[[kind]]
  if (every("omega") && !.ferx_may_drop_every_eta(b)) zero_fix$omega <- character(0)
  if (every("kappa")) zero_fix$kappa <- character(0)
  c(zero_fix$omega, zero_fix$kappa)
}

# ferx-core's may_drop_every_eta(): every stage of the file's own
# `[fit_options] method` chain is FOCE, FOCEI or Laplace (the default is
# focei), and it declares no kappa and no [mixture]. The stage labels come
# from the engine's own token parser; a token it refuses keeps the
# placeholders, as a [fit_options] block the engine cannot parse does.
.ferx_may_drop_every_eta <- function(b) {
  method <- grep("^method\\s*=", b[["fit_options"]] %||% character(0), value = TRUE)
  value <- if (length(method)) sub("^method\\s*=\\s*", "", method[length(method)]) else "focei"
  tokens <- trimws(strsplit(gsub("^\\[|\\]$", "", trimws(value)), ",", fixed = TRUE)[[1L]])
  labels <- tryCatch(ferx_rust_method_token_labels(tokens[nzchar(tokens)]),
                     error = function(e) NA_character_)
  length(labels) > 0L && all(labels %in% c("FOCE", "FOCEI", "LAPLACE")) &&
    !any(grepl("^(kappa|block_kappa)\\b", b[["parameters"]] %||% character(0),
               ignore.case = TRUE)) &&
    is.null(b[["mixture"]])
}

# Parse a .ferx file and return a named list describing model structure.
# Fields: theta_names (pop param names), model_type (label or NULL),
#         iiv, iov, iov_weights, residual.
# Used by ferx_model_inspect() (pre-fit). The engine parses the file and
# returns the list a fit carries as `model_structure`, so the pre-fit labels
# are the fit's (ferx-r #573 review). A file the engine refuses - a
# half-written model - falls back to the regex reader below, so inspect still
# describes it.
.ferx_parse_structure <- function(path) {
  s <- tryCatch(ferx_rust_model_structure(normalizePath(path)),
                error = function(e) NULL)
  if (is.null(s)) return(.ferx_parse_structure_regex(path))
  out <- list(
    theta_names = as.character(s$theta_names),
    model_type  = s$model_type,
    iiv         = as.character(s$iiv),
    iov         = as.character(s$iov),
    iov_weights = as.character(s$iov_weights)
  )
  # Absent for an endpoint-only model (#790), as on a fit: assigning NULL adds
  # no element.
  out$residual <- s$residual
  out
}

# Best-effort regex reading of a .ferx file the engine cannot parse; the same
# fields as .ferx_parse_structure().
.ferx_parse_structure_regex <- function(path) {
  b <- .ferx_extract_blocks(path)

  # Population (theta) parameter names from [parameters].
  #
  # Every declaration keyword is matched case-insensitively because the
  # engine's declaration regexes all carry `(?i)` (model_parser.rs: theta_re,
  # omega_re, sigma_re, kappa_re and the three block_* forms). A model written
  # `THETA TVCL(1.0, 0.001, 100.0)` fits exactly like the lowercase spelling,
  # but matching it case-sensitively here reported *no* thetas, no IIV and no
  # IOV - an entirely blank structure for a model the engine parses fine.
  params      <- b[["parameters"]] %||% character(0)
  theta_lines <- grep("^theta\\s", params, value = TRUE, ignore.case = TRUE)
  thetas <- if (length(theta_lines) > 0L)
    sub("^theta\\s+(\\w+).*", "\\1", theta_lines, ignore.case = TRUE)
  else
    character(0)

  # Optional model-type label from [structural_model]
  struct_lines <- b[["structural_model"]] %||% character(0)
  model_type   <- if (length(struct_lines) > 0L) .ferx_model_type(struct_lines) else NULL

  # IIV and IOV names, in declaration order. Both the diagonal form
  # (`omega NAME ~ ...`) and the block form (`block_omega (A, B) = [...]`)
  # declare names; reading only the diagonal form reported a model whose etas
  # all sit in a block - every ferx_model_to_frem() result - as "IIV: none"
  # (#358).
  iiv_per_line   <- .ferx_declared_names(params, "omega")
  kappa_per_line <- .ferx_declared_names(params, "kappa")
  iiv <- unlist(iiv_per_line, use.names = FALSE) %||% character(0)
  iov <- unlist(kappa_per_line, use.names = FALSE) %||% character(0)

  # Sample-size-weighted IOV (ferx-core #1031): `kappa K ~ 2.0 (sd) weight = NARM`
  # declares `kappa_ik ~ N(0, Omega_IOV / N_ik)`. Capture the weight expression
  # so ferx_model_inspect() shows it pre-fit, mirroring the `iov_weights` the
  # engine attaches to model_structure post-fit. Left as character(0) when no
  # kappa is weighted, so an ordinary IOV model's structure list is unchanged.
  #
  # One entry per name in `iov` - `.ferx_iov_labels()` drops every weight
  # label, silently, when the two vectors differ in length - built by repeating
  # each line's weight by the number of names that line declares (`times = 0`
  # for a line that declares none). `vapply()` keeps the type check that
  # invariant rests on. A `block_kappa` never carries a weight: the engine
  # records none for its names and rejects a block that spells one.
  weight_per_line <- vapply(params, .ferx_split_weight_modifier, character(1L),
                            USE.NAMES = FALSE)
  weight_per_line[.ferx_is_block_decl(params, "kappa")] <- NA_character_
  iov_weights <- rep(weight_per_line, lengths(kappa_per_line))

  # The `~ 0 FIX` placeholders the engine takes out of the model (ferx-core
  # #3150, #3201, #3381) are not etas or kappas of it.
  dropped <- .ferx_zero_fix_dropped(b)
  iiv <- iiv[!iiv %in% dropped]
  kept_iov <- !iov %in% dropped
  iov <- iov[kept_iov]
  iov_weights <- iov_weights[kept_iov]
  if (length(iov_weights) == 0L || all(is.na(iov_weights))) {
    iov_weights <- character(0)
  }

  # Safety net for the next time this parser drifts from the engine's. Every
  # field above is a best-effort regex read of a grammar that lives in Rust,
  # so a form the engine accepts and these patterns miss is reported as an
  # absence rather than an error - the failure mode that let a whole
  # `[parameters]` block read as empty (see the case-insensitivity note
  # above). A block with content but not one recognised declaration in it is
  # not a plausible model; say so rather than hand back a blank structure.
  # Deliberately keyword-agnostic: it fires on whatever the next divergence
  # turns out to be, not just on the ones already known.
  decl_re <- sprintf("^(%s)\\s*[[:space:](]",
                     paste(.ferx_decl_keywords(), collapse = "|"))
  if (length(params) > 0L &&
        !any(grepl(decl_re, params, ignore.case = TRUE))) {
    warning(
      "No parameter declarations recognised in the [parameters] block of '",
      basename(path), "' (", length(params), " non-empty lines). Reporting an ",
      "empty model structure; the engine may still parse this file. If it ",
      "fits, this is a bug in ferx's model inspector - please report it.",
      call. = FALSE
    )
  }

  # Residual error type from [error_model]. Multi-endpoint blocks use a
  # `CMT=N:` prefix per line; report them as "per-CMT (CMT2=proportional,
  # CMT3=additive)" to match the label the Rust engine attaches post-fit.
  err_lines <- b[["error_model"]] %||% character(0)
  err_lines <- err_lines[nzchar(trimws(err_lines)) & !grepl("^\\s*#", err_lines)]
  err_type <- function(line) {
    # Log-transform-both-sides (LTBS): `log(DV) ~ additive(...)` (engine logs DV)
    # or `DV ~ log_additive(...)` (DV already log) is additive error on the log
    # scale; `log(DV) ~ combined(...)` / `DV ~ log_combined(...)` is combined
    # error under LTBS (ferx-core #2729). Detect them BEFORE the plain branches,
    # since both forms contain "additive" / "combined".
    if (grepl("log_(additive|combined)", line, ignore.case = TRUE) ||
        grepl("log\\s*\\(\\s*DV\\s*\\)", line, ignore.case = TRUE)) {
      # The error function, not a sigma name such as `SD_COMBINED`.
      if (grepl("combined\\s*\\(", line, ignore.case = TRUE)) {
        "combined (log-transformed)"
      } else {
        "additive (log-transformed)"
      }
    } else if (grepl("proportional", line, ignore.case = TRUE)) {
      "proportional"
    } else if (grepl("additive", line, ignore.case = TRUE)) {
      "additive"
    } else if (grepl("combined", line, ignore.case = TRUE)) {
      "combined"
    } else {
      NA_character_
    }
  }
  cmt_lines <- grep("^\\s*CMT\\s*=", err_lines, value = TRUE)
  residual <- if (length(err_lines) == 0L) {
    "unknown"
  } else if (length(cmt_lines) > 0L) {
    cmts  <- suppressWarnings(as.integer(sub("^\\s*CMT\\s*=\\s*([0-9]+).*", "\\1", cmt_lines)))
    types <- vapply(cmt_lines, err_type, character(1L))
    if (anyNA(cmts) || anyNA(types)) {
      # An unparseable CMT index or unrecognised error type would otherwise
      # render as "CMTNA=..." / "CMT2=NA". Warn and fall back, mirroring the
      # single-endpoint path, so the residual label never contains NA.
      warning(
        "Unrecognised per-CMT residual error specification; reporting as ",
        "\"unknown\". Lines: ", paste(cmt_lines, collapse = " | "),
        call. = FALSE
      )
      "unknown"
    } else {
      ord <- order(cmts)
      paste0(
        "per-CMT (",
        paste(sprintf("CMT%d=%s", cmts[ord], types[ord]), collapse = ", "),
        ")"
      )
    }
  } else {
    t1 <- err_type(err_lines[1L])
    if (is.na(t1)) {
      warning("Unrecognised residual error type; reporting as \"unknown\". Line: ",
              err_lines[1L], call. = FALSE)
      "unknown"
    } else {
      t1
    }
  }
  list(
    theta_names = thetas,
    model_type  = model_type,
    iiv         = iiv,
    iov         = iov,
    iov_weights = iov_weights,
    residual    = residual
  )
}

# Resolve the dataset path declared in a model file's `[data]` block (#254).
# Returns the resolved path (character(1)) or NULL when the model file declares
# no `[data] path`. Relative paths are resolved by the engine relative to the
# model file's directory. `model_path` must be a path to a .ferx file.
#
# A model the engine cannot parse is not "a model without a `[data]` block":
# answering NULL for it sent every caller to its "No data supplied" error,
# telling the user to add the block the file already had (#387). So by default
# a parse failure is raised the way the explicit-`data` path raises it, through
# `.ferx_engine_call()` - classed `ferx_engine_error` with the diagnostic code
# where validation names one. `strict = FALSE` keeps the old answer (NULL) for
# the one caller that must accept a half-written file: the `ferx_model()`
# constructor, whose object reaches this helper again - strictly - in whichever
# entry point it is piped into.
.ferx_model_data_path <- function(model_path, strict = TRUE) {
  if (is.null(model_path) || !is.character(model_path) ||
      length(model_path) != 1L || !file.exists(model_path)) {
    return(NULL)
  }
  resolve <- function() ferx_rust_model_data_path(normalizePath(model_path))
  p <- if (strict) {
    .ferx_engine_call(resolve(), model_path, NULL)
  } else {
    tryCatch(resolve(), error = function(e) "")
  }
  if (length(p) != 1L || is.na(p) || !nzchar(p)) return(NULL)
  p
}

# The column renames a model file's `[data]` block declares (#730/#742), as a
# data.frame with character columns `target` (the name the engine's reader
# gives the column: `TIME`, `DV`, ... for a role, or an arbitrary rename such
# as `WT` as written) and `actual` (the CSV header, matched case-insensitively).
# Zero rows when the model declares none, or when `model_path` is NULL / not a
# file. The parse runs in the engine, so R never re-implements the block.
# `strict = FALSE` also maps a model the engine cannot parse to zero rows, for
# callers (fit$eta_cov) that must not fail on a model file edited since the fit.
.ferx_model_column_map <- function(model_path, strict = TRUE) {
  none <- data.frame(target = character(0), actual = character(0),
                     stringsAsFactors = FALSE)
  if (is.null(model_path) || !is.character(model_path) ||
      length(model_path) != 1L || is.na(model_path) ||
      !file.exists(model_path)) {
    return(none)
  }
  m <- if (strict) {
    ferx_rust_model_column_map(normalizePath(model_path))
  } else {
    tryCatch(ferx_rust_model_column_map(normalizePath(model_path)),
             error = function(e) NULL)
  }
  if (is.null(m) || length(m$target) == 0L) return(none)
  data.frame(target = as.character(m$target), actual = as.character(m$actual),
             stringsAsFactors = FALSE)
}

# The clauses a model file's `[data_selection]` block states (#794), as a list
# of character vectors `ignore`, `accept` and `ignore_ids`, in the engine's
# spelling: `ignore` / `accept` as the reader reports them in
# `fit$exclusions` (minus the `ignore: ` / `accept: ` prefix), not the raw
# block text, which keeps a quoted value's quotes. All empty when the block
# states none, or when `model_path` is NULL / not a file. `strict = FALSE` also
# maps a model the engine cannot parse to empty, so ferx_fit() reaches its own
# parse of that model and raises its own classed refusal.
.ferx_model_data_selection <- function(model_path, strict = TRUE) {
  none <- list(ignore = character(0), accept = character(0),
               ignore_ids = character(0))
  if (is.null(model_path) || !is.character(model_path) ||
      length(model_path) != 1L || is.na(model_path) ||
      !file.exists(model_path)) {
    return(none)
  }
  s <- if (strict) {
    ferx_rust_model_data_selection(normalizePath(model_path))
  } else {
    tryCatch(ferx_rust_model_data_selection(normalizePath(model_path)),
             error = function(e) NULL)
  }
  if (is.null(s)) return(none)
  list(ignore = as.character(s$ignore), accept = as.character(s$accept),
       ignore_ids = as.character(s$ignore_subjects))
}

# Rename `df`'s columns the way the engine's reader applies a `[data]` column
# map: each `actual` source takes its `target` name, every source resolved
# against the original names before any rename. The source reads the header the
# engine's reader does, by the engine's own rule (ferx_rust_column_match: the
# header spelt as written, else the single header it is the all-upper- or
# all-lower-case spelling of; #851), and a source two headers match by case
# alone is refused as the reader refuses it (E_DATA_AMBIGUOUS_COLUMN). Used by
# the R helpers that re-read the raw CSV (ferx_apply_selection(), fit$eta_cov,
# ferx_contrast_vpc()) so a mapped column is seen under the name the engine
# gives it. Lenient where the engine refuses: a mapped header that is absent is
# skipped rather than raised, since the fit / read that uses the same map
# reports it.
.ferx_apply_column_map <- function(df, column_map) {
  if (is.null(column_map) || nrow(column_map) == 0L) return(df)
  nm  <- names(df)
  idx <- ferx_rust_column_match(
    nm, column_map$actual,
    sprintf("[data]: mapped column `%s` (renamed to `%s`)",
            column_map$actual, column_map$target),
    "E_DATA_AMBIGUOUS_COLUMN"
  )
  ok  <- !is.na(idx)
  nm[idx[ok]] <- column_map$target[ok]
  names(df) <- nm
  df
}
