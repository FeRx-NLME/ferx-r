# Extracted from test-ferx_get_warnings.R:1249

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "ferx", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.core_warning_cats <- function() {
  c(
    "absorption_twin_declined", "bloq_method", "boundary_estimate", "cancelled",
    "condition_number", "convergence", "covariance_failed",
    "covariance_regularized", "covariance_step", "data_quality",
    "degenerate_clearance_or_volume",
    "dw_autocorrelation", "ebe_not_stationary", "ebe_start_dependent", "eps_shrinkage",
    "eta_normality", "eta_shrinkage",
    "experimental", "flat_parameter", "flip_flop", "gradient_fallback",
    "high_correlation", "importance_sampling", "inflated_rse",
    "init_not_representable", "init_outside_bounds", "lower_optimum_probe",
    "mu_referencing",
    "multi_start", "ode_rhs_route", "ode_solver", "omega_structure", "optimizer_config",
    "optimizer_health", "parameter_at_runaway_guard", "practically_unidentifiable",
    "simulation", "sir",
    "stalled_at_init", "threads", "uncertainty_draws_skipped", "vi_bad_basin"
  )
}
.extra_warning_cats <- function() {
  c("covariance", "unused_parameter")
}
.unanswered_warning_cats <- function() {
  character(0)
}
.find_core_src <- function() {
  d <- normalizePath(".", mustWork = FALSE)
  for (i in seq_len(10)) {
    cand <- file.path(d, "ferx-core", "src")
    if (dir.exists(cand)) return(cand)
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  NULL
}
.core_src_at_pin <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(if (identical(cached, NA_character_)) NULL else cached)
    fail <- function() { cached <<- NA_character_; NULL }
    core_src <- .find_core_src(); if (is.null(core_src)) return(fail())
    repo <- dirname(core_src)
    lock <- file.path("..", "..", "src", "rust", "Cargo.lock")
    if (!file.exists(lock)) return(fail())
    ln <- readLines(lock, warn = FALSE)
    i <- grep('^name = "ferx-core"$', ln)
    if (!length(i)) return(fail())
    src_line <- grep("ferx-core.*#", ln[i[1]:min(length(ln), i[1] + 5L)], value = TRUE)
    if (!length(src_line)) return(fail())
    rev <- sub('".*$', "", sub("^.*#", "", src_line[1]))
    if (!grepl("^[0-9a-f]{7,40}$", rev)) return(fail())
    have <- suppressWarnings(system2("git", c("-C", repo, "cat-file", "-e",
                                              paste0(rev, "^{commit}")),
                                     stdout = FALSE, stderr = FALSE))
    if (!identical(have, 0L)) return(fail())
    dest <- file.path(tempdir(), paste0("ferx-core-", substr(rev, 1, 12)))
    if (!dir.exists(dest)) {
      dir.create(dest, recursive = TRUE)
      tar <- file.path(tempdir(), paste0(substr(rev, 1, 12), ".tar"))
      ok <- suppressWarnings(system2("git", c("-C", repo, "archive", "--format=tar",
                                              "-o", tar, rev, "src",
                                              "crates/ferx-model/src"),
                                     stdout = FALSE, stderr = FALSE))
      if (!identical(ok, 0L)) return(fail())
      untar(tar, exdir = dest)
    }
    out <- file.path(dest, c("src", "crates/ferx-model/src"))
    if (!all(dir.exists(out))) return(fail())
    cached <<- out
    out
  }
})
.core_file <- function(roots, ...) {
  p <- file.path(roots, ...)
  hit <- p[file.exists(p)]
  if (!length(hit)) {
    stop("ferx-core at the pin has no ", file.path(...), " under ",
         paste(roots, collapse = " or "), ": it moved, update the guard")
  }
  hit[[1L]]
}

# test -------------------------------------------------------------------------
core_src <- .core_src_at_pin()
skip_if(is.null(core_src), "cannot materialise ferx-core at the pinned revision")
files <- list.files(core_src, pattern = "[.]rs$",
                      recursive = TRUE, full.names = TRUE)
files <- files[!grepl("_tests[.]rs$|/tests/", files)]
lits <- character(0)
for (f in files) {
    ln <- readLines(f, warn = FALSE)
    # Drop whole-line `//` comments before joining: ferx-core quotes its own
    # message text inside comments, and those quotes are not emit sites.
    ln <- ln[!grepl("^[[:space:]]*//", ln)]
    # Rust continues a string literal with a trailing backslash; rejoin so a
    # wrapped message is recovered as one literal.
    joined <- gsub("\\\\\n[[:space:]]*", "", paste(ln, collapse = "\n"))
    m <- gregexpr('"(?:[^"\\\\]|\\\\.)*"', joined, perl = TRUE)
    for (s in regmatches(joined, m)[[1]]) {
      body <- substr(s, 2, nchar(s) - 1)
      if (grepl("^Covariance step", body)) lits <- c(lits, body)
    }
  }
lits <- sort(unique(lits))
expect_gt(length(lits), 8L)
exempt <- c(
    # Inline `#[cfg(test)]` fixture in run_sir.rs (the file itself is not a
    # test-only source, so the path filter above cannot drop it).
    "matrix was not positive definite",
    # ferx-core's REGULARIZED_PREFIX constant (cov_diagnostics.rs): the shared
    # opening of the regularized message, not a message of its own. The message
    # it starts is covered below by "regularized: eigenvalue floor".
    "Covariance step regularized:"
  )
covered <- c(
    "cancelled before completion",
    "ill-conditioned entries",
    "Omega matrix is",
    "base OFV is non-finite",
    "could not compute eigenvalues",
    "regularized: eigenvalue floor",
    "Hessian is not positive definite",
    "off-diagonal FD stencil",
    "OFV evaluations",
    # The two S-matrix failures (ferx-core covariance.rs): one names the
    # subject whose quadrature score could not be evaluated, the other reports
    # the summed cross-product coming out non-finite.
    "quadrature score for subject",
    "non-finite score cross-product",
    # Given targeted arms in #308; answered by the generic fallback before.
    "fd_hessian_step must be",
    "score cross-product matrix",
    # The profiled theta level block's covariance step (profile.rs). The two
    # stencil-point forms share "not finite at some finite-difference point".
    "the profile solve did not converge",
    "the profile objective is not finite at the estimate",
    "not finite at some finite-difference point",
    "the Hessian of the profile objective is not positive",
    "in the profiled levels is not positive definite",
    "a profiled level has no curvature",
    # Also matched by the unprofiled "could not compute eigenvalues" fragment
    # above; listed so the profiled form is accounted for in its own right.
    "of the Hessian of the profile objective (it may",
    # A profile re-solve rejected by the EBE guard (#2214), at the estimates
    # or, since ferx-core #2420, with the levels on their bound held: one
    # templated emit site (`{which} left ...`).
    "subjects' EBEs unconverged and rejected"
  )
accounted <- function(lit) any(vapply(c(exempt, covered),
                                        function(k) grepl(k, lit, fixed = TRUE),
                                        logical(1)))
unaccounted <- lits[!vapply(lits, accounted, logical(1))]
expect_identical(
    unaccounted, character(0),
    info = paste0(
      "ferx-core emits covariance message(s) with no case in the inventory test ",
      "and no exemption. Add a case to \"every covariance message ferx-core ",
      "emits gets non-contradictory guidance\", or exempt it here with the ",
      "reason it is not a warning:\n  ",
      paste(unaccounted, collapse = "\n  ")
    )
  )
