# Correlation matrix of estimated parameters: `fit$cor_matrix` (NULL when the
# covariance step was not run or failed). A correlation close to +/-1 between
# two parameters flags a structural identifiability problem in the model.
# (Formerly the exported ferx_cor_matrix(fit); see issue #226.)
#
# The engine computes it (ferx-core #3605, `parameter_correlation()`), on the
# natural scale: a block Omega or kappa is read as its variances and
# covariances, as NONMEM's .cor reports them, not as the packed Cholesky
# factor `cov_matrix` is stored in. It is the matrix `max_abs_correlation` is
# the largest off-diagonal of, so the two agree. `wire` is its row-major
# flattening, empty when there is no `cov_matrix` or the engine cannot map it
# (a block Omega/kappa in an older bundle that does not record its layout).
# A held coordinate's row and column are NaN on the wire and NA here.
.ferx_cor_matrix_from_wire <- function(wire, cov_matrix) {
  if (is.null(cov_matrix)) return(NULL)
  d <- nrow(cov_matrix)
  if (d == 0L || length(wire) != d * d) return(NULL)
  m <- matrix(as.numeric(wire), nrow = d, ncol = d, byrow = TRUE)
  m[is.nan(m)] <- NA_real_
  dimnames(m) <- dimnames(cov_matrix)
  m
}

# Warnings about rows of `cor_matrix` that the engine left NA for a reason
# other than a held coordinate. Which rows are NA is the engine's call (on the
# natural scale, where a block Omega/kappa row's variance is not the packed
# one), so the warnings read it from `cor_matrix` itself and say nothing about
# a row that has correlations. `fixed` is `fit$cov_fixed`: the mask of the
# coordinates the optimizer held (FIX, and the structural zeros of a mixed
# block Omega). The covariance step gives a held coordinate an all-zero row
# and column, so it has no correlation to report, and that is not a warning -
# every MBMA fit holds `sigma ... FIX` (#424). The warnings are for an NA row
# that is held but not zero, and an NA row on a parameter that WAS estimated.
.ferx_check_cor_matrix <- function(cor_matrix, cov_matrix, fixed = NULL) {
  if (is.null(cor_matrix) || is.null(cov_matrix)) return(invisible(NULL))
  na <- is.na(diag(cor_matrix))
  held <- .ferx_cov_held(cov_matrix, fixed)
  nms <- rownames(cov_matrix)
  label <- function(i) {
    paste(if (is.null(nms)) paste0("#", which(i)) else nms[i], collapse = ", ")
  }
  # The covariance step writes a held coordinate as an all-zero row. A held
  # row that is not zero means the mask and the matrix disagree; its
  # correlations are NA, but not silently.
  odd <- na & held & !.ferx_cov_zero_rows(cov_matrix)
  if (any(odd)) {
    warning("cov_matrix has non-zero entries for held parameter(s) ", label(odd),
            "; their correlations are NA.", call. = FALSE)
  }
  bad <- na & !held
  if (any(bad)) {
    warning("Non-positive variance for estimated parameter(s) ", label(bad),
            "; their correlations are NA.", call. = FALSE)
  }
  invisible(NULL)
}

# Which rows of `cov_matrix` the engine held. The engine's own mask when the
# fit carries one of the right length. Without one - a bundle written before
# #424, or by a writer that does not record it - a row that is exactly zero
# is read as held, since that is how the covariance step writes a
# coordinate it did not estimate; an estimated parameter does not come out
# with an exactly-zero row.
.ferx_cov_held <- function(cov_matrix, fixed = NULL) {
  if (length(fixed) == nrow(cov_matrix)) return(as.logical(unname(fixed)) %in% TRUE)
  .ferx_cov_zero_rows(cov_matrix)
}

# Rows of `cov_matrix` that are exactly zero. Rows only: a covariance matrix
# is symmetric, so the matching column is zero too.
.ferx_cov_zero_rows <- function(cov_matrix) {
  unname(rowSums(!is.na(cov_matrix) & cov_matrix == 0) == ncol(cov_matrix))
}

# `fit$cov_fixed` from the engine's mask: a logical vector named like
# the rows of `cov_matrix`, or NULL when there is no matrix or the mask does
# not cover it.
.ferx_cov_fixed_named <- function(mask, cov_matrix) {
  if (is.null(cov_matrix)) return(NULL)
  mask <- as.logical(unlist(mask, use.names = FALSE))
  if (length(mask) != nrow(cov_matrix)) return(NULL)
  names(mask) <- rownames(cov_matrix)
  mask
}
