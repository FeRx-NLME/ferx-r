- **`fit$cor_matrix` reads a block omega or block kappa on the natural scale**
  (#PRNUM, ferx-core #3605): the engine now computes it, as NONMEM's `.cor`
  reports it, and R no longer takes the correlation of `cov_matrix`, which
  holds a block as its packed Cholesky factor. The block rows of
  `cor_matrix` change (warfarin block omega: r(omega11, omega21) is 0.1617,
  as in NONMEM, where it was 0.0819); fits without a block are unchanged.
  `cor_matrix` is now the matrix `max_abs_correlation` is the largest
  off-diagonal of. A block omega or kappa in a bundle too old to record its
  layout gives `cor_matrix = NULL` rather than the wrong scale.
