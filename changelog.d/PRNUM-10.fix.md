- **A model search's `max_correlation` rejection names the parameter pair
  by its natural names** (#PRNUM, ferx-core #3241): the reason copied into
  a search's step table read `CL ~ chol_eta_V_eta_CL`, the packed Cholesky
  coordinate; it now reads `(CL and eta_V ~ eta_CL)`, the names
  `fit$cov_matrix` uses.
