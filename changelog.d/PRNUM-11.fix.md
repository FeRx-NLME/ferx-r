- **A block `if` on `TIME` in `[odes]` gets the right derivatives** (#PRNUM,
  ferx-core #3514): an `if (...) { ... }` statement whose condition reads
  `TIME` or `time` (not `T`) kept the branch taken at t = 0 for the whole
  subject in the analytic derivatives. An ETA acting only in a branch that
  switched on later had a zero gradient, its EBE stayed at 0, and the
  objective was wrong without a warning; predictions were right. Re-run
  fits of such models.
