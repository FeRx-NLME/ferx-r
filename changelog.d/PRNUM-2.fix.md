- **`max_abs_correlation` and `check_strictness(max_correlation =)` no longer
  count a block variance held on the internal guard** (#PRNUM, ferx-core
  #3605): its correlations could read |r| = 0.999 and fail the gate, or
  penalise a model in a search, for an artifact of the hold.
