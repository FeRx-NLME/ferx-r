- **`ferx_fit(gradient = "fd")` takes an IOV model's KAPPA columns by finite
  differences too** (#PRNUM, ferx-core #3515): on an IOV model the FOCE/FOCEI
  linearisation and the importance-sampling proposal still took those
  columns analytically, so `"fd"` did not check them, and where they were
  wrong (ferx-core #3514) the objective was too low by about a constant per
  subject. `gradient = "fd"` on an IOV model is slower, as on the ETA
  columns; `"auto"` is unchanged.
