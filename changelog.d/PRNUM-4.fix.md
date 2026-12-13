- **After an `EVID = 3`/`4` reset that restarts `TIME`, a model reads `TIME` as
  written** (#PRNUM, ferx-core #1978): in `[odes]` (`TIME`, `T`), in a
  `[binary_model]` or `[count_model]` predictor and in an `[event_model]`
  hazard, as NONMEM's `$DES` and `$ERROR` do. They read the engine's
  shifted clock, so a crossover's second period ran on the wrong times
  (objective off NONMEM's by up to 7648). `TAFD` in `[odes]` now restarts
  at each occasion's first dose, as the sdtab `TAFD` does. Re-run affected
  fits.
