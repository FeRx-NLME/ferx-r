- **`TAFD` and `TAD` restart with a reset that restarts `TIME`** (#PRNUM,
  ferx-core #3611, #3612): inside a period that an `EVID = 3`/`4` reset
  starts by writing `TIME` from 0 again, both clocks count only that
  period's doses, in `[odes]`, the sdtab, `[derived]` and
  `ferx_simulate_adaptive()`. Before the period's first dose `[odes]` reads
  them negative and the sdtab `TAD` reads `NaN`, as at a subject's start.
  `TAFD` in `[odes]` used to count from the subject's first dose on the
  engine's internal shifted clock, and `TAD` across the gap from period 1's
  last dose. A new warning, `W_DOSE_CLOCK_NO_DOSE`, names the subjects whose
  `TAFD`/`TAD`-reading predictions are `NaN` because their dose history has
  no dose. Fits of such data whose `[odes]` read `TAFD` or `TAD` change.
