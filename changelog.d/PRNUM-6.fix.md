- **Resets co-timed with records and doses** (#PRNUM, ferx-core #3593,
  #3595): a time-to-event, count or discrete-state record between a co-timed
  reset and a dose reads the reset state; a dose co-timed with a reset no
  longer reaches an event before the reset, nor is wiped by it, in the
  time-to-event objective and `ferx_predict_survival()`; an `EVID = 4` row
  with an empty `AMT` no longer acts as a dose; at `TIME` >= 524288 records
  on either side of a co-timed reset are no longer read as one instant.
