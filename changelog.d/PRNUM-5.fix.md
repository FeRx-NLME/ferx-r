- **An observation between two co-timed doses sees only the first** (#PRNUM,
  ferx-core #2568), as in NONMEM, also when the first is an `ADDL` dose and
  the second `SS = 1`. Time-to-event, count and discrete-state records follow
  record order at a co-timed dose too. A tie whose records would move past an
  event within 1e-10 is refused with `E_TIE_TOO_CLOSE`, and one holding a
  compartment on/off row with `E_CMT_TOGGLE_TIE`.
