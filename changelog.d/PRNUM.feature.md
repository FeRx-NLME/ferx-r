- **Recurrent time-to-event with an ODE-accumulated hazard** (#PRNUM,
  ferx-core #3152): `type = rtte, clock = forward` with an `[event_model]`
  `hazard = ...` (joint PK-RTTE) now fits; each gap scores off the one
  integrated cumulative hazard. `clock = reset` with an ODE hazard is still
  refused, and `ferx_simulate()` refuses the model (`E_TTE_NOT_SIMULATABLE`).
