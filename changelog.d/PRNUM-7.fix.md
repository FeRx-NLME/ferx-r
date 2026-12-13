- **Events closer together than the event-matching band** (#PRNUM, ferx-core
  #3602): a `[diffusion]` (SDE) fit read a later dose within 1e-12 of a
  record, and the zero-order duration gradient doubled the rate-off term
  when another event lay within 1e-9 of the infusion's end. Each now fires
  once.
