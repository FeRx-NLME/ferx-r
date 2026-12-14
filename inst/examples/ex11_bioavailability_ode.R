## Oral bioavailability with logit-normal F (ODE implementation)
#
# ODE equivalent of ex10_bioavailability.R — same model, same data, same true
# parameters. Useful for verifying that the ODE and analytical paths agree.
#
# Both states are amounts (mg): oral doses go to the depot (CMT=1), IV doses to
# central (CMT=2), and the concentration is central / V via [scaling]. The
# engine applies F at the dose, so F is not in the ODE right-hand side; F is 1
# on the IV dose and F_ORAL on the oral one (see the model file).

library(ferx)

ex <- ferx_example("bioavailability_ode")

fit <- ferx_fit(
  model      = ex$model,
  data       = ex$data,
  method     = "focei",
  covariance = TRUE
)

print(fit)
