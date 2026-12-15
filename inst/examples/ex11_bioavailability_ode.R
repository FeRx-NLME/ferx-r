## Oral bioavailability with logit-normal F (ODE implementation)
#
# ODE equivalent of ex10_bioavailability.R — same model, same data, same true
# parameters. The [odes] system is linear, so the default ode_method = "auto"
# solves it exactly (matrix exponential; fit$ode_linear_exact is TRUE) and the
# fit matches ex10's closed form to rounding. Add
# settings = list(ode_method = "rk45") to run the integrator instead.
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
