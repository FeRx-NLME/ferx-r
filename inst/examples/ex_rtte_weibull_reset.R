library(ferx)

# Repeated time-to-event with a Weibull gap distribution and clock reset
# ([event_model], type = rtte, clock = reset, family = weibull).
#
# With clock = reset the hazard clock restarts at each event, so a subject's
# gaps between events are independent Weibull draws (a renewal process).
# With a shape other than 1 the hazard within a gap changes with time, so this
# differs from the clock-forward model of ferx_example("rtte_exponential").
#
# The data are ferx-core's data/rtte_weibull_reset.csv, simulated with
# TVSCALE = 5, TVSHAPE = 1.5 and omega(ETA_SCALE) = 0.09, with censoring at
# t = 30 (about 6.6 events per subject).
ex <- ferx_example("rtte_weibull_reset")

d <- utils::read.csv(ex$data)
head(d)
summary(as.vector(tapply(d$DV, d$ID, sum)))

# The model file uses method = focei, as ferx-core's example does. ferx warns
# on any RTTE model with a frailty fit by a Laplace-based method, since with
# few events per subject it can underestimate the frailty variance, and
# suggests method = saem or imp.
fit <- ferx_fit(ex$model, ex$data)
print(fit)
fit$warnings

# NONMEM 7.5.1 LAPLACE on the same likelihood and data (ferx-core
# tests/reference/rtte_weibull_reset/nonmem.ext): the maximum-likelihood
# estimates for this dataset. The truth column is what generated it.
data.frame(
  truth = c(TVSCALE = 5, TVSHAPE = 1.5, omega_ETA_SCALE = 0.09, OFV = NA),
  nonmem_laplace = c(5.15939, 1.52987, 0.132247, 3175.86294),
  ferx = round(c(fit$theta[c("TVSCALE", "TVSHAPE")], fit$omega[1, 1],
                 fit$ofv), 5)
)

# The VPC's gap-time curves are the ones a clock-reset model is about: the
# time from event k - 1 to event k.
vpc <- ferx_vpc_tte(ex$model, ex$data, n_sim = 100L, seed = 1L, fit = fit)
head(vpc$gap_band)
plot(vpc, which = "gap")
