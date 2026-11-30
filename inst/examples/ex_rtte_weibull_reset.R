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
# that a Laplace-based fit can underestimate the frailty variance at low event
# rates and suggests method = saem or imp; at ~6.6 events per subject the rate
# is not low.
fit <- ferx_fit(ex$model, ex$data)
print(fit)
fit$warnings

truth <- c(TVSCALE = 5, TVSHAPE = 1.5)
est <- fit$theta[names(truth)]
se <- fit$se_theta[names(truth)]
data.frame(
  truth = truth,
  estimate = round(est, 3),
  lower95 = round(est - 1.96 * se, 3),
  upper95 = round(est + 1.96 * se, 3)
)
fit$omega

# The VPC's gap-time curves are the ones a clock-reset model is about: the
# time from event k - 1 to event k.
vpc <- ferx_vpc_tte(ex$model, ex$data, n_sim = 100L, seed = 1L, fit = fit)
head(vpc$gap_band)
plot(vpc, which = "gap")
