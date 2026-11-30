library(ferx)

# Repeated time-to-event (RTTE), constant hazard, shared frailty
# ([event_model], type = rtte, family = exponential).
#
# Each subject can have several events on CMT 2 (DV = 1), and the record at
# the end of follow-up (t = 20) is right-censored (DV = 0). The hazard
# lambda = TVLAMBDA * exp(ETA_LAMBDA) is constant in time, and the clock runs
# forward: the cumulative hazard is not reset at an event (Andersen-Gill).
#
# The data are ferx-core's data/rtte_exponential.csv, simulated with
# TVLAMBDA = 0.15 and omega(ETA_LAMBDA) = 0.09 (about 3 events per subject).
ex <- ferx_example("rtte_exponential")

d <- utils::read.csv(ex$data)
head(d)
# Events per subject.
summary(as.vector(tapply(d$DV, d$ID, sum)))

# The model file sets method = saem: a Laplace / FOCEI fit can underestimate
# the frailty variance at low event rates (Karlsson et al. 2009), and ferx
# warns when an RTTE model with a frailty is fit that way.
fit <- ferx_fit(ex$model, ex$data)
print(fit)

# SAEM's warnings include one that TVLAMBDA is not mu-referenced, so it is
# updated by the slower numerical M-step; the fit converges regardless.
fit$warnings

data.frame(
  truth = c(TVLAMBDA = 0.15, omega_ETA_LAMBDA = 0.09),
  estimate = round(c(fit$theta[["TVLAMBDA"]], fit$omega[1, 1]), 4)
)

# Visual predictive check for recurrent events: the observed mean cumulative
# function (expected number of events per subject by time) against a band
# from replicates simulated under the fit, plus Kaplan-Meier curves of the
# time to the 1st, 2nd, ... event.
vpc <- ferx_vpc_tte(ex$model, ex$data, n_sim = 100L, seed = 1L, fit = fit)
vpc
head(vpc$mcf_band)
plot(vpc)
