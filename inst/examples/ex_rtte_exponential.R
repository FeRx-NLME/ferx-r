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

# The model file sets method = saem, as ferx-core's example does: with few
# events per subject a Laplace / FOCEI fit can underestimate the frailty
# variance (Karlsson et al. 2009), and ferx warns whenever an RTTE model with
# a frailty is fit that way.
fit <- ferx_fit(ex$model, ex$data)
print(fit)

# SAEM's warnings include one that TVLAMBDA is not mu-referenced, so it is
# updated by the slower numerical M-step.
fit$warnings

# This dataset is not a low-event-rate case: every subject is followed to
# t = 20 and the mean is about 3 events. Here FOCEI reaches the maximum-
# likelihood estimates. NONMEM 7.5.1 LAPLACE on the same data reaches
# TVLAMBDA 0.140618, omega 0.164496, OFV 1748.493 (ferx-core
# tests/reference/rtte_exponential/), which is also the exact Poisson-
# lognormal GLMM fit. The FOCEI run still prints the RTTE warning, and notes
# that the model file's SAEM options do not apply to it.
fit_focei <- ferx_fit(ex$model, ex$data, method = "focei")
data.frame(
  truth = c(TVLAMBDA = 0.15, omega_ETA_LAMBDA = 0.09, OFV = NA),
  nonmem_laplace = c(0.140618, 0.164496, 1748.493),
  ferx_focei = round(c(fit_focei$theta[["TVLAMBDA"]], fit_focei$omega[1, 1],
                       fit_focei$ofv), 5),
  ferx_saem = round(c(fit$theta[["TVLAMBDA"]], fit$omega[1, 1], NA), 5)
)

# SAEM is stochastic, and with 100 subjects and a weakly identified frailty
# its omega moves with the seed: compare a few seeds with the MLE above. The
# truth column is what generated the data, not what this one draw supports.
saem_omega <- vapply(1:5, function(s) {
  ferx_fit(ex$model, ex$data, settings = list(saem_seed = s),
           verbose = FALSE)$omega[1, 1]
}, numeric(1))
round(saem_omega, 3)

# Visual predictive check for recurrent events: the observed mean cumulative
# function (expected number of events per subject by time) against a band
# from replicates simulated under the fit, plus Kaplan-Meier curves of the
# time to the 1st, 2nd, ... event.
vpc <- ferx_vpc_tte(ex$model, ex$data, n_sim = 100L, seed = 1L, fit = fit)
vpc
head(vpc$mcf_band)
plot(vpc)
