library(ferx)

# Count endpoints ([count_model], ferx-core #2877): Poisson and negative
# binomial, each with a random intercept.
#
# DV on CMT 1 is a count with log mean
#   log(lambda) = log(BASE) + BETA * (WT / 70 - 1) + GAM * TRT + ETA_C.
# WT varies between subjects; TRT is 0 on a subject's first three weekly
# records and 1 on the last three. The data (60 subjects x 6 records) are
# simulated by count/simulate_dataset.R, in the same examples folder, with
# BASE = 4, BETA = 0.8, GAM = -0.5, omega(ETA_C) = 0.25, and for the negative
# binomial a dispersion r = 3 (variance lambda + lambda^2 / r). They are the
# data of ferx-core's NONMEM anchors count_pois and count_nb. Both models are
# fit by Laplace (method = laplace in the model file).

# -- Poisson ------------------------------------------------------------------
ex <- ferx_example("count_poisson")
d <- utils::read.csv(ex$data)
head(d)
# Mean and variance of the counts by TRT: a Poisson variable has variance =
# mean, and the random intercept adds to it.
stats::aggregate(DV ~ TRT, d, function(x) c(mean = mean(x), var = stats::var(x)))

fit_p <- ferx_fit(ex$model, ex$data)
# At this build print() labels the structure "1-cpt IV" and the residual
# "per-CMT ()" for an endpoint-only model (ferx-r #790).
print(fit_p)

# NONMEM 7.5.1 LAPLACE on the same likelihood and data (ferx-core
# nonmem_anchor/results/count_pois_laplace.ext). These are the maximum-likelihood
# estimates for this one dataset; the simulation values are what generated it.
data.frame(
  truth = c(BASE = 4, BETA = 0.8, GAM = -0.5, omega = 0.25, OFV = NA),
  nonmem = c(3.96025, 0.67908, -0.41835, 0.26943, 1514.51364),
  ferx = round(c(fit_p$theta[c("BASE", "BETA", "GAM")], fit_p$omega[1, 1],
                 fit_p$ofv), 5)
)
# exp(GAM): the rate ratio of treated to untreated records.
exp(fit_p$theta[["GAM"]])

# -- Negative binomial --------------------------------------------------------
ex_nb <- ferx_example("count_negbin")
fit_nb <- ferx_fit(ex_nb$model, ex_nb$data)
print(fit_nb)

# NONMEM 7.5.1 LAPLACE on the same data (ferx-core
# nonmem_anchor/results/count_nb_laplace.ext). The data inform BETA poorly
# (ferx flags its RSE), so its estimate sits far from the simulated 0.8 in
# both programs. lme4::glmer.nb is not used as a reference: its logLik is not
# this Laplace objective (ferx-core tests/count_nonmem_anchor.rs).
data.frame(
  truth = c(BASE = 4, BETA = 0.8, GAM = -0.5, R = 3, omega = 0.25, OFV = NA),
  nonmem = c(4.36300, 0.30348, -0.63003, 2.53401, 0.21236, 1697.35555),
  ferx = round(c(fit_nb$theta[c("BASE", "BETA", "GAM", "R")],
                 fit_nb$omega[1, 1], fit_nb$ofv), 5)
)

# Overdispersed counts: a Poisson model fit to the negative-binomial data has
# a much higher OFV than the negative-binomial model (one parameter more).
fit_p_on_nb <- ferx_fit(ex$model, ex_nb$data)
c(poisson = fit_p_on_nb$ofv, negbin = fit_nb$ofv)
stopifnot(fit_p_on_nb$ofv - fit_nb$ofv > 3.84)

# Simulate counts at the fitted estimates: DV_SIM holds integer draws.
n_sim <- 50L
sim <- ferx_simulate(ex_nb$model, ex_nb$data, n_sim = n_sim, seed = 1L,
                     fit = fit_nb)
head(sim)
stopifnot(all(sim$DV_SIM == round(sim$DV_SIM)), all(sim$DV_SIM >= 0))
# Each replicate holds the data rows in file order, so TRT is carried across
# by position. Simulated against observed mean count by TRT:
d_nb <- utils::read.csv(ex_nb$data)
sim$TRT <- rep(d_nb$TRT, times = n_sim)
merge(stats::aggregate(DV ~ TRT, d_nb, mean),
      stats::aggregate(DV_SIM ~ TRT, sim, mean))
