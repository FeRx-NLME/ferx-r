library(ferx)

# Model-based meta-analysis (MBMA): naproxen vs placebo in osteoarthritis.
#
# The published case study of Boucher M, Bennetts M, "Many Flavors of
# Model-Based Meta-Analysis: Part II - Modeling Summary Level Longitudinal
# Responses", CPT Pharmacometrics Syst Pharmacol 2018;7(5):288-297,
# doi:10.1002/psp4.12299. 18 trials report the mean WOMAC pain score of a
# placebo arm and a naproxen arm over time (36 arms). The model is an Emax
# time course on the arm mean, with between-study variability on the
# baseline (E0) and on the maximum effect (Emax), covariate effects of a
# flare trial design and of naproxen, and each arm weighted by its reported
# standard error.
#
# Licence: the data are derived from the article's supplementary file
# PSP4-7-288-s007.csv (columns renamed, DV divided by WPSE), licensed
# CC BY-NC 4.0 (https://creativecommons.org/licenses/by-nc/4.0/) - NOT MIT.
# ferx ships them by the authors' written permission; commercial use of
# the data is not granted. See
#   system.file("COPYRIGHTS", package = "ferx")
#   system.file("examples", "mbma_naproxen", "README.md", package = "ferx")
ex <- ferx_example("mbma_naproxen")

d <- utils::read.csv(ex$data)
head(d)
# 122 rows: one per arm and visit. ID is the study, ARM / TRT the arm
# (0 = placebo, 1 = naproxen), FLARE marks a flare-design trial, WPSE is the
# reported standard error of the arm mean, NIND the arm size.
c(studies = length(unique(d$ID)), arms = nrow(unique(d[c("ID", "ARM")])))

# -- The weighting ------------------------------------------------------------
# DV is the arm mean divided by its standard error, DV = WP / WPSE, and the
# model divides its prediction by the same WPSE. With the residual variance
# FIXED to 1, each arm mean enters the likelihood with weight 1 / WPSE^2: a
# precisely measured arm counts for more. The arm mean on its own scale is
# DV * WPSE.
d$WP <- d$DV * d$WPSE

fit <- ferx_fit(ex$model, ex$data)
print(fit)
# The fit warns of positive IWRES autocorrelation (Durbin-Watson about 1.2):
# the visits of one arm share what the model leaves out. The published model
# has no between-arm variability; ARM is in the data as the occasion for a
# between-arm kappa, should you want to add one. The model here is the
# published one, so it stays out.

# -- Against the published analysis -------------------------------------------
# Boucher & Bennetts Table 2, NONMEM column. The paper adds a negative Emax;
# the model subtracts a positive EMAX, so the Emax-family values are negated
# here to compare like with like. ET50 for naproxen is
# TVET50 * exp(B_LET50_TRT): the naproxen effect on ET50 is a shift in log ET50.
th <- fit$theta
published <- c(
  E0_nonflare      = 5.20,
  dE0_flare        = 0.96,
  Emax_nonflare    = 1.16,   # paper: -1.16
  dEmax_flare      = 0.82,   # paper: -0.82
  dEmax_naproxen   = 0.79,   # paper: -0.79, the headline estimate
  ET50_placebo     = 0.69,
  ET50_naproxen    = 0.21,
  sd_eta_E0        = 0.62,
  sd_eta_Emax      = 0.74
)
ferx_est <- c(
  E0_nonflare      = th[["TVE0"]],
  dE0_flare        = th[["B_E0_FLARE"]],
  Emax_nonflare    = th[["TVEMAX"]],
  dEmax_flare      = th[["B_EMAX_FLARE"]],
  dEmax_naproxen   = th[["B_EMAX_TRT"]],
  ET50_placebo     = th[["TVET50"]],
  ET50_naproxen    = th[["TVET50"]] * exp(th[["B_LET50_TRT"]]),
  # fit$omega holds variances; the paper reports SDs.
  sd_eta_E0        = sqrt(fit$omega["ETA_E0", "ETA_E0"]),
  sd_eta_Emax      = sqrt(fit$omega["ETA_EMAX", "ETA_EMAX"])
)
data.frame(published = published, ferx = round(ferx_est, 3),
           difference = round(ferx_est - published, 3))

# The naproxen effect on Emax with its 95% confidence interval. The paper's
# engines report SEs of 0.06 (BUGS), 0.09 (NONMEM) and 0.07 (nlme).
est <- th[["B_EMAX_TRT"]]
se <- fit$se_theta[["B_EMAX_TRT"]]
round(c(estimate = est, se = se, lower95 = est - 1.96 * se,
        upper95 = est + 1.96 * se), 3)

# -- Typical time courses -----------------------------------------------------
# The typical arm mean (ETAs at 0) for each design and treatment, on the
# WOMAC scale, set beside the observed arm means.
typical <- function(time, trt, flare) {
  e0 <- th[["TVE0"]] + th[["B_E0_FLARE"]] * flare
  emax <- th[["TVEMAX"]] + th[["B_EMAX_FLARE"]] * flare + th[["B_EMAX_TRT"]] * trt
  et50 <- th[["TVET50"]] * exp(th[["B_LET50_TRT"]] * trt)
  e0 - emax * time / (time + et50)
}
weeks <- seq(0, max(d$TIME), length.out = 100)
op <- graphics::par(mfrow = c(1, 2))
for (flare in 0:1) {
  sub <- d[d$FLARE == flare, ]
  plot(sub$TIME, sub$WP, col = ifelse(sub$TRT == 1, "firebrick", "grey40"),
       pch = 16, xlab = "Week", ylab = "Mean WOMAC pain",
       main = if (flare == 1) "Flare trials" else "Non-flare trials",
       ylim = range(d$WP))
  graphics::lines(weeks, typical(weeks, 0, flare), col = "grey40", lwd = 2)
  graphics::lines(weeks, typical(weeks, 1, flare), col = "firebrick", lwd = 2)
  graphics::legend("topright", c("placebo", "naproxen"), bty = "n",
                   col = c("grey40", "firebrick"), lwd = 2)
}
graphics::par(op)

# -- Population predictions ---------------------------------------------------
# PRED is on the model's scale, the SE-scaled arm mean, like DV. Multiply by
# WPSE to read it on the WOMAC scale.
pred <- ferx_predict(ex$model, ex$data, fit = fit)
# The rows follow the data file, so the arm and WPSE are carried across by
# position: one study has a placebo and a naproxen arm at the same times.
head(transform(pred, ARM = d$ARM, PRED_WP = PRED * d$WPSE, WP = d$WP))
