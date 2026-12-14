library(ferx)

# Model-based meta-analysis (MBMA): ACR20 response in rheumatoid arthritis.
#
# Case Study 2 of Bracis C, Taneja A, Lyauk YK, Barcomb H, de la Pena A,
# Celliere G, "Model-Based Meta-Analysis With MonolixSuite: A Tutorial for
# Longitudinal Categorical and Continuous Data", CPT Pharmacometrics Syst
# Pharmacol 2026;15:e70158, doi:10.1002/psp4.70158. 9 studies report the
# proportion of ACR20 responders in each arm over time: placebo, abatacept,
# adalimumab and canakinumab, 15 arms in all. The model (the published final
# model, run r03) is an Emax time course on the logit of that proportion,
# with between-study variability and between-arm variability on logit(Emax),
# a drug effect on Emax for each drug and an adalimumab effect on the onset.
#
# Licence: the data are derived from the article's supplementary file
# data_9studies.csv (columns renamed, DV = transY / sqrt(Narm), the drug coded
# as 0/1 indicators), licensed CC BY-NC-ND 4.0
# (https://creativecommons.org/licenses/by-nc-nd/4.0/) - NOT MIT. ferx ships
# them by the authors' written permission; commercial use of the data is not
# granted. See
#   system.file("COPYRIGHTS", package = "ferx")
#   system.file("examples", "mbma_canakinumab", "README.md", package = "ferx")
ex <- ferx_example("mbma_canakinumab")

d <- utils::read.csv(ex$data)
head(d)
# 140 rows: one per arm and visit. ID is the study, ARM the arm within it,
# NARM the arm size, and ABATA / ADALI / CANAKI flag the drug (all 0 =
# placebo). DV is the logit of the arm's responder proportion.
c(studies = length(unique(d$ID)), arms = nrow(unique(d[c("ID", "ARM")])))
d$ACR20 <- stats::plogis(d$DV)

# -- The weighting ------------------------------------------------------------
# A logit is not a natural scale for a proportion's error, so the model
# weights each row by its arm size, twice:
#   DV ~ additive(ADD_ERR) weight = 1 / sqrt(NARM)   residual SD ADD_ERR/sqrt(N)
#   kappa KAPPA_EMAX ... weight = NARM               between-arm variance
#                                                    gamma^2 / N
# Sigma is ESTIMATED: the p(1 - p) factor of the logit's sampling variance is
# never divided out, so ADD_ERR absorbs it.

fit <- ferx_fit(ex$model, ex$data)
print(fit)
# The fit warns of positive IWRES autocorrelation (Durbin-Watson about 1.0):
# the visits of one arm share what the model leaves out. The model here is
# the published one, so it has no residual correlation.

# -- Against NONMEM and Monolix -----------------------------------------------
# Monolix fitted the published model by SAEM, which maximises the exact
# likelihood; ferx's FOCE-I maximises the linearised one, and on these data
# the two optima differ (gamma above all). The like-for-like reference for
# this fit is NONMEM 7.6.0 FOCE-I on the same model, as ferx-core's
# tests/mbma_canakinumab_case_study.rs runs it; ferx reproduces its OFV,
# -277.862354, to within 1e-5. The published Monolix estimates (Table S5) are
# beside it for the reader. omega and gamma are SDs here; gamma is the SD of a
# one-subject arm, so an arm of N has SD gamma / sqrt(N).
th <- fit$theta
nonmem <- c(EMAX_POP = 0.425517, B_EMAX_ABA = 1.514204, B_EMAX_ADA = 1.316897,
            B_EMAX_CAN = 1.146441, T50_POP = 4.120557, B_T50_ADA = -0.711414,
            omega = sqrt(0.117695), gamma = sqrt(1.404888), ADD_ERR = 2.460377)
monolix <- c(EMAX_POP = 0.416792, B_EMAX_ABA = 1.701453, B_EMAX_ADA = 1.124958,
             B_EMAX_CAN = 1.104487, T50_POP = 4.075782, B_T50_ADA = -0.754034,
             omega = 0.253263, gamma = 2.004535, ADD_ERR = 2.466289)
ferx_est <- c(th[c("EMAX_POP", "B_EMAX_ABA", "B_EMAX_ADA", "B_EMAX_CAN",
                   "T50_POP", "B_T50_ADA")],
              # fit$omega and fit$omega_iov hold variances.
              omega = sqrt(fit$omega[1, 1]),
              gamma = sqrt(fit$omega_iov[1, 1]),
              ADD_ERR = fit$sigma[[1]])
data.frame(ferx = round(ferx_est, 4), NONMEM_FOCEI = round(nonmem, 4),
           Monolix_SAEM = round(monolix, 4))
c(ferx_ofv = fit$ofv, nonmem_ofv = -277.862354)

# The canakinumab effect on logit(Emax) with its 95% confidence interval.
est <- th[["B_EMAX_CAN"]]
se <- fit$se_theta[["B_EMAX_CAN"]]
round(c(estimate = est, se = se, lower95 = est - 1.96 * se,
        upper95 = est + 1.96 * se), 3)

# -- Typical time courses -----------------------------------------------------
# The typical responder proportion (random effects at 0) for each drug, set
# beside the observed arm proportions.
typical <- function(time, aba, ada, can) {
  lemax <- stats::qlogis(th[["EMAX_POP"]]) + th[["B_EMAX_ABA"]] * aba +
    th[["B_EMAX_ADA"]] * ada + th[["B_EMAX_CAN"]] * can
  t50 <- th[["T50_POP"]] * exp(th[["B_T50_ADA"]] * ada)
  stats::plogis(lemax) * time / (time + t50)
}
drug <- ifelse(d$ABATA == 1, "abatacept", ifelse(d$ADALI == 1, "adalimumab",
               ifelse(d$CANAKI == 1, "canakinumab", "placebo")))
cols <- c(placebo = "grey40", abatacept = "steelblue", adalimumab = "darkorange",
          canakinumab = "firebrick")
weeks <- seq(0, max(d$TIME), length.out = 100)
plot(d$TIME, d$ACR20, col = cols[drug], pch = 16, cex = sqrt(d$NARM) / 10,
     xlab = "Week", ylab = "ACR20 responders (proportion)", ylim = c(0, 1))
graphics::lines(weeks, typical(weeks, 0, 0, 0), col = cols[["placebo"]], lwd = 2)
graphics::lines(weeks, typical(weeks, 1, 0, 0), col = cols[["abatacept"]], lwd = 2)
graphics::lines(weeks, typical(weeks, 0, 1, 0), col = cols[["adalimumab"]], lwd = 2)
graphics::lines(weeks, typical(weeks, 0, 0, 1), col = cols[["canakinumab"]], lwd = 2)
graphics::legend("topleft", names(cols), col = cols, lwd = 2, bty = "n")
