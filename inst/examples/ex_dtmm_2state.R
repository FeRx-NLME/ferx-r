library(ferx)

# Discrete-time Markov model (DTMM), 2 states ([markov_model], type = dtmm).
#
# Each record's state, awake (0) or asleep (1) on CMT 5, depends on the state
# observed at the subject's previous record. Each `transition` line is the
# probability of moving from A to B at one record; ferx fills in the stay
# probabilities and conditions on each subject's first record. A step is a
# record, whatever the time between records. DOSE shifts the logit of falling
# asleep, and each transition has a random effect.
#
# The data are ferx-core's NONMEM anchor nonmem_anchor/dtmm_2state.csv: 60
# subjects x 16 records, simulated with A_AS = -1.0, B_DOSE = 0.6,
# A_SA = -0.7, omega(ETA_AS) = 0.36, omega(ETA_SA) = 0.16. A few records have
# MDV = 1: the chain then links to the last observed state. PDV is the previous
# observed DV that NONMEM's $PRED reads; ferx ignores it.
ex <- ferx_example("dtmm_2state")

d <- utils::read.csv(ex$data)
head(d)
table(DOSE = d$DOSE[d$MDV == 0], DV = d$DV[d$MDV == 0])

fit <- ferx_fit(ex$model, ex$data)
print(fit)

# Truth versus estimate.
truth <- c(A_AS = -1.0, B_DOSE = 0.6, A_SA = -0.7)
est <- fit$theta[names(truth)]
se <- fit$se_theta[names(truth)]
data.frame(
  truth = truth,
  estimate = round(est, 3),
  lower95 = round(est - 1.96 * se, 3),
  upper95 = round(est + 1.96 * se, 3)
)
fit$omega

# NONMEM 7.5.1 LAPLACE on the same likelihood stopped at OFV 1049.403 with
# omega(ETA_AS) = 0.063 and omega(ETA_SA) = 0.311 (ferx-core
# nonmem_anchor/results/dtmm_2state.ext). This fit, from the model file's own
# initial estimates, reaches a lower OFV with the between-subject variance
# split the other way between the two transitions. ferx at NONMEM's estimates
# gives NONMEM's OFV to within 0.005 (ferx-core tests/dtmm_nonmem_anchor.rs),
# so the two programs score the same objective. The high shrinkage printed
# above says the data inform the two variances weakly.
fit$ofv
stopifnot(fit$ofv < 1049.403)

# Typical one-step transition probabilities at each DOSE in the data.
inv_logit <- function(x) 1 / (1 + exp(-x))
th <- fit$theta
data.frame(
  DOSE = 0:2,
  p_awake_to_asleep = inv_logit(th[["A_AS"]] + th[["B_DOSE"]] * 0:2),
  p_asleep_to_awake = inv_logit(th[["A_SA"]])
)

# Each subject's empirical Bayes estimates of the two random effects.
head(fit$ebe_etas)

# At this build:
# - the engine neither simulates nor predicts a Markov endpoint:
#   ferx_simulate() and ferx_predict() stop with a coded error, and sdtab has
#   no Markov rows (ferx-core #820, #3230);
# - the fit carries a spurious W_DEGENERATE_CL_V warning, although the model
#   has no CL or V (ferx-core #3230);
# - print(fit) labels the structure "1-cpt IV" (ferx-r #790).
fit$warnings
