library(ferx)

# Continuous-time Markov model (CTMM), 2 states ([markov_model], type = ctmm).
#
# Each subject is observed in state awake (0) or asleep (1) at irregular times
# (DV on CMT 5). The model estimates the two transition intensities q01 and q10
# on the log scale; ferx fills the generator's diagonal and scores each pair of
# consecutive observations with P(dt) = expm(Q * dt). No random effects: this
# is the analogue of a two-state R `msm` model.
#
# The data are ferx-core's data/ctmm_2state.csv: 60 subjects simulated
# (Gillespie) with q01 = 0.5 and q10 = 0.3.
ex <- ferx_example("ctmm_2state")

d <- utils::read.csv(ex$data)
head(d)
table(d$DV)           # observed states

fit <- ferx_fit(ex$model, ex$data)
print(fit)

# Truth versus estimate, on the intensity scale. ferx-core records NONMEM
# 7.5.1 METHOD=0 on the same likelihood at OFV 606.98 (LQ01 = -0.540,
# LQ10 = -1.216); 60 subjects pin the intensities only to an SE of ~0.14 on
# the log scale, so q01 sits above its data-generating 0.5.
truth <- c(LQ01 = log(0.5), LQ10 = log(0.3))
est <- fit$theta[names(truth)]
se <- fit$se_theta[names(truth)]
data.frame(
  truth_q = exp(truth),
  estimate_q = round(exp(est), 3),
  lower95_q = round(exp(est - 1.96 * se), 3),
  upper95_q = round(exp(est + 1.96 * se), 3)
)

# Mean sojourn times (1 / intensity), and the long-run share of time asleep,
# q01 / (q01 + q10).
q <- exp(unname(est))
c(mean_awake = 1 / q[1], mean_asleep = 1 / q[2],
  share_asleep = q[1] / (q[1] + q[2]))

# At this build the engine neither simulates nor predicts a Markov endpoint
# (ferx-core #820): ferx_simulate() and ferx_predict() stop with a coded
# error, and sdtab has no Markov rows. print(fit) labels the structure
# "1-cpt IV" (ferx-r #790).
