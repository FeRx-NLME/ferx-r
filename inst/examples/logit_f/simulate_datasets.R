# Simulates the example data for the two logit-normal bioavailability examples:
#   data/bioavailability.csv and data/bioavailability_ode.csv (identical rows)
#     for ferx_example("bioavailability") / ("bioavailability_ode"), and
#   data/warfarin_logit_f.csv for ferx_example("warfarin_logit_f").
# Run:  Rscript simulate_datasets.R <out_dir>   writes the three files into
# <out_dir> (default ../data, i.e. a source checkout's inst/examples/data; in an
# installed package that is the package's own folder, so pass a directory of your
# own). Sourced with `logit_f_out_dir` set, it writes there.
#
# Design: a two-period crossover. Each subject gets an IV bolus into the central
# compartment (CMT = 2) at TIME 0 and, after a washout, the same dose orally into
# the depot (CMT = 1). Oral data alone cannot separate F from CL and V (only
# CL/F and V/F are identified); the IV period fixes CL and V, so F is
# identifiable. ORAL marks the period (0 = IV, 1 = oral). The models read it at
# each dose record, so F applies to the oral dose only.
#
# Concentrations are the closed-form one-compartment solutions, summed over both
# doses (the IV dose's residual at the oral period is included, not assumed to
# be zero), with proportional error: DV = C * (1 + eps), eps ~ N(0, sigma_prop^2).
#   IV bolus:  C(t) = D / V * exp(-k t),                         k = CL / V
#   oral:      C(t) = F D KA / (V (KA - k)) * (exp(-k t) - exp(-KA t))
#   CL = TVCL exp(ETA_CL), V = TVV exp(ETA_V), F = inv_logit(logit(TVF) + ETA_F)

simulate_crossover <- function(n, truth, dose, iv_times, oral_start, oral_times) {
  eta <- function(w) if (w > 0) rnorm(n, 0, sqrt(w)) else rep(0, n)
  eta_cl <- eta(truth$omega_cl); eta_v <- eta(truth$omega_v); eta_f <- eta(truth$omega_f)
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    cl <- truth$cl * exp(eta_cl[i]); v <- truth$v * exp(eta_v[i]); ka <- truth$ka
    f <- plogis(qlogis(truth$f) + eta_f[i]); k <- cl / v
    conc <- function(t) {
      iv <- dose / v * exp(-k * t)
      to <- pmax(t - oral_start, 0)
      oral <- f * dose * ka / (v * (ka - k)) * (exp(-k * to) - exp(-ka * to))
      iv + oral
    }
    obs_t <- c(iv_times, oral_start + oral_times)
    dv <- conc(obs_t) * (1 + rnorm(length(obs_t), 0, truth$sigma_prop))
    dose_rows <- data.frame(ID = i, TIME = c(0, oral_start), AMT = dose, EVID = 1,
                            CMT = c(2, 1), DV = ".", MDV = 1, ORAL = c(0, 1))
    obs_rows <- data.frame(ID = i, TIME = obs_t, AMT = 0, EVID = 0, CMT = 2,
                           DV = sprintf("%.4f", dv), MDV = 0,
                           ORAL = rep(c(0, 1), c(length(iv_times), length(oral_times))))
    r <- rbind(dose_rows, obs_rows)
    rows[[i]] <- r[order(r$TIME, -r$EVID), ]
  }
  do.call(rbind, rows)
}

if (!exists("logit_f_out_dir", inherits = FALSE)) {
  args <- commandArgs(trailingOnly = TRUE)
  logit_f_out_dir <- if (length(args)) args[1] else file.path("..", "data")
}
write_data <- function(d, name) {
  write.csv(d, file.path(logit_f_out_dir, name), row.names = FALSE, quote = FALSE)
}

# bioavailability: the true values stated in models/bioavailability.ferx.
# Washout 168 h (about 24 half-lives at CL = 5, V = 50).
set.seed(20261214)
bio <- simulate_crossover(
  n = 20, dose = 100,
  truth = list(cl = 5, v = 50, ka = 1.5, f = 0.70,
               omega_cl = 0.09, omega_v = 0, omega_f = 0.10, sigma_prop = 0.15),
  iv_times = c(0.25, 0.5, 1, 2, 4, 8, 12, 24),
  oral_start = 168, oral_times = c(0.5, 1, 2, 4, 8, 12, 24)
)
write_data(bio, "bioavailability.csv")
write_data(bio, "bioavailability_ode.csv")

# warfarin_logit_f: warfarin-like values, stated in models/warfarin_logit_f.ferx.
# Washout 672 h (four weeks, about 16 half-lives at CL = 0.134, V = 8.1).
set.seed(20261215)
war <- simulate_crossover(
  n = 20, dose = 100,
  truth = list(cl = 0.134, v = 8.1, ka = 1.0, f = 0.80,
               omega_cl = 0.07, omega_v = 0.02, omega_f = 0.10, sigma_prop = 0.10),
  iv_times = c(0.5, 1, 2, 4, 8, 12, 24, 48, 72, 96, 120),
  oral_start = 672, oral_times = c(0.5, 1, 2, 4, 8, 12, 24, 48, 72, 96, 120)
)
write_data(war, "warfarin_logit_f.csv")
