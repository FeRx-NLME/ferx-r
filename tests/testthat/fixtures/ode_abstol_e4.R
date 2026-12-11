# Writes ode_abstol_e4.csv: the oral Michaelis-Menten data of ferx-core's
# tests/ode_abstol_data_scale.rs (#2960) in its x1e-4 units, a 20e-4 dose and
# concentrations around 1e-4, so the default ode_abstol is scaled to the data
# (ferx-core #3557). ode_abstol_e4.ferx is that test's model at the same unit.
# Run from tests/testthat/fixtures.
times <- c(0.25, 0.5, 1, 2, 4, 8, 12, 24)
unit <- 1e-4

# Central concentration at `times` for a 20 mg dose, by RK4 at h = 1e-3 in mg/L.
profile <- function(vm, v) {
  km <- 5.5
  ka <- 1.3
  f <- function(x) c(-ka * x[1], ka * x[1] / v - vm * x[2] / (km + x[2]))
  h <- 1e-3
  x <- c(20, 0)
  t <- 0
  out <- numeric(length(times))
  for (j in seq_along(times)) {
    while (t < round(times[j] / h)) {
      k1 <- f(x)
      k2 <- f(x + h / 2 * k1)
      k3 <- f(x + h / 2 * k2)
      k4 <- f(x + h * k3)
      x <- x + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
      t <- t + 1
    }
    out[j] <- x[2]
  }
  out
}

rows <- character()
for (i in 0:5) {
  spread <- i - 2.5
  rows <- c(rows, sprintf("%d,0,.,1,%.17g,1,0,1", i + 1, 20 * unit))
  conc <- profile(3.5 * exp(0.15 * spread), 11 * exp(-0.1 * spread))
  for (j in seq_along(times)) {
    # Deterministic +-15 % residuals, and an LLOQ of 1e-3 mg/L, as in core.
    dv <- conc[j] * (1 + 0.15 * sin(1 + i * 7 + (j - 1) * 3))
    if (dv >= 1e-3) {
      rows <- c(rows, sprintf("%d,%g,%.17g,0,.,2,0,0", i + 1, times[j], dv * unit))
    }
  }
}
writeLines(c("ID,TIME,DV,EVID,AMT,CMT,RATE,MDV", rows), "ode_abstol_e4.csv")
