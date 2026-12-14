library(ferx)

# Logit-normal bioavailability:
#   F_i = inv_logit(logit(THETA_F) + ETA_F_i)
# THETA_F is specified directly on the (0, 1) scale in the [parameters] block;
# ferx maps it to the logit scale internally so the optimiser works on an
# unbounded parameter. omega ETA_F is BSV variance on the logit scale.
#
# The data are an IV/oral crossover: oral data alone cannot tell F apart from
# CL and V. F applies to the oral dose only (ORAL = 1 on its dose record);
# see the model file for the design and the simulation values (F = 0.80).
ex <- ferx_example("warfarin_logit_f")

fit <- ferx_fit(ex$model, ex$data)
print(fit)

# THETA_F estimate stays on the natural (0, 1) scale; ETA_F variance is on
# the logit scale and does not have a CV% interpretation.
fit$theta["THETA_F"]
fit$ebe_etas
