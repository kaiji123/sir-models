## Cryptosporidiosis with environmental oocysts and exponential dose–response
## Cryptosporidium (also adaptable to Giardia cysts).
## Parameter values: 0 of 9 checked against the source; the rest are recalled or illustrative.
## Reference: Author-constructed SIRS + environment structure [I]. The dose–response is Haas CN et al., exponential model with r ≈ 0.004 per oocyst (IOWA strain): J Am Water Works Assoc 1996;88(9):131–136 [M]. Giardia exponential r ≈ 0.0199 (Rose, Haas & Regli 1991, Am…
##
## Assumptions:
##   - People are infected only through the water, with an exponential dose-response in the
##     number of oocysts swallowed.
##   - Every infected person sheds oocysts at the same rate; oocysts die at a constant rate,
##     and water treatment removes a fixed fraction rem_t.
##   - Immunity is complete while it lasts, then wanes back to full susceptibility.
##   - Births balance background deaths in every compartment, so the population size is
##     constant.
##   - [simplification] The SIRS-plus-environment structure and the transmission scaling are
##     illustrative; only the dose-response comes from the literature.
##
## Implied by the equations:
##   - Deterministic: the equations follow average behaviour in a large population. Chance
##     events (an outbreak dying out by luck, extinction at small numbers) are not modelled,
##     and compartments can hold fractions of individuals.
##   - Within each compartment all individuals are identical and mix at random. Differences
##     between individuals (age, risk, place) exist only where the diagram splits them into
##     separate compartments.
##   - Per-capita flows are memoryless: the chance of leaving a compartment does not depend
##     on how long someone has been in it. With a constant rate r the time spent there is
##     exponentially distributed with mean 1/r; a chain of compartments gives a more
##     realistic, peaked duration.
##   - All parameters are constant in time: no seasonality, interventions or behaviour
##     change during the run.
##   - Not divided by a population total: the rate of S → I (driven by Oc) grows with the
##     absolute numbers in the driving compartments (density-dependent mass action, or
##     another form such as a saturating dose-response).
##
## Generated from a compartmental model diagram (model format v1).
## Regenerating from the same diagram always gives this exact file.
##
## Compartments: S, I, R, Oc
## Flows (time unit: days):
##   (outside) -> S   : mu_h * N
##   S -> I           : lam * S
##   I -> R           : gam_c * I
##   R -> S           : omega_c * R
##   (outside) -> Oc  : sh_vol * I
##   Oc -> (outside)  : mu_o * Oc
##   S -> (outside)   : mu_h * S
##   I -> (outside)   : mu_h * I
##   R -> (outside)   : mu_h * R

library(deSolve)

# ---- Time ------------------------------------------------------------
times <- seq(0, 1095, by = 2)  # days

# ---- Parameters ------------------------------------------------------
parameters <- c(
  exp_c = 1,              # water-consumption events per day [I] (day^-1)
  vol_d = 1,              # volume ingested per event [I] (L)
  r_dose = 0.004,         # exponential dose–response parameter [M] (per oocyst)
  gam_c = 1 / 14,         # recovery and end of shedding [M/I] (day^-1)
  sh_vol = 2e-4,          # shedding divided by water volume. [I] chosen to give R0 ≈ 2. (oocysts L^-1 day^-1 per infected)
  mu_o = 0.05,            # oocyst inactivation and flushing [I] (day^-1)
  omega_c = 1 / 365,      # waning immunity [I] (day^-1)
  mu_h = 1 / (70 * 365),  # birth/death [I] (day^-1)
  rem_t = 0               # fractional log-removal by treatment, for example 0.99 [I]
)

# ---- Initial conditions ----------------------------------------------
state <- c(
  S = 9990,  # susceptible
  I = 10,    # infected/shedding
  R = 0,     # immune (partial, waning)
  Oc = 0     # oocysts per litre in the community water source
)

# ---- Model equations -------------------------------------------------
crypto_oocyst_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Total population
    N <- S + I + R

    # Derived quantities
    dose <- vol_d * Oc * (1 - rem_t)
    lam <- exp_c * (1 - exp(-r_dose * dose))                                # daily infection probability as a hazard
    R0_cr <- exp_c * r_dose * vol_d * sh_vol * N / (mu_o * (gam_c + mu_h))  # linearised R0 (about 2)

    # Rates of change
    dS <- mu_h * N - lam * S + omega_c * R - mu_h * S
    dI <- lam * S - gam_c * I - mu_h * I
    dR <- gam_c * I - omega_c * R - mu_h * R
    dOc <- sh_vol * I - mu_o * Oc

    list(c(dS, dI, dR, dOc))
  })
}

# ---- Solve -----------------------------------------------------------
out <- ode(y = state, times = times, func = crypto_oocyst_model, parms = parameters)
out <- as.data.frame(out)

# ---- Plot ------------------------------------------------------------
compartment_cols <- c(S = "#333333", I = "#B71C1C", R = "#4E8A3E", Oc = "#333333")
matplot(out$time, out[, names(compartment_cols)], type = "l", lty = 1, lwd = 2,
        col = compartment_cols, xlab = "Time (days)", ylab = "Number of individuals",
        main = "Cryptosporidiosis with environmental oocysts and exponential dose–response")
legend("topright", legend = names(compartment_cols), col = compartment_cols,
       lty = 1, lwd = 2, bty = "n")
