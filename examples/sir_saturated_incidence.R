## SIR with saturated incidence (Capasso–Serio)
## cholera (Bari 1973 epidemic), generic.
## The incidence g(I)S with g bounded represents protective behaviour or saturation at high prevalence.
## Parameter values: 0 of 3 checked against the source; the rest are recalled or illustrative.
## Reference: Capasso V. & Serio G. (1978) "A generalization of the Kermack–McKendrick deterministic epidemic model", Math. Biosci. 42:43–61
## Source: https://doi.org/10.1016/0025-5564(78)90006-8
##
## Assumptions:
##   - The force of infection saturates at high prevalence (beta * I / (1 + alpha_s * I)),
##     standing in for protective behaviour or crowding.
##   - Recovery gives lifelong immunity; there are no births or deaths.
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
##   - Closed population: no births, deaths or migration, so the total N stays constant.
##     Reasonable for a single epidemic that is short compared with a lifetime.
##   - All parameters are constant in time: no seasonality, interventions or behaviour
##     change during the run.
##   - Not divided by a population total: the rate of S → I (driven by I) grows with the
##     absolute numbers in the driving compartments (density-dependent mass action, or
##     another form such as a saturating dose-response).
##
## Generated from a compartmental model diagram (model format v1).
## Regenerating from the same diagram always gives this exact file.
##
## Compartments: S, I, R
## Flows (time unit: days):
##   S -> I  : lambda * S
##   I -> R  : gamma * I

library(deSolve)

# ---- Time ------------------------------------------------------------
times <- seq(0, 365, by = 0.5)  # days

# ---- Parameters ------------------------------------------------------
parameters <- c(
  beta = 5e-5,      # transmission coefficient [illustrative]
  alpha_s = 0.002,  # saturation ("psychological"/crowding) constant (1/person) [illustrative]
  gamma = 0.2       # recovery (1/day) [illustrative]
)

# ---- Initial conditions ----------------------------------------------
state <- c(
  S = 9990,  # susceptible
  I = 10,    # infectious
  R = 0      # recovered
)

# ---- Model equations -------------------------------------------------
sir_saturated_incidence_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Total population
    N <- S + I + R

    # Derived quantities
    lambda <- beta * I / (1 + alpha_s * I)  # saturating force of infection

    # Rates of change
    dS <- -lambda * S
    dI <- lambda * S - gamma * I
    dR <- gamma * I

    list(c(dS, dI, dR))
  })
}

# ---- Solve -----------------------------------------------------------
out <- ode(y = state, times = times, func = sir_saturated_incidence_model, parms = parameters)
out <- as.data.frame(out)

# ---- Plot ------------------------------------------------------------
compartment_cols <- c(S = "#333333", I = "#B71C1C", R = "#4E8A3E")
matplot(out$time, out[, names(compartment_cols)], type = "l", lty = 1, lwd = 2,
        col = compartment_cols, xlab = "Time (days)", ylab = "Number of individuals",
        main = "SIR with saturated incidence (Capasso–Serio)")
legend("topright", legend = names(compartment_cols), col = compartment_cols,
       lty = 1, lwd = 2, bty = "n")
