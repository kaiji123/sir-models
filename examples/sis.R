## SIS
## Infection without lasting immunity (e.g. many bacterial STIs): recovered people become susceptible again.
## Reference: Keeling & Rohani (2008), Modeling Infectious Diseases in Humans and Animals, §2.4
##
## Assumptions:
##   - Recovery gives no immunity at all: recovered people are immediately as susceptible as
##     before.
##   - There is no latent period: people are infectious as soon as they are infected.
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
##   - Frequency-dependent: the rate of S → I (driven by I) is divided by a population
##     total, so the number of contacts per person does not grow with population size.
##
## Generated from a compartmental model diagram (model format v1).
## Regenerating from the same diagram always gives this exact file.
##
## Compartments: S, I
## Flows (time unit: days):
##   S -> I  : lam * S
##   I -> S  : gamma * I

library(deSolve)

# ---- Time ------------------------------------------------------------
times <- seq(0, 200, by = 1)  # days

# ---- Parameters ------------------------------------------------------
parameters <- c(
  beta = 0.3,     # transmission rate per day
  gamma = 1 / 10  # recovery rate = 1/(infectious period)
)

# ---- Initial conditions ----------------------------------------------
state <- c(
  S = 999,  # Susceptible
  I = 1     # Infectious
)

# ---- Model equations -------------------------------------------------
sis_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Total population
    N <- S + I

    # Derived quantities
    lam <- beta * I / N  # force of infection

    # Rates of change
    dS <- -lam * S + gamma * I
    dI <- lam * S - gamma * I

    list(c(dS, dI))
  })
}

# ---- Solve -----------------------------------------------------------
out <- ode(y = state, times = times, func = sis_model, parms = parameters)
out <- as.data.frame(out)

# ---- Plot ------------------------------------------------------------
compartment_cols <- c(S = "#333333", I = "#B71C1C")
matplot(out$time, out[, names(compartment_cols)], type = "l", lty = 1, lwd = 2,
        col = compartment_cols, xlab = "Time (days)", ylab = "Number of individuals",
        main = "SIS")
legend("topright", legend = names(compartment_cols), col = compartment_cols,
       lty = 1, lwd = 2, bty = "n")
