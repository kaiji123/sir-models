## Trachoma SIS with periodic mass azithromycin (Lietman 1999)
## Ocular Chlamydia trachomatis.
## Parameter values: 0 of 7 checked against the source; the rest are recalled or illustrative.
## Reference: Lietman T, Porco T, Dawson C, Blower S. Global elimination of trachoma: how frequently should we administer mass chemotherapy? Nat Med 1999;5(5):572–576
## Source: https://doi.org/10.1038/8451
##
## Assumptions:
##   - Infection gives no immunity: cured and recovered people are immediately susceptible
##     again.
##   - Each mass treatment round is a short pulse that clears a share cover_m * eff_m of
##     infections, independently of earlier rounds (nobody is systematically missed).
##   - No infections are imported from outside the community.
##   - [simplification] The original was a stochastic model; deterministic SIS can never
##     reach exactly zero, so measure elimination as prevalence below 1/N.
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
##   - Rates change over time only where written as functions of t (mda_on); everything else
##     is constant during the run.
##   - Frequency-dependent: the rate of S → I (driven by I) is divided by a population
##     total, so the number of contacts per person does not grow with population size.
##
## Generated from a compartmental model diagram (model format v1).
## Regenerating from the same diagram always gives this exact file.
##
## Compartments: S, I
## Flows (time unit: weeks):
##   S -> I  : b_tr * I / N * S
##   I -> S  : (1 / dur_tr + mda_rate) * I

library(deSolve)

# ---- Time ------------------------------------------------------------
times <- seq(0, 520, by = 1)  # weeks

# ---- Parameters ------------------------------------------------------
parameters <- c(
  dur_tr = 26,    # mean duration of infection in children [I] (week)
  R0_tr = 2,      # gives about 50% endemic prevalence (1 − 1/R0) [I]
  cover_m = 0.8,  # MDA coverage [I]
  eff_m = 0.95,   # azithromycin efficacy [M]
  int_m = 52,     # treatment interval: 52 annual, 26 biannual [V that these intervals were compared] (week)
  t_start = 52,   # first MDA round [I] (week)
  win_m = 1       # length of the treatment pulse [I] (week)
)

# ---- Initial conditions ----------------------------------------------
state <- c(
  S = 500,  # uninfected
  I = 500   # infected with ocular chlamydia
)

# ---- Model equations -------------------------------------------------
trachoma_sis_mda_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Total population
    N <- S + I

    # Derived quantities
    b_tr <- R0_tr / dur_tr
    mda_on <- ifelse(t >= t_start & (t - t_start - int_m * floor((t - t_start) / int_m)) < win_m, 1, 0)
    mda_rate <- mda_on * (-log(1 - cover_m * eff_m) / win_m)  # a pulse giving the cover×eff kill in each round

    # Rates of change
    dS <- -b_tr * I / N * S + (1 / dur_tr + mda_rate) * I
    dI <- b_tr * I / N * S - (1 / dur_tr + mda_rate) * I

    list(c(dS, dI))
  })
}

# ---- Solve -----------------------------------------------------------
out <- ode(y = state, times = times, func = trachoma_sis_mda_model, parms = parameters, hmax = 1)
out <- as.data.frame(out)

# ---- Plot ------------------------------------------------------------
compartment_cols <- c(S = "#333333", I = "#B71C1C")
matplot(out$time, out[, names(compartment_cols)], type = "l", lty = 1, lwd = 2,
        col = compartment_cols, xlab = "Time (weeks)", ylab = "Number of individuals",
        main = "Trachoma SIS with periodic mass azithromycin (Lietman 1999)")
legend("topright", legend = names(compartment_cols), col = compartment_cols,
       lty = 1, lwd = 2, bty = "n")
