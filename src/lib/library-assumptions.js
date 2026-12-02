// Assumptions of each library model, merged into the model by def() in library.js.
//
//   model:       assumptions of the model itself: what must hold for its results to be meaningful.
//   simplified:  where this version departs from the cited source, so readers know what changed.
//
// Only model-specific points are listed here. The generic ones that follow from the equations
// (deterministic, homogeneous mixing, memoryless durations, closed population, constant rates,
// frequency- vs density-dependent transmission) are derived by impliedAssumptions() in generator.js.
// Every statement here can be checked against the model's own equations or its research notes.

export default {
  // -------------------------------------------------------------------------
  // Basic
  // -------------------------------------------------------------------------
  si: {
    model: [
      'Infection is lifelong: infected people never recover, die of the infection or stop being infectious.',
      'Infectiousness is the same for the whole time someone is infected.',
    ],
  },
  sis: {
    model: [
      'Recovery gives no immunity at all: recovered people are immediately as susceptible as before.',
      'There is no latent period: people are infectious as soon as they are infected.',
    ],
  },
  sir: {
    model: [
      'Recovery gives complete, lifelong immunity.',
      'There is no latent period: people are infectious as soon as they are infected.',
      'The infection causes no deaths, and everyone starts susceptible except the initial cases.',
    ],
  },
  sir_vital: {
    model: [
      'Births exactly balance deaths (same rate mu), so the population size is constant.',
      'Every newborn is susceptible: no maternal antibodies and no vaccination.',
      'The infection does not change mortality; everyone dies at the background rate mu.',
      'Recovery gives complete, lifelong immunity.',
    ],
  },
  sirs: {
    model: [
      'Immunity wanes all at once: people move straight from fully immune to fully susceptible.',
      'Reinfections are as likely and as infectious as first infections.',
    ],
  },
  seir: {
    model: [
      'Latently infected people (E) do not transmit at all.',
      'Recovery gives complete, lifelong immunity, and the infection causes no deaths.',
    ],
  },
  seir_vital: {
    model: [
      'Births exactly balance deaths (same rate mu), and every newborn is susceptible.',
      'Latently infected people (E) do not transmit.',
      'beta is derived from R0 using the SEIR formula with background mortality, so R0 is the input, not beta.',
      'Recovery gives complete, lifelong immunity, and the infection does not change mortality.',
    ],
  },
  seirs: {
    model: [
      'Latently infected people (E) do not transmit.',
      'Immunity wanes all at once back to full susceptibility; reinfections behave exactly like first infections.',
    ],
  },
  sird: {
    model: [
      'Death and recovery end the infectious period at the same rate: deaths happen after the same average time as recoveries.',
      'The dead do not transmit.',
      'A fixed proportion cfr of infections is fatal, whatever the age or health of the person.',
    ],
  },
  seird: {
    model: [
      'Latently infected people (E) do not transmit, and the dead do not transmit.',
      'A fixed proportion cfr of infections is fatal; fatal and non-fatal cases are infectious for the same average time.',
    ],
  },

  // -------------------------------------------------------------------------
  // Interventions
  // -------------------------------------------------------------------------
  sir_newborn_vacc: {
    model: [
      'Vaccination happens at birth and is perfect and lifelong: vaccinated people (V) can never be infected.',
      'Coverage p is constant over time.',
      'Births exactly balance deaths, so the population size is constant.',
    ],
  },
  sirv_campaign: {
    model: [
      'The vaccine is perfect and lifelong: vaccinated people (V) can never be infected.',
      'Only susceptibles are vaccinated; no doses go to infected or recovered people.',
      'Vaccination starts abruptly on day t_vac and continues at a constant per-capita rate, with no limit on doses.',
    ],
  },
  leaky_vaccine: {
    model: [
      'The vaccine is leaky: every vaccinated person has the same reduced risk (1 - eff) at each exposure, rather than some fully protected and the rest not at all.',
      'Vaccine protection does not wane.',
      'Infections in vaccinated people are as infectious and last as long as infections in unvaccinated people.',
      'Vaccination happened before the start of the run; nobody is vaccinated during it.',
    ],
  },
  siqr: {
    model: [
      'Isolated people (Q) cause no infections at all: isolation is perfect.',
      'Isolation does not shorten the infection: isolated people recover at the same rate gamma.',
      'Detection happens at a constant rate q, whatever how long someone has been ill.',
    ],
  },
  seir_lockdown: {
    model: [
      'Lockdown cuts transmission by the same proportion eff for everyone, switching on and off instantly at t_on and t_off.',
      'Adherence does not fade during the lockdown, and contacts return exactly to normal afterwards.',
      'The latent period (E) is not infectious.',
    ],
  },

  // -------------------------------------------------------------------------
  // Natural history
  // -------------------------------------------------------------------------
  msir: {
    model: [
      'Every newborn has maternal antibodies that fully protect them while in M.',
      'Births exactly balance deaths, so the population size is constant.',
      'Recovery gives complete, lifelong immunity.',
    ],
  },
  seiar: {
    model: [
      'A fixed proportion ps of infections become symptomatic; the rest stay asymptomatic throughout.',
      'Asymptomatic infections are less infectious by a fixed factor rA but last as long as symptomatic ones.',
      'Latently infected people (E) do not transmit.',
    ],
  },
  covid_sepiar: {
    model: [
      'People transmit before symptoms start (P), with relative infectiousness rP.',
      'Asymptomatic infections are less infectious by a fixed factor rA and last as long as symptomatic ones.',
      'beta is set from R0, so changing the natural-history parameters keeps R0 fixed.',
      'Recovery gives lasting immunity; there are no deaths or hospital admissions.',
    ],
    simplified: [
      'Uses only the compartment structure of Davies et al. (2020): one age group, no age-specific susceptibility or contact matrices.',
    ],
  },
  seihrd: {
    model: [
      'Hospitalised people (H) do not transmit, and deaths only happen in hospital.',
      'The proportion hospitalised (h) and the proportion of admissions who die (m) are fixed.',
      'Hospital capacity is unlimited: care does not get worse as admissions rise.',
    ],
  },
  seachr: {
    model: [
      'The force of infection beta * (rA * A + C) / N is assumed; the original diagram does not define it.',
      'Hospitalised people (H) do not transmit.',
      'Recovered people are re-exposed at a reduced rate (sigma * lam) and then become infected again, more often asymptomatically.',
      'Immunity also wanes slowly (alpha) back to full susceptibility.',
    ],
  },
  seeiir: {
    model: [
      'The latent and infectious periods follow Erlang (gamma, shape 2) distributions with the same means as the SEIR model.',
      'Both infectious stages are equally infectious.',
    ],
  },
  sirws: {
    model: [
      'Immunity wanes in two steps (R to W to S), so the duration of immunity is Erlang-distributed with mean 1/kappa.',
      'Exposure while immunity is waning (W) never causes infection; it boosts immunity straight back to R.',
      'Births exactly balance deaths, and every newborn is susceptible.',
    ],
  },
  carrier: {
    model: [
      'A fixed proportion q of acute infections become chronic carriers, whatever the age at infection.',
      'Carriers are much less infectious (eps) than acute cases but stay infectious for years.',
      'Recovery, from either acute infection or carriage, gives lifelong immunity.',
    ],
  },
  tb: {
    model: [
      'A fixed proportion p of new infections progresses quickly to disease; the rest enter lifelong latency with a constant reactivation rate v.',
      'Latently infected people cannot be reinfected: there is no exogenous reinfection.',
      'Only active TB (I) is infectious.',
      'TB deaths are replaced by births (muTB * I is added to births), so the population size is constant.',
    ],
  },
  hiv_stages: {
    model: [
      'Each stage (acute, chronic, AIDS) has its own fixed infectiousness, and partner change rate cp is the same for everyone.',
      'Nobody receives treatment; all AIDS cases die of AIDS.',
      'New adults enter at a constant per-capita rate (mu * N) and are all susceptible.',
    ],
  },
  ebola: {
    model: [
      'Transmission happens in three settings at separate rates: community (I), hospital (H) and funerals (Fu).',
      'Latently infected people (E) do not transmit.',
      'A fixed proportion theta of cases is hospitalised, and the case fatality delta is the same in and out of hospital.',
      'Buried bodies and recovered people never transmit.',
    ],
  },

  // -------------------------------------------------------------------------
  // Transmission routes
  // -------------------------------------------------------------------------
  cholera_siwr: {
    model: [
      'People are infected both directly by other people (betaI) and from the water (betaW), and the two routes add up.',
      'Infection from water grows linearly with pathogen concentration W, with no saturation at high doses.',
      'Every infectious person sheds into the water at the same rate, and pathogens decay at a constant rate xi.',
      'Recovery gives lasting immunity within the time simulated.',
    ],
  },
  ross_macdonald: {
    model: [
      'Mosquitoes bite at a constant rate a and choose humans at random; humans are not otherwise infectious to each other.',
      'Infected humans recover without immunity (SIS), while infected mosquitoes stay infectious for life.',
      'There is no extrinsic incubation period: mosquitoes are infectious as soon as they are infected.',
      'Mosquito births balance deaths, so the mosquito population size is constant.',
    ],
  },
  dengue_vector: {
    model: [
      'Mosquitoes bite at a constant rate a and choose humans at random.',
      'Only one serotype circulates, and human recovery gives lifelong immunity.',
      'Mosquito births balance deaths, so the mosquito population size is constant, with no seasonality.',
      'Infected mosquitoes stay infectious for life once the extrinsic incubation period ends.',
    ],
    simplified: [
      'Keeps only the host SEIR and vector SEI structure of Manore et al. (2014); parameter values are illustrative.',
    ],
  },
  rabies_density: {
    model: [
      'Transmission is density-dependent: the contact rate grows with fox density (lam = beta * I).',
      'The population is regulated by a death rate that rises linearly with density towards carrying capacity K.',
      'Every rabid animal dies of the disease; nobody recovers or becomes immune.',
      'Incubating animals (E) do not transmit, but they still breed (births are b * N, including E and I).',
    ],
  },
  sir_two_age: {
    model: [
      'Mixing between children and adults is described by a fixed WAIFW matrix of four transmission rates.',
      'Children age into adults at a constant rate, so time spent as a child is exponentially distributed rather than a fixed 15 years.',
      'Adult mortality (mu_a) is set so that deaths balance births and the total population stays constant.',
      'Recovery gives lifelong immunity in both age groups.',
    ],
  },
  seir_seasonal: {
    model: [
      'Transmission varies with a sine wave of period one year (amplitude beta1); nothing else is seasonal.',
      'Births exactly balance deaths, and every newborn is susceptible.',
      'Recovery gives lifelong immunity.',
    ],
  },

  // -------------------------------------------------------------------------
  // Classic extensions (from the research notes)
  // -------------------------------------------------------------------------
  sitr_treatment: {
    model: [
      'Treated people (Tr) are less infectious by a factor delta and recover faster.',
      'Treatment starts at a constant rate tau among untreated infectious people, with no limit on drug supply.',
      'Latently infected people (E) do not transmit.',
    ],
  },
  sir_saturated_treatment: {
    model: [
      'Treatment capacity is limited: the per-capita treatment rate falls as r_max / (1 + alpha_t * I) as cases rise.',
      'Incidence is mass action (beta * I * S), as in the source papers.',
      'Recruitment into S is constant (Lambda), not proportional to population size.',
    ],
    simplified: [
      'Uses the saturated treatment form of Zhonghua & Yaohong (2009) rather than the constant, piecewise treatment rate of Wang & Ruan (2004).',
    ],
  },
  sir_saturated_incidence: {
    model: [
      'The force of infection saturates at high prevalence (beta * I / (1 + alpha_s * I)), standing in for protective behaviour or crowding.',
      'Recovery gives lifelong immunity; there are no births or deaths.',
    ],
  },
  sir_awareness: {
    model: [
      'Susceptibles become aware through contact with infectious people only (rate phi_a * I / N), and forget at a constant rate.',
      'Awareness reduces susceptibility by a fixed factor sigma_a and has no effect on infectious people.',
    ],
    simplified: [
      'Funk et al. (2009) used a network model with graded awareness levels; this is a simplified well-mixed synthesis with a single awareness level.',
    ],
  },
  svirs_waning_vaccine: {
    model: [
      'The vaccine is leaky (relative susceptibility sigma_v) and wanes at rate theta_v.',
      'A fixed proportion p_nb of newborns is vaccinated, and susceptibles are also vaccinated at a constant rate.',
      'Natural immunity also wanes, back to full susceptibility.',
    ],
  },
  siv_backward_bifurcation: {
    model: [
      'The vaccine is leaky (relative susceptibility sigma_v) and wanes; recovery from infection gives no immunity.',
    ],
    simplified: [
      'The flow structure is the standard SIV form described in the abstract and later literature; the paper\'s own equations were not checked.',
    ],
  },
  sirv_booster: {
    model: [
      'Protection from primary vaccination, boosting and infection all wane into the same partially susceptible state W.',
      'Boosters are given only to people in W, at a constant rate.',
      'No single study supplies this structure: it is illustrative.',
    ],
  },
  seiqhr_sars: {
    model: [
      'Exposed people (E) are mildly infectious, and isolation (H) reduces but does not stop transmission.',
      'Quarantined exposed people (Q) cause no infections (eps_Q = 0).',
      'Quarantine and isolation happen at constant rates, with unlimited capacity.',
    ],
  },
  amr_bonhoeffer: {
    model: [
      'Each host carries one strain at a time: there is no coinfection with sensitive and resistant bacteria.',
      'Both strains transmit equally well (b_tr); the cost of resistance appears only as a different clearance rate.',
      'A fixed fraction f_tr of infected hosts is treated; treatment cures sensitive infections and has no effect on resistant ones.',
      'Resistance emerges de novo in a fixed fraction s_res of treated sensitive infections.',
      'Cured hosts are immediately susceptible again: infection gives no immunity.',
    ],
    simplified: [
      'The paper gives no value for the transmission rate b, so b_tr is illustrative.',
    ],
  },
  amr_hospital_lipsitch: {
    model: [
      'Each patient is colonised by at most one strain; colonisation does not cause disease or change length of stay.',
      'A fixed share of admissions already carries each strain (m_s, m_r), whatever happens inside the hospital.',
      'Drug 1 clears only the sensitive strain; drug 2 clears both. Both strains transmit equally well.',
      'Admissions exactly equal discharges, so the number of patients is constant.',
    ],
    simplified: [
      'The structure was reconstructed from memory of Lipsitch et al. (2000) and not checked against the paper.',
    ],
  },
  two_strain_cross_immunity: {
    model: [
      'Nobody is infected with both strains at once.',
      'Recovery from one strain reduces susceptibility to the other by a fixed factor (sigma), but not its infectiousness or duration.',
      'After infection with both strains a person is immune to both for life.',
      'Each strain is imported at a small constant rate (imp, about one infection a year), so it never dies out completely between epidemics.',
      'Births balance deaths, and the infection causes no deaths.',
    ],
  },
  superinfection_nowak_may: {
    model: [
      'Only the more virulent strain 1 can superinfect: it takes over hosts infected with strain 2 instantly, never the reverse.',
      'Infected hosts never recover; virulence is the extra death rate (v1, v2) of infected hosts.',
      'Transmission is mass action (b * Y, not divided by N), and new hosts arrive at a constant rate Lambda.',
    ],
  },
  sir_reinfection_partial: {
    model: [
      'Immunity is partial but does not wane: recovered people are always reinfected at the reduced rate sigma_r * lambda.',
      'Vaccination at birth gives exactly the same partial protection as recovery.',
      'Reinfections are as infectious and as long as first infections.',
    ],
  },
  sir_vertical_transmission: {
    model: [
      'A fixed proportion q_v of babies born to infectious mothers is infected at birth; all other newborns are susceptible.',
      'Infection does not change fertility or mortality.',
      'Newborns of recovered mothers have no maternal immunity.',
      'Recovery gives lifelong immunity.',
    ],
  },
  sidr_diagnosis: {
    model: [
      'Diagnosed people keep some contacts and transmit at a reduced fraction kappa_d, and recover faster because they are treated.',
      'Diagnosis happens at a constant rate, however long someone has been ill.',
      'No one becomes a carrier, and recovery gives lasting immunity.',
      'This is an illustrative structure, not taken from one study.',
    ],
  },
  cholera_codeco2001: {
    model: [
      'People are infected only from the water; there is no direct person-to-person transmission.',
      'The probability of infection follows a saturating dose-response a * B / (K + B), where K is the dose that infects half of those exposed.',
      'Every infected person sheds bacteria into the water at the same rate e; bacteria cannot multiply in the water (net loss rate -nb_mb).',
    ],
    simplified: [
      'Adds a recovered compartment R for bookkeeping; the original has only S and I with a constant human population.',
    ],
  },
  cholera_andrews_basu2011: {
    model: [
      'People are infected from contaminated water (saturating in vibrio concentration) and directly from other people.',
      'A fixed 20% of infections are symptomatic; asymptomatic people transmit and shed at a tenth of the symptomatic rate.',
      'From day t_int, consumption of contaminated water falls exponentially.',
      'Immunity from infection and from vaccination both wane, on average after about 3 years.',
      'Cholera deaths happen only among symptomatic cases.',
    ],
    simplified: [
      'A single population; the published model was fitted separately to 10 departments of Haiti.',
      'The published compartment list, priors and posteriors were not checked, so treat this as a Haiti-style model.',
    ],
  },
  typhoid_pitzer2014: {
    model: [
      'Chronic carriers never clear infection; they leave only by dying.',
      'Transmission is split between a short cycle (person to person) and a long cycle (through contaminated water, which is seasonal).',
      'After immunity wanes, reinfections are subclinical and, like carriers, less infectious (r_car).',
    ],
    simplified: [
      'Drops the age structure of the published model.',
      'The paper\'s equations (Text S1) were not readable, so the structure is reconstructed from the main text.',
    ],
  },
  polio_wpv_opv: {
    model: [
      'Immunity is fully cross-protective: infection with wild, vaccine (Sabin) or vaccine-derived virus protects against all three.',
      'OPV is given at birth, and a fixed share take_v of vaccinated newborns is infected with vaccine virus.',
      'Vaccine virus reverts to vaccine-derived poliovirus with a fixed probability per transmission.',
      'Intestinal immunity wanes back to full susceptibility.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Reversion is a single per-transmission probability, a large simplification of stepwise genetic reversion.',
      'The equations and values were not checked against Fine & Carneiro (1999) or later work; treat all values as illustrative.',
    ],
  },
  rotavirus_pitzer2009: {
    model: [
      'Maternal antibodies fully protect newborns until they wane.',
      'Each infection is followed by temporary full immunity; later infections are less likely (sus_1, sus_2), shorter and less infectious (rho_inf).',
      'Transmission varies seasonally as a sine wave.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'No age structure, and third and later infections are merged into one stage; the published model is age-structured with up to four.',
    ],
  },
  norovirus_simmons2013: {
    model: [
      'All first infections are symptomatic.',
      'Immunity protects against disease but not infection: immune people are reinfected asymptomatically at the full rate.',
      'Latent and asymptomatic people transmit at a reduced fraction eps_ea of the symptomatic rate.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'One age group; the paper used separate contact rates for children under 5 and others, so R0 here is approximate.',
    ],
  },
  schisto_snail_mwb: {
    model: [
      'Humans are tracked only through their mean worm burden; the human population H is constant.',
      'Worms are distributed among people as a negative binomial with fixed aggregation k_agg, and only mated pairs produce eggs.',
      'People acquire worms in proportion to the number of shedding snails; snails are infected in proportion to miracidia output.',
      'Snails grow logistically; shedding snails do not reproduce and die faster.',
    ],
    simplified: [
      'The mating breakpoint is reproduced only qualitatively, and snail and worm values are illustrative.',
    ],
  },
  sth_mean_worm: {
    model: [
      'Worms are distributed among people as a negative binomial with fixed aggregation k_agg.',
      'Egg output per worm falls with burden (density-dependent fecundity); mating is ignored.',
      'Uptake of infective stages by people does not deplete the environmental reservoir.',
      'The host population is constant, and treatment (tau_m) is a constant per-worm removal rate.',
    ],
  },
  trachoma_sis_mda: {
    model: [
      'Infection gives no immunity: cured and recovered people are immediately susceptible again.',
      'Each mass treatment round is a short pulse that clears a share cover_m * eff_m of infections, independently of earlier rounds (nobody is systematically missed).',
      'No infections are imported from outside the community.',
    ],
    simplified: [
      'The original was a stochastic model; deterministic SIS can never reach exactly zero, so measure elimination as prevalence below 1/N.',
    ],
  },
  crypto_oocyst: {
    model: [
      'People are infected only through the water, with an exponential dose-response in the number of oocysts swallowed.',
      'Every infected person sheds oocysts at the same rate; oocysts die at a constant rate, and water treatment removes a fixed fraction rem_t.',
      'Immunity is complete while it lasts, then wanes back to full susceptibility.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'The SIRS-plus-environment structure and the transmission scaling are illustrative; only the dose-response comes from the literature.',
    ],
  },
  lepto_rodent_env: {
    model: [
      'Humans are dead-end hosts: they are infected from the environment and never transmit.',
      'Infected rodents shed for life; rodents are infected both directly and from the environment.',
      'Rodent births are logistic (the term can go negative above K_r).',
      'Human immunity wanes; human births balance background deaths, and leptospirosis deaths come on top.',
    ],
  },
  scabies_mda: {
    model: [
      'Infestation gives no immunity: cured people are immediately susceptible again.',
      'Ivermectin kills mites but not eggs: after one dose people carry eggs (Ie) that hatch into a new infestation unless the second dose clears them.',
      'Carried eggs (Ie) are not infectious.',
      'Each dose reaches a random share of the population, independently of who got the first dose.',
    ],
    simplified: [
      'Lydeamore et al. (2019) is simplified to two infected states.',
    ],
  },
  flu_arino2008_antiviral: {
    model: [
      'Latently infected people do not transmit (eps_L = 0), and asymptomatic infections are half as infectious.',
      'Symptomatic people withdraw from a fraction q_w of contacts and leave the mixing population.',
      'Antiviral treatment or prophylaxis reduces susceptibility and infectiousness by fixed factors (sigma) and can stop at rate theta.',
      'Influenza deaths happen only among symptomatic cases; recovery gives immunity for the rest of the epidemic.',
    ],
    simplified: [
      'Some Table 1 values were assigned from row order and table captions because the PDF text extraction misaligned the labels.',
    ],
  },
  flu_seasonal_vax: {
    model: [
      'Transmission varies with a cosine wave over the year, peaking at t_peak.',
      'Only susceptibles are vaccinated, during a fixed annual campaign window; no doses are wasted on immune people.',
      'The vaccine is all-or-nothing: a share ve of those vaccinated is fully protected until protection wanes.',
      'Infection- and vaccine-derived immunity wane back to full susceptibility; a single strain circulates every year.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
  },

  // -------------------------------------------------------------------------
  // Respiratory
  // -------------------------------------------------------------------------
  covid_sidarthe: {
    model: [
      'Undetected and detected infections transmit at different rates: diagnosis cuts transmission.',
      'Transmission and diagnosis rates change in steps on fixed days (3 and 11), standing in for Italian lockdown measures.',
      'Only people in intensive care (Th) can die, and recovery gives immunity: no reinfection.',
      'No births and no deaths from other causes; all rates are divided by the constant Npop, including the dead.',
    ],
    simplified: [
      'Values are from the arXiv preprint; the published Nature Medicine version uses somewhat different ones.',
    ],
  },
  covid_kucharski2020: {
    model: [
      'Incubation and infectious periods follow Erlang (shape 2) distributions.',
      'Transmission drops from R_pre to R_post in one step on day t_switch (travel restrictions in Wuhan).',
      'A fixed share p_rep of cases is reported, after a mean delay rep_delay from symptom onset; Qr and Cr are bookkeeping and do not transmit.',
    ],
    simplified: [
      'The original was stochastic, with the transmission rate following geometric Brownian motion and an observation model for exported cases; here it is a single step change.',
    ],
  },
  covid_vax_waning: {
    model: [
      'Vaccines reduce the risk of infection (leaky), with high protection (ve_V) that wanes to low protection (ve_W); boosters restore high protection.',
      'Infections in vaccinated people are as infectious, as severe and as long as in unvaccinated people (vh_red is listed but unused).',
      'Infection-derived immunity wanes into the same partially protected state as waned vaccination.',
      'Deaths happen only in hospital.',
      'An illustrative structure, not taken from one study.',
    ],
  },
  rsv_weber2001_graded: {
    model: [
      'Maternal antibodies fully protect newborns until they wane.',
      'Reinfections are less likely (f2) than first infections, but just as infectious and just as long.',
      'Immunity after each infection is temporary; transmission varies with a sine wave over the year.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Two infection stages instead of the four in Weber et al. (2001); the paper\'s fitted b0, b1 and phase were not available.',
    ],
  },
  pertussis_hethcote_mild: {
    model: [
      'Infection and vaccination give full immunity that wanes into a partially immune state (W).',
      'Infections in waned people are always mild and half as infectious (rel_m); severe infections happen only in the never-infected, never-vaccinated.',
      'A fixed share p_vac of newborns is vaccinated.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Hethcote (1997) is age-structured with many age groups; here everything is one group, with illustrative values.',
    ],
  },
  measles_mseir_2dose: {
    model: [
      'Maternal antibodies fully protect newborns until they wane.',
      'Vaccine-induced immunity is perfect and lifelong; dose 1 fails in a fixed share (1 - e1), and only those children can take up dose 2.',
      'Vaccination happens at constant per-capita rates instead of at fixed ages.',
      'Measles causes no deaths. Births balance background deaths in every compartment, so the population size is constant.',
    ],
  },
  tb_mdr_treatment: {
    model: [
      'One drug-sensitive and one MDR strain; MDR transmits less well by a fixed factor fit_r.',
      'Latent infection or past disease gives partial protection (x_prot) against reinfection.',
      'Resistance is acquired during treatment of drug-sensitive TB at a fixed rate; MDR treatment is less successful.',
      'Everyone dies at the background rate mu, and people with active TB also at mu_tb; births replace all deaths, so the population size is constant.',
    ],
    simplified: [
      'Cohen & Murray (2004) had three strains (sensitive, unfit MDR, fit MDR); this has one MDR strain.',
    ],
  },
  pneumo_vt_nvt_lipsitch: {
    model: [
      'Colonisation gives no immunity: people clear carriage and are immediately susceptible again.',
      'Carrying one serotype reduces acquisition of the other by a fixed factor (comp); dual carriage is possible.',
      'The vaccine protects against acquisition of vaccine-type serotypes only (ve), and protection does not wane.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Whether Lipsitch (1997) allows dual carriage was not checked; set comp = 0 for complete exclusion.',
    ],
  },
  varicella_zoster_brisson: {
    model: [
      'After varicella, VZV stays latent for life; re-exposure to varicella boosts immunity and prevents zoster (exogenous boosting).',
      'Zoster happens only after boosting has waned, at a constant reactivation rate, and is less infectious (rel_z) than varicella.',
      'Zoster happens at most once (Rz is permanent), and vaccinated people never get varicella or zoster.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'No age structure, and latency of the vaccine strain is ignored; values are mostly illustrative.',
    ],
  },
  rubella_crs: {
    model: [
      'Children and adults mix at random; a constant share of adult susceptibles is pregnant at any time.',
      'A fixed share q_crs of infections in pregnant women leads to a baby with congenital rubella syndrome.',
      'Vaccination is given only at birth, is perfect and lifelong; vaccinated people do not age between groups.',
      'Ageing out of childhood is exponential (mean 15 years) rather than at a fixed age.',
    ],
  },
  mumps_waning_lewnard: {
    model: [
      'Infection gives lifelong immunity; vaccine immunity wanes (mean about 27 years) back to full susceptibility.',
      'Boosters reach all susceptibles, including people who were never vaccinated.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Lewnard & Grad (2018) is age-structured; here there is one age group.',
    ],
  },
  meningo_carriage_trotter: {
    model: [
      'The conjugate vaccine protects against carriage (ve_c), not only disease, so it reduces transmission and gives herd protection.',
      'Invasive disease is a fixed small fraction (ccr) of new carriage acquisitions and does not affect transmission.',
      'Carriers are not vaccinated.',
      'Births balance background deaths in every compartment, so the population size is constant.',
    ],
    simplified: [
      'Trotter et al. (2005) is age-structured; here there is one group, and only R0 is taken from the paper.',
    ],
  },
  sars_chowell_seijr: {
    model: [
      'The population is split into high-risk and lower-risk susceptibles, with relative susceptibility p_low.',
      'Exposed people are slightly infectious (q_e), and diagnosed, isolated people (J) still transmit at a reduced fraction l_iso.',
      'Undiagnosed and isolated cases die at the same rate.',
    ],
  },
  hiv_art_tasp_granich: {
    model: [
      'Untreated infection passes through four stages of equal mean length; people on ART progress more slowly.',
      'People on ART are 99% less infectious (eps_art).',
      'Transmission falls as prevalence rises (exp(-alpha_h * P)), standing in for heterogeneity in risk.',
      'From t_start, everyone with HIV starts ART at the same rate whatever their stage; dropout returns them to the same stage.',
      'All HIV deaths are replaced by new susceptible adults.',
    ],
    simplified: [
      'The exp(-alpha * P^n) heterogeneity term is recalled from Granich et al. and not checked against the paper; all values are illustrative.',
    ],
  },
  hiv_core_noncore_mixing: {
    model: [
      'Two sexual-activity groups mix partly within their own group (eps_mix) and partly at random in proportion to partner numbers.',
      'People with AIDS have no sexual partners, and people on ART are much less infectious (eps_art).',
      'AIDS deaths are replaced by new susceptibles, a fixed share f_h of them high-activity.',
      'One sex: the model does not separate men and women.',
    ],
  },
  hiv_prep_msm: {
    model: [
      'Acute infection is ten times as infectious (ra) as chronic infection; virally suppressed people on ART do not transmit (eps_art = 0).',
      'PrEP reduces the risk of infection by 86% (PROUD trial); people start and stop PrEP at constant rates.',
      'Diagnosed people do not change their sexual behaviour.',
      'Everyone has the same partner change rate; HIV deaths are replaced by new susceptibles.',
    ],
  },
  gonorrhoea_core_group_hethcote_yorke: {
    model: [
      'Infection gives no immunity: treated or recovered people are immediately susceptible again.',
      'Core and non-core groups differ only in partner change rate; mixing is partly within group (eps_mix), partly proportionate.',
      'Partnerships are between men and women only, and are balanced between sexes.',
    ],
    simplified: [
      'Hethcote & Yorke also split infecteds into symptomatic (treated fast) and asymptomatic; this version has one infected class per group.',
    ],
  },
  gonorrhoea_amr_whittles: {
    model: [
      'Both strains are equally transmissible; resistance costs only through a different natural clearance rate (alpha_r).',
      'A fixed share pi_cef of symptomatic cases is treated with cefixime, which fails for a share phi_f of resistant infections.',
      'Infection gives no immunity, and everyone has the same sexual behaviour.',
      'All infected states (incubating, symptomatic, asymptomatic and treated) are equally infectious.',
    ],
    simplified: [
      'The original model is stochastic; this is its deterministic analogue.',
      'Which compartments are infectious could not be confirmed from the main text; all are assumed to be.',
    ],
  },
  syphilis_staged_garnett: {
    model: [
      'Only primary and secondary syphilis are infectious; early latent infection can relapse to the secondary stage.',
      'Treatment at any stage gives temporary immunity (mean 5 years) before people become susceptible again.',
      'Everyone has the same partner change rate.',
      'Tertiary syphilis is left out because it does not transmit.',
    ],
    simplified: [
      'Stage durations come from Feldman & Mishra (2019), because the full text of Garnett et al. (1997) was not available.',
    ],
  },
  chlamydia_seirs_screening_althaus: {
    model: [
      'Partnerships are heterosexual and random, with the same partner change rate for everyone.',
      'Natural clearance of asymptomatic infection gives temporary immunity, but treatment (after symptoms or screening) does not ("arrested immunity").',
      'Symptomatic infections are always treated; screening finds asymptomatic infections at a constant rate.',
      'Latently infected people do not transmit.',
    ],
    simplified: [
      'The asymmetry between treatment and natural clearance was not checked against the full paper.',
    ],
  },
  hpv_vaccination_simplified: {
    model: [
      'A single high-risk HPV type, with random heterosexual mixing.',
      'A fixed share of cleared infections leads to natural immunity, which wanes; the rest return to susceptible straight away.',
      'Vaccination is at entry into the sexually active population and is leaky (ve), with no waning when w_vac = 0.',
      'Disease (CIN, cancer) is not modelled and does not affect transmission.',
    ],
    simplified: [
      'Elbasha et al. (2007) also includes age, sexual activity groups, CIN and cancer stages, screening and warts; all are left out, and values are illustrative.',
    ],
  },
  hsv2_latent_reactivation: {
    model: [
      'Infection is lifelong: after the primary episode people alternate between latency and recurrent episodes.',
      'Latent infection still transmits at a low level (asymptomatic shedding).',
      'Reactivation happens at a constant rate, not declining with time since infection.',
    ],
    simplified: [
      'Blower et al. (1998) also tracked drug-resistant strains and treated states; this has one strain.',
    ],
  },
  hbv_carrier_vaccination: {
    model: [
      'The chance of becoming a carrier after acute infection (q_c) is fixed, not falling with age at infection.',
      'Carriers are less infectious (eps_c) and die faster (mu_c); a fixed share of babies born to carrier mothers is infected.',
      'Sexual transmission among adults is folded into the single transmission rate.',
      'Vaccine-derived immunity wanes back to full susceptibility.',
    ],
    simplified: [
      'With no age structure the model cannot reproduce the bistable ("catastrophic") endemicity described by Medley et al. (2001).',
    ],
  },
  hcv_pwid_treatment_martin: {
    model: [
      'High-risk people who inject drugs are infected Pi_h times faster; everyone eventually moves from high to low risk, never back.',
      'A fixed number of treatments per 1000 PWID per year is shared among chronic cases; acute cases are not treated, and failures cannot be retreated.',
      'People on treatment who will be cured are not infectious; cure gives no immunity.',
      'People who stop injecting or die are replaced, so the PWID population is constant.',
    ],
    simplified: [
      'Leaves out stratification by opioid substitution therapy, which would double the model.',
    ],
  },
  htlv1_sexual_vertical: {
    model: [
      'Infection is lifelong; a small fixed share of carriers develops disease (ATL/HAM) each year.',
      'Transmission from men to women is more efficient than from women to men.',
      'A fixed share of babies born to carrier mothers is infected, and newborns enter the sexually active population straight away.',
      'People with disease are counted as half women, half men, and disease deaths are replaced by births.',
      'A composite teaching model, not a reproduction of a published one.',
    ],
  },

  // -------------------------------------------------------------------------
  // Vector-borne
  // -------------------------------------------------------------------------
  malaria_chitnis2008_seirs_sei: {
    model: [
      'The number of bites is limited both by how often mosquitoes want to bite and by how many bites a human can receive, moving smoothly from frequency dependence to mass action.',
      'Recovered humans are partially immune and asymptomatic but slightly infectious to mosquitoes; immunity wanes.',
      'Death rates of humans and mosquitoes rise linearly with their own population size.',
      'All newborn humans and mosquitoes are susceptible; humans also arrive by immigration.',
    ],
  },
  malaria_superinfection_boosting: {
    model: [
      'People can carry several independent broods of parasites, each cleared after a fixed time, so clearance slows as exposure rises (superinfection).',
      'Immunity is lost only if a person is not re-exposed within tau_imm days (boosting).',
      'Immune humans are not infectious to mosquitoes.',
      'Mosquito births balance deaths, so the mosquito population size is constant.',
    ],
    simplified: [
      'An illustrative composite: Aron\'s (1988) model has more structure, and both formulas were written from memory.',
    ],
  },
  dengue_two_serotype: {
    model: [
      'Infection with one serotype gives lifelong immunity to it; secondary infections with the other serotype are possible, and immunity after two infections is complete.',
      'Secondary infections are as infectious as primary ones (x_sec = 1, no antibody-dependent enhancement) and last as long.',
      'Mosquitoes have no extrinsic incubation period and stay infectious for life; mosquito recruitment is constant (A_v).',
      'There is no temporary cross-protection between serotypes.',
    ],
  },
  zika_gao2016_sexual: {
    model: [
      'Zika spreads both through mosquito bites and sexually.',
      'Asymptomatic people infect neither mosquitoes nor sexual partners; convalescents transmit only sexually.',
      'Exposed people are mildly infectious to mosquitoes (eta) and sexually (kappa).',
      'No human births or deaths over the outbreak; mosquito births balance deaths.',
    ],
    simplified: [
      'The equations appear only as an image in the paper, so they were rebuilt from its text description of the transmission terms.',
    ],
  },
  chikungunya_yakob2013_reunion: {
    model: [
      'Symptomatic and asymptomatic people are equally infectious to mosquitoes.',
      'Recovery gives lifelong immunity; there are no human births or deaths during the epidemic.',
      'Mosquito births balance deaths, so the mosquito population size is constant, with no seasonality.',
    ],
    simplified: [
      'The equations are rebuilt from the text, because they appear only as images; whether asymptomatic people infect mosquitoes is not confirmed.',
    ],
  },
  wnv_bowman2005: {
    model: [
      'Birds are the amplifying hosts; humans are dead-end hosts and never infect mosquitoes.',
      'Infected birds and mosquitoes stay infected until they die; there is no vertical transmission in mosquitoes.',
      'Only hospitalised humans die of the infection; recovery gives lifelong immunity.',
      'Mosquito, bird and human recruitment are constant, with no seasonality within the transmission season.',
    ],
  },
  lyme_tick_mouse: {
    model: [
      'Larvae hatch uninfected (no transovarial transmission) and become infected only by feeding on infected mice.',
      'Mice are the only competent reservoir and stay infected for life; deer feed adult ticks but never transmit Borrelia.',
      'There is no co-feeding transmission and no seasonality.',
      'Questing, feeding and moulting are lumped into one stage per tick life stage.',
    ],
    simplified: [
      'An illustrative composite after Rosà et al. (2003); values were tuned to give a stable tick population, not calibrated.',
    ],
  },
  vl_leishmaniasis_isc: {
    model: [
      'Transmission is anthroponotic: sandflies are infected only by humans, with no animal reservoir.',
      'Asymptomatic infections are weakly infectious but numerous; people with kala-azar, under treatment or with PKDL are more infectious.',
      'Immunity after recovery wanes slowly.',
      'Sandfly births balance deaths, so the sandfly population size is constant.',
    ],
    simplified: [
      'Stauch et al. (2011) split infection into several serological and PCR stages; they are merged into Ah here, and all values are illustrative.',
    ],
  },
  chagas_household_cohen2001: {
    model: [
      'Bugs share their bites among humans, dogs and chickens in proportion to host numbers weighted by preference; chickens are fed on but cannot be infected.',
      'Infection is lifelong in humans, dogs and bugs.',
      'Only vector-borne transmission: no congenital, oral or transfusion routes.',
      'A single household, with fractional numbers of hosts allowed; bug numbers grow logistically.',
    ],
  },
  yellow_fever_urban_vacc: {
    model: [
      'Only viraemic people (Ih) infect mosquitoes; people in the severe (toxic) phase are not infectious.',
      'Reactive vaccination starts on day t_vac, reaches only susceptibles and gives immediate, lifelong protection.',
      'No human births or deaths except from yellow fever; mosquito births balance deaths.',
      'The sylvatic cycle (monkeys and forest mosquitoes) is left out.',
    ],
  },
  rvf_gaff2007: {
    model: [
      'Aedes pass the virus to their eggs (transovarial transmission); Culex do not.',
      'Eggs hatch only during the yearly flood window and only while adult mosquitoes are below carrying capacity.',
      'Humans are dead-end hosts and are left out; livestock recover with lifelong immunity.',
    ],
    simplified: [
      'The full text could not be fetched, so the equations and all values are reconstructed or illustrative.',
      'Gaff et al. (2007) has constant parameters; the flood forcing is an optional extension (set flood_len = 365 to switch it off).',
    ],
  },
  plague_keeling_gilligan2000: {
    model: [
      'Rats are SIR; a fixed share p_inh of offspring of resistant rats inherit resistance, and infected rats do not breed.',
      'Fleas leave rats that die of plague and search for a new host; when rats are scarce they bite humans instead.',
      'Humans do not feed back into the rat-flea system.',
      'Nf is the mean number of fleas per rat, not a head count.',
    ],
    simplified: [
      'The rat-flea equations and values were recalled, not read; the human SIR block is an illustrative add-on.',
    ],
  },
  trypanosomiasis_rogers1988: {
    model: [
      'Tsetse take a fixed share of blood meals from humans (f_hum) and the rest from cattle, which act as a reservoir.',
      'The extrinsic incubation period has two stages, so survival through it is only approximated.',
      'Recovered humans and cattle are immune only temporarily.',
      'Tsetse births balance deaths, so the tsetse population size is constant.',
    ],
    simplified: [
      'All values are illustrative, chosen within ranges commonly quoted from Rogers (1988).',
    ],
  },
  bluetongue_gubbins2008: {
    model: [
      'Biting rate, midge mortality and the speed of the extrinsic incubation period all depend on temperature, which follows a sine wave over the year.',
      'Below 13.4 °C the virus does not develop in midges.',
      'Midges feed on cattle and sheep in fixed proportions; only sheep die of bluetongue.',
      'The number of midges is held constant, and host births and deaths are ignored within the season.',
    ],
    simplified: [
      'The temperature functions were recalled from Gubbins et al. (2008) and not checked; other values are illustrative.',
    ],
  },

  // -------------------------------------------------------------------------
  // Zoonoses & emerging, animal & wildlife
  // -------------------------------------------------------------------------
  ebola_chowell_2004: {
    model: [
      'Transmission is constant until interventions start on day tau, then falls exponentially at rate q.',
      'Latently infected people (E) do not transmit, and the dead do not transmit: no funeral or hospital transmission.',
      'A fixed proportion cfr of cases dies; fatal and non-fatal cases are infectious for the same average time.',
    ],
  },
  ebola_rivers_2014_intervention: {
    model: [
      'Transmission happens in the community (I), in hospital (H) and at funerals (Fn), at separate rates.',
      'A fixed share theta of cases is hospitalised; the case fatality cfr is the same in and out of hospital.',
      'Safe burial ends transmission (Fn to R), and vaccination of susceptibles gives immediate, lifelong protection.',
    ],
  },
  nipah_bat_pig_human: {
    model: [
      'Spillover from bats to pigs and from pigs to humans grows with the number of infected animals (density-dependent); transmission within each species is frequency-dependent.',
      'Humans transmit in the community and, more strongly, in hospital.',
      'Bat immunity wanes; pig and human recovery gives lasting immunity.',
      'Bat and pig births balance their deaths; humans have no births or background deaths over the outbreak.',
    ],
    simplified: [
      'The human layer is assembled from Bangladesh epidemiology rather than one ODE paper, and all values are illustrative.',
    ],
  },
  mers_camel_human_hospital: {
    model: [
      'Humans are infected by camels (density-dependent spillover) and by other humans, mostly in hospital.',
      'Human-to-human transmission alone is below the epidemic threshold; outbreaks need repeated index cases from camels.',
      'Deaths happen only in hospital; camel immunity wanes.',
      'Camel births balance camel deaths.',
    ],
    simplified: [
      'Chowell et al. (2014) modelled the camel reservoir as an outside source of index cases; the camel SIRS here is an addition.',
    ],
  },
  h5n1_poultry_human_iwami: {
    model: [
      'Birds use mass-action (density-dependent) incidence with constant recruitment.',
      'Humans infected with the avian strain are a dead end; the strain mutates within them (rate nu) into a human-transmissible strain.',
      'There are no latent periods.',
    ],
    simplified: [
      'All values are illustrative; the paper\'s parameter table was not retrieved.',
    ],
  },
  mpox_human_animal_reservoir: {
    model: [
      'Humans are infected both by rodents (density-dependent spillover) and by other humans.',
      'Residual smallpox vaccination protects partially (eps_v) and wanes.',
      'Recovery gives lasting immunity.',
      'Human recruitment is constant (bh) and all humans die at the background rate; infectious rodents are removed at rate gamma_r as well as dying at mu_r.',
    ],
    simplified: [
      'All values are illustrative except vaccine effectiveness; the paper\'s parameter table was not retrieved.',
    ],
  },
  smallpox_emergency_vaccination_response: {
    model: [
      'Only infectious people in the community transmit; isolated people (Q) do not.',
      'Vaccination starts on day tau_v and is limited to cap doses a day; doses go to susceptible and latent people.',
      'Vaccine protection is immediate; it protects most susceptibles (eps_pre) and half of the already infected (eps_post), however long ago they were infected.',
    ],
    simplified: [
      'Kaplan et al. (2002) is a much richer queueing model with tracing queues, staffing and separate disease stages; this keeps only the capacity limit and the ring-versus-mass contrast.',
    ],
  },
  brucellosis_sheep_human_environment: {
    model: [
      'Sheep are infected both directly and from Brucella in the environment; the two routes add up.',
      'Humans are a dead end: they are infected by sheep and the environment, but never infect anyone.',
      'Humans recover to susceptible, not immune; some acute infections become chronic.',
      'Sheep recruitment is constant and all sheep leave at rate mu_s; humans die at rate mu_h and are not replaced.',
    ],
    simplified: [
      'Neither paper\'s full parameter table was retrieved; the values are illustrative.',
    ],
  },
  rabies_dog_human_vaccination: {
    model: [
      'Dog-to-dog transmission is density-dependent: the hazard is beta_d * Id / area.',
      'Only a fraction rd of exposed dogs develop rabies; the rest return to susceptible.',
      'Humans are a dead end; post-exposure prophylaxis prevents disease in a fixed share of bite victims.',
      'Every rabid dog and every human with clinical rabies dies; all other dogs die at the background rate md.',
    ],
  },
  btb_cattle_badger: {
    model: [
      'Cattle are infected by other cattle (frequency-dependent) and by badgers (density-dependent), and badgers by both.',
      'Infected cattle are test-negative at first (Ec), so test-and-slaughter catches only test-positive animals.',
      'Reactors and background deaths are replaced by restocking, so herd size stays roughly constant.',
      'Culling badgers can raise transmission to cattle (perturbation effect), switched on whenever culling is active.',
    ],
    simplified: [
      'The published parameter table was not retrieved; all rates are illustrative.',
    ],
  },
  asf_wild_boar_carcass: {
    model: [
      'Boar that die of ASF become infectious carcasses, which keep infecting boar until they decay or are removed.',
      'Pigs are infected both directly (frequency-dependent) and by carcasses (density-dependent).',
      'Births follow logistic growth towards carrying capacity Kb; survivors are immune for life.',
    ],
    simplified: [
      'Only the case fatality is well established; the rates are illustrative and seasonality is left out.',
    ],
  },
  cwd_deer_environmental: {
    model: [
      'Infected deer are infectious from infection until death; there is no recovery and no latent period.',
      'Deer are infected directly and from prions in the environment, both density-dependent.',
      'Prions accumulate from shedding and from carcasses of deer that die of CWD, and decay slowly.',
      'Births follow logistic growth towards carrying capacity Kd.',
    ],
  },
  chytrid_amphibian_zoospore: {
    model: [
      'Toads are infected directly and by free-living zoospores, both density-dependent.',
      'Zoospores can grow outside the host (saprobic growth), limited at high density.',
      'All infected toads are alike: there is no variation in zoospore burden and no separate class for infected adults.',
      'Toad births follow logistic growth towards carrying capacity Kz.',
    ],
    simplified: [
      'Only the functional forms are from the source; the values are illustrative.',
    ],
  },

  // -------------------------------------------------------------------------
  // Within-host
  // -------------------------------------------------------------------------
  hiv_target_cell_therapy: {
    model: [
      'Infection is limited by the supply of target cells, which are produced at a constant rate; there is no immune response.',
      'Infected cells produce virus at a constant rate from the moment they are infected (no eclipse phase).',
      'Therapy starts on day tau_rx with constant efficacy against infection (eps_rt) and virus production (eps_pi).',
      'Compartments are cell and virus concentrations, not people, and use different units (per µL and per mL).',
    ],
  },
  influenza_within_host_teiv: {
    model: [
      'The infection ends only because target cells run out: there is no regeneration and no immune response.',
      'Newly infected cells pass through an eclipse phase (I1) before producing virus.',
    ],
    simplified: [
      'Sources disagree on the units and values of the parameters; check them against Baccam et al. (2006) before use.',
    ],
  },
  hcv_neumann_interferon: {
    model: [
      'Interferon can block virus production (eta) and new infections (eps); the paper found that it mainly blocks production.',
      'Therapy takes effect after a short delay tau_lag and then has constant efficacy.',
      'Target cells are produced at a constant rate; there is no immune response.',
    ],
  },
  hiv_ctl_nowak_bangham: {
    model: [
      'Cytotoxic T cells kill infected cells and multiply in proportion to both infected cells and existing CTLs.',
      'Target cells are produced at a constant rate, and infected cells produce virus at a constant rate.',
      'An illustrative theory model: the values are not estimates.',
    ],
  },
};
