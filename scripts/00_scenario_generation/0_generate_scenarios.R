# ================================================================================== #
# ================================================================================== #
# Generate scenario table for experiments in the age-structured two-pathogen IBM     #
# ================================================================================== #
#                                                                                    #
# Defines a set of baseline simulation parameters and then creates scenario-specific #
# parameter grids by overriding selected values. The resulting scenario combinations #
# are assembled into a single data frame and exported as a CSV file for downstream   # 
# simulation runs.                                                                   # 
#                                                                                    #
# ================================================================================== #
# ================================================================================== #


# ---------------------------------------------------------------------------------- #
# Load packages                                                                      #
# ---------------------------------------------------------------------------------- #

library(here)
library(dplyr)
library(readr)

here::i_am("scripts/00_scenario_generation/0_generate_scenarios.R")
library(here)

# ---------------------------------------------------------------------------------- #
# Base parameters                                                                    #
# ---------------------------------------------------------------------------------- #

# These parameters match the argument names passed to the simulation script.
base_params <- list(
  n_cores = 1,  
  network_type = "Synth",                        # household network structure the simulation should generate or load ("Synth" or "ERGM")
  n_individuals = 2500,                          # size of each household network, i.e. the number of individuals (nodes) per simulated network
  n_networks = 100,                              # number of separate household networks of size n_individuals are generated
  pathogen_1 = "COVID-19",                       # name of the first pathogen simulated
  pathogen_2 = "FLU-A",                          # name of the second pathogen simulated
  n_initial_seeds_1 = 20,                        # number of initial infections (seeds) introduced for pathogen 1 at the start of the simulation
  n_initial_seeds_2 = 20,                        # number of initial infections (seeds) introduced for pathogen 2 at the start of the simulation
  seed_time_2 = 60,                              # time (in simulation days) when pathogen 2 is introduced into the population
  t_max = 365,                                   # maximum simulation time (in days)
  additional_seed_time = 10000,                  # time (in simulation days) when additional seeding of infections occurs after the initial seeds
  R_target_1 = 1.5,                              # household reproduction number (R*) for pathogen 1
  R_target_2 = 1.5,                              # household reproduction number (R*) for pathogen 2
  household_to_global_transmission_ratio = 8.27, # ratio between the per-contact transmission probabilities within households (qh) and in the global population (qg)
  symptomatic_fraction_1 = 0.69,                 # fraction of infections that develop symptoms for pathogen 1
  symptomatic_fraction_2 = 0.67,                 # fraction of infections that develop symptoms for pathogen 2
  asymptomatic_relative_infectiousness_1 = 0.5,  # relative infectiousness of asymptomatic infections compared to symptomatic ones for pathogen 1
  asymptomatic_relative_infectiousness_2 = 0.33, # relative infectiousness of asymptomatic infections compared to symptomatic ones for pathogen 2
  short_term_interaction_1 = 0,                  # short-term interaction parameter: effect of being infectious with pathogen 1 on susceptibility to pathogen 2
  short_term_interaction_2 = 0,                  # short-term interaction parameter: effect of being infectious with pathogen 2 on susceptibility to pathogen 1
  long_term_interaction_1 = 1,                   # long-term interaction parameter: effect of being infectious with pathogen 1 on susceptibility to pathogen 2
  long_term_interaction_2 = 1,                   # long-term interaction parameter: effect of being infectious with pathogen 2 on susceptibility to pathogen 1
  interaction_duration = 10,                     # maximum duration (in simulation days) during which long-term interaction is applied
  interaction_waning_type = 0,                   # ID for different type of waning of immunity (0: constant scaling, 1: linear waning to baseline, 2: partial protection then linear waning, 3: declining facilitation, 4: faster declining facilitation)
  allow_reinfection = 0,                         # indicator controlling whether an individual who has recovered can become infected again with the same pathogen: 0 (no reinfection possible) or 1 (reinfection allowed)
  global_contact_scaling = 1,                    # proportionate reduction in global contacts relative to baseline mixing
  quarantine_probability_1 = 0.3,                # probability that a symptomatic infected individual goes into home isolation for pathogen 1
  quarantine_probability_2 = 0.3,                # probability that a symptomatic infected individual goes into home isolation for pathogen 2
  quarantine_contact_reduction = 1,              # parameter multiplying the household contact rate after home isolation
  vaccination_coverage_1 = 0,                    # target proportion of the population that should be vaccinated against pathogen 1
  vaccination_coverage_2 = 0,                    # target proportion of the population that should be vaccinated against pathogen 2
  vaccination_start_time_1 = 0,                  # start day (in simulation time) when vaccination campaigns begin for pathogen 1
  vaccination_start_time_2 = 0,                  # start day (in simulation time) when vaccination campaigns begin for pathogen 2
  vaccination_same_recipients = TRUE             # indicator that decides whether vaccination against the two pathogens is given to the same individuals or to separate groups
)



# ---------------------------------------------------------------------------------- #
# Helper functions                                                                   #
# ---------------------------------------------------------------------------------- #


# Generate a full scenario parameter grid from base parameters
#
# This function takes a set of scenario-specific parameter overrides and
# combines them with the global `base_params`. It then creates a full
# factorial design (all combinations) of the resulting parameter set and
# attaches a scenario label.
#
# @param scenario_mod A named list of parameters that override `base_params`.
#   Values can be scalars or vectors (for grid expansion).
# @param scenario_name A string identifying the scenario (e.g. "VACC_sametime").
#
# @return A data frame containing all parameter combinations for the scenario,
#   with a `scenario` column prepended.
generate_scenario_df <- function(scenario_mod, scenario_name) {
  
  # Start from the global base parameter set
  current_params <- base_params
  
  # Override base parameters with scenario-specific values
  for (param_name in names(scenario_mod)) {
    current_params[[param_name]] <- scenario_mod[[param_name]]
  }
  
  # Create full factorial combinations of all parameters
  # Each vector-valued parameter expands into all possible combinations
  df <- do.call(expand.grid, c(current_params, stringsAsFactors = FALSE))
  
  # Add scenario identifier to track origin of each row
  df$scenario <- scenario_name
  
  # Reorder columns: scenario first, then parameters in base_params order
  df %>% dplyr::select(scenario, dplyr::all_of(names(base_params)))
}


# This function appends a unique identifier (`id`) to each row of a
# scenario data frame. The ID is constructed by combining the scenario
# name with the row number (e.g. "VACC_1", "VACC_2"). It also ensures
# that `scenario` and `id` are the leading columns.
#
# @param df A data frame containing a `scenario` column.
#
# @return The input data frame with an added `id` column and reordered
#   columns (`scenario`, `id`, then remaining variables).
add_scenario_id <- function(df) {
  
  df %>%
    dplyr::mutate(
      id = paste0(scenario, "_", dplyr::row_number())
    ) %>%
    dplyr::relocate(scenario, id)
}

# ---------------------------------------------------------------------------------- #
# Scenario Creation                                                                  #
# ---------------------------------------------------------------------------------- #

# Scenario: simultaneous vaccination timing 
vacc_sametime <- list(
  short_term_interaction_1 = 0,
  short_term_interaction_2 = 0,
  vaccination_coverage_1 = c(0, 0.20, 0.40, 0.60, 0.80),
  vaccination_coverage_2 = c(0, 0.20, 0.40, 0.60, 0.80),
  vaccination_start_time_1 = c(-90, -75, -60, -45, -30, -15, 0, 15, 30, 45, 60, 75, 90), 
  vaccination_start_time_2 = c(-90, -75, -60, -45, -30, -15, 0, 15, 30, 45, 60, 75, 90))

vacc_sametime_df <- generate_scenario_df(vacc_sametime, "vacc_sametime") %>% 
  dplyr::filter(
    vaccination_start_time_1 == vaccination_start_time_2,
    vaccination_coverage_1 == vaccination_coverage_2
  ) %>% 
  dplyr::group_by(vaccination_coverage_1) %>% 
  dplyr::filter(
    !(vaccination_coverage_1 == 0 &
        vaccination_start_time_1 != min(vaccination_start_time_1))
  ) %>% 
  dplyr::ungroup() %>% 
  add_scenario_id()



# Scenario: different vaccination timing 
vacc_difftime <- list(
  short_term_interaction_1 = 0,
  short_term_interaction_2 = 0,
  vaccination_coverage_1 = c(0, 0.20, 0.40, 0.60, 0.80),
  vaccination_coverage_2 = c(0, 0.20, 0.40, 0.60, 0.80),
  vaccination_start_time_1 = c(-90, -75, -60, -45, -30, -15, 0, 15, 30),
  vaccination_start_time_2 = 30
)

vacc_difftime_df <- generate_scenario_df(vacc_difftime, "VACC_difftime") %>% 
  dplyr::filter(vaccination_coverage_1 == vaccination_coverage_2) %>% 
  dplyr::group_by(vaccination_coverage_1) %>% 
  dplyr::filter(
    !(vaccination_coverage_1 == 0 &
        vaccination_start_time_1 != min(vaccination_start_time_1))
  ) %>% 
  dplyr::ungroup() %>% 
  add_scenario_id()



# ---------------------------------------------------------------------------------- #
# Combine Scenarios                                                                  #
# ---------------------------------------------------------------------------------- #

all_scenarios_df <- dplyr::bind_rows(
  vacc_sametime_df,
  vacc_difftime_df
)

# ---------------------------------------------------------------------------------- #
# Export Scenarios                                                                   #
# ---------------------------------------------------------------------------------- #

output_file <- here::here("data", "processed", "scenarios.csv")
readr::write_csv(all_scenarios_df, output_file)
