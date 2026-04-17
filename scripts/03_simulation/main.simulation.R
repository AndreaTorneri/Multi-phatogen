# ==================================================================================
# ==================================================================================
#
# ==================================================================================
# ==================================================================================

################################################
### Execution mode detection                 ###
################################################

# VSC mode:   the 'scenario' environment variable is set by SLURM.
#             All parameters are parsed from it; paths are flat under VSC_SCRATCH.
# Local mode: 'scenario' is absent; hard-coded parameter values are used;
#             paths follow the project subfolder structure via here().

scenario_string <- Sys.getenv("scenario")
vsc_mode <- nchar(scenario_string) > 0

if (vsc_mode) {
  scenario_values <- strsplit(scenario_string, ",")[[1]]
  out_dir_name <- scenario_values[2]
  data_dir     <- file.path(Sys.getenv("VSC_SCRATCH"), "MultiPath")
  out          <- file.path(data_dir, out_dir_name)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  cat("Output Dir =", out, "\n")
} else {
  library(here)
  here::i_am("scripts/03_simulation/main.simulation.R")
  data_dir     <- here("data", "processed")
  out_dir_name <- "local_test"
  out          <- here("results", out_dir_name)
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
}

################################################
### Parameters                               ###
################################################

if (vsc_mode) {

  # --- VSC: read every parameter from the scenario CSV row ---
  network_type                           <- as.character(scenario_values[4])
  n_individuals                          <- as.numeric(scenario_values[5])
  n_networks                             <- as.numeric(scenario_values[6])
  pathogen                               <- as.character(c(scenario_values[7], scenario_values[8]))
  n_initial_seeds                        <- as.numeric(c(scenario_values[9], scenario_values[10]))
  seed_time_2                            <- as.numeric(scenario_values[11])
  t_max                                  <- as.numeric(scenario_values[12])
  additional_seed_time                   <- as.numeric(scenario_values[13])
  R                                      <- as.numeric(c(scenario_values[14], scenario_values[15]))
  household_to_global_transmission_ratio <- as.numeric(scenario_values[16])
  symptomatic_fraction                   <- as.numeric(c(scenario_values[17], scenario_values[18]))
  asymptomatic_relative_infectiousness   <- as.numeric(c(scenario_values[19], scenario_values[20]))
  short_term_interaction                 <- as.numeric(c(scenario_values[21], scenario_values[22]))
  long_term_interaction                  <- as.numeric(c(scenario_values[23], scenario_values[24]))
  interaction_duration                   <- as.numeric(scenario_values[25])
  interaction_waning_type                <- as.numeric(scenario_values[26])
  allow_reinfection                      <- as.numeric(scenario_values[27])
  decrease.global_contact_scaling        <- as.numeric(scenario_values[28])
  quarantine_probability                 <- as.numeric(c(scenario_values[29], scenario_values[30]))
  quarantine_contact_reduction           <- as.numeric(scenario_values[31])
  vaccination_coverage                   <- as.numeric(c(scenario_values[32], scenario_values[33]))
  vaccination_start_time                 <- as.numeric(c(scenario_values[34], scenario_values[35]))
  vaccination_same_recipients            <- as.logical(scenario_values[36])

  cat("network_type=", network_type, "\n")
  cat("n_individuals=", n_individuals, "\n")
  cat("n_networks=", n_networks, "\n")

} else {

  # --- Local: hard-coded test values ---
  network_type                           <- "Synth"
  n_individuals                          <- 100
  n_networks                             <- 2
  pathogen                               <- c("COVID-19", "FLU-A")
  n_initial_seeds                        <- c(20, 20)
  seed_time_2                            <- 60
  t_max                                  <- 365
  additional_seed_time                   <- 100000
  R                                      <- c(1.5, 1.5)
  household_to_global_transmission_ratio <- 8.27
  symptomatic_fraction                   <- c(0.69, 0.67)
  asymptomatic_relative_infectiousness   <- c(0.5, 0.33)
  short_term_interaction                 <- c(0, 0)
  long_term_interaction                  <- c(1, 1)
  interaction_duration                   <- 10
  interaction_waning_type                <- 0
  allow_reinfection                      <- 0
  decrease.global_contact_scaling        <- 1
  quarantine_probability                 <- c(0.3, 0.3)
  quarantine_contact_reduction           <- 1
  vaccination_coverage                   <- c(0.2, 0.2)
  vaccination_start_time                 <- c(0, 30)
  vaccination_same_recipients            <- TRUE

}

 #################################
### Load necessary R-packages ###
#################################

library(ergm)
library(RGeode)
library(dplyr)
library(tidyverse)
library(data.table)

# relative age weights used to select vaccination recipients
# historical Belgian booster profile, used only as weights
# from https://www.coronaviruscovid19.be/coronavirus-vaccinatie (14/4/2026)
vaccination_age_weights <- c(
  "0_12"    = 0.00,
  "13_18"   = 0.35,
  "19_65"   = 1.00,
  "66_plus" = 1.08
)

#################################################
### Load household networks and               ###
### pathogen-specific transmission parameters ###
#################################################

# -------------------------------------------------------------- #
# Two types of household networks can be loaded:                 #
# * ERGM (data-driven)                                           #
# * Synthetic (household size representative but random mixing)  #
# -------------------------------------------------------------- #

if(network_type == "ERGM"){
  # load the corresponding network
  load(file.path(data_dir, "sim_basis_complete_n_1000.RData"))
  HH_networks <- HH_sim
  # load and store transmission parameters for each pathogen
  transmission_within_household <- transmission_global <- NULL
  for(p in 1:length(pathogen)){
    name.s <- file.path(
      data_dir,
      paste0(
        "TransParam_ERGMNetworks_nIndividuals", n_individuals,
        "_nNetwork", n_networks,
        "_R", R[p],
        "_ratioqhqg", household_to_global_transmission_ratio,
        "_symptomatic_fraction", symptomatic_fraction[1],
        "_asymptomatic_relative_infectiousness", asymptomatic_relative_infectiousness[p],
        ".RData"
      )
    )
    load(name.s)
    transmission_within_household[p] <- inf.path.h
    transmission_global[p] <- inf.path.g
  }
}

if(network_type == "Synth"){
  # load the corresponding network
  name.n <- file.path(
    data_dir,
    paste0("HH_Networks_nIndividuals", n_individuals, "_nNetworks", n_networks, ".RData")
  )
  load(name.n)
  # load and store transmission parameters for each pathogen
  transmission_within_household <- transmission_global <- NULL
  for(p in 1:length(pathogen)){
    pathogen.TP <- pathogen[p]
    if(pathogen[p] == "DELTA" | pathogen[p] == "OMICRON"){pathogen.TP <- "COVID-19"}
    if(pathogen[p] == "XP" | pathogen[p] == "XA"){pathogen.TP <- "XS"}
    name.s <- file.path(
      data_dir,
      paste0(
        "TP_Synth_nIndividuals", n_individuals,
        "_nNetworks", n_networks,
        "_R", R[p],
        "_ratioqhqg", household_to_global_transmission_ratio,
        "_symptomatic_fraction", symptomatic_fraction[p],
        "_asymptomatic_relative_infectiousness", asymptomatic_relative_infectiousness[p],
        "_pathogen", pathogen.TP,
        "_cdec", quarantine_contact_reduction,
        "_comp", quarantine_probability[p],
        ".RData"
      )
    )
    load(name.s)
    transmission_within_household[p] <- inf.path.h
    transmission_global[p] <- inf.path.g
  }
}

# Mean number of daily global contacts at baseline
global_contact_scaling <- 8.29 * decrease.global_contact_scaling

age_levels <- c("0_12", "13_18", "19_65", "66_plus")
contact_matrix <- matrix(
  c(
    4.0, 2.0, 1.5, 0.5,
    1.5, 5.0, 2.0, 0.5,
    1.0, 1.5, 4.5, 1.0,
    0.5, 0.5, 1.5, 3.0
  ),
  nrow = 4,
  byrow = TRUE,
  dimnames = list(age_levels, age_levels)
)

contact_matrix_global <- contact_matrix[age_levels, age_levels]

# Use the contact matrix only for relative age-specific contact activity
age_activity_raw <- rowSums(contact_matrix_global)
age_activity_rel <- age_activity_raw / mean(age_activity_raw)

# Preserve the overall global-contact scale from global_contact_scaling
global_contact_rate_by_age <- global_contact_scaling * age_activity_rel

# Conditional age-mixing probabilities for global contacts
global_contact_age_probabilities <- sweep(
  contact_matrix_global,
  1,
  rowSums(contact_matrix_global),
  "/"
)





#################################################
### Load functions, set simulation parameters ###
#################################################

if (vsc_mode) {
  source("functions.simulation.R")
} else {
  source(here::here("scripts", "03_simulation", "functions.simulation.R"))
}

n.sim <- 100
set.seed(1062021)

# Define the output file name
output_file <- file.path(out, paste0(out_dir_name, "_simulation_results.RData"))

###########################
### Prepare output file ###
###########################

epi.outbreak <- list()
epi.outbreak$parameters <- list(network_type = network_type, n_individuals = n_individuals, n_networks = n_networks, pathogen = pathogen, n_initial_seeds = n_initial_seeds, seed_time_2 = seed_time_2, 
                                t_max = t_max, additional_seed_time = additional_seed_time, R = R, household_to_global_transmission_ratio = household_to_global_transmission_ratio, symptomatic_fraction = symptomatic_fraction, asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness, short_term_interaction = short_term_interaction, 
                                long_term_interaction = long_term_interaction, interaction_duration = interaction_duration, interaction_waning_type = interaction_waning_type, 
                                allow_reinfection = allow_reinfection, decrease.global_contact_scaling = decrease.global_contact_scaling, quarantine_probability = quarantine_probability, 
                                quarantine_contact_reduction = quarantine_contact_reduction, vaccination_coverage = vaccination_coverage, vaccination_start_time = vaccination_start_time, 
                                vaccination_same_recipients = vaccination_same_recipients, vaccination_age_weights = vaccination_age_weights, contact_matrix = contact_matrix, 
                                global_contact_rate_by_age = global_contact_rate_by_age, global_contact_age_probabilities = global_contact_age_probabilities, vaccination_age_weights = vaccination_age_weights)

###################
### SIMULATIONS ###
###################

for(i in 1:n.sim){
  print(paste0("simulation ", i))
  # select a network at random
  temp.HH.netw <- HH_networks[[sample(1:length(HH_networks), 1)]]
  epi.outbreak[[i]] <- sim.multipathogen(household_network = temp.HH.netw,
                                         pathogen = pathogen, 
                                         n_initial_seeds = n_initial_seeds,
                                         seed_time_2 = seed_time_2,
                                         t_max = t_max,
                                         additional_seed_time = additional_seed_time,
                                         symptomatic_fraction = symptomatic_fraction,
                                         asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
                                         transmission_within_household = transmission_within_household,
                                         transmission_global = transmission_global,
                                         short_term_interaction = short_term_interaction,
                                         long_term_interaction = long_term_interaction,
                                         interaction_duration = interaction_duration,
                                         interaction_waning_type = interaction_waning_type,
                                         allow_reinfection = allow_reinfection,
                                         quarantine_probability = quarantine_probability,
                                         quarantine_contact_reduction = quarantine_contact_reduction,
                                         vaccination_coverage = vaccination_coverage,
                                         vaccination_start_time = vaccination_start_time,
                                         vaccination_same_recipients = vaccination_same_recipients,
                                         vaccination_age_weights = vaccination_age_weights,
                                         global_contact_rate_by_age = global_contact_rate_by_age, global_contact_age_probabilities = global_contact_age_probabilities)
  # Save results after each simulation to prevent data loss
  # This overwrites the file with the most current results
  save(epi.outbreak, file = output_file)
}

