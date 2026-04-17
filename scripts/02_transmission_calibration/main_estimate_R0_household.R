# ==================================================================================
# ==================================================================================
# Calibrate transmission parameters for one or more pathogens
# ==================================================================================
#
# Loads pre-generated household networks, defines pathogen-specific calibration
# targets and epidemiological parameters, and estimates transmission parameters
# that reproduce a target household reproduction number in the age-structured
# individual-based model (IBM).
#
# ==================================================================================
# ==================================================================================


# ----------------------------------------------------------------------------------
# Extract command-line arguments
# ----------------------------------------------------------------------------------

#args <- commandArgs(trailingOnly = TRUE)

# working directory
#path_out = args[1]
#cat(", path_out=", path_out) # concatenate and print

# number of cores to run in parallel
#n_cores = as.numeric(args[3]) 
#cat(", n_cores=", n_cores) # concatenate and print

# household network structure the simulation should generate or load ("Synth" or "ERGM")
#network_type = as.character(args[4]) 
#cat(", network_type=", network_type)

# size of each household network, i.e. the number of individuals (nodes) per simulated network
#n_individuals = as.numeric(args[5])
#cat(", n_individuals=", n_individuals)

# number of separate household networks of size n_individuals are generated
#n_networks = as.numeric(args[6])
#cat(", n_networks=", n_networks)

# names of the pathogens
#pathogen_1 <- as.character(args[7])
#cat(", pathogen_1=", pathogen_1)
#pathogen_2 <- as.character(args[8])
#cat(", pathogen_2=", pathogen_2)
#pathogen <- c(pathogen_1, pathogen_2)

# household reproduction number (R*)
#R_target_1 <- as.numeric(args[13])
#cat(", R_target_1=", R_target_1)
#R_target_2 <- as.numeric(args[14])
#cat(", R_target_2=", R_target_2)
#R_target <- c(R_target_1, R_target_2)

# ratio between the per-contact transmission probabilities within households (qh) and in the global population (qg)
#household_to_global_transmission_ratio= as.numeric(args[15])
#cat(", household_to_global_transmission_ratio=", household_to_global_transmission_ratio)

# fraction of infections that develop symptoms
#symptomatic_fraction_1 <- as.numeric(args[16])
#cat(", symptomatic_fraction_1=", symptomatic_fraction_1)
#symptomatic_fraction_2 <- as.numeric(args[17])
#cat(", symptomatic_fraction_2=", symptomatic_fraction_2)
#symptomatic_fraction <- c(symptomatic_fraction_1, symptomatic_fraction_2)

# relative infectiousness of asymptomatic infections compared to symptomatic ones
#asymptomatic_relative_infectiousness_1 <- as.numeric(args[18])
#cat(", asymptomatic_relative_infectiousness_1=", asymptomatic_relative_infectiousness_1)
#asymptomatic_relative_infectiousness_2 <- as.numeric(args[19])
#cat(", asymptomatic_relative_infectiousness_2=", asymptomatic_relative_infectiousness_2)
#asymptomatic_relative_infectiousness <- c(asymptomatic_relative_infectiousness_1, asymptomatic_relative_infectiousness_2)

# parameter multiplying the household contact rate after home isolation
#quarantine_probability_1 <- as.numeric(args[29])
#cat(", quarantine_probability_1=", quarantine_probability_1)
#quarantine_probability_2 <- as.numeric(args[30])
#cat(", quarantine_probability_2=", quarantine_probability_2)
#quarantine_probability <- c(quarantine_probability_1, quarantine_probability_2)

# parameter multiplying the household contact rate after home isolation
#quarantine_contact_reduction <- as.numeric(args[31])
#cat(", quarantine_contact_reduction=", quarantine_contact_reduction)
#quarantine_contact_reduction <- rep(quarantine_contact_reduction, 2)

# ----------------------------------------------------------------------------------
# Define testing scenario
# ----------------------------------------------------------------------------------

# This block hard-codes a local testing configuration for development and
# debugging. It can be replaced by the command-line argument block above when
# running the full workflow in batch mode.

# household network structure the simulation should generate or load ("Synth" or "ERGM")
network_type = "Synth"

# size of each household network, i.e. the number of individuals (nodes) per simulated network
n_individuals = 100

# number of separate household networks of size n_individuals are generated
n_networks = 2

# household reproduction number (R*)
R_target = c(1.5, 1.5)

# ratio between the per-contact transmission probabilities within households (qh) and in the global population (qg)
household_to_global_transmission_ratio = 8.27      

# fraction of infections that develop symptoms
symptomatic_fraction = c(0.69, 0.67)

# relative infectiousness of asymptomatic infections compared to symptomatic ones
asymptomatic_relative_infectiousness = c(0.5, 0.33)

# names of the pathogens
pathogen = c("COVID-19", "FLU-A")

# parameter multiplying the household contact rate after home isolation
quarantine_contact_reduction = c(1,1)

# parameter multiplying the household contact rate after home isolation
quarantine_probability =  c(0.3,0.3)


# ----------------------------------------------------------------------------------
# Define file paths
# ----------------------------------------------------------------------------------

# Declare script location to ensure {here} resolves paths relative to project root
here::i_am("scripts/02_transmission_calibration/main_estimate_R0_household.R")

# Path to the calibration helper function
function_path <- here(
  "scripts",
  "02_transmission_calibration",
  "functions_estimate_R0_household.R"
)

# Path to the processed household network file for the synthetic network setting
network_input_path <- here(
  "data",
  "processed",
  paste0(
    "HH_Networks_nIndividuals",
    n_individuals,
    "_nNetworks",
    n_networks,
    ".RData"
  )
)

# Directory in which calibrated transmission parameters will be saved
output_dir <- here("data", "processed")


# ----------------------------------------------------------------------------------
# Load packages and calibration function
# ----------------------------------------------------------------------------------

# Load package needed for network objects
library("network")
library(here)

source(function_path)
# ----------------------------------------------------------------------------------
# Define age structure and contact structure
# ----------------------------------------------------------------------------------

# Age groups used throughout the age-structured transmission model
age_levels <- c("0_12", "13_18", "19_65", "66_plus")

# Same raw contact matrix as in the simulation script
contact_matrix_raw <- matrix(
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

# Rescale so calibration matches the simulation logic:
# in the simulation, the global contact rate is scaled by lambda.g
# and distributed across ages according to the relative row sums.
global_contact_matrix <- contact_matrix_raw / mean(rowSums(contact_matrix_raw))

# contact_matrix <- read.csv(
#   here("data", "raw", "social_contact_matrix.csv")
# )


# ----------------------------------------------------------------------------------
# Load household networks and calibrate transmission parameters
# ----------------------------------------------------------------------------------

# Loop over pathogens and calibrate transmission parameters separately for
# each pathogen-specific parameter set
for (p in seq_along(pathogen)) {
  
  if (network_type == "ERGM") {
    # Load pre-generated ERGM household networks
    load("sim_basis_complete_n_1000.RData")
    HH_networks <- HH_sim
    
    # Construct output file name for ERGM-based calibration results
    name.tp <- paste(
      "TP_Synth_nIndividuals", n_individuals,
      "_nNetworks", n_networks,
      "_R", R_target[p],
      "_ratioqhqg", household_to_global_transmission_ratio,
      "_symptomatic_fraction", symptomatic_fraction[p],
      "_asymptomatic_relative_infectiousness", asymptomatic_relative_infectiousness[p],
      "_pathogen", pathogen[p],
      "_cdec", quarantine_contact_reduction[p],
      "_comp", quarantine_probability[p],
      ".RData",
      sep = ""
    )
  }
  
  if (network_type == "Synth") {
    # Load pre-generated synthetic household networks
    load(network_input_path)
    
    # Construct output file name for synthetic-network calibration results
    name.tp <- paste(
      "TP_Synth_nIndividuals", n_individuals,
      "_nNetworks", n_networks,
      "_R", R_target[p],
      "_ratioqhqg", household_to_global_transmission_ratio,
      "_symptomatic_fraction", symptomatic_fraction[p],
      "_asymptomatic_relative_infectiousness", asymptomatic_relative_infectiousness[p],
      "_pathogen", pathogen[p],
      "_cdec", quarantine_contact_reduction[p],
      "_comp", quarantine_probability[p],
      ".RData",
      sep = ""
    )
  }
  
  # --------------------------------------------------------------------------
  # Define calibration parameters
  # --------------------------------------------------------------------------
  
  # Average daily contact rates used to relate household and global mixing
  # These values are based on Mossong et al. (2008) for Belgium
  lambda_h <- 3.34
  lambda_g <- 8.29
  
  # Effective scaling between household and global transmission
  household_to_global_scaling <-
    lambda_h / lambda_g * household_to_global_transmission_ratio
  
  # Pathogen-specific calibration target and tolerance
  r_target_current <- R_target[p]
  tolerance <- 0.01 * R_target[p]
  
  # Number of household-network draws averaged per candidate transmission value
  n_simulations <- 1
  
  # Number of simulations used when estimating the calibration objective
  estimate_n_sim <- 1
  
  
  # --------------------------------------------------------------------------
  # Calibrate transmission parameters
  # --------------------------------------------------------------------------
  
  # Set seed for reproducibility of the calibration procedure
  n_seed <- 2591991
  set.seed(n_seed)
  
  transmission_parameters <- calibrate_r0_household(
    household_to_global_scaling = household_to_global_scaling,
    tolerance = tolerance,
    R_target = r_target_current,
    hh_networks = HH_networks,
    n_sim_network = n_simulations,
    estimate_n_sim = estimate_n_sim,
    probability_asymptomatic = 1 - symptomatic_fraction[p],
    asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness[p],
    lambda_g = lambda_g,
    pathogen = pathogen[p],
    quarantine_contact_reduction = quarantine_contact_reduction[p],
    quarantine_probability = quarantine_probability[p],
    age_levels = age_levels,
    global_contact_matrix = global_contact_matrix
  )
  
  
  # --------------------------------------------------------------------------
  # Extract and save calibrated transmission parameters
  # --------------------------------------------------------------------------
  
  # Extract calibrated household and global transmission parameters
  inf.path.h <- transmission_parameters$beta.h
  inf.path.g <- transmission_parameters$q_g
  
  # Save calibrated transmission parameters for downstream simulation scripts
  save(
    inf.path.h,
    inf.path.g,
    file = file.path(output_dir, name.tp)
  )
}
