# ==================================================================================
# ==================================================================================
# Generate synthetic household networks with age structure
# ==================================================================================
#
# Constructs synthetic household contact networks for the age-structured
# individual-based model (IBM). The script loads processed household
# composition data, generates household networks using the predefined
# generation function, and saves the resulting network objects for use
# in downstream simulations.
#
# ==================================================================================
# ==================================================================================


# ----------------------------------------------------------------------------------
# Define file paths
# ----------------------------------------------------------------------------------

# Declare script location to ensure {here} resolves paths relative to project root
here::i_am("scripts/01_population_generation/02_generate_household_networks.R")

# Path to processed household composition data (input)
input_path <- here("data", "processed", "household_composition.RData")

# Path to save generated household networks (output directory + dynamic filename)
output_dir <- here("data", "processed")

# ----------------------------------------------------------------------------------
# Load packages
# ----------------------------------------------------------------------------------

library(dplyr)
library(network)
library(here)
  
# ----------------------------------------------------------------------------------
# Load household network generation function
# ----------------------------------------------------------------------------------

# Source the function that generates synthetic household networks with
# age structure. Keeping this logic separate improves modularity and reuse.
source(
  here("scripts", "01_population_generation", "02_function_create_synth_netw_age.R")
)

# ----------------------------------------------------------------------------------
# Load processed household composition data
# ----------------------------------------------------------------------------------

# Load cleaned household composition data used to sample household structures
load(here("data", "processed", "household_composition.RData"))

# ----------------------------------------------------------------------------------
# Define model parameters
# ----------------------------------------------------------------------------------

# Number of individuals (nodes) in each generated network
n_individuals <- 100

# Number of independent household networks to generate
n_networks <- 2

# Maximum supported household size
# Larger household types are excluded before sampling
max_hh_size <- 7

# Set random seed for reproducibility
set.seed(250991)


# ----------------------------------------------------------------------------------
# Generate household networks
# ----------------------------------------------------------------------------------

# Generate synthetic household networks by sampling empirical household
# compositions until the target population size is reached
HH_networks <- create_synth_netw_age(
  n_individuals = n_individuals,
  n_networks = n_networks,
  hh_composition = household_composition,
  max_hh_size = max_hh_size
)

# ----------------------------------------------------------------------------------
# Save generated networks
# ----------------------------------------------------------------------------------

# Create informative file name including network size and number of networks
file_name <- paste0(
  "HH_Networks_nIndividuals",
  n_individuals,
  "_nNetworks",
  n_networks,
  ".RData"
)

# Save generated networks for downstream simulation and analysis
save(
  HH_networks,
  file = here("data", "processed", file_name)
)
