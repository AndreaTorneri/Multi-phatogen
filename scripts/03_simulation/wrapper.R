# ==================================================================================
# wrapper.R — Per-scenario VSC workflow
# ==================================================================================
#
# Called by simulation.slurm for each SLURM array job. For the scenario assigned
# to this job, it:
#   1. Parses the scenario parameters
#   2. Generates the household network if not yet present
#   3. Runs transmission parameter calibration if not yet present
#   4. Runs the simulation
# Results are copied from VSC_SCRATCH to VSC_DATA by simulation.slurm after this script exits.
#
# Expects: environment variable 'scenario' set by SLURM (a CSV row from scenarios.csv)
#          household_composition.RData already present in data_dir (one-time setup)
# ==================================================================================

# ----------------------------------------------------------------------------------
# 1. Parse scenario
# ----------------------------------------------------------------------------------

scenario_string <- Sys.getenv("scenario")
if (nchar(scenario_string) == 0) {
  stop("Environment variable 'scenario' not set. wrapper.R must be run via SLURM.")
}

scenario_values <- strsplit(scenario_string, ",")[[1]]

out_dir_name <- scenario_values[2]
data_dir     <- file.path(Sys.getenv("VSC_SCRATCH"), "MultiPath")
out          <- file.path(data_dir, out_dir_name)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cat("Output Dir =", out, "\n")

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

cat("scenario=", out_dir_name, "\n")
cat("network_type=", network_type, "\n")
cat("n_individuals=", n_individuals, "\n")
cat("n_networks=", n_networks, "\n")

# ----------------------------------------------------------------------------------
# 2. Generate household network if not present
# ----------------------------------------------------------------------------------

hh_file <- file.path(
  data_dir,
  paste0("HH_Networks_nIndividuals", n_individuals, "_nNetworks", n_networks, ".RData")
)

if (!file.exists(hh_file)) {
  cat("Household network not found. Generating:", hh_file, "\n")

  library(dplyr)
  library(network)

  source("02_function_create_synth_netw_age.R")
  load("household_composition.RData")

  set.seed(250991)
  HH_networks <- create_synth_netw_age(
    n_individuals  = n_individuals,
    n_networks     = n_networks,
    hh_composition = household_composition,
    max_hh_size    = 7
  )

  save(HH_networks, file = hh_file)
  cat("Household network saved.\n")
} else {
  cat("Household network already exists. Skipping generation.\n")
}

# ----------------------------------------------------------------------------------
# 3. Run transmission parameter calibration for any missing TP files
# ----------------------------------------------------------------------------------

library(network)

source("functions_estimate_R0_household.R")

age_levels <- c("0_12", "13_18", "19_65", "66_plus")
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
global_contact_matrix <- contact_matrix_raw / mean(rowSums(contact_matrix_raw))

lambda_h <- 3.34
lambda_g <- 8.29
household_to_global_scaling <- lambda_h / lambda_g * household_to_global_transmission_ratio

for (p in seq_along(pathogen)) {

  pathogen.TP <- pathogen[p]
  if (pathogen[p] %in% c("DELTA", "OMICRON")) pathogen.TP <- "COVID-19"
  if (pathogen[p] %in% c("XP", "XA"))         pathogen.TP <- "XS"

  tp_file <- file.path(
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

  if (!file.exists(tp_file)) {
    cat("TP file not found for pathogen", pathogen[p], ". Running calibration.\n")

    load(hh_file)

    set.seed(2591991)
    transmission_parameters <- calibrate_r0_household(
      household_to_global_scaling      = household_to_global_scaling,
      tolerance                        = 0.01 * R[p],
      R_target                         = R[p],
      hh_networks                      = HH_networks,
      n_sim_network                    = 1,
      estimate_n_sim                   = 1,
      probability_asymptomatic         = 1 - symptomatic_fraction[p],
      asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness[p],
      lambda_g                         = lambda_g,
      pathogen                         = pathogen.TP,
      quarantine_contact_reduction     = quarantine_contact_reduction,
      quarantine_probability           = quarantine_probability[p],
      age_levels                       = age_levels,
      global_contact_matrix            = global_contact_matrix
    )

    inf.path.h <- transmission_parameters$beta.h
    inf.path.g <- transmission_parameters$q_g

    save(inf.path.h, inf.path.g, file = tp_file)
    cat("TP file saved:", tp_file, "\n")
  } else {
    cat("TP file already exists for pathogen", pathogen[p], ". Skipping calibration.\n")
  }
}

# ----------------------------------------------------------------------------------
# 4. Run simulation
# ----------------------------------------------------------------------------------

cat("Starting simulation for scenario:", out_dir_name, "\n")
source("main.simulation.R")
cat("Simulation complete.\n")
