# ================================================================================== #
# ================================================================================== #
# Process household composition data for the age-structured IBM                      #
# ================================================================================== #
#                                                                                    #
# Reads raw household composition data by age group from an Excel file,              #
# performs cleaning and validation steps, and exports a processed dataset            #
# for use in the age-structured individual-based model (IBM).                        #
#                                                                                    #
# ================================================================================== #
# ================================================================================== #

# ---------------------------------------------------------------------------------- #
# Load packages                                                                      #
# ---------------------------------------------------------------------------------- #

library(readxl)
library(dplyr)
library(here)


# ---------------------------------------------------------------------------------- #
# Define file paths                                                                  #
# ---------------------------------------------------------------------------------- #

# Declare script location to ensure {here} resolves paths relative to project root
here::i_am("scripts/01_population_generation/01_process_household_composition.R")

# Path to raw household composition data (Excel input)
input_path <- here("data", "raw", "Huishoudens-leeftijd 1-1-2025V2.xlsx")

# Path to save processed dataset (RData for efficient loading)
output_path <- here("data", "processed", "household_composition.RData")

# ---------------------------------------------------------------------------------- #
# Read raw data                                                                      #
# ---------------------------------------------------------------------------------- #

# Import household composition data from Excel
# Column names are kept as-is and cleaned in the next step
household_composition <- readxl::read_excel(input_path)

# ---------------------------------------------------------------------------------- #
# Rename variables to analysis-friendly names                                        #
# ---------------------------------------------------------------------------------- #

# Convert original (Dutch) column names to clear, snake_case variable names
# This improves readability and consistency across the project
household_composition <- household_composition %>%
  dplyr::rename(
    household_size = Huishoudgrootte,
    n_age_0_12     = `Aantal personen tussen 0-12 jaar`,
    n_age_13_18    = `Aantal personen tussen 13-18 jaar`,
    n_age_19_65    = `Aantal personen tussen 19-65 jaar`,
    n_age_66_plus  = `Aantal personen 66+ jaar`,
    n_households   = `Aantal huishoudens`
  )

# ---------------------------------------------------------------------------------- #
# Clean and coerce variables                                                         # 
# ---------------------------------------------------------------------------------- #

# Remove unsupported household size category ("10+")
# The IBM requires fixed household sizes, so open-ended categories are excluded

# Convert variables to appropriate numeric types to ensure consistent downstream use
household_composition <- household_composition %>%
  dplyr::filter(household_size != "10+") %>%
  dplyr::mutate(
    household_size = as.integer(household_size),
    n_households   = as.numeric(n_households)
  )

# ---------------------------------------------------------------------------------- #
# Validate internal consistency                                                      #
# ---------------------------------------------------------------------------------- #

# Check that household size equals the sum of individuals across age groups
# This ensures that the data were read and transformed correctly
stopifnot(
  all(
    household_composition$household_size ==
      household_composition$n_age_0_12 +
      household_composition$n_age_13_18 +
      household_composition$n_age_19_65 +
      household_composition$n_age_66_plus
  )
)

# ---------------------------------------------------------------------------------- #
# Save processed dataset                                                             #
# ---------------------------------------------------------------------------------- #

# Save cleaned and validated dataset as an RData object
# This format allows fast loading in simulation and analysis scripts
save(household_composition, file = output_path)

