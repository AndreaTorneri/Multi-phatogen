# ==================================================================================
# ==================================================================================
# Plot household age composition by household size
# ==================================================================================
#
# Loads processed household composition data and visualises the age structure
# of households across household sizes. The script computes the distribution
# of household sizes, derives the age composition within each size category,
# and combines both to produce a stacked bar plot for downstream reporting
# and manuscript preparation.
#
# ==================================================================================
# ==================================================================================

# ----------------------------------------------------------------------------------
# Load packages
# ----------------------------------------------------------------------------------


library(dplyr)
library(ggplot2)
library(here)
library(tidyr)

# ----------------------------------------------------------------------------------
# Define file paths
# ----------------------------------------------------------------------------------

# Declare script location to ensure {here} resolves paths relative to project root
here::i_am("scripts/01_population_generation/03_plot_household_size_age_density.R")

# Path to processed household composition data (input)
input_path <- here("data", "processed", "household_composition.RData")

# Path to save the figure (output)
output_path <- here("figures", "household_age_by_size.pdf")

# ----------------------------------------------------------------------------------
# Load processed household composition data
# ----------------------------------------------------------------------------------

# Load cleaned household composition data used for summarisation and plotting
load(input_path)


# ----------------------------------------------------------------------------------
# Compute household size distribution
# ----------------------------------------------------------------------------------

# Summarise the total number of households by household size and convert these
# counts into a relative distribution
household_size_density <- household_composition %>%
  dplyr::group_by(household_size) %>%
  dplyr::summarise(
    n_households = sum(n_households),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    density = n_households / sum(n_households)
  )


# ----------------------------------------------------------------------------------
# Compute age composition within household size
# ----------------------------------------------------------------------------------

# Reshape the household composition data to long format so that age groups
# can be summarised consistently across household sizes
household_age_long <- household_composition %>%
  tidyr::pivot_longer(
    cols = starts_with("n_age_"),
    names_to = "age_group",
    values_to = "n_in_household"
  ) %>%
  dplyr::mutate(
    # Convert household counts into numbers of individuals by age group
    individuals = n_in_household * n_households,
    
    # Recode age-group labels to plot-friendly values
    age_group = dplyr::recode(
      age_group,
      n_age_0_12 = "0-12",
      n_age_13_18 = "13-18",
      n_age_19_65 = "19-65",
      n_age_66_plus = "66+"
    )
  )

# Aggregate the number of individuals by household size and age group, then
# convert these counts to within-size proportions
household_age_comp <- household_age_long %>%
  dplyr::group_by(household_size, age_group) %>%
  dplyr::summarise(
    individuals = sum(individuals),
    .groups = "drop"
  ) %>%
  dplyr::group_by(household_size) %>%
  dplyr::mutate(
    prop = individuals / sum(individuals)
  ) %>%
  dplyr::ungroup()


# ----------------------------------------------------------------------------------
# Combine summaries for plotting
# ----------------------------------------------------------------------------------

# Scale the within-household age composition by the overall household size
# distribution so that stacked bar heights reflect household size density
household_plot <- household_age_comp %>%
  dplyr::left_join(household_size_density, by = "household_size") %>%
  dplyr::mutate(
    height = density * prop,
    household_size = factor(
      household_size,
      levels = sort(unique(household_size))
    ),
    age_group = factor(
      age_group,
      levels = c("0-12", "13-18", "19-65", "66+")
    )
  )


# ----------------------------------------------------------------------------------
# Create plot
# ----------------------------------------------------------------------------------

# Create stacked bar plot showing the age composition of households across
# household sizes. The total height of each bar corresponds to the relative
# frequency of that household size.
p <- ggplot(
  household_plot %>% dplyr::filter(household_size %in% c("1", "2", "3", "4", "5", "6", "7")),
  aes(x = household_size, y = height, fill = age_group)
) +
  geom_col(color = "grey30", linewidth = 0.2) +
  labs(
    x = "Household size",
    y = "Household size density",
    fill = "Age group"
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

# Display plot in the active graphics device
p


# ----------------------------------------------------------------------------------
# Save figure
# ----------------------------------------------------------------------------------

# Save figure as a PDF for reporting and manuscript preparation
ggsave(
  filename = output_path,
  plot = p,
  width = 7,
  height = 4.5
)
