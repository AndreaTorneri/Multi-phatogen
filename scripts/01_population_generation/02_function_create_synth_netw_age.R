#' Create synthetic household networks with age structure
#'
#' This function generates undirected household contact networks by repeatedly
#' sampling empirical household compositions with age structure and assigning
#' individuals to fully connected household clusters. Each network represents
#' a synthetic population of fixed size with explicit household membership and
#' age-group attributes.
#'
#' @param n_individuals Integer. Number of individuals in each generated network.
#' @param n_networks Integer. Number of independent household networks to generate.
#' @param hh_composition Data frame containing household compositions. Each row
#'   represents one household type and must include a household size, age-group
#'   counts (prefixed with `n_age_`), and a household frequency.
#' @param max_hh_size Integer. Maximum supported household size. Household types
#'   exceeding this size are excluded prior to sampling.
#'
#' @return A list of `network` objects. Each network contains vertex attributes
#'   identifying household membership (`hh_id`), household size (`hh_size`),
#'   and age group (`age_group`).
#'
#' @details
#' Household types are sampled with replacement according to their empirical
#' frequency. Individuals within the same household are assumed to be in
#' complete contact with each other, resulting in fully connected household
#' subgraphs. Age groups are stored as vertex attributes and are not encoded
#' in the adjacency matrix.
#'
create_synth_netw_age <- function(n_individuals,
                                  n_networks,
                                  hh_composition,
                                  max_hh_size) {
  
  # ---------------------------------------------------------------------------
  # Preprocess household composition data
  # ---------------------------------------------------------------------------
  
  # Restrict to supported household sizes and compute sampling probabilities
  # from the empirical number of households
  hh_composition <- hh_composition |>
    dplyr::filter(household_size <= max_hh_size) |>
    dplyr::mutate(prob = n_households / sum(n_households))
  
  # Stop early if no eligible household compositions remain after filtering
  if (nrow(hh_composition) == 0) {
    stop("No household compositions available after applying max_hh_size.")
  }
  
  # Identify age-group columns dynamically so the function adapts to the
  # structure of the input data
  age_cols <- grep("^n_age_", names(hh_composition), value = TRUE)
  
  # Extract age-group labels from the age-count column names
  # For example, `n_age_0_12` becomes `0_12`
  age_labels <- sub("^n_age_", "", age_cols)
  
  # Preallocate output list for the generated household networks
  hh_networks <- vector("list", n_networks)
  
  
  # ---------------------------------------------------------------------------
  # Generate synthetic household networks
  # ---------------------------------------------------------------------------
  
  for (w in seq_len(n_networks)) {
    
    # Preallocate adjacency matrix and vertex-level attributes
    # This avoids repeated object growth inside the loop
    adj_mat   <- matrix(0L, n_individuals, n_individuals)
    age_group <- rep(NA_character_, n_individuals)
    hh_id     <- rep(NA_integer_, n_individuals)
    hh_size   <- rep(NA_integer_, n_individuals)
    
    # Track the number of assigned individuals and household IDs
    count <- 0L
    hh_counter <- 0L
    
    # Sample households until the target population size is reached
    while (count < n_individuals) {
      
      # Sample one household type according to empirical household frequencies
      row <- hh_composition[
        sample.int(nrow(hh_composition), 1, prob = hh_composition$prob),
      ]
      
      # Reconstruct the household age composition from the age-count columns
      members <- unlist(
        Map(
          rep,
          age_labels,
          as.integer(row[age_cols])
        ),
        use.names = FALSE
      )
      
      k <- length(members)
      
      # Check that the reconstructed age composition matches household size
      if (k != row$household_size) {
        stop("Age structure does not match household_size.")
      }
      
      # Skip households that would exceed the target population size
      if (count + k > n_individuals) {
        next
      }
      
      # Assign current household members to the population
      hh_counter <- hh_counter + 1L
      idx <- (count + 1L):(count + k)
      
      age_group[idx] <- members
      hh_id[idx]     <- hh_counter
      hh_size[idx]   <- k
      
      # Within-household contacts are assumed to form a fully connected clique
      if (k > 1L) {
        comb <- utils::combn(idx, 2)
        adj_mat[comb[1, ], comb[2, ]] <- 1L
        adj_mat[comb[2, ], comb[1, ]] <- 1L
      }
      
      # Update the number of assigned individuals
      count <- count + k
    }
    
    # Confirm that the population has been filled exactly
    stopifnot(count == n_individuals)
    
    # Trim all objects to the realised population size
    # This is mainly defensive, since count should equal n_individuals here
    adj_mat   <- adj_mat[seq_len(count), seq_len(count)]
    age_group <- age_group[seq_len(count)]
    hh_id     <- hh_id[seq_len(count)]
    hh_size   <- hh_size[seq_len(count)]
    
    
    # -------------------------------------------------------------------------
    # Convert to a network object and attach vertex attributes
    # -------------------------------------------------------------------------
    
    net <- network::network(adj_mat, directed = FALSE)
    
    # Store household membership, household size, and age group as attributes
    network::set.vertex.attribute(net, "hh_id", hh_id)
    network::set.vertex.attribute(net, "hh_size", hh_size)
    network::set.vertex.attribute(net, "age_group", as.character(age_group))
    
    # Save generated network in the output list
    hh_networks[[w]] <- net
  }
  
  hh_networks
}