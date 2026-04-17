# ==================================================================================
# ==================================================================================
# Simulation helper functions for the two-pathogen individual-based model
# ==================================================================================
#
# This script contains the core functions used by the simulation workflow driven by
# 'main.simulation.R'. Together, these functions:
#   - initialise and update the epidemic state of the population,
#   - schedule and execute stochastic contact, infection, recovery, isolation,
#     seeding, and vaccination events,
#   - represent short-term and long-term pathogen interactions,
#   - and summarise the resulting epidemic trajectories.
# ==================================================================================
# ==================================================================================





# ============================================================
# Run the two-pathogen simulation
# ============================================================
# Simulates the spread of two pathogens in a household-structured
# population with optional isolation, vaccination, short-term
# interaction, and long-term interaction.
# ============================================================

sim.multipathogen <- function(
    n_initial_seeds,                      # Number of initial infections introduced for each pathogen at the start of the simulation
    seed_time_2,                          # Day on which pathogen 2 is introduced into the population
    household_network,                    # Household contact network used in the simulation, with individual- and household-level attributes
    additional_seed_time,                 # Day on which additional infections are introduced after the initial seeding
    short_term_interaction,               # Short-term effect of current infection with one pathogen on susceptibility to the other pathogen
    symptomatic_fraction,                 # Proportion of infections that become symptomatic for each pathogen
    transmission_within_household,        # Per-contact transmission probability for within-household contacts for each pathogen
    transmission_global,                  # Per-contact transmission probability for global (non-household) contacts for each pathogen
    asymptomatic_relative_infectiousness, # Infectiousness of asymptomatic cases relative to symptomatic cases for each pathogen
    long_term_interaction,                # Longer-term effect of prior infection with one pathogen on susceptibility to the other pathogen
    pathogen,                             # Names of the pathogens being simulated
    quarantine_contact_reduction,         # Multiplier applied to household contact rate during home isolation
    t_max,                                # Maximum simulation duration, in days
    quarantine_probability,               # Probability that a symptomatic person enters home isolation for each pathogen
    allow_reinfection,                    # Whether reinfection with the same pathogen is allowed (0 = no, 1 = yes)
    interaction_waning_type,              # Type of waning pattern for the interaction/immunity effect
    interaction_duration,                 # Maximum number of days that the long-term interaction effect lasts
    vaccination_coverage,                 # Proportion of the population vaccinated against each pathogen
    vaccination_start_time,               # Day vaccination starts for each pathogen
    vaccination_same_recipients,          # Whether both vaccines are given to the same individuals (TRUE) or different groups (FALSE)
    global_contact_rate_by_age,           # Age-specific global contact rates used to generate the timing of global contacts
    global_contact_age_probabilities,     # Row-normalised age-mixing probabilities used to select the age group of a global contact recipient
    vaccination_age_weights               # Relative age-specific sampling weights used to prioritise vaccination recipients
){
  
  # ----------------------------------------------------------
  # 1. Create auxiliary objects from the household network
  # ----------------------------------------------------------
  # Extract the network size and the key vertex attributes that
  # define household membership and age group.
  
  # number of individuals in the network
  network_size <- network.size(household_network)
  # household identifier for each individual
  household_id <- household_network %v% "hh_id"
  # household size for each individual
  household_size <- household_network %v% "hh_size"
  # age group for each individual
  age_class <- household_network %v% "age_group"
  
  # simulation environment passed to helper functions
  env <- environment()
  # store age groups explicitly in the environment
  env$age_class <- age_class
  
  # log of realised global contacts by age group
  global_contact_log <- data.table(
    infector_age = character(),
    infectee_age = character()
  )
  
  # Stop if the household network does not contain age-group information for its individuals
  if (is.null(age_class)) {
    stop("The network is missing the vertex attribute `age_class`.")
  }
  
  
  # ----------------------------------------------------------
  # 2. Initialise pathogen-specific status tables
  # ----------------------------------------------------------
  # 'status' stores the infection, recovery, vaccination, and
  # symptom history for every individual and for each pathogen.
  
  status <- data.table(
    infected = rep(FALSE, network_size),      # Indicator whether the individual is currently infected with the pathogen
    infection_time = as.numeric(NA),       # Time at which the individual became infected
    infected_by = as.numeric(NA),          # ID of the individual who infected this person (0 if externally seeded)
    infection_type = 0,                    # Infection type indicator (0 = not infected, 1 = symptomatic, 2 = asymptomatic)
    symptom_onset_time = Inf,              # Scheduled time of symptom onset (Inf if no symptom onset is scheduled)
    vaccinated = FALSE,                    # Indicator whether the individual has been vaccinated against the pathogen
    vaccination_time = Inf,                # Time at which the individual was vaccinated (Inf if never vaccinated)
    recovered = rep(FALSE, network_size),     # Indicator whether the individual has recovered from the pathogen
    recovery_time = Inf                    # Scheduled recovery time (Inf if recovery is not currently scheduled)
  )
  status <- list(status, status)
  names(status) <- pathogen
  
  
  # ----------------------------------------------------------
  # 3. Initialise the event time table
  # ----------------------------------------------------------
  # 'events' stores the next scheduled time of each major event
  # type that can occur in the simulation.
  
  events <- data.table(
    contact = Inf,                                                  # Time of the next scheduled contact event, whether household or global
    home_isolation = Inf,                                           # Time of the next scheduled start of home isolation
    recovery = Inf,                                                 # Time of the next scheduled recovery event
    pathogen_2_introduction = seed_time_2,                          # Time at which pathogen 2 is introduced into the population
    additional_seeding_time_1 = additional_seed_time,               # Time of the additional external seeding event for pathogen 1
    additional_seeding_time_2 = seed_time_2 + additional_seed_time, # Time of the additional external seeding event for pathogen 2
    vaccination_time_1 = Inf,                                       # Time of the next scheduled vaccination event for pathogen 1
    vaccination_time_2 = Inf                                        # Time of the next scheduled vaccination event for pathogen 2
  )
  
  
  # ----------------------------------------------------------
  # 4. Initialise the event log
  # ----------------------------------------------------------
  # 'event_log' records all realised events during the
  # simulation and is later used to reconstruct epidemic curves.
  
  event_log <- setDT(data.frame(
    time = NA,  # Time at which the event occurs in the simulation
    type = NA,  # Type of event recorded, such as infection, recovery, vaccination, or isolation
    id = NA     # ID of the individual involved in the event
  ))
  
  
  # ----------------------------------------------------------
  # 5. Initialise transmission parameters
  # ----------------------------------------------------------
  # For each individual and pathogen, store the current
  # transmission probabilities for household and global contacts,
  # together with the corresponding contact rates.
  
  transmission_parameters <- setDT(data.frame(
    id = 1:network_size, # ID of the individual
    household_transmission_probability_1 = as.numeric(0), # Current per-contact transmission probability for pathogen 1 through household contacts
    global_transmission_probability_1 = as.numeric(0),    # Current per-contact transmission probability for pathogen 1 through global contacts
    household_transmission_probability_2 = as.numeric(0), # Current per-contact transmission probability for pathogen 2 through household contacts
    global_transmission_probability_2 = as.numeric(0),    # Current per-contact transmission probability for pathogen 2 through global contacts
    household_contact_rate = sapply(1:network_size, function(j) length(get.neighborhood(household_network, j))), # Number of potential within-household contacts for the individual
    global_contact_rate = unname(global_contact_rate_by_age[as.character(age_class)]), # Age-specific rate at which the individual makes global contacts
    susceptibility = 1 # Multiplicative susceptibility factor for the individual
  ))
  
  
  
  # ----------------------------------------------------------
  # 6. Initialise isolation tables
  # ----------------------------------------------------------
  # For each pathogen, store whether each individual is in home
  # isolation and, if so, the start and end times.
  
  home_isolation <- setDT(data.frame(
    id = 1:network_size,          # ID of the individual
    in_home_isolation = FALSE, # Indicator whether the individual is currently in home isolation
    start = as.numeric(Inf),   # Scheduled start time of home isolation (Inf if no isolation is scheduled)
    end = as.numeric(Inf)      # Scheduled end time of home isolation (Inf if no isolation end is scheduled)
  ))
  home_isolation <- list(home_isolation, home_isolation)
  names(home_isolation) <- pathogen
  
  
  # ----------------------------------------------------------
  # 7. Initialise proposed contact tables
  # ----------------------------------------------------------
  # For each individual, separately store the next proposed
  # household contact and the next proposed global contact.
  
  next_contact <- list(
    household = setDT(data.frame(
      id = 1:network_size,             # ID of the individual who will make the next household contact
      next_contact_time = Inf,      # Scheduled time of the individual's next household contact
      infectee_next_contact = NA)), # ID of the individual targeted by that next household contact
    global = setDT(data.frame(
      id = 1:network_size,             # ID of the individual who will make the next global contact
      next_contact_time = Inf,      # Scheduled time of the individual's next global contact
      infectee_next_contact = NA)   # ID of the individual targeted by that next global contact
    )
  )
  
  # ----------------------------------------------------------
  # 8. Initialise vaccination schedule tables
  # ----------------------------------------------------------
  # Each pathogen receives its own vaccination schedule table.
  # Using 'copy()' ensures that the two data.tables are kept
  # independent.
  
  template_vaccination <- setDT(data.frame(
    id = 1:network_size,      # ID of the individual
    vaccination_time = Inf # Scheduled vaccination time for the individual (Inf if no vaccination is scheduled)
  ))
  
  next_vaccination <- list(
    copy(template_vaccination), # Table of scheduled vaccination times for pathogen 1
    copy(template_vaccination)  # Table of scheduled vaccination times for pathogen 2
  )
  names(next_vaccination) <- pathogen # Name the list elements by pathogen for easier indexing
  
  
  # ----------------------------------------------------------
  # 9. Initialise simulation clock
  # ----------------------------------------------------------
  
  current_time <- 0
  
  env <- environment()
  
  
  # ----------------------------------------------------------
  # 10. Initial immunisation
  # ----------------------------------------------------------
  # Draw vaccination times for both pathogens and immediately
  # apply any vaccinations scheduled before time 0.
  
  generate_vaccination_times(
    vaccination_coverage = vaccination_coverage,
    vaccination_start_time = vaccination_start_time,
    pathogen = pathogen,
    vaccination_same_recipients = vaccination_same_recipients,
    vaccination_age_weights = vaccination_age_weights,
    env = env
  )  
  
  for(p in 1:length(pathogen)){
    initial_vaccinations <- which(next_vaccination[[p]]$vaccination_time < 0)
    for(i in initial_vaccinations){
      status[[p]]$vaccinated[i] <- TRUE
      status[[p]]$vaccination_time[i] <- next_vaccination[[p]]$vaccination_time[i]
      next_vaccination[[p]]$vaccination_time[i] <- Inf
    }
  }
  
  
  # ----------------------------------------------------------
  # 11. Seed the first pathogen
  # ----------------------------------------------------------
  # Initial infections are introduced in households of size 2.
  # This is a modelling choice intended to reduce stochasticity.
  
  first_cases_1 <- identify_initial_cases(
    pathogen_index = 1, 
    household_size = household_size, 
    status = status, 
    pathogen = pathogen, 
    n_initial_seeds = n_initial_seeds
  )
  
  if(length(first_cases_1 > 0)){
    for(j in first_cases_1){
      infection(infectee = j, 
                pathogen_index = 1, 
                infector = 0,
                current_time = current_time, 
                symptomatic_fraction = symptomatic_fraction, 
                quarantine_probability = quarantine_probability,
                pathogen = pathogen,   
                asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,   
                env = env, 
                transmission_within_household = transmission_within_household, 
                transmission_global = transmission_global)
    }
  }else{
    print("PROBLEM: there are no first_cases_1!")
  }
  
  # counter for occasions where an acceptance probability exceeds 1
  err <- 0
  
  # sanity check after initial seeding
  nI1 <- sum(status[[1]]$infected)
  nI2 <- sum(status[[2]]$infected)
  if (nI1 + nI2 == 0) stop("No initial infections after seeding.")
  
  
  # ----------------------------------------------------------
  # 12. Main event-driven epidemic loop
  # ----------------------------------------------------------
  # Continue while at least one infection is active, or until the
  # second pathogen still needs to be introduced, and stop once
  # the simulation horizon is reached.
  
  while(
    (sum(status[[1]]$infected + status[[2]]$infected) > 0 & current_time < t_max) | 
      (current_time < seed_time_2 & current_time < t_max)
  ) {
    if(current_time %% 30 == 0){
      print(paste0(current_time))
    }
    
    
    # --------------------------------------------------------
    # 12A. Generate new proposed contacts where needed
    # --------------------------------------------------------
    
    generate_next_contact(env = env)
    
  
    # --------------------------------------------------------
    # 12B. Identify the next event time and event type(s)
    # --------------------------------------------------------
    
    next_event <- identify_next_event(env)
    current_time <- next_event$time
    
    
    # --------------------------------------------------------
    # 12C. Execute all event types occurring at that time
    # --------------------------------------------------------
    
    for(evt in next_event$type){
      
      # ------------------------------------------------------
      # Event: vaccination
      # ------------------------------------------------------
      
      if (evt %in% c("vaccination_time_1", "vaccination_time_2")) {
        
        # Extract the pathogen index from the event label
        p_event <- as.integer(sub("vaccination_time_", "", evt))
        
        # Set the simulation time to the time of the current event
        current_time <- next_event$time
        
        # Identify all individuals whose vaccination is scheduled for this exact time
        # A small numerical tolerance is used to avoid floating-point matching issues
        matches <- which(abs(next_vaccination[[p_event]]$vaccination_time - current_time) < 1e-9)
        
        if (length(matches) > 0) {
          for (i in matches) {
            
            # Mark the individual as vaccinated and record the vaccination time
            status[[p_event]]$vaccinated[i]       <- TRUE
            status[[p_event]]$vaccination_time[i] <- current_time
            
            # Remove the scheduled vaccination event now that it has been executed
            next_vaccination[[p_event]]$vaccination_time[i] <- Inf
            
            # Record the vaccination event in the event log
            event_log <- rbind(
              event_log,
              list(current_time, paste0("vaccination ", p_event), i)
            )
          }
        }
      }
      
      # ------------------------------------------------------
      # Event: contact
      # ------------------------------------------------------
      
      if (evt == "contact") {
        
        # Identify all contacts scheduled for the current earliest contact time
        # and randomly select one contact to execute
        contacts <- list_next_contacts(env = env)
        selected_contact <- contacts[sample(nrow(contacts), 1), ]
        
        # ----------------------------------------------------
        # Contact step 1: determine the contacted individual
        # ----------------------------------------------------
        
        if (selected_contact$type == "household") {
          # For household contacts, select the infectee from household neighbours
          infectee_pool <- get.neighborhood(household_network, selected_contact$id)
          
          # If household neighbours exist, randomly choose one as the contact recipient
          if (length(infectee_pool) > 0) {
            infectee <- infectee_pool[sample(length(infectee_pool), 1)]
          } else {
            infectee <- NA
          }
          
          # Store the selected infectee and clear the scheduled household contact
          selected_contact$infectee_next_contact <- infectee
          next_contact$household$next_contact_time[selected_contact$id] <- Inf
          
        } else {
          # For global contacts, select the infectee from outside the infector's household
          infectee_pool <- setdiff(
            1:network_size,
            c(selected_contact$id, get.neighborhood(household_network, selected_contact$id))
          )
          
          if (length(infectee_pool) > 0) {
            # Determine the age group to be contacted using the age-specific global mixing probabilities
            infector_age <- as.character(age_class[selected_contact$id])
            
            target_age <- sample(
              age_levels,
              size = 1,
              prob = global_contact_age_probabilities[infector_age, age_levels]
            )
            
            # Restrict the pool to candidates in the sampled target age group
            candidate_pool <- infectee_pool[
              as.character(age_class[infectee_pool]) == target_age
            ]
            
            # If no candidate exists in the sampled age group, fall back to the full eligible pool
            if (length(candidate_pool) > 0) {
              infectee <- sample(candidate_pool, size = 1)
            } else {
              infectee <- sample(infectee_pool, size = 1)
            }
          } else {
            infectee <- NA_integer_
          }
          
          # Store the selected infectee
          selected_contact$infectee_next_contact <- infectee
          
          # Record the ages involved in the realised global contact
          if (!is.na(infectee)) {
            global_contact_log <- rbind(
              global_contact_log,
              data.table(
                infector_age = as.character(age_class[selected_contact$id]),
                infectee_age = as.character(age_class[infectee])
              )
            )
          }
          
          # Clear the scheduled global contact for this infector
          next_contact$global$next_contact_time[selected_contact$id] <- Inf
        }
        
        # ----------------------------------------------------
        # Contact step 2: evaluate transmission for each pathogen
        # ----------------------------------------------------
        # For each pathogen, check whether the infector is infected and whether
        # the contacted individual is susceptible to that pathogen.
        
        for (p1 in 1:length(pathogen)) {
          
          # Index of the other pathogen
          p2 <- setdiff(1:length(pathogen), p1)
          
          # Transmission is only possible if the infector is currently infected with pathogen p1
          if (status[[p1]]$infected[selected_contact$id] == TRUE) {
            
            # Transmission is only evaluated if the infectee is neither currently infected
            # nor recovered from pathogen p1
            if (status[[p1]]$infected[selected_contact$infectee_next_contact] == FALSE &&
                status[[p1]]$recovered[selected_contact$infectee_next_contact] == FALSE) {
              
              # Apply short-term interaction if the infectee is currently infected with the other pathogen
              short_term_multiplier <- ifelse(
                status[[p2]]$infected[selected_contact$infectee_next_contact] == TRUE,
                short_term_interaction[p1],
                1
              )
              
              # Apply long-term interaction if the infectee has a recent infection history with the other pathogen
              long_term_multiplier <- compute_long_term_interaction(
                pathogen_index_1 = p1,
                pathogen_index_2 = p2,
                infectee = selected_contact$infectee_next_contact,
                interaction_duration = interaction_duration,
                long_term_interaction = long_term_interaction,
                interaction_waning_type = interaction_waning_type,
                pathogen = pathogen,
                env = env
              )
              
              # Select the appropriate transmission probability for the realised contact type
              q <- ifelse(
                selected_contact$type == "global",
                transmission_parameters[[paste0("global_transmission_probability_", p1)]][selected_contact$id],
                transmission_parameters[[paste0("household_transmission_probability_", p1)]][selected_contact$id]
              )
              
              # Compute the time-varying vaccine effect for the infectee and constrain it to [0, 1]
              VE <- vaccine_effectiveness(
                t = current_time - status[[p1]]$vaccination_time[selected_contact$infectee_next_contact],
                pathogen_index = p1,
                interaction_waning_type = interaction_waning_type,
                pathogen = pathogen
              )
              VE <- pmin(pmax(VE, 0), 1)
              
              # Compute the probability that this contact results in infection
              # For global contacts, individuals in home isolation cannot be infected through global mixing
              acceptance_rate <- ifelse(
                (selected_contact$type == "global" &&
                   home_isolation[[p1]]$in_home_isolation[selected_contact$infectee_next_contact] == TRUE) ||
                  status[[p1]]$infected[selected_contact$infectee_next_contact] == TRUE,
                0,
                infectiousness_profile(
                  t = current_time - status[[p1]]$infection_time[selected_contact$id],
                  pathogen_index = p1,
                  pathogen = pathogen
                ) * short_term_multiplier * long_term_multiplier * q * (1 - VE)
              )
              
              # Track cases where the computed acceptance probability exceeds 1
              if (acceptance_rate > 1) {
                err <- err + 1
              }
              
              # Realise infection stochastically
              random <- runif(1)
              if (random < acceptance_rate) {
                
                # Infect the contacted individual if a valid infectee was selected
                if (!is.na(selected_contact$infectee_next_contact) &&
                    length(selected_contact$infectee_next_contact) > 0) {
                  infection(
                    infectee = selected_contact$infectee_next_contact,
                    pathogen_index = p1,
                    current_time = current_time,
                    symptomatic_fraction = symptomatic_fraction,
                    infector = selected_contact$id,
                    quarantine_probability = quarantine_probability,
                    pathogen = pathogen,
                    asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
                    env = env,
                    transmission_within_household = transmission_within_household,
                    transmission_global = transmission_global
                  )
                } else {
                  print("PROBLEM: there is no infectee to infect!")
                }
              }
            }
          }
        }
      }
    
      # ------------------------------------------------------
      # Event: home isolation
      # ------------------------------------------------------
    
      if (evt == "home_isolation") {
        
        # Check both pathogen-specific home-isolation tables
        for (p in 1:length(pathogen)) {
          
          # Identify individuals whose home isolation starts at the current simulation time
          quarantines <- which(home_isolation[[p]]$start == current_time)
          
          for (q in quarantines) {
            # Clear the scheduled start time now that home isolation has begun
            home_isolation[[p]][q, start := Inf]
            
            # Set the end of home isolation to the scheduled recovery time
            home_isolation[[p]][q, stop := status[[p]]$recovery_time[q]]
            
            # Mark the individual as currently being in home isolation
            home_isolation[[p]][q, in_home_isolation := TRUE]
            
            # Remove any already scheduled global or household contact for this individual
            next_contact$global[q, next_contact_time := Inf]
            next_contact$household[q, next_contact_time := Inf]
            
            # Reduce the household contact rate during home isolation
            transmission_parameters[
              q,
              household_contact_rate := transmission_parameters[q, household_contact_rate] * quarantine_contact_reduction
            ]
          }
        }
      }
  
      # ------------------------------------------------------
      # Event: recovery
      # ------------------------------------------------------
    
      if (evt == "recovery") {
        
        # Check both pathogen-specific status tables for individuals recovering now
        for (p in 1:2) {
          
          # Identify individuals whose recovery time matches the current recovery event
          recoveries <- which(status[[p]]$recovery_time == events$recovery)
          
          for (r in recoveries) {
            # Update infection status to indicate that the individual has recovered
            status[[p]][r, infected := FALSE]
            status[[p]][r, recovered := TRUE]
            
            # Clear the scheduled recovery time now that recovery has occurred
            status[[p]][r, recovery_time := Inf]
            
            # Record the recovery event in the event log
            event_log <- rbind(
              event_log,
              list(current_time, paste0("recovery from ", p, pathogen[p]), r)
            )
            
            # End any home isolation associated with this pathogen
            home_isolation[[p]][r, in_home_isolation := FALSE]
            home_isolation[[p]][r, start := Inf]
            home_isolation[[p]][r, end := Inf]
            
            # Restore the individual's baseline household contact rate
            transmission_parameters$household_contact_rate[r] <- length(get.neighborhood(household_network, r))
            
            # If the individual is no longer infected with either pathogen,
            # remove any remaining scheduled contacts
            if (status[[1]]$infected[r] + status[[2]]$infected[r] == 0) {
              next_contact$global$next_contact_time[r] <- next_contact$household$next_contact_time[r] <- Inf
            }
          }
        }
      }
    
      
      # ------------------------------------------------------
      # Event: introduction of the second pathogen
      # ------------------------------------------------------
      
      # Process the introduction of pathogen 2 into the population
      if (evt == "pathogen_2_introduction") {
        
        # Select the initial cases for pathogen 2 at its scheduled introduction time
        first.cases.2 <- identify_initial_cases(
          pathogen_index = 2,
          household_size = household_size,
          status = status,
          pathogen = pathogen,
          n_initial_seeds = n_initial_seeds
        )
        
        if (length(first.cases.2) > 0) {
          for (j in first.cases.2) {
            # Infect each selected initial case for pathogen 2
            infection(
              infectee = j,
              pathogen_index = 2,
              infector = 0,
              current_time = current_time,
              symptomatic_fraction = symptomatic_fraction,
              transmission_within_household = transmission_within_household,
              transmission_global = transmission_global,
              quarantine_probability = quarantine_probability,
              pathogen = pathogen,
              asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
              env = env
            )
          }
        } else {
          # Warn if no valid initial cases could be selected
          print("PROBLEM: there are no first.cases.2!")
        }
        
        # Clear the event time so that pathogen 2 is introduced only once
        events[, pathogen_2_introduction := Inf]
      }
    
      # ------------------------------------------------------
      # Event: additional seeding of pathogen 1
      # ------------------------------------------------------
      
      if (evt == "additional_seeding_time_1") {
        
        # Identify individuals who are currently not infected with pathogen 1
        not_infected <- which(status[[1]]$infected != TRUE)
        
        # Introduce additional externally seeded infections only if enough susceptible individuals are available
        if (n_initial_seeds[1] < length(not_infected)) {
          
          # Randomly select the individuals who will receive the additional seed infections
          new_cases <- sample(not_infected, n_initial_seeds[1])
          
          if (length(new_cases) > 0) {
            for (j in new_cases) {
              # Infect each newly seeded individual with pathogen 1
              infection(
                infectee = j,
                pathogen_index = 1,
                infector = 0,
                current_time = current_time,
                symptomatic_fraction = symptomatic_fraction,
                transmission_within_household = transmission_within_household,
                transmission_global = transmission_global,
                quarantine_probability = quarantine_probability,
                pathogen = pathogen,
                asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
                env = env
              )
            }
          } else {
            # Warn if no additional seed cases could be generated
            print("PROBLEM: there are no new seedings for pathogen 1!")
          }
        }
        
        # Clear the event time so that this additional seeding event occurs only once
        events$additional_seeding_time_1 <- Inf
      }
      
      # ------------------------------------------------------
      # Event: additional seeding of pathogen 2
      # ------------------------------------------------------
      
      if (evt == "additional_seeding_time_2") {
        
        # Identify individuals who are currently not infected with pathogen 2
        not_infected <- which(status[[2]]$infected != TRUE)
        
        # Introduce additional externally seeded infections only if enough susceptible individuals are available
        if (n_initial_seeds[2] < length(not_infected)) {
          
          # Randomly select the individuals who will receive the additional seed infections
          new_cases <- sample(not_infected, n_initial_seeds[2])
          
          if (length(new_cases) > 0) {
            for (j in new_cases) {
              # Infect each newly seeded individual with pathogen 2
              infection(
                infectee = j,
                pathogen_index = 2,
                infector = 0,
                current_time = current_time,
                symptomatic_fraction = symptomatic_fraction,
                transmission_within_household = transmission_within_household,
                transmission_global = transmission_global,
                quarantine_probability = quarantine_probability,
                pathogen = pathogen,
                asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
                env = env
              )
            }
          } else {
            # Warn if no additional seed cases could be generated
            print("PROBLEM: there are no new seedings for pathogen 2!")
          }
        }
        
        # Clear the event time so that this additional seeding event occurs only once
        events$additional_seeding_time_2 <- Inf
      }
    }
  }  
  
  # ----------------------------------------------------------
  # 13. Process the event log into epidemic summaries
  # ----------------------------------------------------------
  
  # Remove the initial placeholder row from the event log
  event_log <- na.omit(event_log)

  # Add age group to every event by mapping individual ID to age_class
  event_log$age_group <- age_class[as.integer(event_log$id)]

  # Initialise prevalence and incidence for pathogen 1 at day 0
  # using the number of initially seeded infections
  current_infections_1 <- n_initial_seeds[1]
  new_infections_1     <- n_initial_seeds[1]
  
  # Initialise prevalence and incidence for pathogen 2 at day 0
  # only if pathogen 2 is introduced immediately at the start
  current_infections_2 <- ifelse(seed_time_2 == 0, n_initial_seeds[2], 0)
  new_infections_2     <- ifelse(seed_time_2 == 0, n_initial_seeds[2], 0)
  
  # Determine the final simulation day represented in the event log
  last_day <- round(max(event_log$time))
  
  # Create a day-level version of the event log by assigning each event
  # to the corresponding integer simulation day
  daily_events <- event_log
  daily_events$time <- floor(daily_events$time)
  
  # Aggregate the number of events by day and event type
  daily_events <- daily_events %>% 
    group_by(time, type) %>% 
    summarise(n = n())
  
  
  # ----------------------------------------------------------
  # 14. Reconstruct daily incidence and prevalence
  # ----------------------------------------------------------
  # Daily counts are reconstructed from the event log by scanning
  # over all simulation days up to the final observed day.
  
  for (i in 1:last_day) {
    print(i)
    
    # Identify all events that occurred during simulation day i
    # Here, events are assigned to day i if their event time falls in (i, i + 1]
    temp_time <- setdiff(
      which(event_log$time > i),
      which(event_log[, 1] > i + 1)
    )
    
    # Count new infections with pathogen 1 during day i,
    # including both symptomatic and asymptomatic infections
    temp_inf_1 <- c(
      which(event_log[temp_time, ]$type == "symptomatic infection 1"),
      which(event_log[temp_time]$type == "asymptomatic infection 1")
    )
    
    # Count new infections with pathogen 2 during day i,
    # including both symptomatic and asymptomatic infections
    temp_inf_2 <- c(
      which(event_log[temp_time]$type == "symptomatic infection 2"),
      which(event_log[temp_time]$type == "asymptomatic infection 2")
    )
    
    # Identify all events that occurred up to and including day i
    # These are used to reconstruct the number of currently infected individuals
    temp_time <- setdiff(
      1:length(event_log$time),
      which(event_log$time > i + 1)
    )
    
    # Reconstruct prevalence of pathogen 1 on day i as:
    # cumulative infections up to day i minus cumulative recoveries up to day i
    temp_current_infections_1 <-
      length(which(event_log[temp_time]$type == "symptomatic infection 1")) +
      length(which(event_log[temp_time]$type == "asymptomatic infection 1")) -
      length(which(event_log[temp_time]$type == "recovery from 1COVID-19"))
    
    # Reconstruct prevalence of pathogen 2 on day i as:
    # cumulative infections up to day i minus cumulative recoveries up to day i
    temp_current_infections_2 <-
      length(which(event_log[temp_time]$type == "symptomatic infection 2")) +
      length(which(event_log[temp_time]$type == "asymptomatic infection 2")) -
      length(which(event_log[temp_time]$type == "recovery from 2FLU-A"))
    
    # Append the reconstructed daily prevalence values
    current_infections_1 <- c(current_infections_1, temp_current_infections_1)
    current_infections_2 <- c(current_infections_2, temp_current_infections_2)
    
    # Append the reconstructed daily incidence values
    new_infections_1 <- c(new_infections_1, length(temp_inf_1))
    new_infections_2 <- c(new_infections_2, length(temp_inf_2))
  }
  
  
  # ----------------------------------------------------------
  # 15. Compute final summary outputs
  # ----------------------------------------------------------
  
  # Count the total number of infections caused by pathogen 1
  # over the full simulation, including both symptomatic and asymptomatic cases
  final_size_1 <- length(which(event_log$type == "symptomatic infection 1")) +
    length(which(event_log$type == "asymptomatic infection 1"))
  
  # Count the total number of infections caused by pathogen 2
  # over the full simulation, including both symptomatic and asymptomatic cases
  final_size_2 <- length(which(event_log$type == "symptomatic infection 2")) +
    length(which(event_log$type == "asymptomatic infection 2"))
  
  # Assemble the daily epidemic time series for both pathogens,
  # including reconstructed incidence and prevalence
  epidemic_details <- data.frame(
    day = 0:last_day,
    incidence_1 = new_infections_1,
    incidence_2 = new_infections_2,
    prevalence_1 = current_infections_1,
    prevalence_2 = current_infections_2
  )
  
  # Store the final epidemic size for each pathogen
  final_size <- data.frame(
    final_size_1 = final_size_1,
    final_size_2 = final_size_2
  )
  
  # Compute the peak daily incidence and the first day on which it is reached
  peak_incidence <- data.frame(
    peak_incidence_1 = max(epidemic_details$incidence_1),
    time_peak_incidence_1 = which(epidemic_details$incidence_1 == max(epidemic_details$incidence_1))[1],
    peak_incidence_2 = max(epidemic_details$incidence_2),
    time_peak_incidence_2 = which(epidemic_details$incidence_2 == max(epidemic_details$incidence_2))[1]
  )
  
  # Compute the peak daily prevalence and the first day on which it is reached
  peak_prevalence <- data.frame(
    peak_prevalence_1 = max(epidemic_details$prevalence_1),
    time_peak_prevalence_1 = which(epidemic_details$prevalence_1 == max(epidemic_details$prevalence_1))[1],
    peak_prevalence_2 = max(epidemic_details$prevalence_2),
    time_peak_prevalence_2 = which(epidemic_details$prevalence_2 == max(epidemic_details$prevalence_2))[1]
  )
  
  # Store the scenario settings used for this simulation run
  scenario <- data.frame(
    pathogen_1 = pathogen[1],
    pathogen_2 = pathogen[2],
    n_initial_seeds = n_initial_seeds,
    seed_time_2 = seed_time_2,
    t_max = t_max,
    additional_seed_time = additional_seed_time,
    symptomatic_fraction_1 = symptomatic_fraction[1],
    symptomatic_fraction_2 = symptomatic_fraction[2],
    asymptomatic_relative_infectiousness_1 = asymptomatic_relative_infectiousness[1],
    asymptomatic_relative_infectiousness_2 = asymptomatic_relative_infectiousness[2],
    transmission_within_household = transmission_within_household,
    transmission_global = transmission_global,
    short_term_interaction = short_term_interaction,
    long_term_interaction = long_term_interaction,
    interaction_duration = interaction_duration,
    interaction_waning_type = interaction_waning_type,
    allow_reinfection = allow_reinfection,
    quarantine_probability_1 = quarantine_probability[1],
    quarantine_probability_2 = quarantine_probability[2],
    quarantine_contact_reduction_1 = quarantine_contact_reduction[1],
    quarantine_contact_reduction_2 = quarantine_contact_reduction[2],
    vaccination_coverage_1 = vaccination_coverage[1],
    vaccination_coverage_2 = vaccination_coverage[2],
    vaccination_start_time_1 = vaccination_start_time[1],
    vaccination_start_time_2 = vaccination_start_time[2],
    vaccination_same_recipients = vaccination_same_recipients
  )


  # ----------------------------------------------------------
  # 16. Age-stratified summaries
  # ----------------------------------------------------------
  # All computations are vectorised data.table group-by operations
  # on the already-built event_log. No simulation overhead.

  age_levels_out <- c("0_12", "13_18", "19_65", "66_plus")

  # Subset infection and recovery events once, label by pathogen index
  inf_events <- event_log[type %in% c(
    "symptomatic infection 1", "asymptomatic infection 1",
    "symptomatic infection 2", "asymptomatic infection 2"
  )]
  inf_events[, pathogen_idx := fifelse(grepl(" 1$", type), 1L, 2L)]
  inf_events[, day := floor(time)]

  rec_events <- event_log[grepl("^recovery from", type)]
  rec_events[, pathogen_idx := fifelse(grepl("^recovery from 1", type), 1L, 2L)]
  rec_events[, day := floor(time)]

  # --- Age-stratified daily incidence ---
  inc_by_age <- inf_events[, .(n = .N), by = .(day, age_group, pathogen_idx)]

  # Expand to all day / age / pathogen combinations so zeros are explicit
  full_grid <- CJ(day = 0:last_day, age_group = age_levels_out, pathogen_idx = 1:2)
  inc_by_age <- merge(full_grid, inc_by_age, by = c("day", "age_group", "pathogen_idx"), all.x = TRUE)
  inc_by_age[is.na(n), n := 0L]

  inc_wide <- dcast(inc_by_age, day + age_group ~ pathogen_idx, value.var = "n")
  setnames(inc_wide, c("1", "2"), c("incidence_1", "incidence_2"))

  # --- Age-stratified daily prevalence (cumulative infections - cumulative recoveries) ---
  inf_daily  <- inf_events[, .(inf = .N), by = .(day, age_group, pathogen_idx)]
  rec_daily  <- rec_events[, .(rec = .N), by = .(day, age_group, pathogen_idx)]

  prev_data <- merge(full_grid, inf_daily,  by = c("day", "age_group", "pathogen_idx"), all.x = TRUE)
  prev_data <- merge(prev_data, rec_daily, by = c("day", "age_group", "pathogen_idx"), all.x = TRUE)
  prev_data[is.na(inf), inf := 0L]
  prev_data[is.na(rec), rec := 0L]
  setorder(prev_data, age_group, pathogen_idx, day)
  prev_data[, prevalence := cumsum(inf) - cumsum(rec), by = .(age_group, pathogen_idx)]

  prev_wide <- dcast(prev_data[, .(day, age_group, pathogen_idx, prevalence)],
                     day + age_group ~ pathogen_idx, value.var = "prevalence")
  setnames(prev_wide, c("1", "2"), c("prevalence_1", "prevalence_2"))

  # Combine into a single age-stratified epidemic details table
  epidemic_details_by_age <- merge(inc_wide, prev_wide, by = c("day", "age_group"))
  setorder(epidemic_details_by_age, age_group, day)

  # --- Age-stratified final size ---
  final_size_by_age <- inf_events[, .(
    final_size_1 = sum(pathogen_idx == 1L),
    final_size_2 = sum(pathogen_idx == 2L)
  ), by = age_group]

  # --- Age-stratified peak incidence ---
  peak_incidence_by_age <- epidemic_details_by_age[, .(
    peak_incidence_1       = max(incidence_1),
    time_peak_incidence_1  = day[which.max(incidence_1)],
    peak_incidence_2       = max(incidence_2),
    time_peak_incidence_2  = day[which.max(incidence_2)]
  ), by = age_group]

  # --- Age-stratified peak prevalence ---
  peak_prevalence_by_age <- epidemic_details_by_age[, .(
    peak_prevalence_1       = max(prevalence_1),
    time_peak_prevalence_1  = day[which.max(prevalence_1)],
    peak_prevalence_2       = max(prevalence_2),
    time_peak_prevalence_2  = day[which.max(prevalence_2)]
  ), by = age_group]


  # ----------------------------------------------------------
  # 17. Return simulation output
  # ----------------------------------------------------------
  
  return(list(scenario = scenario,
              event_log = event_log,
              age_class = age_class,
              status.matrix.1 = status[1],
              status.matrix.2 = status[2],
              epidemic_details = epidemic_details,
              epidemic_details_by_age = epidemic_details_by_age,
              final_size = final_size,
              final_size_by_age = final_size_by_age,
              peak_incidence = peak_incidence,
              peak_incidence_by_age = peak_incidence_by_age,
              peak_prevalence = peak_prevalence,
              peak_prevalence_by_age = peak_prevalence_by_age,
              global_contact_log = global_contact_log))
}





# ----------------------------------------------------------
# Get pathogen-specific incubation period
# ----------------------------------------------------------
# Returns the incubation period length used for the selected
# pathogen. This value is used to schedule symptom onset for
# symptomatic infections.

incubation_period <- function(pathogen){
  if(pathogen == "COVID-19" | pathogen == "DELTA" | pathogen== "OMICRON"){
    #return(rlnorm(1,meanlog = log(5.2), sdlog = log(1.7)))
    return(5.288462)
  }
  if(pathogen == "FLU-A"){
    #return(rlnorm(1,meanlog = log(1.4), sdlog = log(1.51))) 
    return(2)
  }
  if(pathogen == "RSV"){
    return(rlnorm(1,meanlog = log(4.4), sdlog = log(1.24))) 
  }
}


# ----------------------------------------------------------
# Get pathogen-specific infectious period length
# ----------------------------------------------------------
# Returns the infectious period length in days for the selected
# pathogen.

infectious_period_length <- function(pathogen){
  if(pathogen == "COVID-19" | pathogen == "OMICRON" | pathogen == "DELTA"){
    return(12)
  }
  if(pathogen == "FLU-A"){
    return(8)  
  }
}

# ----------------------------------------------------------
# Get infectiousness profile over time since infection
# ----------------------------------------------------------
# Defines the infectiousness measure as a function of time
# since infection. The function is pathogen-specific and is
# used to determine the probability that a contact leads to
# transmission at a given time point.
# (see the example for influenza using data reported in Carrat et al. 2008)

infectiousness_profile <- function(t, 
                                   pathogen_index, 
                                   pathogen
){
  infectiousness_value <- 0
  if(pathogen[pathogen_index] %in% c("COVID-19", "DELTA", "OMICRON")){
    infectiousness_value = dgamma(t, shape = 12, rate = 2.08) / (pgamma(12, shape = 12, rate = 2.08))
  }
  
  if(pathogen[pathogen_index] == "FLU-A"){
    # Setting infectiousness measure according to Carrat et al. (2008) for H1N1
    #VL<-data.frame(x=0:8,y=c(0,1.75,3,2.5,1.8,1.25,0.75,0.5,0)) 
    #vl.flu<-nlsLM(y~a*dgamma(x=x,shape = s1,scale = sc1),start = list(a=10,s1=1.5,sc1=1.5),data = VL, weights = c(0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,100))
    #prms<-vl.flu$m$getPars()
    #print(prms)
    #plot(seq(0,8,0.1),prms[1]*dgamma(x=seq(0,8,0.1),shape = prms[2],scale = prms[3]),ylim = c(0,3.1))
    #points(VL, col="red")
    #f.vl<-function(t){
    #  return(prms[1]*dgamma(t,shape = prms[2],scale = prms[3]))
    #}
    #k<-integrate(f.vl,lower = 0,upper = 8)
    #prms[1]/ k$value
    infectiousness_value = 1.001592 * dgamma(t, shape = 4.604016, scale = 0.5922317)
    #return(dgamma(t,shape = 3.5, rate = 1.15)/(pgamma(6.24,shape = 3.5,rate = 1.15)))
  }
  
  if(pathogen[pathogen_index] == "RSV"){
    infectiousness_value = dgamma(t, shape = 15, rate = 2.6)/(pgamma(12, shape = 15, rate = 2.6))
  }
  
  return(infectiousness_value)
}


# ----------------------------------------------------------
# Get vaccine effectiveness as a function of time since vaccination
# ----------------------------------------------------------
# Returns a time-varying vaccine effect for the selected
# pathogen. This value is used to reduce the probability of
# infection following contact.

vaccine_effectiveness <- function(t, 
                                  interaction_waning_type, 
                                  pathogen_index, 
                                  pathogen
){
  if(pathogen[pathogen_index] == "FLU-A"){
    return(94.748176 * dgamma(t, shape = 1.038451, scale = 129.382569))
  }
  
  if(pathogen[pathogen_index] == "COVID-19"){
    # Curve approximating symptomatic infection Omicron Qatar Chemateilly et al. 2022 
    #return(6104.4743*dlnorm(t,meanlog = 4.3125, sdlog = 0.9887)/100)
    return(59.187991 * dlnorm(t, meanlog = 4.282671, sdlog = 1.004660))
  }
} 


# ----------------------------------------------------------
# Compute long-term interaction effect on susceptibility
# ----------------------------------------------------------
# Returns the multiplicative susceptibility modification caused
# by previous infection with the other pathogen.
#
# Depending on 'interaction_type', the effect may be constant
# or may decay over time since recovery.

compute_long_term_interaction <- function(
    pathogen_index_1, 
    pathogen_index_2, 
    infectee, 
    interaction_duration, 
    long_term_interaction, 
    interaction_waning_type, 
    pathogen, 
    env
){
  interaction_multiplier <- 1
  if(env$status[[pathogen_index_2]]$recovered[infectee] == TRUE){
    time_since_other_infection <- env$current_time - (
      env$status[[pathogen_index_2]]$infection_time[infectee] + 
        infectious_period_length(pathogen[pathogen_index_2])
    )
    if(time_since_other_infection < interaction_duration){ 
      if(interaction_waning_type == 0){
        interaction_multiplier <- long_term_interaction[pathogen_index_2]
      }
      
      if(interaction_waning_type == 1){
        interaction_multiplier <- (time_since_other_infection/interaction_duration)
      }
      
      if(interaction_waning_type == 2){
        interaction_multiplier <- 0.25 + (time_since_other_infection/(2*interaction_duration))
      }
      
      if(interaction_waning_type == 3){
        interaction_multiplier <- 2.5 - time_since_other_infection/10
      }
      
      if(interaction_waning_type == 4){
        interaction_multiplier <- 3 - time_since_other_infection/5
      }
    }  
  }
  
  return(interaction_multiplier)
}

# ----------------------------------------------------------
# Identify initial seed cases for a pathogen
# ----------------------------------------------------------
# Selects the initial infections for the specified pathogen.
# Seeds are sampled from households of size 2 among individuals
# not yet infected with that pathogen.

identify_initial_cases <- function(
    pathogen_index, 
    household_size, 
    status, 
    pathogen, 
    n_initial_seeds
  ){
  p <- if (is.character(pathogen_index)) match(pathogen_index, pathogen) else pathogen_index  # robust
  potential.seeds <- which(household_size == 2)
  first.cases <- sample(potential.seeds[ status[[p]]$infected[potential.seeds] == FALSE ],
                        n_initial_seeds[p])
  first.cases
}


# ----------------------------------------------------------
# Process an infection event
# ----------------------------------------------------------
# Updates all state objects associated with a newly infected
# individual for the selected pathogen.
#
# This includes:
#   - infection and recovery times,
#   - symptom status,
#   - transmission parameters,
#   - possible isolation scheduling,
#   - and event logging.

infection <- function(infectee, 
                      pathogen_index, 
                      infector, 
                      current_time, 
                      symptomatic_fraction, 
                      transmission_within_household, 
                      transmission_global, 
                      quarantine_probability, 
                      pathogen, 
                      asymptomatic_relative_infectiousness, 
                      env
){
  # Index of the pathogen currently being processed
  p <- pathogen_index
  
  # Create local copies so that updates affect only the current pathogen-specific tables
  status_copy <- copy(env$status[[p]])
  home_isolation_copy <- copy(env$home_isolation[[p]])
  
  # Register the new infection and schedule its recovery
  status_copy[infectee, infected := TRUE]
  status_copy[infectee, infection_time := current_time]
  status_copy[infectee, recovery_time := current_time + infectious_period_length(pathogen = pathogen[p])]
  status_copy[infectee, infected_by := infector]

  # Determine whether the new infection is symptomatic
  if(runif(1) < symptomatic_fraction[p]){ 
    
    # Symptomatic infections receive the baseline transmission probabilities
    env$transmission_parameters[infectee, (paste0("household_transmission_probability_", p)) := transmission_within_household[p]]
    env$transmission_parameters[infectee, (paste0("global_transmission_probability_", p)) := transmission_global[p]]
  
    # Record infection type and schedule symptom onset
    status_copy[infectee, infection_type := 1]
    status_copy[infectee, symptom_onset_time := current_time+incubation_period(pathogen[p])]

    # With pathogen-specific probability, symptomatic cases enter home isolation
    if(runif(1) < quarantine_probability[p]){
      home_isolation_copy[infectee, in_home_isolation := TRUE]
      home_isolation_copy[infectee, start := status_copy[infectee, symptom_onset_time]]
      home_isolation_copy[infectee, end := status_copy[infectee, recovery_time]]
    }
    
    # Add the symptomatic infection to the event log
    env$event_log <- rbind(env$event_log, list(current_time, paste0("symptomatic infection ", p), infectee))
    
  }else{

    # Asymptomatic infections have reduced transmission probabilities
    env$transmission_parameters[
      infectee,
      (paste0("household_transmission_probability_", p)) :=
        transmission_within_household[p] * asymptomatic_relative_infectiousness[p]
    ]
    
    env$transmission_parameters[
      infectee,
      (paste0("global_transmission_probability_", p)) :=
        transmission_global[p] * asymptomatic_relative_infectiousness[p]
    ]
    
    # Record infection type as asymptomatic
    status_copy[infectee, infection_type := 2]

    env$event_log <- rbind(env$event_log, list(current_time, paste0("asymptomatic infection ", p), infectee))
  }
  
  # Write the updated pathogen-specific tables back into the simulation environment
  env$status[[p]] <- status_copy
  env$home_isolation[[p]] <- home_isolation_copy
}


# ----------------------------------------------------------
# Generate the next proposed contacts
# ----------------------------------------------------------
# Schedules one future household contact and one future global
# contact for infected individuals who do not already have one
# pending, subject to isolation restrictions.

generate_next_contact = function(env){
  
  # Identify all individuals who are currently infected with at least one pathogen
  infected <- which(env$status[[1]]$infected == TRUE | env$status[[2]]$infected == TRUE)
  
  # Among infected individuals, select those who do not yet have a household contact scheduled
  household_contacts <- setdiff(infected, which(env$next_contact$household$next_contact_time < Inf))
  
  # Among infected individuals, select those who do not yet have a global contact scheduled
  # and who are not currently in home isolation for either pathogen
  global_contacts <- setdiff(
    setdiff(
      infected, 
      which(env$next_contact$global$next_contact_time < Inf)
    ),
    c(
      env$home_isolation[[1]][env$home_isolation[[1]]$in_home_isolation==TRUE,]$id,
      env$home_isolation[[2]][env$home_isolation[[2]]$in_home_isolation==TRUE,]$id
    )
  )
  
  # Schedule the next household contact time for each eligible infected individual                 
  for(j in household_contacts){
    env$next_contact$household[j,next_contact_time := ifelse(env$transmission_parameters[j, household_contact_rate] != 0, # check whether there are any household members
                                                 rexp(1, env$transmission_parameters[j, household_contact_rate]) + env$current_time,
                                                 Inf)]
  }
  
  # Schedule the next global contact time for each eligible infected individual
  for(j in global_contacts){
    env$next_contact$global[
      j, 
      next_contact_time := rexp(1, env$transmission_parameters$global_contact_rate[j]) + env$current_time
    ]
  }
}


# ----------------------------------------------------------
# Generate vaccination times
# ----------------------------------------------------------
# Schedules vaccination times for both pathogens according to
# target coverage, start time, optional age weighting, and the
# rule governing whether the same individuals receive both
# vaccines.
#
# Two cases are handled:
#   A. Same recipients for both pathogens
#   B. Different recipients for each pathogen
# ----------------------------------------------------------

generate_vaccination_times = function(vaccination_coverage,
                                      vaccination_start_time,
                                      pathogen,
                                      vaccination_same_recipients,
                                      vaccination_age_weights,
                                      env){
  
  
  # --------------------------------------------------------
  # Helper: sample individuals with age-dependent weights
  # --------------------------------------------------------
  
  sample_weighted_by_age <- function(eligible_ids, n_select) {
    # Return no one if there are no eligible individuals or no vaccinations to assign
    if (length(eligible_ids) == 0 || n_select <= 0) {
      return(integer(0))
    }
    
    # Retrieve the age group of each eligible individual
    age_labels <- as.character(env$age_class[eligible_ids])
    
    # Assign age-specific sampling weights to the eligible individuals
    w <- vaccination_age_weights[age_labels]
    w[is.na(w)] <- 0
    
    # Keep only individuals with a strictly positive vaccination weight
    keep <- which(w > 0)
    if (length(keep) == 0) {
      return(integer(0))
    }
    
    eligible_ids <- eligible_ids[keep]
    w <- w[keep]
    
    # Do not attempt to sample more individuals than are available
    n_select <- min(n_select, length(eligible_ids))
    
    # Sample vaccination recipients without replacement using age-based weights
    sample(eligible_ids, size = n_select, prob = w, replace = FALSE)
  }
  
  # --------------------------------------------------------
  # Helper: draw a vaccination time during the rollout window
  # --------------------------------------------------------
  
  # length of the vaccination rollout window in days
  rollout_length <- 60
  # normal quantile used to calibrate the spread of rollout times
  z <- qnorm(0.975)
  
  draw_time <- function(start) {
    # Centre the rollout around the middle of the campaign window
    mean_t <- start + rollout_length / 2
    sd_t   <- rollout_length / (2 * z)
    
    # Draw a vaccination time and truncate it to the rollout window
    t <- rnorm(1, mean = mean_t, sd = sd_t)
    min(max(t, start), start + rollout_length)
  }
  
  # --------------------------------------------------------
  # Case A: same recipients for both pathogens
  # --------------------------------------------------------
  
  if (vaccination_same_recipients) {
    # target coverage for pathogen 1
    cov1 <- vaccination_coverage[1]
    # target coverage for pathogen 2
    cov2 <- vaccination_coverage[2]
    # shared coverage that can be assigned to the same individuals
    min_cov <- min(cov1, cov2)
    
    # Identify individuals not yet vaccinated against either pathogen
    non_vaccinated_both <- which(
      env$status[[ pathogen[1] ]]$vaccinated == FALSE &
        env$status[[ pathogen[2] ]]$vaccinated == FALSE
    )
    
    # Sample the shared set of vaccination recipients
    n_shared <- round(min_cov * env$network_size)
    shared <- sample_weighted_by_age(non_vaccinated_both, n_shared)
    
    # ------------------------------------------------------
    # A1. Same start date -> same vaccination time
    # ------------------------------------------------------
    
    if (vaccination_start_time[1] == vaccination_start_time[2]) {
      # Assign the same vaccination time for both pathogens
      for (i in shared) {
        t_shared <- draw_time(vaccination_start_time[1])
        env$next_vaccination[[ pathogen[1] ]]$vaccination_time[i] <- t_shared
        env$next_vaccination[[ pathogen[2] ]]$vaccination_time[i] <- t_shared
      }
      
    } else {
      
    # ----------------------------------------------------
    # A2. Different start dates -> different times
    # ----------------------------------------------------
      # Assign separate vaccination times for the two pathogen-specific campaigns
      for (i in shared) {
        t1 <- draw_time(vaccination_start_time[1])
        t2 <- draw_time(vaccination_start_time[2])
        
        env$next_vaccination[[ pathogen[1] ]]$vaccination_time[i] <- t1
        env$next_vaccination[[ pathogen[2] ]]$vaccination_time[i] <- t2
      }
    }
    
    # ------------------------------------------------------
    # Add extra recipients if one pathogen has higher coverage
    # ------------------------------------------------------
    # If pathogen 1 has higher target coverage, vaccinate additional individuals for pathogen 1 only
    if (cov1 > cov2) {
      n_extra <- round((cov1 - cov2) * env$network_size)
      pool <- setdiff(which(env$status[[ pathogen[1] ]]$vaccinated == FALSE), shared)
      extra <- sample_weighted_by_age(pool, n_extra)
      for (i in extra) {
        env$next_vaccination[[ pathogen[1] ]]$vaccination_time[i] <- draw_time(vaccination_start_time[1])
      }
    }
    
    # If pathogen 2 has higher target coverage, vaccinate additional individuals for pathogen 2 only
    if (cov2 > cov1) {
      n_extra <- round((cov2 - cov1) * env$network_size)
      pool <- setdiff(which(env$status[[ pathogen[2] ]]$vaccinated == FALSE), shared)
      extra <- sample_weighted_by_age(pool, n_extra)
      for (i in extra) {
        env$next_vaccination[[ pathogen[2] ]]$vaccination_time[i] <- draw_time(vaccination_start_time[2])
      }
    }
    
    # Exit after assigning all vaccination times for the shared-recipient case
    return(invisible(NULL))
  }
  
  # --------------------------------------------------------
  # Case B: different recipients per pathogen
  # --------------------------------------------------------
  
  for (p in 1:2) {
    # target vaccination coverage for pathogen p
    cov  <- vaccination_coverage[p]
    # vaccination campaign start time for pathogen p
    start <- vaccination_start_time[p]
    # number of individuals to vaccinate for pathogen p
    n_new <- round(cov * env$network_size)
    
    # Identify individuals not yet vaccinated against pathogen p
    non_vaccinated <- which(env$status[[ pathogen[p] ]]$vaccinated == FALSE)
    # Sample vaccination recipients using the age-based weighting scheme
    to_vacc <- sample_weighted_by_age(non_vaccinated, n_new)
    
    # Assign a vaccination time to each selected individual
    for (i in to_vacc) {
      env$next_vaccination[[ pathogen[p] ]]$vaccination_time[i] <- draw_time(start)
    }
  }
}



# ----------------------------------------------------------
# Identify the next event time and event type(s)
# ----------------------------------------------------------
# Updates the stored event times and returns all event types
# that are scheduled at the earliest time.

identify_next_event <- function(env){
  # Update the time of the next contact event across all scheduled household and global contacts
  env$events[, contact :=
               min(c(env$next_contact$household$next_contact_time,
                     env$next_contact$global$next_contact_time), na.rm = TRUE)]
  
  # Update the time of the next scheduled start of home isolation across both pathogens
  env$events[, home_isolation :=
               min(c(env$home_isolation[[1]]$start,
                     env$home_isolation[[2]]$start), na.rm = TRUE)]
  
  # Update the time of the next recovery event across both pathogens
  env$events[, recovery :=
               min(c(env$status[[1]]$recovery_time,
                     env$status[[2]]$recovery_time), na.rm = TRUE)]
  
  # Update the next scheduled vaccination time for pathogen 1
  env$events[, vaccination_time_1 := min(env$next_vaccination[[1]]$vaccination_time)]
  
  # Update the next scheduled vaccination time for pathogen 2
  env$events[, vaccination_time_2 := min(env$next_vaccination[[2]]$vaccination_time)]
  
  # Identify the earliest event time among all event types
  tmin <- min(unlist(env$events), na.rm = TRUE)
  
  # Collect all event types that occur at that earliest time
  next_events <- names(env$events)[unlist(env$events) == tmin]
  
  # Return the next event type(s) together with their event time
  return(list(type = next_events, time = tmin))
}


# ----------------------------------------------------------
# List all currently due contacts
# ----------------------------------------------------------
# Returns a combined table of household and global contacts
# whose scheduled time is equal to the earliest outstanding
# contact time.

list_next_contacts <- function(env){
  # Extract all scheduled global contacts that occur at the earliest contact time
  contacts_global <- env$next_contact$global[
    env$next_contact$global$next_contact_time == min(
      env$next_contact$global$next_contact_time,
      env$next_contact$household$next_contact_time
    ),
  ]
  
  # Label these contacts as global contacts
  try(contacts_global$type <- "global", silent = TRUE)
  
  # Extract all scheduled household contacts that occur at the earliest contact time
  contacts_household <- env$next_contact$household[
    env$next_contact$household$next_contact_time == min(
      env$next_contact$global$next_contact_time,
      env$next_contact$household$next_contact_time
    ),
  ]
  
  # Label these contacts as household contacts
  try(contacts_household$type <- "household", silent = TRUE)
  
  # Combine all contacts scheduled for the next contact event time
  contacts <- rbind(contacts_global, contacts_household)
  
  # Return the set of candidate next contacts
  return(contacts)
}















