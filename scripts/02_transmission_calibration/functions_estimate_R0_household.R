# ============================================================
# Calibrate transmission parameters to match a target R0
# ============================================================
# Searches for a community transmission scaling parameter q_g
# such that the resulting household-structured basic
# reproduction number (R0), estimated from repeated stochastic
# simulations, is close to a user-specified target value.
#
# ============================================================

calibrate_r0_household <- function(
    household_to_global_scaling,           # multiplicative factor linking within-household to community transmission: q_h = household_to_global_scaling * q_g
    tolerance,                             # acceptable absolute difference between estimated mean R0 and the target value
    R_target,                              # target basic reproduction number to calibrate to
    hh_networks,                           # household network object or list of household network objects used for R0 estimation
    n_sim_network,                         # number of network-level replicate evaluations used for each candidate q_g
    probability_asymptomatic,              # probability that a newly infected individual is asymptomatic
    asymptomatic_relative_infectiousness,  # relative infectiousness of asymptomatic infections
    lambda_g,                              # baseline community contact rate
    pathogen,                              # pathogen type determining the epidemiological parameters used in the R0 calculation
    quarantine_contact_reduction,          # multiplicative reduction in contact rate during quarantine
    quarantine_probability,                # probability that symptomatic infections isolate
    age_levels,
    global_contact_matrix,
    estimate_n_sim = 100,                  # number of stochastic household outbreak simulations passed to estimate_R0_household() per network evaluation
    q_g_init = 0.1,                        # initial candidate value for the community transmission scaling parameter q_g
    q_g_lower = 0,                         # lower bound of the search interval for q_g
    q_g_upper = 1,                         # upper bound of the search interval for q_g
    verbose = TRUE                         # logical indicator for printing progress messages during calibration
) {
  
  # ----------------------------------------------------------
  # 1. Input normalisation
  # ----------------------------------------------------------
  # Allow either:
  #   - a list of household networks, or
  #   - a single household network

  if (!is.list(hh_networks)) {
    hh_networks <- list(hh_networks)  # wrap a single household network in a list
  }
  
  if (is.null(age_levels)) {
    stop("`age_levels` must not be `NULL`.")
  }
  
  if (is.null(global_contact_matrix)) {
    stop("`global_contact_matrix` must not be `NULL`.")
  }
  
  
  # ----------------------------------------------------------
  # Helper: Estimate mean R0 for a candidate q_g
  # ----------------------------------------------------------
  # For a given candidate community transmission scaling parameter q_g:
  #
  #   1. compute the corresponding within-household transmission
  #      parameter q_h
  #   2. repeatedly sample a household network
  #   3. estimate R0 on that network
  #   4. average the resulting R0 estimates across replicates
  #
  # The returned value is the mean R0 associated with the
  # candidate q_g.
  evaluate_candidate_r0 <- function(n_sim_network, q_g_value) {
    
    # within-household transmission parameter implied by the candidate q_g
    q_h_value <- household_to_global_scaling * q_g_value  
    # storage for network-level R0 estimates
    r_values <- numeric(n_sim_network)                    
    
    for (i in seq_len(n_sim_network)) {
      
      # report the current network-level replicate
      if (verbose) {
        message("Calibration replicate: ", i, "/", n_sim_network)            
      }
      
      # randomly select one household network
      network_index <- sample(seq_along(hh_networks), size = 1)  
      # retrieve the selected household network
      hh_network <- hh_networks[[network_index]]                 
      
      r_values[i] <- estimate_R0_household(
        HH_network = hh_network,                                                     # selected household network    
        q_g = q_g_value,                                                             # candidate community transmission scaling parameter                                
        estimate_n_sim = estimate_n_sim,                                             # number of stochastic household outbreak simulations                          
        q_h = q_h_value,                                                             # within-household transmission parameter linked to q_g
        probability_asymptomatic = probability_asymptomatic,                         # probability of asymptomatic infection
        asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness, # relative infectiousness of asymptomatic infections
        lambda_g = lambda_g,                                                         # baseline community contact rate
        pathogen = pathogen,                                                         # pathogen type
        quarantine_contact_reduction = quarantine_contact_reduction,                 # reduction in contact during quarantine
        quarantine_probability = quarantine_probability,                              # probability that symptomatic infections isolate
        age_levels = age_levels,
        global_contact_matrix = global_contact_matrix
      )
    }
    
    mean(r_values)  # mean R0 across network-level replicate evaluations for this candidate q_g
  }
  
  
  # ----------------------------------------------------------
  # 2. Initial candidate
  # ----------------------------------------------------------
  # Start from the user-supplied initial candidate q_g and
  # compute the associated q_h and mean R0 estimate.
  q_g_current <- q_g_init                                  # current candidate value of the community transmission scaling parameter
  q_h_current <- household_to_global_scaling * q_g_current # current implied within-household transmission parameter
  
  q_g_min <- q_g_lower                                   # current lower bracket for q_g
  q_g_max <- q_g_upper                                   # current upper bracket for q_g
  
  iteration <- 1                                         # calibration iteration counter
  r_current <- evaluate_candidate_r0(n_sim_network, q_g_current)        # estimated mean R0 for the initial candidate
  
  # printing progress message
  if (verbose) {
    message(
      "Iteration ", iteration,
      ": target = ", R_target,
      ", mean R0 = ", round(r_current, 3),
      ", diff = ", round(abs(r_current - R_target), 3),
      ", q_g = ", round(q_g_current, 6),
      ", q_h = ", round(q_h_current, 6)
    )                                                    # report the calibration status for the initial candidate
  }
  
  
  # ----------------------------------------------------------
  # 4. Randomised bracket search
  # ----------------------------------------------------------
  # Repeatedly update q_g until the estimated mean R0 is within
  # the specified tolerance of the target R0.
  #
  # Logic:
  #   - if the current estimated R0 is too large, move q_g
  #     downward by updating the upper bracket
  #   - if the current estimated R0 is too small, move q_g
  #     upward by updating the lower bracket
  #
  # The next candidate q_g is drawn uniformly at random from the
  # updated bracket interval.
  #
  # Unlike the original implementation, the returned q_g is
  # always the value that actually produced the in-tolerance
  # estimate.
  while (abs(r_current - R_target) > tolerance) {
    
    iteration <- iteration + 1                           # move to the next calibration iteration
    
    if (r_current > R_target) {
      q_g_max <- q_g_current                             # current q_g becomes the new upper bracket because the estimated R0 is too large
      q_g_current <- stats::runif(1, min = q_g_min, max = q_g_max) # sample a new candidate below the current value
    } else {
      q_g_min <- q_g_current                             # current q_g becomes the new lower bracket because the estimated R0 is too small
      q_g_current <- stats::runif(1, min = q_g_min, max = q_g_max) # sample a new candidate above the current value
    }
    
    q_h_current <- household_to_global_scaling * q_g_current # update the implied within-household transmission parameter
    r_current <- evaluate_candidate_r0(n_sim_network, q_g_current)          # estimate mean R0 for the new candidate
    
    if (verbose) {
      message(
        "Iteration ", iteration,
        ": target = ", R_target,
        ", mean R0 = ", round(r_current, 3),
        ", diff = ", round(abs(r_current - R_target), 3),
        ", q_g = ", round(q_g_current, 6),
        ", q_h = ", round(q_h_current, 6)
      )                                                  # report the calibration status for the updated candidate
    }
  }
  
  
  # ----------------------------------------------------------
  # 5. Return calibrated transmission parameters
  # ----------------------------------------------------------
  # Return the candidate parameters that achieved an estimated
  # mean R0 within the requested tolerance of the target value.
  data.frame(
    q_g = q_g_current,   # calibrated community transmission scaling parameter
    beta.h = q_h_current # calibrated within-household transmission parameter implied by q_g
  )
}











# ----------------------------------------------------------
# Initialise household state
# ----------------------------------------------------------
# Creates the data structure that stores the epidemiological
# state of all household members at the start of a simulation.
# Each row corresponds to one individual in the household.

initialise_household_state <- function(
    household_ages,
    q_h
) {
  
  size <- length(household_ages)
  
  data.frame(
    member_id = 1:size,                 # index of the household member
    age_group = as.character(household_ages),
    infection_status = 0,               # 0 = susceptible, 1 = infectious, -1 = recovered
    recovery_time = Inf,                # scheduled recovery time (Inf if not infected)
    needs_contact_event = 0,            # indicator whether the individual currently needs a contact event scheduled
    q_h = rep((size - 1) * q_h , size), # within-household transmission/contact rate
    symptom_onset_time = Inf,           # symptom onset time (Inf if not scheduled)
    infection_time = Inf,               # time of infection (Inf if not infected)
    infection_type = 0,                 # 1 = symptomatic, 2 = asymptomatic, 3 = symptomatic with quarantine
    stringsAsFactors = FALSE
    )                
}


# ----------------------------------------------------------
# Initialise contact event structure
# ----------------------------------------------------------
# Creates the data structure that stores the next scheduled
# within-household contact events for each household member.
# Each row corresponds to one individual in the household.

initialise_contact_time <- function(
    household_state # household state data.frame created by initialise_household_state()
    ) {
  
  data.frame(
    member_id = household_state$member_id,                           # household member index
    next_contact_time = rep(NA, length(household_state$member_id)),  # time of next proposed contact event
    contact_target = rep(NA, length(household_state$member_id))      # household member targeted by the proposed contact
  )
}


# ----------------------------------------------------------
# Initialise event time structure
# ----------------------------------------------------------
# Creates the data structure that stores the scheduled time
# of the next possible events in the household outbreak
# simulation. These events determine the next transition in
# the stochastic simulation.

initialise_events <- function() {
  data.frame(
    next_contact_event_time = Inf, # next scheduled contact event in the household
    home_isolation_time = Inf,     # next scheduled symptom onset triggering home isolation
    recovery_event_time = Inf      # next scheduled recovery event
    )
}

# ----------------------------------------------------------
# Get pathogen-specific infectious period length
# ----------------------------------------------------------
# Returns the mean infectious period length associated with
# the selected pathogen. The value is used elsewhere in the
# household outbreak simulation and R0 calculation.

infectious_period_length <- function(
    pathogen   # pathogen type determining the mean infectious period length
){
  
  if(pathogen == "COVID-19" | pathogen == "OMICRON" | pathogen == "DELTA"){
    return(12)   # mean infectious period length for COVID-19 / Omicron / Delta
  }
  
  if(pathogen == "FLU-A"){
    return(8)    # mean infectious period length for influenza A
  }
  
  if(pathogen == "FLU-B"){
    return(4.8)  # mean infectious period length for influenza B
  }
  
  if(pathogen == "XP" | pathogen == "XS" | pathogen == "XA"){
    return(4)    # mean infectious period length for XP / XS / XA pathogen scenarios
  }
}



# ----------------------------------------------------------
# Get infectiousness profile over time since infection
# ----------------------------------------------------------
# Returns the infectiousness measure at time t after
# infection for the selected pathogen. This quantity is used
# as a time-dependent transmission probability weight in the
# household outbreak simulation.

infectiousness_profile <- function(
    t,         # time since infection
    pathogen   # pathogen type determining the infectiousness profile
){
  
  if(pathogen == "COVID-19" | pathogen == "DELTA" | pathogen == "OMICRON"){
    return(
      # gamma-shaped infectiousness profile for COVID-19 / Delta / Omicron, normalised over the infectious period
      dgamma(t, shape = 12, rate = 2.08) / (pgamma(15, shape = 12, rate = 2.08))
    )  
  }
  
  if (pathogen == "FLU-A"){
    return(
      # fitted gamma-shaped infectiousness profile for influenza A
      1.001592 * dgamma(t, shape = 4.604016, scale = 0.5922317)
    )  
  }
  
  if (pathogen == "FLU-B"){
    return(
      # gamma-shaped infectiousness profile for influenza B, normalised over the infectious period
      dgamma(t, shape = 3.5, rate = 1.15) / (pgamma(6.24, shape = 3.5, rate = 1.15))
    )  
  }
  
  if (pathogen == "RSV"){
    return(
      # gamma-shaped infectiousness profile for RSV, normalised over the infectious period
      dgamma(t, shape = 15, rate = 2.6) / (pgamma(12, shape = 15, rate = 2.6))
    )  
  }
  
  if (pathogen == "XP" | pathogen == "XS" | pathogen == "XA"){
    if (t <= 2){
      # linearly increasing infectiousness in the first half of the infectious period
      return(0.25 * t)      
    } else {
      # linearly decreasing infectiousness in the second half of the infectious period
      return(-0.25 * t + 1) 
    }
  }
}

# ----------------------------------------------------------
# Get pathogen-specific incubation period
# ----------------------------------------------------------
# Returns the incubation period (time from infection to
# symptom onset) for the selected pathogen. This value is
# used to schedule symptom onset events that may trigger
# quarantine or contact reduction.

incubation_period <- function(
    pathogen   # pathogen type determining the incubation period
){
  
  if(pathogen == "COVID-19" | pathogen == "DELTA" | pathogen == "OMICRON"){
    # return(rlnorm(1, meanlog = log(5.2), sdlog = log(1.7)))
    return(5.288462)   # fixed incubation period for COVID-19 / Delta / Omicron
  }
  
  if(pathogen == "FLU-A"){
    # return(rlnorm(1, meanlog = log(1.4), sdlog = log(1.51))) 
    return(2)          # fixed incubation period for influenza A
  }
  
  if(pathogen == "RSV"){
    return(
      rlnorm(1, meanlog = log(4.4), sdlog = log(1.24))
    )                # stochastic incubation period (log-normal) for RSV
  }
}





# ----------------------------------------------------------
# Compute outbreak summary (no quarantine scenario)
# ----------------------------------------------------------
# Computes summary statistics for a simulated household
# outbreak in the scenario without quarantine. These
# quantities are later used for the R0 decomposition.

compute_outbreak_summary_no_quarantine <- function(
    household_state,                        # data.frame containing the epidemiological state of the household
    beta_g,                                 # global transmission rate parameter
    asymptomatic_relative_infectiousness,    # relative infectiousness of asymptomatic infections
    age_levels,
    global_contact_matrix
    ) {
  
  infected_idx <- which(household_state$infection_status == -1)
  
  if (length(infected_idx) == 0) {
    stop("No recovered infected individuals found in `household_state`.")
  }
  
  global_contribution_by_age <- setNames(
    rep(0, length(age_levels)),
    age_levels
  )
  
  for (idx in infected_idx) {
    infector_age <- household_state$age_group[idx]
    
    infectiousness_multiplier <- if (
      household_state$infection_type[idx] == 2
    ) {
      asymptomatic_relative_infectiousness
    } else {
      1
    }
    
    global_contribution_by_age <-
      global_contribution_by_age +
      beta_g *
      infectiousness_multiplier *
      global_contact_matrix[infector_age, age_levels]
  }
  
  list(
    outbreak_size = length(infected_idx),
    global_transmission_contribution_by_age =
      global_contribution_by_age / length(infected_idx)
  )
}


# ----------------------------------------------------------
# Compute outbreak summary (quarantine branch scenario)
# ----------------------------------------------------------
# Computes summary statistics for a simulated household
# outbreak in the scenario with quarantine (q-branch).
# In this setting, individuals with infection_type = 3
# represent symptomatic cases subject to quarantine,
# contributing only partially (pre-symptomatic phase)
# to global transmission.

compute_outbreak_summary_qbranch <- function(
    household_state,
    beta_g,
    asymptomatic_relative_infectiousness,
    presymptomatic_infectiousness_fraction,
    age_levels,
    global_contact_matrix
) {
  infected_idx <- which(household_state$infection_status == -1)
  
  if (length(infected_idx) == 0) {
    stop("No recovered infected individuals found in `household_state`.")
  }
  
  global_contribution_by_age <- setNames(
    rep(0, length(age_levels)),
    age_levels
  )
  
  for (idx in infected_idx) {
    infector_age <- household_state$age_group[idx]
    
    infectiousness_multiplier <- if (
      household_state$infection_type[idx] == 2
    ) {
      asymptomatic_relative_infectiousness
    } else if (household_state$infection_type[idx] == 3) {
      presymptomatic_infectiousness_fraction
    } else {
      1
    }
    
    global_contribution_by_age <-
      global_contribution_by_age +
      beta_g *
      infectiousness_multiplier *
      global_contact_matrix[infector_age, age_levels]
  }
  
  list(
    outbreak_size = length(infected_idx),
    global_transmission_contribution_by_age =
      global_contribution_by_age / length(infected_idx)
  )
}


# ----------------------------------------------------------
# Update scheduled event times
# ----------------------------------------------------------
# Updates the event time structure after changes in the
# household state or contact schedule. The function stores
# the next upcoming contact event, recovery event, and
# symptom onset event that may trigger home isolation.
update_event_times <- function(
    events,           # data.frame storing the currently scheduled next event times
    contact_time,     # data.frame storing the next proposed contact event for each household member
    household_state   # data.frame containing the epidemiological state of the household
) {
  
  ifelse(
    # check whether any contact events are currently scheduled
    length(which(is.na(contact_time$next_contact_time) == FALSE)) > 0,   
    # earliest scheduled contact event
    events$next_contact_event_time <- min(contact_time$next_contact_time, na.rm = TRUE), 
    # no contact events scheduled
    events$next_contact_event_time <- Inf                                
  )
  
  # earliest scheduled recovery event
  events$recovery_event_time <- min(household_state$recovery_time, na.rm = TRUE) 
  # earliest scheduled symptom onset triggering home isolation
  events$home_isolation_time <- min(household_state$symptom_onset_time, na.rm = TRUE)    
  
  # updated event time structure
  events  
}

# ----------------------------------------------------------
# Select next event type
# ----------------------------------------------------------
# Determines which event occurs next in the simulation
# based on the smallest scheduled event time. If multiple
# events are scheduled at the same earliest time, one is
# selected at random to break ties.

select_next_event <- function(
    events   # data.frame containing the scheduled times of possible events
) {
  
  # identify event(s) with the earliest scheduled time
  next_events <- colnames(events)[min(events) == events]  
  
  # if multiple events occur at the same time
  if (length(next_events) > 1) {  
    # randomly select one event to proceed
    next_events <- sample(next_events, 1)                   
  }
  
  # name of the next event to execute
  next_events  
}


# ----------------------------------------------------------
# Simulate household outbreak
# ----------------------------------------------------------
# Simulates the stochastic spread of infection within a
# household, starting from a single primary case.
# The simulation tracks infection, recovery, contact
# events, and optionally home isolation/quarantine.
# At the end, it returns summary statistics for the
# realised outbreak.

simulate_household_outbreak <- function(
    household_ages,
    q_h,
    mu,
    probability_asymptomatic,
    asymptomatic_relative_infectiousness,
    pathogen,
    beta_g,
    age_levels,
    global_contact_matrix,
    quarantine = FALSE,
    primary_type = c("symptomatic",
                     "asymptomatic", 
                     "symptomatic_quarantine"), 
    quarantine_probability = 0,
    quarantine_contact_reduction = 0,
    summary_type = c("no_quarantine", "qbranch"),
    presymptomatic_infectiousness_fraction = NULL
) {
  
  size <- length(household_ages)
  
  if (is.null(age_levels)) {
    stop("`age_levels` must not be `NULL`.")
  }
  
  if (is.null(global_contact_matrix)) {
    stop("`global_contact_matrix` must not be `NULL`.")
  }
  
  if (is.null(rownames(global_contact_matrix)) ||
      is.null(colnames(global_contact_matrix))) {
    stop("`global_contact_matrix` must have row names and column names.")
  }
  
  if (!all(age_levels %in% rownames(global_contact_matrix))) {
    stop("All `age_levels` must appear in `rownames(global_contact_matrix)`.")
  }
  
  if (!all(age_levels %in% colnames(global_contact_matrix))) {
    stop("All `age_levels` must appear in `colnames(global_contact_matrix)`.")
  }
  
  if (!all(household_ages %in% age_levels)) {
    stop("All values in `household_ages` must appear in `age_levels`.")
  }
  
  # ensure valid primary case type is selected
  primary_type <- match.arg(primary_type)  
  # ensure valid summary type is selected
  summary_type <- match.arg(summary_type)  
  
  size <- length(household_ages)
  
  # initialise epidemiological state of the household
  household_state <- initialise_household_state(
    household_ages = household_ages,
    q_h = q_h
  )
  
  # randomly select the primary case
  primary <- sample(1:length(household_state$member_id), 1)   
  # primary case starts infectious
  household_state$infection_status[primary] <- 1     
  # schedule recovery of the primary case
  household_state$recovery_time[primary] <- mu   
  # primary case needs an initial contact event scheduled
  household_state$needs_contact_event[primary] <- 1     
  # infection starts at time 0
  household_state$infection_time[primary] <- 0                
  
  # primary case is symptomatic
  if (primary_type == "symptomatic") {
    household_state$infection_type[primary] <- 1              
    
  } else if (primary_type == "asymptomatic") {
    # reduce contact infectiousness for asymptomatic primary case
    household_state$q_h[primary] <- household_state$q_h[primary] * asymptomatic_relative_infectiousness 
    # primary case is asymptomatic
    household_state$infection_type[primary] <- 2              
    
  } else if (primary_type == "symptomatic_quarantine") {
    # schedule symptom onset for quarantined symptomatic primary case
    household_state$symptom_onset_time[primary] <- incubation_period(pathogen = pathogen) 
    # primary case is symptomatic and will isolate at symptom onset
    household_state$infection_type[primary] <- 3              
  }
  
  # initialise structure for scheduled contact events
  contact_time <- initialise_contact_time(household_state)    
  
  # simulation clock starts at time 0
  current_time <- 0                                           
  
  # initialise structure for next event times
  events <- initialise_events()                               
  
  # continue until no infectious individuals remain
  while (length(which(household_state$infection_status == 1)) > 0) { 
    # schedule a new contact event for each infectious individual that needs one
    for (i in which(household_state$needs_contact_event == 1)) {      
      # draw next contact time from an exponential waiting time
      contact_time$next_contact_time[i] <- rexp(1, household_state$q_h[i]) + current_time
      
      # all possible household contacts except self
      possible_contact_targets <- setdiff(
        household_state$member_id,
        household_state$member_id[i]
      )
      
      # contact event is now scheduled
      household_state$needs_contact_event[i] <- 0
      
      if (length(possible_contact_targets) > 1) {
        infectee <- sample(possible_contact_targets, 1)
      } else {
        infectee <- possible_contact_targets
      }
      
      contact_time$contact_target[i] <- infectee                 
    }
    
    # update next possible event times
    events <- update_event_times(events, contact_time, household_state) 
    # determine which type of event happens next
    next_events <- select_next_event(events)       
    # extract time of the next event
    next_event_time <- events[[next_events]]                                     
    
    if (next_events == "next_contact_event_time") {
      # advance simulation clock to the contact event time
      current_time <- next_event_time            
      # identify the individual making the contact
      infector <- which(contact_time$next_contact_time == current_time)  
      # identify the contacted individual
      infectee <- contact_time$contact_target[infector]                  
      
      # infection only possible if contacted individual is susceptible
      if (household_state$infection_status[infectee] == 0 &              
          runif(1) < infectiousness_profile(
            # infectiousness depends on time since infection of the infector
            t = current_time - household_state$infection_time[infector], 
            pathogen = pathogen
          )) {
        
        # infectee becomes infectious
        household_state$infection_status[infectee] <- 1   
        # schedule recovery for the new case
        household_state$recovery_time[infectee] <- current_time + mu   
        # default newly infected case is symptomatic
        household_state$infection_type[infectee] <- 1                    
        
        if (runif(1) < probability_asymptomatic) {
          # reduce infectiousness/contact rate for asymptomatic case
          household_state$q_h[infectee] <- household_state$q_h[infectee] * asymptomatic_relative_infectiousness 
          # classify new case as asymptomatic
          household_state$infection_type[infectee] <- 2                  
        } else {
          if (quarantine) {
            if (runif(1) < quarantine_probability) {
              # schedule symptom onset for quarantined symptomatic case
              household_state$symptom_onset_time[infectee] <- current_time + incubation_period(pathogen = pathogen) 
              # classify new case as symptomatic with quarantine
              household_state$infection_type[infectee] <- 3              
            }
          }
        }
        
        # store infection time of the new case
        household_state$infection_time[infectee] <- current_time      
        # newly infected individual needs a contact event scheduled
        household_state$needs_contact_event[infectee] <- 1           
        # infector also needs a new contact event scheduled
        household_state$needs_contact_event[infector] <- 1   
        # clear completed contact event for the infector
        contact_time[infector, 2:3] <- NA                                
        
      } else {
        # unsuccessful contact: infector still needs a new contact event
        household_state$needs_contact_event[infector] <- 1          
        # clear completed contact event for the infector
        contact_time[infector, 2:3] <- NA                                
      }
      
    } else if (next_events == "recovery_event_time") {
      # advance simulation clock to the recovery time
      current_time <- next_event_time                              
      # identify recovering individual(s)
      recovered <- which(household_state$recovery_time == current_time)  
      # remove scheduled recovery event
      household_state$recovery_time[recovered] <- Inf                    
      # recovered individuals are no longer infectious
      household_state$infection_status[recovered] <- -1                  
      # clear any pending contact event for recovered individuals
      contact_time[recovered, 2:3] <- rep(NA, 2)                         
      
    } else if (next_events == "home_isolation_time") {
      # advance simulation clock to the symptom onset / isolation time
      current_time <- next_event_time                                          
      # identify individual(s) developing symptoms now
      symptomatic <- which(household_state$symptom_onset_time == current_time)
      # remove scheduled symptom onset event
      household_state$symptom_onset_time[symptomatic] <- Inf             
      # clear any pending contact event at onset of home isolation
      contact_time[symptomatic, 2:3] <- rep(NA, 2)                       
      
      if (quarantine_contact_reduction != 0) {
        # reduce contact rate under quarantine
        household_state$q_h[symptomatic] <- household_state$q_h[symptomatic] * quarantine_contact_reduction
        # schedule a new contact event under the reduced contact rate
        household_state$needs_contact_event[symptomatic] <- 1            
      }
    }
  }
  
  return(
    list(
      household_state = household_state,
      primary_age = household_state$age_group[primary]
    )
  )
}



# ============================================================
# Estimate household-structured basic reproduction number (R0)
# ============================================================
# Estimates the basic reproduction number (R0) for a pathogen
# in a household-structured population using repeated
# stochastic household outbreak simulations and a
# branching-process / next-generation approximation.
#
# High-level structure:
#   1. Set pathogen-specific epidemiological parameters
#   2. Summarise household-size distribution from the network
#   3. Set pathogen-specific pre-symptomatic infectiousness mass
#   4. Enter one of two simulation branches:
#        - no quarantine
#        - quarantine enabled
#   5. Aggregate simulated household outcomes
#   6. Compute R0 from the resulting transmission quantities
#
# Notes:
#   - This function combines deterministic setup, stochastic
#     household outbreak simulation, and final aggregation.
#   - Comments are intended to clarify the logic without
#     changing code execution order or RNG usage.
# ============================================================

estimate_R0_household <- function(
    HH_network,                            # household contact network
    q_g,                                   # community transmission scaling parameter
    estimate_n_sim,                        # number of stochastic household simulations per household size
    q_h ,                                  # within-household transmission/contact parameter
    probability_asymptomatic,              # probability that a newly infected individual is asymptomatic
    asymptomatic_relative_infectiousness,  # relative infectiousness of asymptomatic individuals
    lambda_g,                              # baseline community contact rate
    pathogen,                              # pathogen type (determines epidemiological parameters)
    quarantine_contact_reduction,          # multiplicative reduction in within-household contact rate during quarantine
    quarantine_probability,                 # probability that symptomatic infections isolate
    age_levels,
    global_contact_matrix
){
  
  if (is.null(age_levels)) {
    stop("`age_levels` must not be `NULL`.")
  }

  if (is.null(global_contact_matrix)) {
    stop("`global_contact_matrix` must not be `NULL`.")
  }
  
  # ----------------------------------------------------------
  # 1. Epidemiological parameter setup
  # ----------------------------------------------------------
  # These quantities depend only on the selected pathogen and
  # the community transmission scaling inputs.
  
  mu <- infectious_period_length(pathogen = pathogen)   # mean infectious period length for the selected pathogen
  beta_g <- q_g * lambda_g                              # effective global transmission rate
  
  
  # ----------------------------------------------------------
  # 2. Household structure summary from the input network
  # ----------------------------------------------------------
  # Extract household identifiers and household sizes from the
  # input household network. These are used to reconstruct the
  # empirical household-size distribution represented in the
  # simulated population.
  
  household_id <- HH_network %v% "hh_id"                       # household identifier for each individual
  household_size <- HH_network %v% "hh_size"                   # household size for each individual
  age_group <- HH_network %v% "age_group"                      # age group for each individual
  
  n <- length(household_id)                                    # total number of individuals in the network
  m <- length(unique(household_id))                            # total number of households in the network
  
  household_ids_unique <- sort(unique(household_id))
  
  household_age_map <- lapply(household_ids_unique, function(id) {
    age_group[household_id == id]
  })
  names(household_age_map) <- as.character(household_ids_unique)
  
  household_age_map_by_size <- split(
    household_age_map,
    vapply(household_age_map, length, integer(1))
  )
  
  # Number of households of each household size:
  #   m.n[1] = number of size-1 households
  #   m.n[2] = number of size-2 households
  #   ...
  m.n <- rep(0, max(unique(household_size)))
  
  R0 <- NULL                                            # placeholder for the final R0 estimate
  
  for(i in 1:length(m.n)){
    m.n[i] <- length(unique(household_id[which(household_size == i)])) # count households of size i
  }
  
  h.n <- m.n / m                                        # household-size distribution: proportion of households of size 1, 2, 3, ...
  mu.h <- sum(h.n * (1:length(h.n)))                    # mean household size under the empirical household-size distribution
  
  # Only households of size >= 2 are simulated explicitly.
  # Size-1 households are handled analytically later.
  household_size.considered <- 2:max(household_size)
  
  missing_sizes <- setdiff(
    household_size.considered,
    as.integer(names(household_age_map_by_size))
  )
  
  if (length(missing_sizes) > 0) {
    stop(paste0("No empirical households found for household sizes: ", paste(missing_sizes, collapse = ", "), "."))
  }
  
  
  # ----------------------------------------------------------
  # 3. Pathogen-specific pre-symptomatic infectiousness mass
  # ----------------------------------------------------------
  # When quarantine is enabled, symptomatic individuals who
  # isolate are assumed to contribute only the fraction of their
  # infectiousness that occurs before symptom onset.
  #
  # This quantity is only needed in the quarantine branch.
  
  if (pathogen == "XA"){
    presymptomatic_infectiousness_fraction <- 0.875
  } else if (pathogen == "XS"){
    presymptomatic_infectiousness_fraction <- 0.5
  } else if (pathogen == "XP"){
    presymptomatic_infectiousness_fraction <- 0.125
  } else if (pathogen == "FLU-A"){
    presymptomatic_infectiousness_fraction <- 0.3187491
  } else if (pathogen == "COVID-19"){
    presymptomatic_infectiousness_fraction <- 0.4207456
  }
  
  
  # ----------------------------------------------------------
  # 4. Main simulation branch selection
  # ----------------------------------------------------------
  # Two modelling branches are considered:
  #
  #   A. quarantine_probability == 0
  #      No symptomatic infections isolate.
  #      Two infectious source types are tracked:
  #        1 = symptomatic
  #        2 = asymptomatic
  #
  #   B. quarantine_probability != 0
  #      Symptomatic infections may isolate.
  #      Three infectious source types are tracked:
  #        1 = symptomatic, no quarantine
  #        2 = asymptomatic
  #        3 = symptomatic, quarantine
  #
  # In both branches, repeated household outbreak simulations are
  # run separately for each household size and source type.
  
  if (quarantine_probability == 0){
    
    # --------------------------------------------------------
    # 4A. Storage objects for the no-quarantine branch
    # --------------------------------------------------------
    # For each household size s:
    #
    #   AR[[s]]
    #     final outbreak sizes from simulations started by a
    #     symptomatic primary case
    #
    #   AR.as[[s]]
    #     final outbreak sizes from simulations started by an
    #     asymptomatic primary case
    #
    #   global_transmission_contribution.s[[s]]
    #     average per-infected-individual between-household
    #     transmission contribution from outbreaks started by a
    #     symptomatic primary case
    #
    #   global_transmission_contribution.as[[s]]
    #     same quantity for outbreaks started by an asymptomatic
    #     primary case
    #
    # Each list element is initialised with a single 0 so that the
    # element exists even if no simulation values are appended.
    AR <- list()
    AR.as <- list()
    global_transmission_contribution.as <- list()
    global_transmission_contribution.s <- list()
    
    for (s in seq_len(max(unique(household_size)))) {
      AR[[s]] <- setNames(vector("list", length(age_levels)), age_levels)
      AR.as[[s]] <- setNames(vector("list", length(age_levels)), age_levels)
      global_transmission_contribution.s[[s]] <-
        setNames(vector("list", length(age_levels)), age_levels)
      global_transmission_contribution.as[[s]] <-
        setNames(vector("list", length(age_levels)), age_levels)
      
      for (age in age_levels) {
        AR[[s]][[age]] <- numeric(0)
        AR.as[[s]][[age]] <- numeric(0)
        global_transmission_contribution.s[[s]][[age]] <- list()
        global_transmission_contribution.as[[s]][[age]] <- list()
      }
    }
    
    
    # --------------------------------------------------------
    # 5. Stochastic household simulation (no quarantine)
    # --------------------------------------------------------
    # For each Monte Carlo replicate:
    #   - simulate one outbreak for each household size >= 2
    #     with a symptomatic primary case
    #   - simulate one outbreak for each household size >= 2
    #     with an asymptomatic primary case
    #
    # The simulation outputs are stored by household size and
    # source type.
    
    for (j in 1:estimate_n_sim){
      
      # ------------------------------------------------------
      # 5A. Symptomatic primary-case simulations
      # ------------------------------------------------------
      # Here the primary case is forced to be symptomatic.
      # No quarantine is applied in this branch.
      for (k in household_size.considered) {
        household_ages <-
          household_age_map_by_size[[as.character(k)]][[
            sample.int(
              length(household_age_map_by_size[[as.character(k)]]),
              1
            )
          ]]
        
        sim <- simulate_household_outbreak(
          household_ages = household_ages,
          q_h = q_h,
          mu = mu,
          probability_asymptomatic = probability_asymptomatic,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          pathogen = pathogen,
          beta_g = beta_g,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix,
          quarantine = FALSE,
          primary_type = "symptomatic",
          quarantine_probability = 0,
          quarantine_contact_reduction = 0,
          summary_type = "no_quarantine",
          presymptomatic_infectiousness_fraction = NULL
        )
        
        household_state <- sim$household_state
        primary_age <- sim$primary_age
        
        res <- compute_outbreak_summary_no_quarantine(
          household_state = household_state,
          beta_g = beta_g,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix
        )
        
        AR[[k]][[primary_age]] <- c(
          AR[[k]][[primary_age]],
          res$outbreak_size
        )
        
        global_transmission_contribution.s[[k]][[primary_age]] <- c(
          global_transmission_contribution.s[[k]][[primary_age]],
          list(res$global_transmission_contribution_by_age)
        )
      }
      
      
      # ------------------------------------------------------
      # 5B. Asymptomatic primary-case simulations
      # ------------------------------------------------------
      # Here the primary case is forced to be asymptomatic.
      # No quarantine is applied in this branch.
      for (k in household_size.considered) {
        household_ages <-
          household_age_map_by_size[[as.character(k)]][[
            sample.int(
              length(household_age_map_by_size[[as.character(k)]]),
              1
            )
          ]]
        
        sim <- simulate_household_outbreak(
          household_ages = household_ages,
          q_h = q_h,
          mu = mu,
          probability_asymptomatic = probability_asymptomatic,
          asymptomatic_relative_infectiousness = asymptomatic_relative_infectiousness,
          pathogen = pathogen,
          beta_g = beta_g,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix,
          quarantine = FALSE,
          primary_type = "asymptomatic",
          quarantine_probability = 0,
          quarantine_contact_reduction = 0,
          summary_type = "no_quarantine",
          presymptomatic_infectiousness_fraction = NULL
        )
        
        household_state <- sim$household_state
        primary_age <- sim$primary_age
        
        res <- compute_outbreak_summary_no_quarantine(
          household_state = household_state,
          beta_g = beta_g,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix
        )
        
        AR.as[[k]][[primary_age]] <- c(
          AR.as[[k]][[primary_age]],
          res$outbreak_size
        )
        
        global_transmission_contribution.as[[k]][[primary_age]] <- c(
          global_transmission_contribution.as[[k]][[primary_age]],
          list(res$global_transmission_contribution_by_age)
        )                                   # store average between-household transmission contribution
      }
    }
    
    
    # --------------------------------------------------------
    # 6. Aggregate household outcomes (no-quarantine branch)
    # --------------------------------------------------------
    # For each household size, compute:
    #   - mean final outbreak size
    #   - mean between-household transmission contribution
    #
    # Quantities are kept separate for:
    #   a = asymptomatic source households
    #   s = symptomatic source households
    #
    # Important indexing convention:
    #   entry [1] corresponds to households of size 1
    #   entry [2] corresponds to households of size 2
    #   ...
    
    ar.s <- setNames(vector("list", length(age_levels)), age_levels)
    ar.a <- setNames(vector("list", length(age_levels)), age_levels)
    
    bg.s <- setNames(vector("list", length(age_levels)), age_levels)
    bg.a <- setNames(vector("list", length(age_levels)), age_levels)
    
    for (source_age in age_levels) {
      ar.s[[source_age]] <- numeric(max(unique(household_size)))
      ar.a[[source_age]] <- numeric(max(unique(household_size)))
      
      ar.s[[source_age]][1] <- 1
      ar.a[[source_age]][1] <- 1
      
      bg.s[[source_age]] <- vector("list", max(unique(household_size)))
      bg.a[[source_age]] <- vector("list", max(unique(household_size)))
      
      bg.s[[source_age]][[1]] <- setNames(rep(beta_g, length(age_levels)), age_levels)
      bg.a[[source_age]][[1]] <- setNames(
        rep(beta_g * asymptomatic_relative_infectiousness, length(age_levels)),
        age_levels
      )
    }
    
    mean_age_vector <- function(x, age_levels) {
      if (length(x) == 0) {
        return(setNames(rep(0, length(age_levels)), age_levels))
      }
      
      mat <- do.call(rbind, x)
      colMeans(mat)
    }
    
    for (s in 2:max(unique(household_size))) {
      for (source_age in age_levels) {
        ar.a[[source_age]][s] <- if (
          length(AR.as[[s]][[source_age]]) > 0
        ) {
          mean(AR.as[[s]][[source_age]])
        } else {
          0
        }
        
        ar.s[[source_age]][s] <- if (
          length(AR[[s]][[source_age]]) > 0
        ) {
          mean(AR[[s]][[source_age]])
        } else {
          0
        }
        
        bg.s[[source_age]][[s]] <- mean_age_vector(
          global_transmission_contribution.s[[s]][[source_age]],
          age_levels
        )
        
        bg.a[[source_age]][[s]] <- mean_age_vector(
          global_transmission_contribution.as[[s]][[source_age]],
          age_levels
        )
      }
    }
    
    # --------------------------------------------------------
    # 7. Construct the age-structured next-generation matrix
    #    for the no-quarantine branch
    # --------------------------------------------------------
    
    pa <- probability_asymptomatic
    
    source_states <- expand.grid(
      source_type = c("a", "s"),
      source_age = age_levels,
      stringsAsFactors = FALSE
    )
    
    ngen.mat <- matrix(
      0,
      nrow = nrow(source_states),
      ncol = nrow(source_states),
      dimnames = list(
        paste(source_states$source_type, source_states$source_age, sep = "_"),
        paste(source_states$source_type, source_states$source_age, sep = "_")
      )
    )
    
    FsH.a <- setNames(numeric(length(age_levels)), age_levels)
    FsH.s <- setNames(numeric(length(age_levels)), age_levels)
    
    beta_g.a <- setNames(vector("list", length(age_levels)), age_levels)
    beta_g.s <- setNames(vector("list", length(age_levels)), age_levels)
    
    for (source_age in age_levels) {
      FsH.a[source_age] <- sum(ar.a[[source_age]] * h.n)
      FsH.s[source_age] <- sum(ar.s[[source_age]] * h.n)
      
      beta_g.a[[source_age]] <- Reduce(
        `+`,
        Map(function(bg_vec, weight) bg_vec * weight, bg.a[[source_age]], h.n)
      )
      
      beta_g.s[[source_age]] <- Reduce(
        `+`,
        Map(function(bg_vec, weight) bg_vec * weight, bg.s[[source_age]], h.n)
      )
    }
    
    for (src_age in age_levels) {
      row_a <- paste("a", src_age, sep = "_")
      row_s <- paste("s", src_age, sep = "_")
      
      for (tgt_age in age_levels) {
        col_a <- paste("a", tgt_age, sep = "_")
        col_s <- paste("s", tgt_age, sep = "_")
        
        ngen.mat[row_a, col_a] <-
          FsH.a[src_age] * beta_g.a[[src_age]][tgt_age] * pa
        ngen.mat[row_a, col_s] <-
          FsH.a[src_age] * beta_g.a[[src_age]][tgt_age] * (1 - pa)
        
        ngen.mat[row_s, col_a] <-
          FsH.s[src_age] * beta_g.s[[src_age]][tgt_age] * pa
        ngen.mat[row_s, col_s] <-
          FsH.s[src_age] * beta_g.s[[src_age]][tgt_age] * (1 - pa)
      }
    }
    
    R0 <- Re(eigen(ngen.mat)$values[1])
    
  } else {
    
    # --------------------------------------------------------
    # 8. Storage objects for the quarantine branch
    # --------------------------------------------------------
    
    AR <- list()
    AR.as <- list()
    AR.sc <- list()
    global_transmission_contribution.as <- list()
    global_transmission_contribution.s <- list()
    global_transmission_contribution.sc <- list()
    
    for (s in seq_len(max(unique(household_size)))) {
      AR[[s]] <- setNames(vector("list", length(age_levels)), age_levels)
      AR.as[[s]] <- setNames(vector("list", length(age_levels)), age_levels)
      AR.sc[[s]] <- setNames(vector("list", length(age_levels)), age_levels)
      
      global_transmission_contribution.s[[s]] <-
        setNames(vector("list", length(age_levels)), age_levels)
      global_transmission_contribution.as[[s]] <-
        setNames(vector("list", length(age_levels)), age_levels)
      global_transmission_contribution.sc[[s]] <-
        setNames(vector("list", length(age_levels)), age_levels)
      
      for (age in age_levels) {
        AR[[s]][[age]] <- numeric(0)
        AR.as[[s]][[age]] <- numeric(0)
        AR.sc[[s]][[age]] <- numeric(0)
        
        global_transmission_contribution.s[[s]][[age]] <- list()
        global_transmission_contribution.as[[s]][[age]] <- list()
        global_transmission_contribution.sc[[s]][[age]] <- list()
      }
    }    
    
    
    # --------------------------------------------------------
    # 9. Stochastic household simulation (quarantine branch)
    # --------------------------------------------------------
    # For each Monte Carlo replicate and each household size >= 2,
    # simulate outbreaks for three different primary-case types:
    #
    #   9A. symptomatic, no quarantine
    #   9B. asymptomatic
    #   9C. symptomatic, quarantine
    #
    # This makes the source-type structure explicit for the later
    # 3 x 3 next-generation matrix.
    
    for (j in 1:estimate_n_sim){        
      
      # ------------------------------------------------------
      # 9A. Symptomatic non-quarantining primary-case simulations
      # ------------------------------------------------------
      # The primary case is forced to be symptomatic and is
      # treated as a non-quarantining source type.
      for (k in household_size.considered) {
        household_ages <-
          household_age_map_by_size[[as.character(k)]][[
            sample.int(
              length(household_age_map_by_size[[as.character(k)]]),
              1
            )
          ]]
        
        sim <- simulate_household_outbreak(
          household_ages = household_ages,
          q_h = q_h,
          mu = mu,
          probability_asymptomatic = probability_asymptomatic,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          pathogen = pathogen,
          beta_g = beta_g,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix,
          quarantine = TRUE,
          primary_type = "symptomatic",
          quarantine_probability = quarantine_probability,
          quarantine_contact_reduction = quarantine_contact_reduction,
          summary_type = "qbranch",
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction
        )
        
        household_state <- sim$household_state
        primary_age <- sim$primary_age
        
        res <- compute_outbreak_summary_qbranch(
          household_state = household_state,
          beta_g = beta_g,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix
        )
        AR[[k]][[primary_age]] <- c(
          AR[[k]][[primary_age]],
          res$outbreak_size
        )
        
        global_transmission_contribution.s[[k]][[primary_age]] <- c(
          global_transmission_contribution.s[[k]][[primary_age]],
          list(res$global_transmission_contribution_by_age)
        )
        
      }
      
      
      # ------------------------------------------------------
      # 9B. Asymptomatic primary-case simulations
      # ------------------------------------------------------
      # The primary case is forced to be asymptomatic.
      for (k in household_size.considered) {
        household_ages <-
          household_age_map_by_size[[as.character(k)]][[
            sample.int(
              length(household_age_map_by_size[[as.character(k)]]),
              1
            )
          ]]
        
        sim <- simulate_household_outbreak(
          household_ages = household_ages,
          q_h = q_h,
          mu = mu,
          probability_asymptomatic = probability_asymptomatic,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          pathogen = pathogen,
          beta_g = beta_g,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix,
          quarantine = TRUE,
          primary_type = "asymptomatic",
          quarantine_probability = quarantine_probability,
          quarantine_contact_reduction = quarantine_contact_reduction,
          summary_type = "qbranch",
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction
        )
        
        household_state <- sim$household_state
        primary_age <- sim$primary_age
        
        res <- compute_outbreak_summary_qbranch(
          household_state = household_state,
          beta_g = beta_g,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix
        )
        
        AR.as[[k]][[primary_age]] <- c(
          AR.as[[k]][[primary_age]],
          res$outbreak_size
        )
        
        global_transmission_contribution.as[[k]][[primary_age]] <- c(
          global_transmission_contribution.as[[k]][[primary_age]],
          list(res$global_transmission_contribution_by_age)
        )
      }
      
      
      # ------------------------------------------------------
      # 9C. Symptomatic quarantining primary-case simulations
      # ------------------------------------------------------
      # The primary case is forced to be symptomatic and
      # quarantining. Its between-household transmission
      # contribution is therefore restricted to the pre-symptomatic
      # infectiousness fraction.
      for (k in household_size.considered) {
        household_ages <-
          household_age_map_by_size[[as.character(k)]][[
            sample.int(
              length(household_age_map_by_size[[as.character(k)]]),
              1
            )
          ]]
        
        sim <- simulate_household_outbreak(
          household_ages = household_ages,
          q_h = q_h,
          mu = mu,
          probability_asymptomatic = probability_asymptomatic,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          pathogen = pathogen,
          beta_g = beta_g,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix,
          quarantine = TRUE,
          primary_type = "symptomatic_quarantine",
          quarantine_probability = quarantine_probability,
          quarantine_contact_reduction = quarantine_contact_reduction,
          summary_type = "qbranch",
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction
        )
        
        household_state <- sim$household_state
        primary_age <- sim$primary_age
        
        res <- compute_outbreak_summary_qbranch(
          household_state = household_state,
          beta_g = beta_g,
          asymptomatic_relative_infectiousness =
            asymptomatic_relative_infectiousness,
          presymptomatic_infectiousness_fraction =
            presymptomatic_infectiousness_fraction,
          age_levels = age_levels,
          global_contact_matrix = global_contact_matrix
        )
        
        AR.sc[[k]][[primary_age]] <- c(
          AR.sc[[k]][[primary_age]],
          res$outbreak_size
        )
        
        global_transmission_contribution.sc[[k]][[primary_age]] <- c(
          global_transmission_contribution.sc[[k]][[primary_age]],
          list(res$global_transmission_contribution_by_age)
        )
      }
    }
    
    
    # --------------------------------------------------------
    # 10. Aggregate household outcomes (quarantine branch)
    # --------------------------------------------------------
    # For each household size, compute:
    #   - mean final outbreak size
    #   - mean between-household transmission contribution
    #
    # Quantities are kept separate for the three source types:
    #   a   = asymptomatic
    #   s   = symptomatic non-quarantining
    #   sc  = symptomatic quarantining
    
    ar.s <- setNames(vector("list", length(age_levels)), age_levels)
    ar.a <- setNames(vector("list", length(age_levels)), age_levels)
    ar.sc <- setNames(vector("list", length(age_levels)), age_levels)
    
    bg.s <- setNames(vector("list", length(age_levels)), age_levels)
    bg.a <- setNames(vector("list", length(age_levels)), age_levels)
    bg.sc <- setNames(vector("list", length(age_levels)), age_levels)
    
    for (source_age in age_levels) {
      ar.s[[source_age]] <- numeric(max(unique(household_size)))
      ar.a[[source_age]] <- numeric(max(unique(household_size)))
      ar.sc[[source_age]] <- numeric(max(unique(household_size)))
      
      ar.s[[source_age]][1] <- 1
      ar.a[[source_age]][1] <- 1
      ar.sc[[source_age]][1] <- 1
      
      bg.s[[source_age]] <- vector("list", max(unique(household_size)))
      bg.a[[source_age]] <- vector("list", max(unique(household_size)))
      bg.sc[[source_age]] <- vector("list", max(unique(household_size)))
      
      bg.s[[source_age]][[1]] <- setNames(rep(beta_g, length(age_levels)), age_levels)
      bg.a[[source_age]][[1]] <- setNames(
        rep(beta_g * asymptomatic_relative_infectiousness, length(age_levels)),
        age_levels
      )
      bg.sc[[source_age]][[1]] <- setNames(
        rep(beta_g * presymptomatic_infectiousness_fraction, length(age_levels)),
        age_levels
      )
    }
    
    mean_age_vector <- function(x, age_levels) {
      if (length(x) == 0) {
        return(setNames(rep(0, length(age_levels)), age_levels))
      }
      
      mat <- do.call(rbind, x)
      colMeans(mat)
    }
    
    for (s in 2:max(unique(household_size))) {
      for (source_age in age_levels) {
        ar.a[[source_age]][s] <- if (
          length(AR.as[[s]][[source_age]]) > 0
        ) {
          mean(AR.as[[s]][[source_age]])
        } else {
          0
        }
        
        ar.s[[source_age]][s] <- if (
          length(AR[[s]][[source_age]]) > 0
        ) {
          mean(AR[[s]][[source_age]])
        } else {
          0
        }
        
        ar.sc[[source_age]][s] <- if (
          length(AR.sc[[s]][[source_age]]) > 0
        ) {
          mean(AR.sc[[s]][[source_age]])
        } else {
          0
        }
        
        bg.s[[source_age]][[s]] <- mean_age_vector(
          global_transmission_contribution.s[[s]][[source_age]],
          age_levels
        )
        
        bg.a[[source_age]][[s]] <- mean_age_vector(
          global_transmission_contribution.as[[s]][[source_age]],
          age_levels
        )
        
        bg.sc[[source_age]][[s]] <- mean_age_vector(
          global_transmission_contribution.sc[[s]][[source_age]],
          age_levels
        )
      }
    }
    
    FsH.a <- setNames(numeric(length(age_levels)), age_levels)
    FsH.s <- setNames(numeric(length(age_levels)), age_levels)
    FsH.sc <- setNames(numeric(length(age_levels)), age_levels)
    
    beta_g.a <- setNames(vector("list", length(age_levels)), age_levels)
    beta_g.s <- setNames(vector("list", length(age_levels)), age_levels)
    beta_g.sc <- setNames(vector("list", length(age_levels)), age_levels)
    
    for (source_age in age_levels) {
      FsH.a[source_age] <- sum(ar.a[[source_age]] * h.n)
      FsH.s[source_age] <- sum(ar.s[[source_age]] * h.n)
      FsH.sc[source_age] <- sum(ar.sc[[source_age]] * h.n)
      
      beta_g.a[[source_age]] <- Reduce(
        `+`,
        Map(function(bg_vec, weight) bg_vec * weight, bg.a[[source_age]], h.n)
      )
      
      beta_g.s[[source_age]] <- Reduce(
        `+`,
        Map(function(bg_vec, weight) bg_vec * weight, bg.s[[source_age]], h.n)
      )
      
      beta_g.sc[[source_age]] <- Reduce(
        `+`,
        Map(function(bg_vec, weight) bg_vec * weight, bg.sc[[source_age]], h.n)
      )
    }
    
    
    # --------------------------------------------------------
    # 11. Aggregate household-level quantities over the
    #     household-size distribution
    # --------------------------------------------------------
    # The vectors ar.* and bg.* still vary by household size.
    # Here they are averaged over the empirical household-size
    # distribution h.n.
    #
    # Resulting quantities:
    #
    #   FsH.a
    #     mean household final outbreak size for asymptomatic
    #     source households
    #
    #   FsH.s
    #     mean household final outbreak size for symptomatic
    #     non-quarantining source households
    #
    #   FsH.sc
    #     mean household final outbreak size for symptomatic
    #     quarantining source households
    #
    #   beta_g.a
    #     mean between-household transmission contribution for
    #     asymptomatic source households
    #
    #   beta_g.s
    #     mean between-household transmission contribution for
    #     symptomatic non-quarantining source households
    #
    #   beta_g.sc
    #     mean between-household transmission contribution for
    #     symptomatic quarantining source households
    
    
    
    # --------------------------------------------------------
    # 12. Build the 3 x 3 next-generation matrix
    # --------------------------------------------------------
    # In the quarantine branch, offspring are classified into
    # three infectious source types:
    #
    #   a   = asymptomatic
    #   s   = symptomatic non-quarantining
    #   sc  = symptomatic quarantining
    #
    # Matrix entry naming convention:
    #   m.xy = expected number of offspring of type y produced
    #          by one source of type x
    #
    # For example:
    #   m.as  = asymptomatic source -> symptomatic non-quarantining offspring
    #   m.asc = asymptomatic source -> symptomatic quarantining offspring
    #   m.sca = symptomatic quarantining source -> asymptomatic offspring
    #
    # The offspring type probabilities are determined as follows:
    #   - with probability probability_asymptomatic, the offspring infection is
    #     asymptomatic
    #   - with probability (1 - probability_asymptomatic), the offspring
    #     infection is symptomatic
    #   - conditional on being symptomatic, it is:
    #         non-quarantining with probability (1 - quarantine_probability)
    #         quarantining with probability quarantine_probability
    
    # --------------------------------------------------------
    # 12. Build the age-structured next-generation matrix
    #     for the quarantine branch
    # --------------------------------------------------------
    
    pa <- probability_asymptomatic
    n_age <- length(age_levels)
    
    source_states <- expand.grid(
      source_type = c("a", "s", "sc"),
      source_age = age_levels,
      stringsAsFactors = FALSE
    )
    
    R0.M <- matrix(
      0,
      nrow = nrow(source_states),
      ncol = nrow(source_states),
      dimnames = list(
        paste(source_states$source_type, source_states$source_age, sep = "_"),
        paste(source_states$source_type, source_states$source_age, sep = "_")
      )
    )
    
    for (src_age in age_levels) {
      row_a <- paste("a", src_age, sep = "_")
      row_s <- paste("s", src_age, sep = "_")
      row_sc <- paste("sc", src_age, sep = "_")
      
      for (tgt_age in age_levels) {
        col_a <- paste("a", tgt_age, sep = "_")
        col_s <- paste("s", tgt_age, sep = "_")
        col_sc <- paste("sc", tgt_age, sep = "_")
        
        R0.M[row_a, col_a] <-
          FsH.a[src_age] * beta_g.a[[src_age]][tgt_age] * pa
        R0.M[row_a, col_s] <-
          FsH.a[src_age] * beta_g.a[[src_age]][tgt_age] *
          (1 - pa) * (1 - quarantine_probability)
        R0.M[row_a, col_sc] <-
          FsH.a[src_age] * beta_g.a[[src_age]][tgt_age] *
          (1 - pa) * quarantine_probability
        
        R0.M[row_s, col_a] <-
          FsH.s[src_age] * beta_g.s[[src_age]][tgt_age] * pa
        R0.M[row_s, col_s] <-
          FsH.s[src_age] * beta_g.s[[src_age]][tgt_age] *
          (1 - pa) * (1 - quarantine_probability)
        R0.M[row_s, col_sc] <-
          FsH.s[src_age] * beta_g.s[[src_age]][tgt_age] *
          (1 - pa) * quarantine_probability
        
        R0.M[row_sc, col_a] <-
          FsH.sc[src_age] * beta_g.sc[[src_age]][tgt_age] * pa
        R0.M[row_sc, col_s] <-
          FsH.sc[src_age] * beta_g.sc[[src_age]][tgt_age] *
          (1 - pa) * (1 - quarantine_probability)
        R0.M[row_sc, col_sc] <-
          FsH.sc[src_age] * beta_g.sc[[src_age]][tgt_age] *
          (1 - pa) * quarantine_probability
      }
    }
    
    # --------------------------------------------------------
    # 13. Compute R0 from the dominant eigenvalue
    # --------------------------------------------------------
    R0 <- Re(eigen(R0.M)$values[1])
  }
  
  
  # ----------------------------------------------------------
  # 14. Return final reproduction number estimate
  # ----------------------------------------------------------
  return(R0)
}



