create_curve <- function(xeva, drugid=NULL, min_timepoints=4){
  if(is.null(drugid)) drugid <- setdiff(sample(xeva@drug$drug.id, 4), "untreated")
  models <- xeva@model %>% 
    dplyr::filter(drug %in% drugid) %>%
    dplyr::select(c(patient.id, drug)) %>% unique
  
  ## Get some example datasets to work with
  dfps <- apply(models, 1, function(mi){
    dfp_i <- getExperiment(object=xeva, patient.id = mi['patient.id'],
                           drug=mi['drug'], control.name='untreated')$batch 
    if(length(unique(dfp_i$exp.type))  == 2 &
        all(table(dfp_i$exp.type) > min_timepoints)){
      dfp_i
    } else {
      NULL
    }
  })
  dfps <- dfps[which(!sapply(dfps, is.null))]
  
  dats <- lapply(names(dfps), function(dfp_id){
    dat <- dfps[[dfp_id]]
    .getInterpolation(dat, seq(0, max(dat$time), by=2)) %>%
      dplyr::mutate(ID=dfp_id)
  })
  
  dat_all <- do.call(rbind, dats)
  treatment_all <- dat_all %>% 
    dplyr::filter(!is.na(x2))
  
  
}

.arima <- function(){
  
}

.xhmm <- function(trxdat){
  # trxdat <- dats
  require(depmixS4)
  # 1. Prepare data: Calculate daily percentage change in volume for each treated tumor.
  rate_data <- lapply(trxdat, function(i){
    volumes <- i %>%
      dplyr::filter(!is.na(x2)) %>%
      pull(x2)
    data.frame("vc"=diff((volumes)),
               "ID"=unique(i$ID))
  }) %>% do.call(rbind, .)
  nsteps <- rate_data %>% 
    group_by(ID) %>% 
    summarise(N = n()) %>% 
    pull(N)
  
  # 2. Define the HMM structure (3 states: Growth, Stable, Shrinkage)
  model = depmixS4::depmix(
    response = vc ~ 1,
    data = rate_data,
    nstates = 3,
    family = gaussian(), # Assuming rates are normally distributed
    ntimes = nsteps
  )

  # 3. Fit the model
  set.seed(42) # For reproducibility
  fitted_hmm = depmixS4::fit(model, emcontrol=depmixS4::em.control(random.start=TRUE)) 
  posterior_states = depmixS4::posterior(fitted_hmm)
  
  # 4. Simulate data
  sim_obj <- depmixS4::simulate(fitted_hmm, nsim = 6)
  simulated_data <- sim_obj@data
  simulated_rates <- sim_obj@response
  length(simulated_rates)
  
  simulated_rates = depmixS4::simulate(fitted_hmm, nsim = 6, what="response")@response
  exp(simulated_rates[[t-1]])
  # Convert the simulated rates back to Volume (V_t)
  # V_t = V_{t-1} * exp(r_t)
  
  V0 = 200 # Starting volume
  synthetic_volume = numeric(6)
  synthetic_volume[1] = V0
  
  for (t in 2:6) {
    # V_t = V_{t-1} * exp(r_t)
    synthetic_volume[t] = synthetic_volume[t-1] * exp(simulated_rates[[t-1]][[1]]) 
    # Note: simulated_rates has nsim-1 elements if used as a differential series
  }
  
}




