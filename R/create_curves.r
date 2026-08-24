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





