library(PDXai)

# ------------------------------------------------------------------------------
# 7. Build Longitudinal Tumor Datasets
# ------------------------------------------------------------------------------

dfps <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
  if(ds_i == 'cfi945'){
    dfps_i <- apply(datasets[[ds_i]]$batch.patients, 1, function(bpid){
      if(exp_use=='model'){
        model_tmp <- Xeva::getExperiment(object=xeva_pred,
                                         patient.id=bpid['patient'],
                                         batch=bpid['batch'],
                                         drug=datasets[[ds_i]]$drug, control.name='H2O')$model %>%
          dplyr::select(c(model.id, time, volume, exp.type)) %>%
          dplyr::mutate(drug.name = datasets[[ds_i]]$drug,
                        upper=NA,
                        lower=NA,
                        patient=bpid['patient']) %>%
          magrittr::set_colnames(., c('model.id', 'time', 'mean', 'exp.type',
                                      'drug.name', 'upper', 'lower', 'patient'))
        model_dfps <- split(model_tmp,f=gsub("^.*\\.", "", model_tmp$model.id))
        keep_idx <- which(sapply(model_dfps, function(i) length(unique(i$exp.type))==2))
        model_dfps[keep_idx]
      } else if(exp_use == 'batch'){
        Xeva::getExperiment(object=xeva_pred,
                            patient.id=bpid['patient'],
                            batch=bpid['batch'],
                            drug=datasets[[ds_i]]$drug,
                            control.name='H2O',
                            max.time=max_timepoints)$batch %>%
          dplyr::mutate(drug.name = datasets[[ds_i]]$drug)
      }
    }) %>% setNames(., batch.patient.map$batch)
    if(exp_use=='model') dfps_i <- unlist(dfps_i, recursive = F)
  } else {
    if("UID" %in% colnames(datasets[[ds_i]])) {
      uids <- datasets[[ds_i]]$UID
    } else {
      uids <- datasets[[ds_i]]$patient_id
    }
    dfps_i <- apply(datasets[[ds_i]], 1, function(ds_row_i){
      Xeva::getExperiment(object=xeva, patient.id=ds_row_i['patient_id'],
                          drug=ds_row_i['drug'], control.name=control_name,
                          max.time=max_timepoints)$batch
    }) %>%
      setNames(., uids)
  }

  # Filter for only samples that have a minimum timepoint
  idx <- sapply(dfps_i, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2 &
       all(table(dfp_i$exp.type) > min_timepoints))
  }) %>% which()
  dfps_i <- dfps_i[idx]
  return(dfps_i)
})
# saveRDS(dfps, file="~/git/PDXai/data/dfps.rds")


# ------------------------------------------------------------------------------
# 8. Add Non-Discriminatory Training Cohort
# ------------------------------------------------------------------------------

if(add_balanced_nd_cohort){
  dfps_nds <- unlist(dfps_nd, recursive=F)
  dfps_nds<- dfps_nds[which(!sapply(dfps_nds, is.null))]
  # sapply(dfps_nds, dim) %>% do.call(rbind, .)
  dfps$balanced <- c(dfps$balance, dfps_nds)
  nd_df <- data.frame(dataset='balanced',
                      UID=names(dfps_nds),
                      Response=ifelse(grepl("^PD", names(dfps_nds)), "PD", "ND"),
                      patient_id=seq_along(dfps_nds),
                      drug="Simulated")
  datasets[[train_ds_i]] <- rbind(datasets[[train_ds_i]],
                                  nd_df)
}


