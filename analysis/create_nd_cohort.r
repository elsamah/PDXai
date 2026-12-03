### Bit of code to take the balanced training dataset
## and randomly sample from one class of mRECIST criteria
## such as PR.  Take the treatment-arm from any two samples and 
## and create [class_nsize] number of "synthetic" curves by
## treating one sample as the treatment and one as the control-arm.
## This should create an "ND" group where there is no functional
## difference between the treatment- and control-arm.
library(tidyverse)
library(Xeva)
source("~/git/PDXai/code/features_general.r")
source("~/git/PDXai/code/features_magnitude.r")
source("~/git/PDXai/code/features_slope.r")
source("~/git/PDXai/code/classifier.r")
source("~/git/PDXai/code/visualization.r")


pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
modelsdir <- file.path(pdir, 'models')
acqres_f <- file.path(modelsdir, "acqres.mcgill.rds")
acqres_model <- readRDS(acqres_f)
outfile="~/git/PDXai/data/dfps_nds.rds"
set.seed(1234)

max_size=200
max_timepoints=60
class_nsize=40  # How many curves to generate for each class
time_unified <- seq(0, max_timepoints, by=2)
vc_thresholds <- c(-70, -30, 30)
training_anno <- read.table(file="~/git/PDXai/ref/balanced_training_ids_5.csv",
                            sep=",", header=T) %>%
  dplyr::select(c(dataset, sampleid, Rev)) %>%
  magrittr::set_colnames(., c("dataset", "UID", "Response")) %>%
  dplyr::mutate("patient_id"=gsub("^.*?\\.(.*)", "\\1", UID),
                "drug"=gsub("^(.*?)\\..*", "\\1", UID))
training_spl <- split(training_anno, f=gsub("[+-]", "", training_anno$Response))

uids <- training_anno$UID
dfps_nd <- apply(training_anno, 1, function(ds_row_i){
  getExperiment(object=xeva, patient.id=ds_row_i['patient_id'],
                drug=ds_row_i['drug'], control.name=control_name,
                max.time=max_timepoints)$batch 
}) %>% 
  setNames(., uids)


.getTrx <- function(dfps_nd, uid, set_to_ctrl=FALSE){
  res <- dfps_nd[[uid]] %>%
    dplyr::filter(exp.type=='treatment')
  if(set_to_ctrl){
    res <- dplyr::mutate(res, exp.type='control')
  }
  return(res)
}

dfps_nds <- lapply(training_spl[c('PD', 'CR', 'PR', 'SD')], function(p_df){
# dfps_nds <- lapply(training_spl[c('CR', 'PR', 'SD')], function(p_df){
  idx_matrix <- suppressWarnings(matrix(sample(seq_len(nrow(p_df)), replace = T, 
                                               size = (max_size*2)), ncol=2))
  ids <- apply(idx_matrix, 1, function(idx_i){
    paste(p_df[idx_i[1],'UID'],  p_df[idx_i[2],'UID'], sep="_") %>%
      make.names() %>%
      gsub("\\.+", ".", .)
  })

  dfps_simulated <- apply(idx_matrix, 1, function(idx_i){
    tryCatch({
      rbind(.getTrx(dfps_nd, p_df[idx_i[1],'UID']),
            .getTrx(dfps_nd, p_df[idx_i[2],'UID'], TRUE)) %>%
        dplyr::mutate(drug.name = 'Simulated')
    }, error=function(e){NULL})
  }) %>%
    setNames(., ids)
  dfps_simulated <- dfps_simulated[which(!sapply(dfps_simulated, is.null))]
  
  
  ## Ensure that we are looking at curves that are trajectorily similar across slope and ABC
  feature_simulated <- pbapply::pblapply(dfps_simulated, function(dfp_i){
    .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
                vc_thresholds=vc_thresholds)
  }) %>% setNames(., names(dfps_simulated)) %>%
    do.call(cbind, .) %>%
    t %>% as.data.frame %>%
    dplyr::select(dplyr::matches("abc|fcslope")) 
  feature_z <- feature_simulated %>% 
    dplyr::mutate(dplyr::across(dplyr::everything(), ~ as.numeric(scale(as.numeric(.x))))) %>%
    dplyr::mutate(sumz=rowSums(abs(.)),
                  extreme_z = dplyr::if_any(-sumz, ~ abs(.x) > 2))
  selected_ids <- feature_z %>%
    dplyr::filter(!extreme_z) %>%
    dplyr::slice_min(sumz, n = class_nsize) %>%
    rownames()
  
  return(dfps_simulated[selected_ids])
})
dfps_nds <- lapply(dfps_nds, function(dfp_i){
  dfp_i[which(!sapply(dfp_i, is.null))]
})
saveRDS(dfps_nds, file=outfile)


# feature_simulated <- pblapply(dfps_simulated, function(dfp_i){
#   .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
#               vc_thresholds=vc_thresholds)
# }) %>% setNames(., names(dfps_simulated))
# feature_simulated <- do.call(cbind, feature_simulated)
# feature <- .validateData(as.data.frame(t(feature_simulated)), remove_na = FALSE)
# feature <- .predict_acquired_resistance(data=feature, model=acqres_model)


# get_confusion_matrix(V$rf$model, feature, method='rf')
idx <- 30
lapply(names(dfps_nds), function(dataset){
  ggPlotDrugCurve(dfps_nds, dataset=dataset, sampleid = names(dfps_nds[[dataset]])[idx], time_unified)
}) %>%
  cowplot::plot_grid(plotlist=., nrow=1)
