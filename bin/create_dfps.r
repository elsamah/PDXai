#----------------
#### plotPDX ####
library(zoo)
library(Xeva)
library(tidyverse)
library(openxlsx)
library(pbapply)



####################
#### Parameters ####
## For CFI-945:
# 'batch' to use the average across replicates, or 
# 'model' to use each replicate and aggregate afterwards
exp_use <- 'model' 

## Checks to make sure the control and treatment arm both have at least
# these many timepoint measurements
min_timepoints <- 2

# Organize dataset train/test/external
train_ds_i <- 'balanced'
test_ds_i <- 'paclitaxel_byl719'
predict_ds_i <- 'cfi945'

# ML methods and feature patterns
method <- 'xgboost'
pattern <- '*'
patterns <- paste0("^", c("abc", "trxauc", "slope", "fcslope", "2ndder", "vc", "nadir", ".*"), "_")
methods <- c('multilogr', 'lda', 'ensvm', 'rbfsvm',
             'polysvm', 'rf', 'xgboost', 'nnet')

pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
outdir <- file.path(pdir, 'results')
modelsdir <- file.path(pdir, 'models')

#-----------------------------------------####
#---           LOAD IN RAW DATA           ----
xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")

xeva_945 <- readRDS("~/Downloads/UHN_TNBC_ALL_202507_v1_DrugResponse.rds")
batch.id <- xeva_945@sensitivity$batch$batch.name
batch <- grep("^[a-zA-Z0-9]*.CFI-400945$", batch.id, value=TRUE)
patient.id <- gsub("\\..*", "", batch)
batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)


patient_ids <- readRDS("~/Downloads/Xeva_PDXE_patientid.rds")
paclitaxel.truthxlsx <- openxlsx::read.xlsx("~/Downloads/paclitaxel_Stratification.xlsx")
paclitaxel.truthxlsx <- paclitaxel.truthxlsx[-36,]

byl719.truthxlsx <- openxlsx::read.xlsx("~/Downloads/BYL719_Strat.xlsx") %>%
  dplyr::filter(!is.na(X2))

training_anno <- read.table(file="~/git/PDXai/ref/balanced_training_ids_3.csv",
                            sep=",", header=T) %>%
  dplyr::mutate(UID=paste0(drug, ".", patient_id))

datasets <- list("balanced"=training_anno,
                 "paclitaxel_byl719"=rbind(
                   data.frame("drug"="paclitaxel",
                              "patient_id"=paclitaxel.truthxlsx$patient.ID,
                              "UID"=paste0('paclitaxel.', paclitaxel.truthxlsx$patient.ID),
                              "Response"=paclitaxel.truthxlsx$X2),
                   data.frame("drug"="BYL719",
                              "patient_id"=byl719.truthxlsx$patient.ID,
                              "UID"=paste0('BYL719.', byl719.truthxlsx$patient.ID),
                              "Response"=byl719.truthxlsx$X2)),
                 'cfi945'=list('drug'='CFI-400945', 
                               'batch.patients'=batch.patient.map))


#-----------------------------------------####
#-----         SETUP THE DATA             ----
dfps <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
  if(ds_i == 'cfi945'){
    dfps <- apply(datasets[[ds_i]]$batch.patients, 1, function(bpid){
      if(exp_use=='model'){
        model_tmp <- getExperiment(object=xeva_945, 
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
        getExperiment(object=xeva_945, 
                      patient.id=bpid['patient'], 
                      batch=bpid['batch'],
                      drug=datasets[[ds_i]]$drug, control.name='H2O')$batch %>%
          dplyr::mutate(drug.name = datasets[[ds_i]]$drug)
      }
    }) %>% setNames(., batch.patient.map$patient)
    if(exp_use=='model') dfps <- unlist(dfps, recursive = F)
  } else {
    if("UID" %in% colnames(datasets[[ds_i]])) {
      uids <- datasets[[ds_i]]$UID
    } else {
      uids <- datasets[[ds_i]]$patient_id
    }
    dfps <- apply(datasets[[ds_i]], 1, function(ds_row_i){
      getExperiment(object=xeva, patient.id=ds_row_i['patient_id'],
                    drug=ds_row_i['drug'], control.name=control_name)$batch 
    }) %>% 
      setNames(., uids)
  }
  
  # Filter for only samples that have a minimum timepoint
  idx <- sapply(dfps, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2 &
       all(table(dfp_i$exp.type) > min_timepoints))
  }) %>% which
  dfps <- dfps[idx]
  return(dfps)
})
saveRDS(dfps, file=file.path("~/git/PDXai/data", "dfps.rds"))
