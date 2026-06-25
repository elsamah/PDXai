#----------------
#### plotPDX ####
library(zoo)
library(Xeva)
library(tidyverse)
library(openxlsx)
library(pbapply)
#ML Tools
library(caret)
library(randomForest)
library(glmnet)
library(e1071)
library(pbapply)
library(xgboost)
library(tidymodels)
library(discrim)

#----- Xeva_945 fix ----
xeva_945 <- readRDS("~/Downloads/UHN_TNBC_ALL_202507_v1_DrugResponse.rds")

batch.id <- xeva_945@sensitivity$batch$batch.name
batch <- grep("^[a-zA-Z0-9]*.CFI-400945$", batch.id, value=TRUE)
patient.id <- gsub("\\..*", "", batch)
batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)



#----- Continue ----
xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")
patient_ids <- readRDS("~/Downloads/Xeva_PDXE_patientid.rds")
paclitaxel.truthxlsx <- openxlsx::read.xlsx("~/Downloads/paclitaxel_Stratification.xlsx")
paclitaxel.truthxlsx <- paclitaxel.truthxlsx[-36,]
byl719.truthxlsx <- openxlsx::read.xlsx("~/Downloads/BYL719_Strat.xlsx") %>%
  dplyr::filter(!is.na(X2))
training_anno <- read.table(file="~/git/PDXai/balanced_training_ids_3.csv",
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
control_name <- 'untreated'
xeva_subs <- lapply(datasets[c(1:2)], function(dsi){
  subsetXeva(xeva, ids = dsi$drug, id.name="drug") %>%
    subsetXeva(., ids = dsi$patient_id, id.name="patient.id")
})

####################
#### Parameters ####
## For CFI-945:
# 'batch' to use the average across replicates, or 
# 'model' to use each replicate and aggregate afterwards
exp_use <- 'model' 

## Checks to make sure the control and treatment arm both have at least
# these many timepoint measurements
min_timepoints <- 2

pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
outdir <- file.path(pdir, 'results')
modelsdir <- file.path(pdir, 'models')
###################
#### FUNCTIONS ####
source("~/git/PDXai/code/features_general.r")
source("~/git/PDXai/code/features_magnitude.r")
source("~/git/PDXai/code/features_slope.r")
source("~/git/PDXai/code/classifier.r")

#############################
#### Plot Single Patient ####
patient_id = datasets$paclitaxel$patient_id[36]
patient_id = datasets$paclitaxel$patient_id[31]

# patient_id='X-1921'
id='LKA136.X-1443'
patient_id=gsub("^.*\\.", "", id)
drug_id <- gsub("\\..*", "", id)
Xeva::plotPDX(xeva, 
              drug = drug_id, 
              vol.normal = FALSE, 
              model.id = NULL,
              #control.col = "#a6611a",
              #treatment.col = "#018571", 
              major.line.size = 1, 
              patient.id =patient_id,
              control.name = control_name,
              #max.time = 50, 
              SE.plot = "ribbon",
              title = patient_id)

idx <- c(1:30)
bpids <- datasets[['cfi945']]$batch.patients#[idx,]
bpids$pred <- cfi945_pred$predictions
pdf("~/Desktop/x.pdf", height = 20, width = 20)
lapply(idx, function(i){
  Xeva::plotPDX(xeva_945, drug = 'CFI-400945', 
                vol.normal = T, 
                model.id = NULL,
                #control.col = "#a6611a",
                #treatment.col = "#018571", 
                major.line.size = 1, 
                patient.id =bpids$patient[i],
                batch=bpids$batch[i],
                control.name = 'H2O',
                max.time = 60,
                SE.plot = "ribbon",
                title = paste0(bpids$patient[i], " - ", cfi945_pred$predictions[i])) +
    ylim(-2,8)
}) %>%
  cowplot::plot_grid(plotlist=.)

dev.off()



###############################
#### Create Feature Matrix ####
# time_unified <- seq(0, max(sapply(dfps, function(i) max(i$time))), by=2)
time_unified <- seq(0, 60, by=2)
features <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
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
  idx <- sapply(dfps, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2 &
       all(table(dfp_i$exp.type) > min_timepoints))
  }) %>% which
  dfps <- dfps[idx]
  
  i <- 1
  print(ds_i)
  feature_mat <- pblapply(dfps, function(dfp_i){
    # print(paste0(ds_i, " - ", i))
    i <<- i + 1
    .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4)
  }) %>% setNames(., names(dfps))
  feature_mat <- do.call(cbind, feature_mat)
  # feature_mat <- feature_mat2
  return(list("dfps"=dfps, "feature_mat"=feature_mat))
})
feature_mats <- lapply(features, function(i) i$feature_mat)
dfps <- lapply(features, function(i) i$dfps)

##########################
#### Train Classifier ####
train_ds_i <- 'balanced'
test_ds_i <- 'paclitaxel_byl719'
predict_ds_i <- 'cfi945'

pattern <- c(".*")      # Default pattern - use everything
method <- c("rf")  # Default classifier - XGBoost tends to have the best performance
patterns <- paste0("^", c("abc", "trxauc", "slope", "fcslope", "2ndder", "vc", "nadir", ".*"), "_")
methods <- c('multilogr', 'lda', 'ensvm', 'rbfsvm',
             'polysvm', 'rf', 'xgboost', 'nnet')
methods <- c('rf', 'xgboost')

## Comment/uncomment the following to switch between iterating through freature (Vpatterns)
## or iterating through the different classifiers (Vmethods)
Vmethods <- lapply(methods, function(method){
# Vpatterns <- lapply(patterns, function(pattern){
  ## Assemble your datasets
  data <- as.data.frame(t(feature_mats[[train_ds_i]]))
  ext_data <- as.data.frame(t(feature_mats[[test_ds_i]]))
  pred_data <- as.data.frame(t(feature_mats[[predict_ds_i]]))
  col_idx <- grep(pattern, colnames(data), ignore.case = T)   # Prune number of features to use
  data <- .validateData(data[,col_idx], truthdf = datasets[[train_ds_i]], remove_na = TRUE)
  ext_data <- .validateData(ext_data[,col_idx], truthdf = datasets[[test_ds_i]])
  pred_data <- .validateData(pred_data[,col_idx])
  # apply(dplyr::select(ext_data, -mrecist), 2, function(i) {
  #   c("min"=min(i), quantile(as.numeric(i), c(0.05, 0.95)), "max"=max(i))
  # }) %>% t %>% round(., 2)
  
  ## Split training data into 80/20 split
  set.seed(123)
  train_index <- caret::createDataPartition(data$mrecist, p = 0.8, list = FALSE)
  train_data <- data[train_index, ]
  test_data <- data[-train_index, ]

  ## Train ML classifier
  # methods <- c('multilogr', 'lda', 'ensvm', 'rbfsvm',
  #              'polysvm', 'rf', 'xgboost', 'nnet')
  # method='xgboost'
  model <- train_model(train_data, method=method)$model
  
  
  ## Report the performance metrics for our classifier and mRECIST
  # $byClass[,'F1']
  tdata_res <- get_confusion_matrix(model, test_data, method=method)
  edata_res <- get_confusion_matrix(model, ext_data, method=method)
  tdata_mr_res <- get_mrecist_confusion_matrix(dfps[[train_ds_i]], test_data)
  edata_mr_res <- get_mrecist_confusion_matrix(dfps[[test_ds_i]], ext_data)
  cfi945_pred <- get_confusion_matrix(model, pred_data, method=method, get_cm = FALSE)
  
  if(exp_use == 'model') {
    pred <- take_aggregate_pred(data = pred_data, 
                                prediction = cfi945_pred$predictions,
                                use.prob=T)
  } else {
    pred <- data.frame("patient"=rownames(pred_data),
                       "pred"=cfi945_pred$predictions)
  }

  list("perf"=c(get_perf_metrics(tdata_res$confusion, 'MLtest'),
                get_perf_metrics(edata_res$confusion, 'MLext'),
                get_perf_metrics(tdata_mr_res$confusion, 'mRtest'),
                get_perf_metrics(edata_mr_res$confusion, 'mRext')),
       "pred"=pred,
       "model"=model,
       "nonmatching_preds"=rbind(log_nonmatching_preds(tdata_res$predictions, 
                                                       test_data, train_ds_i), #datasets[[train_ds_i]]$drug),
                                 log_nonmatching_preds(edata_res$predictions, 
                                                       ext_data, test_ds_i))) #datasets[[test_ds_i]]$drug)))
})



if(exists("Vmethods")){
  # Vmethods <- readRDS(file=file.path(modelsdir, "Vmethods.rds"))
  message("Analyzing classifier methodology")
  names(Vmethods) <- methods
  V <- Vmethods
  outf <- 'Vmethods_performance'
  saveRDS(Vmethods, file=file.path(modelsdir, "Vmethods.rds"))
} 
if (exists("Vpatterns")){
  # Vpatterns <- readRDS(file=file.path(modelsdir, paste0("Vpatterns.", method, ".rds")))
  message("Analyzing feature patterns")
  names(Vpatterns) <- gsub("[\\^_]", "", patterns)
  V <- Vpatterns
  outf <- paste0('Vpatterns_performance', method)
  saveRDS(Vpatterns, file=file.path(modelsdir, paste0("Vpatterns.", method, ".rds")))
}

perf_summary <- sapply(V, function(i) as.matrix(i$perf)) %>% round(., 3) %>%
  magrittr::set_colnames(names(V)) %>% 
  magrittr::set_rownames(names(V[[1]]$perf))
write.table(perf_summary, sep=",", quote=F, row.names = T, col.names = T)
write.table(perf_summary, file=file.path(outdir, paste0(outf, ".csv")), 
            sep=",", quote=F, row.names = T, col.names = T)

preds <- lapply(V, function(i) dplyr::select(i$pred, c(patient, pred))) %>%
  purrr::reduce(., left_join, by='patient') %>%
  tibble::column_to_rownames('patient') %>%
  magrittr::set_colnames(names(V))
V$xgboost$pred


############################################
#### SHAP Feature prediction inspection ####
library(shapviz)
xgb_fit <- extract_fit_engine(Vmethods$xgboost$model)
shp <- shapviz::shapviz(xgb_fit, X_pred=as.matrix(dplyr::select(train_data, -mrecist)))
sv_importance(shp, show_numbers = TRUE)
sv_importance(shp, kind = "beeswarm")
sv_dependence(shp, v = c('slope', 'slope_break5'), share_y = TRUE)  # patchwork object

idx=1
sample_i <- as.matrix(dplyr::select(pred_data[idx,,drop=F], -mrecist))
shp_i <- shapviz::shapviz(xgb_fit, X_pred = sample_i)
shapviz::sv_waterfall(shp_i)

############################################
#### Inspect Wrongly Classified Samples ####
names(V) <- methods
nonmatch_preds <- V$rf$nonmatching_preds
nonmatch_preds$prediction <- as.character(nonmatch_preds$prediction)
nonmatch_preds$reported <- as.character(nonmatch_preds$reported)
pdxplots <- apply(dplyr::filter(nonmatch_preds, reported=='PR'), 1, function(nm_i){
  tryCatch({
    Xeva::plotPDX(xeva_subs[[nm_i['dataset']]], 
                  drug =gsub("\\..*", "", nm_i['samples']), #datasets[[nm_i['dataset']]]$drug, 
                  vol.normal = TRUE, 
                  model.id = NULL,
                  #control.col = "#a6611a",
                  #treatment.col = "#018571", 
                  major.line.size = 1, 
                  patient.id =gsub("^.*\\.", "", nm_i['samples']),
                  control.name = control_name,
                  max.time = 60,
                  SE.plot = "ribbon",
                  title = paste0(nm_i['dataset'], "_", nm_i['samples'])) +
      labs(subtitle=paste0("Pred=", nm_i['prediction'], "; Given=", nm_i['reported'])) +
      ylim(-2,8) + xlim(0,60)
  }, error=function(e){NULL})
})

pdf(file.path(outdir, "nonmatching_preds.rf.pdf"), width = 20, height = 20)
cowplot::plot_grid(plotlist=pdxplots)
dev.off()


###############################
#### Visualize F1 harcoded ####
rowids <- c("mRECIST", "ABC", "DeltaSlope", "TrxSlope", "TrxAUC",
            "CtrlInflections", "TrxInflections", "TrxMetrics",
            "TrxCurvature", "GeneralMetrics", "Aggregate")
ktestdf <- data.frame("CR"=c(NA, NA,NA,NA,NA,NA,NA,NA,NA,NA, NA),
                      "PD"=c(NA, 0.759,0.8,0.759,0.69,0.727,0.632,0.69,0.733,0.786, 0.889),
                      "PR"=c(NA, 0.444,0.471,0.429,0.375,0.308,NA,0.286,0.533,0.5, 0.625),
                      "SD"=c(0.276, NA,NA,0.5,0.333,NA,NA,0.5,0.4,0.571, 0.5)) %>%
  magrittr::set_rownames(rowids)
exttestdf <- data.frame("CR"=c(0.286, NA,NA,0.667,0.5,NA,NA,0.8,0.308,0.875, 0.571),
                        "PD"=c(NA, 0.712,0.627,0.677,0.679,0.588,0.5,0.549,0.623,0.824, 0.846),
                        "PR"=c(0.105, 0.51,0.576,0.256,0.435,0.308,NA,0.465,0.229,0.578, 0.622),
                        "SD"=c(0.239, NA,NA,0.25,0.444,0.125,NA,0.522,0.261,0.5, 0.381)) %>%
  magrittr::set_rownames(rowids)
dat <- exttestdf
dat <- reshape2::melt(t(dat)) %>%
  magrittr::set_colnames(., c("RECIST", "Feature", "F1")) %>%
  dplyr::mutate("Category"=factor(ifelse(grepl("mRECIST", Feature), "Xeva", "Classifier"),
                                  levels=c("Xeva", "Classifier")),
                "Feature"=factor(Feature, levels=rowids))
dat[is.na(dat)] <- 0
ggplot(dat, aes(x=Feature, y=F1, color=RECIST, group=RECIST)) + 
  facet_grid(.~Category, space="free", scales="free") + 
  geom_line() + geom_point() +
  ylim(0,1) +
  cowplot::theme_cowplot() +
  theme(axis.text.x = element_text(angle=90, hjust=1)) +
  labs(title="External dataset predictions",
       subtitle="Trained on 80% paclitaxel, tested on BYL719 (n=134)")