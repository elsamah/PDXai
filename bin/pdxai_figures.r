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



####################
#### Parameters ####
## For CFI-945:
# 'batch' to use the average across replicates, or 
# 'model' to use each replicate and aggregate afterwards
exp_use <- 'model' 
exp_use <- 'batch'  # for xeva_mcgill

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
add_balanced_nd_cohort <- TRUE # Used the balanced dataset to create a Non-Discriminatory (ND) cohort 

pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
outdir <- file.path(pdir, 'results')
modelsdir <- file.path(pdir, 'models')

###################
#### FUNCTIONS ####
source("~/git/PDXai/code/features_general.r")
source("~/git/PDXai/code/features_magnitude.r")
source("~/git/PDXai/code/features_slope.r")
source("~/git/PDXai/code/classifier.r")
source("~/git/PDXai/code/visualization.r")

##############################################
#-----------------------------------------####
#--- Raw data ----------------------------####
xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")
xeva_mcgill <- readRDS("~/Downloads/Xeva_McGill.rds")
xeva_pred <- xeva_mcgill
batch <- xeva_mcgill@sensitivity$batch$batch.name
patient.id <- gsub("\\..*", "", batch)
batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)

patient_ids <- readRDS("~/Downloads/Xeva_PDXE_patientid.rds")
external_anno <- read.table(file="~/git/PDXai/ref/BYL719_Paclitaxel_ids.csv",
                            sep=",", header=T) %>%
  magrittr::set_colnames(., c("dataset", "UID", "Response")) %>%
  dplyr::mutate("patient_id"=gsub("^.*?\\.(.*)", "\\1", UID),
                "drug"=gsub("^(.*?)\\..*", "\\1", UID))

training_anno <- read.table(file="~/git/PDXai/ref/balanced_training_ids_5.csv",
                            sep=",", header=T) %>%
  dplyr::select(c(dataset, sampleid, Rev)) %>%
  magrittr::set_colnames(., c("dataset", "UID", "Response")) %>%
  dplyr::mutate("patient_id"=gsub("^.*?\\.(.*)", "\\1", UID),
                "drug"=gsub("^(.*?)\\..*", "\\1", UID))
dfps_nd <- readRDS("~/git/PDXai/data/dfps_nds.rds")

datasets <- list("balanced"=training_anno,
                 "paclitaxel_byl719"=external_anno,
                 'cfi945'=list('drug'='Gemcit.Doxo.Cispl.Pacli', 
                               'batch.patients'=batch.patient.map))
                 # 'cfi945'=list('drug'='CFI-400945', 
                 #               'batch.patients'=batch.patient.map))

# xeva_945 <- readRDS("~/Downloads/UHN_TNBC_ALL_202507_v1_DrugResponse.rds")
# xeva_pred <- xeva_945
# batch.id <- xeva_945@sensitivity$batch$batch.name
# batch <- grep("^[a-zA-Z0-9]*.CFI-400945$", batch.id, value=TRUE)
# patient.id <- gsub("\\..*", "", batch)
# batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)
# paclitaxel.truthxlsx <- openxlsx::read.xlsx("~/Downloads/paclitaxel_Stratification.xlsx")
# paclitaxel.truthxlsx <- paclitaxel.truthxlsx[-36,]
# byl719.truthxlsx <- openxlsx::read.xlsx("~/Downloads/BYL719_Strat.xlsx") %>%
#   dplyr::filter(!is.na(X2))
# rbind(data.frame("drug"="paclitaxel",
#                  "patient_id"=paclitaxel.truthxlsx$patient.ID,
#                  "UID"=paste0('paclitaxel.', paclitaxel.truthxlsx$patient.ID),
#                  "Response"=paclitaxel.truthxlsx$X2),
#       data.frame("drug"="BYL719",
#                  "patient_id"=byl719.truthxlsx$patient.ID,
#                  "UID"=paste0('BYL719.', byl719.truthxlsx$patient.ID),
#                  "Response"=byl719.truthxlsx$X2))

#-----------------------------------------####
#--- Data Setup --------------------------####
time_unified <- seq(0, 60, by=2)
dfps <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
  if(ds_i == 'cfi945'){
    dfps_i <- apply(datasets[[ds_i]]$batch.patients, 1, function(bpid){
      if(exp_use=='model'){
        model_tmp <- getExperiment(object=xeva_pred, 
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
        getExperiment(object=xeva_pred, 
                      patient.id=bpid['patient'], 
                      batch=bpid['batch'],
                      drug=datasets[[ds_i]]$drug, control.name='H2O')$batch %>%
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
      getExperiment(object=xeva, patient.id=ds_row_i['patient_id'],
                    drug=ds_row_i['drug'], control.name=control_name)$batch 
    }) %>% 
      setNames(., uids)
  }
  
  # Filter for only samples that have a minimum timepoint
  idx <- sapply(dfps_i, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2 &
       all(table(dfp_i$exp.type) > min_timepoints))
  }) %>% which
  dfps_i <- dfps_i[idx]
  return(dfps_i)
})
saveRDS(dfps, file="~/git/PDXai/data/dfps.rds")

if(add_balanced_nd_cohort){
  dfps_nds <- unlist(dfps_nd, recursive=F)
  dfps$balanced <- c(dfps$balance, dfps_nds)
  nd_df <- data.frame(dataset='balanced',
                      UID=names(dfps_nds),
                      Response=ifelse(grepl("^PD", names(dfps_nds)), "PD", "ND"),
                      patient_id=seq_along(dfps_nds),
                      drug="Simulated")
  datasets[[train_ds_i]] <- rbind(datasets[[train_ds_i]],
                                  nd_df)
}

feature_mats <- lapply(dfps, function(dfps_i){
  feature_mat <- pblapply(dfps_i, function(dfp_i){
    .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
                vc_thresholds=c(-70, -30, 30))
  }) %>% setNames(., names(dfps_i))
  feature_mat <- do.call(cbind, feature_mat)
  return(feature_mat)
})
# dfps.mcgill = dfps
# names(dfps$cfi945) <- names(dfps.mcgill)

## Assemble your datasets
data <- as.data.frame(t(feature_mats[[train_ds_i]]))
ext_data <- as.data.frame(t(feature_mats[[test_ds_i]]))
pred_data <- as.data.frame(t(feature_mats[[predict_ds_i]]))
col_idx <- grep(pattern, colnames(data), ignore.case = T)   # Prune number of features to use
data <- .validateData(data[,col_idx], 
                      truthdf = datasets[[train_ds_i]], 
                      remove_na = TRUE)
ext_data <- .validateData(ext_data[,col_idx], truthdf = datasets[[test_ds_i]])
pred_data <- .validateData(pred_data[,col_idx])

## Split training data into 80/20 split
set.seed(1234)
train_index <- caret::createDataPartition(data$mrecist, p = 0.8, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]

#-----------------------------------------####
#---           Train Classifiers          ----
Vmethods_f <- file.path(modelsdir, "Vmethods.mcgill.rds")
acqres_f <- file.path(modelsdir, "acqres.mcgill.rds")

outf <- 'Vmethods_performance'
data_grps <- list("train"=train_data,
                  "test"=test_data,
                  "external"=ext_data,
                  "predict"=pred_data)
if(file.exists(acqres_f)){
  acqres_model <- readRDS(acqres_f)
} else {
  acqres_model <- .train_acquired_resistance(train_data)
  saveRDS(acqres_model, file=acqres_f)
}
data_grps <- lapply(data_grps, function(dat, model){
  .predict_acquired_resistance(data=dat, model=model)
}, model=acqres_model)


if(file.exists(Vmethods_f)){
  message("Readng to Vmethods")
  Vmethods <- readRDS(file=Vmethods_f)
} else {
  set.seed(1234)
  Vmethods <- lapply(methods, function(method){
    ## Train ML classifier
    # model <- Vmethods[[method]]$model
    model <- train_model(.split_mrecist(data_grps$train, ret='mrecist'), method=method)$model
    
    ## Report the performance metrics for our classifier and mRECIST
    tdata_res <- get_confusion_matrix(model, data_grps$test, method=method)
    edata_res <- get_confusion_matrix(model, data_grps$external, method=method)
    tdata_mr_res <- get_mrecist_confusion_matrix(dfps[[train_ds_i]], data_grps$test)
    edata_mr_res <- get_mrecist_confusion_matrix(dfps[[test_ds_i]], data_grps$external)
    cfi945_pred <- get_confusion_matrix(model, data_grps$predict, method=method, get_cm = FALSE)
    # cbind(test_data[,c('nadir_mrecist', 'mrecist')], data.frame("x"=tdata_mr_res$predictions)) %>% View
    
    if(exp_use == 'model') {
      pred <- take_aggregate_pred(data = data_grps$predict, 
                                  prediction = cfi945_pred$predictions,
                                  use.prob=T)
    } else {
      prob_cols <- grep(".pred_[CR|PD|PR|SD]", colnames(cfi945_pred$predictions), value=T)
      pred <- data.frame("patient"=rownames(pred_data)) %>%
        cbind(., cfi945_pred$predictions) %>%
        rowwise() %>%
        dplyr::mutate(pred = .pred_class,
                      pred_prob = max(c_across(all_of(prob_cols))))
        
    }
    
    list("perf"=c(get_perf_metrics(tdata_res$confusion, 'MLtest'),
                  get_perf_metrics(edata_res$confusion, 'MLext'),
                  get_perf_metrics(tdata_mr_res$confusion, 'mRtest'),
                  get_perf_metrics(edata_mr_res$confusion, 'mRext')),
         "pred"=pred,
         "model"=model,
         "full_preds"=rbind(
           log_nonmatching_preds(tdata_res$predictions, data_grps$test, train_ds_i,
                                 tdata_mr_res$predictions, ret.full=T), #datasets[[train_ds_i]]$drug),
           log_nonmatching_preds(edata_res$predictions, data_grps$external, test_ds_i,
                                 edata_mr_res$predictions, ret.full=T)    #datasets[[test_ds_i]]$drug)))
         ),
         "nonmatching_preds"=rbind(
           log_nonmatching_preds(tdata_res$predictions, data_grps$test, train_ds_i,
                                 tdata_mr_res$predictions), #datasets[[train_ds_i]]$drug),
           log_nonmatching_preds(edata_res$predictions, data_grps$external, test_ds_i,
                                 edata_mr_res$predictions)    #datasets[[test_ds_i]]$drug)))                     
           )   
         ) 
  })
  names(Vmethods) <- methods
  saveRDS(Vmethods, file=Vmethods_f)
}

message("Analyzing classifier methodology")
V <- Vmethods
# perf_summary <- sapply(V, function(i) as.matrix(i$perf)) %>% round(., 3) %>%
#   magrittr::set_colnames(names(V)) %>% 
#   magrittr::set_rownames(names(V[[1]]$perf))
# write.table(perf_summary, sep=",", quote=F, row.names = T, col.names = T)
# write.table(perf_summary, file=file.path(outdir, paste0(outf, ".csv")), 
#             sep=",", quote=F, row.names = T, col.names = T)
# 
# preds <- lapply(V, function(i) dplyr::select(i$pred, c(patient, pred))) %>%
#   purrr::reduce(., left_join, by='patient') %>%
#   tibble::column_to_rownames('patient') %>%
#   magrittr::set_colnames(names(V))
# preds_df <- apply(preds, 1, function(i){
#   table(factor(i, levels=c('CR', 'PR', 'SD', 'PD')))
# }) %>% t %>% as.data.frame
# V$xgboost$pred %>% head

#-----------------------------------------####
#---           Fig 1. Overview            ----
#---   1.a) Datasets                      ----
mis <- Xeva::modelInfo(xeva)

ggs_stats <- lapply(names(datasets) %>% setNames(., .), function(ds_id){
  print(ds_id)
  # ds_id <- 'balanced'
  # idx <- 1
  if(ds_id == 'cfi945'){
    bars <- sapply(dfps[[ds_id]], function(dfpred){
      # BestAvgResponse was calculated as the minimum of the average of ∆Vt from t = 0 to t for t ≥ 14 days.
      # dfpred = dfps$cfi945[[1]]
      dftreat <- split(dfpred, f=dfpred$exp.type)$treatment
      vc <- Xeva:::.tumorVolumeChange(dftreat$mean)
      avg_resp <- Xeva:::.avgResponse(vc)
      bar <- Xeva:::.getBestResponse(dftreat$time, avg_resp, 
                                     min.time = 14)$value
      return(bar)
    })
    resp <- ifelse(bars > 0, 'Resistant', 'Sensitive')
    savage_ds <- datasets[[ds_id]]$batch.patients %>%
      tibble::column_to_rownames("batch")
    ids <- intersect(names(resp), rownames(savage_ds))
    df <- data.frame('patient'= savage_ds[ids,'patient'],
               'drug'= gsub("^.*\\.", "", rownames(savage_ds[ids,,drop=F])),
               'tissue'='Breast',
               'response'=resp[ids],
               'acqres'=NA)
    ds_id <- 'PDX_McGill'

  } else {
    df <- apply(datasets[[ds_id]], 1, function(ds_i){
      if(ds_i['drug'] == 'Simulated'){
        pid <- 'Simulated_patient'
        did <- 'Simulated_drug'
        tissue <- 'Simulated'
      } else {
        pid <- as.character(gsub("^.*?\\.(X-[0-9]*)", "\\1", ds_i['UID']))
        did <- as.character(gsub("^(.*)\\.X[-0-9]*$", "\\1", ds_i['UID']))
        tissue <- dplyr::filter(mis, 
                                patient.id == pid & 
                                  drug == did) %>%
          dplyr::pull(tissue.name)
      }
      
      c('patient'= pid,
        'drug'= did,
        'tissue'=tissue,
        'response'=as.character(gsub("[-+]", "", ds_i['Response'])),
        'acqres'=as.character(gsub(".*?([-+])", "\\1", ds_i['Response'])))
    }) %>% t %>% as.data.frame
    if(any(!grepl("[\\+\\-]", df$acqres))){
      df[which(!grepl("[\\+\\-]", df$acqres)),'acqres'] <- NA
    }
    if(ds_id == 'paclitaxel_byl719') ds_id <- 'PDXE_Validation'
    if(ds_id == 'balanced') ds_id <- 'PDXE_Balanced'

  }
  
  cnt_a <- apply(dplyr::select(df, -c('response', 'acqres')), 2, function(i) length(unique(i)))
  cnt_b <- apply(dplyr::select(df, c('response', 'acqres')), 2, table) %>% unlist
 
  # --- cnt_a: unique counts of patient/drug/tissue ---
  cnt_a_df <- data.frame(
    category = names(cnt_a),
    n = as.integer(cnt_a)
  ) %>%
    mutate(category = factor(category, levels = category[order(n)]))
  
  p_a <- ggplot(cnt_a_df, aes(x = n, y = category)) +
    geom_col(fill = "steelblue", show.legend = FALSE) +
    geom_text(aes(label = n), hjust = -0.15, size = 3.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = NULL, title = ds_id) +
    cowplot::theme_cowplot()
  
  # --- cnt_b: response / acqres category counts (from before) ---
  cnt_b_df <- bind_rows(
    df %>% count(category = response) %>% mutate(variable = "response"),
    df %>% count(category = acqres)   %>% mutate(variable = "acqres")
  ) %>%
    mutate(category = factor(category, levels = rev(c('PD', 'SD', 'PR', 'CR', 'ND', '+', '-', 'Sensitive', 'Resistant'))),
           variable = factor(variable, levels = rev(c('response', 'acqres')))) %>%
    dplyr::filter(!is.na(category))
  
  all_colors <- c(
    "response" = "#fc8d62",
    "acqres" = "#66c2a5"
  )
  
  p_b <- ggplot(cnt_b_df, aes(x = n, y = category, fill = variable)) +
    geom_col(show.legend = FALSE) +
    scale_fill_manual(values = all_colors) +
    geom_text(aes(label = n), hjust = -0.15, size = 3.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Count", y = NULL, title = NULL) +
    cowplot::theme_cowplot()
  
  # --- stack them ---
  p_a / p_b +
    plot_layout(heights = c(1, 2))  # give more vertical room to the 2-facet plot
  
})


cp_stats <- cowplot::plot_grid(plotlist=ggs_stats, ncol=3, labels = c('B', 'C', 'D'))

#---   1.b) Example DR-curves             ----
V <- Vmethods
full_preds <- V$rf$full_preds

acqres_model <- readRDS(acqres_f)
# acqres_model <- .train_acquired_resistance(train_data)
dat <- train_data
acqres_pred <- predict(acqres_model, dat, type='prob') %>%
  dplyr::mutate("samples"=rownames(dat),
                'dataset'='balanced')
break.size = 10
ggs <- lapply(c('CR', 'PR', 'SD', 'PD', 'ND'), function(order_by){
  .getNgg(full_preds, order_by = paste0('.pred_', order_by), dfps=dfps, plot=T) + 
    theme(legend.position = "none", title = element_blank())
})
ggs[[6]] <- .getNgg(acqres_pred, order_by='.pred_pos', dfps = dfps, plot=T, 
                    n=1) +
  labs(subtitle = "Regrowth") +
  theme(legend.position = "none", title = element_blank())
ggs[[1]] <- ggs[[1]] + 
  labs(y="Volume Change", x="") +
  theme(axis.title = element_text(size=13))
ggs[[3]] <- ggs[[3]] + 
  labs(x='Time', y="") +
  theme(axis.title = element_text(size=13)) +
  theme(legend.position = "bottom") 

cp_curves <- cowplot::plot_grid(plotlist=ggs, nrow=1, 
                                labels = c("E", rep("", 5)), align='hv')
pdf(file.path(outdir, "figure1_dataset_curves.pdf"), width = 10, height = 5.5)
cowplot::plot_grid(cp_stats, cp_curves, nrow=2, rel_heights = c(1.2, 1))
dev.off()

#-----------------------------------------####
#---  Supp.Fig. 1) Treatment-Control Arm  ----
method='rf'
full_preds <- V[[method]]$full_preds
preds_spl <- split(full_preds, f=full_preds$prediction)
x_df <- preds_spl$ND %>% dplyr::filter(dataset != 'balanced') 


# p_df <- preds_spl[['CR']]
# idx_matrix <- matrix(sample(seq_len(nrow(p_df))), ncol=2)
# dfps_simulated <- apply(idx_matrix, 1, function(idx_i){
#   .getTrx <- function(dfps, row, set_to_ctrl=FALSE){
#     res <- dfps[[p_df[row,'dataset']]][[p_df[row,'samples']]] %>%
#       dplyr::filter(exp.type=='treatment')
#     if(set_to_ctrl){
#       res <- dplyr::mutate(res, exp.type='control')
#     }
#     return(res)
#   }
#   rbind(.getTrx(dfps, idx_i[1]),
#         .getTrx(dfps, idx_i[2], TRUE)) %>%
#     dplyr::mutate(drug.name = 'Simulated')
# })
# names(dfps_simulated) <- seq_along(dfps_simulated)
# 
# feature_simulated <- pblapply(dfps_simulated, function(dfp_i){
#   .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
#               vc_thresholds=c(-70, -30, 30))
# }) %>% setNames(., names(dfps))
# feature_simulated <- do.call(cbind, feature_simulated)
# feature <- .validateData(as.data.frame(t(feature_simulated)), remove_na = FALSE)
# 
# acqres_model <- readRDS(acqres_f)
# feature <- .predict_acquired_resistance(data=feature, model=acqres_model)
# 
# get_confusion_matrix(V$rf$model, feature, method='rf')
# ggPlotDrugCurve(list("sim"=dfps_simulated), dataset='sim', sampleid = '1', time_unified)



X <- hardhat::forge(data_grps2[[row['dataset']]][row['samples'],,drop=F],
                    blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X))
names(shp) <- inv_class_map[names(shp)]
shap_p <- .plotAggregateShapWaterfall(shp, order_by='PD', max_n=13)
shap_p

build_prob_plot <- function(row, show_ylab=FALSE){
  probs <- as.data.frame(t(row)) %>%
    dplyr::select(starts_with(".pred_")) %>%
    tidyr::pivot_longer(everything(), names_to = "class", values_to = "prob") %>%
    dplyr::mutate(class = factor(gsub("^\\.pred_", "", class),
                                 levels=c('CR','PR', 'SD', 'PD', 'ND')),
                  prob = as.numeric(prob))
  
  p <- ggplot(probs, aes(x = class, y = prob, fill=class)) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_fill_manual(values = c("CR" = "#1F4E79", "PR" = "#5B9BD5",
                                 "SD" = "#F4A6A6", "PD" = "#C00000", "ND" = "#7F7F7F")) +
    # geom_text(aes(label = round(prob, 1)), vjust = -0.4,size = 3) +
    scale_y_continuous(labels = c(0, 0.5, 1), breaks=c(0, 0.5, 1),
                       limits = c(0, 1.05), expand = c(0, 0)) +
    labs(x = NULL, y = "Probability") +
    cowplot::theme_cowplot() +
    theme(legend.position = 'none') 
  # axis.text.y = element_blank(),
  # axis.ticks.y = element_blank(),
  if(show_ylab){
    p <- p + labs(y = "Probability")
  } else {
    p <- p + theme(axis.title.y = element_blank())
  }
  p
  
  
}
build_label_strip <- function(row){
  lab <- sprintf("P:%s | R:%s | X:%s",
                 row['prediction'], row['reported'], row['xeva'])
  ggdraw() +
    draw_label(lab, size = 9, fontface = "bold")
}
build_curve_plot <- function(row, dfps, time_unified, show_ylab=FALSE){
  p <- ggPlotDrugCurve(dfps, dataset = row['dataset'], 
                       sampleid = row['samples'], time_unified)
  p <- p +
    labs(title = NULL, x = NULL, y = NULL) +
    theme(
      plot.title = element_blank(),
      axis.title.x = element_blank(),
      legend.position = "none"
    )
  if(show_ylab){
    p <- p + labs(y = "Volume Change")
  } else {
    p <- p + labs(y = NULL) + theme(axis.title.y = element_blank())
  }
  p
}



ggs <- lapply(seq_len(nrow(x_df)), function(rowidx){
  row <- unlist(x_df[rowidx,])
  res <- cowplot::plot_grid(
    build_prob_plot(row, show_ylab = (rowidx == 1)),
    build_label_strip(row),
    build_curve_plot(row, dfps, time_unified, show_ylab = (rowidx == 1)),
    ncol = 1, align = 'v',
    rel_heights = c(0.35, 0.08, 0.57)
  )
})
gg <- cowplot::plot_grid(plotlist=ggs, nrow=1)
x_lab <- ggdraw() + draw_label("Time", size = 14)
legend_source <- ggPlotDrugCurve(dfps, dataset = x_df$dataset[1],
                                 sampleid = x_df$samples[1], time_unified) +
  theme(legend.position = "bottom")
shared_legend <- cowplot::get_legend(legend_source)


gg_final <- plot_grid(gg, x_lab, shared_legend,  ncol = 1, rel_heights = c(1, 0.05, 0.05))
pdf(file.path(outdir, "Sfigure4_NC_classification.pdf"), height = 8, width = 10)
gg_final
dev.off()


#--- Supp. Fig. 2)  Feature distributions ####
time_unified <- seq(0, 60, by=2)
dataset <- 'balanced'
control_name <- 'untreated'
min_timepoints <- 2

# Extract Drug-sample UIDs
if("UID" %in% colnames(datasets[[dataset]])) {
  uids <- datasets[[dataset]]$UID
} else {
  uids <- datasets[[dataset]]$patient_id
}

# Get the Drug-response curve data for the dataset from Xeva
dfps <- apply(datasets[[dataset]], 1, function(ds_row_i){
  Xeva::getExperiment(object=xeva, 
                      patient.id=ds_row_i['patient_id'],
                      drug=ds_row_i['drug'], 
                      control.name=control_name)$batch 
}) %>% 
  setNames(., uids)
idx <- sapply(dfps, function(dfp_i){
  # Ensure treatment and control; Ensure > 2 timepoints
  (length(unique(dfp_i$exp.type))  == 2 &
     all(table(dfp_i$exp.type) > min_timepoints))
}) %>% which
dfps <- dfps[idx]


feature_mat <- pblapply(dfps, function(dfp_i){
  .getMetrics(dat=dfp_i, break.size=10, time_unified=time_unified, window_size=4)
}) %>% setNames(., names(dfps))
feature_mat <- do.call(cbind, feature_mat)


feature_melt <- reshape2::melt(feature_mat) %>% 
  magrittr::set_colnames(., c("Feature", "UID", "value"))
patterns <- c('^abc', '^trxauc', '^slope', '^fcslope', '^2ndder', '^vc', '^nadir') %>%
  setNames(., gsub("\\^", "", .))

# Build one ridgeline panel per feature group
plots <- lapply(names(patterns), function(group_name) {
  print(group_name)
  pattern_i <- patterns[group_name]
  df <- feature_melt %>%
    dplyr::filter(grepl(pattern_i, Feature)) %>%
    dplyr::mutate(value = as.numeric(value))
  
  # Scale values within each feature to z-scores so all ridges
  # share one x-axis — key to compactness
  df2 <- df %>%
    group_by(Feature) %>%
    mutate(value_scaled = (value - mean(value, na.rm=TRUE)) / 
             sd(value, na.rm=TRUE)) %>%
    ungroup()
  
  
  # ggplot(df, aes(x = value_scaled, y = Feature, fill = after_stat(x))) +
  # x <- names(which(table(df$Feature) > 0))[10]
  # dplyr::filter(df, Feature == x) %>%
  if(any(is.infinite(df$value))) df$value[which(is.infinite(df$value))] <- NA
  ggplot(df, aes(x = value, y = Feature, fill = after_stat(x))) +
    ggridges::geom_density_ridges_gradient(
      scale = 1.5,          # overlap between ridges; increase for more compact
      rel_min_height = 0.01 # trims tiny tails
    ) +
    scale_fill_viridis_c(option = "mako", direction = -1) +
    labs(title = group_name,
         x = "Score",
         y = NULL) +
    cowplot::theme_cowplot() +
    ggridges::theme_ridges(font_size = 9) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 10),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 7))
})

# Combine all panels into one figure
pdf(file.path(outdir, "SFig1.features_ridgeline.pdf"), width = 8.5, height = 11) # US Letter
cowplot::plot_grid(
  plotlist = plots,
  ncol = 2,       # 2 columns of groups fits well on a page
  align = "hv"
)
dev.off()



#-----------------------------------------####
#--- Fig. 2) Performance metrics -------- ####
library(tidyverse)
library(patchwork)
library(ggtext)

V <- Vmethods
perf_summary <- sapply(V, function(i) as.matrix(i$perf)) %>% round(., 3) %>%
  magrittr::set_colnames(names(V)) %>% 
  magrittr::set_rownames(names(V[[1]]$perf))


# ── 1. Config ──────────────────────────────────────────────────────────────────
ML_MODELS <- c("xeva", "multilogr", "lda", "ensvm", "rbfsvm", "polysvm", "rf", "xgboost", "nnet")
MODEL_LABELS <- setNames(c("Xeva", "Multilog", "LDA", "Linear-SVM", "RBF-SVM", 
                           "Poly-SVM", "RF", "XGBoost", "NNet"), ML_MODELS)

SUMMARY_METRICS <- c("Balanced_Accuracy", "Macro_F1", "Accuracy", "Kappa")
METRIC_LABELS <- setNames(c("Balanced accuracy", "Macro F1", 
                            "Overall accuracy", "Cohen's kappa"), SUMMARY_METRICS)

CLASS_METRICS <- c("F1_CR", "F1_PR", "F1_SD", "F1_PD")
CLASS_LABELS <- setNames(c("CR", "PR", "SD", "PD"), CLASS_METRICS)

# Colour scheme
COL_TEST <- "#185FA5"   # ML test
COL_EXT <- "#5DCAA5"   # ML external
DATASET_COLOURS <- c("PDXE_Balanced" = COL_TEST,
                     "PDXE_Validation" = COL_EXT)
DATASET_SHAPES <- c("PDXE_Balanced" = 16,
                    "PDXE_Validation" = 17)

# ── 2. Tidy the dataframe ──────────────────────────────────────────────────────
tidy_perf <- function(df) {
  df %>%
    rownames_to_column("row_key") %>%
    separate(row_key, into = c("dataset", "metric"), sep = "\\.", extra = "merge") %>%
    pivot_longer(cols = all_of(ML_MODELS[-1]), names_to = "model", values_to = "value")
}

df_long <- tidy_perf(as.data.frame(perf_summary)) 
df_long_spl <- split(df_long, f=df_long$dataset %in% c('MLtest', 'MLext'))
tmp <- df_long_spl[['FALSE']] %>% 
  dplyr::filter(model=="lda") %>%
  dplyr::mutate(model = "xeva",
                dataset=gsub("mR", "ML", dataset))
df_long <- rbind(df_long_spl[['TRUE']], tmp)

# ── 3. Separate ML vs mRECIST and extract one value per mRECIST row ───────────
df_ml <- df_long %>%
  dplyr::mutate(split = if_else(str_detect(dataset, "test"), 
                                "PDXE_Balanced", "PDXE_Validation"),
                model= factor(model, levels = ML_MODELS),
                model_label = MODEL_LABELS[model])

dplyr::filter(df_long, dataset == 'MLext') %>% # 'MLext', 'MLtest'
  tidyr::pivot_wider(names_from = model, values_from = value) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(count = sum(c_across(-c(metric, dataset, xeva)) >= xeva))

# ── 4. Panel A — summary metrics dot plot ─────────────────────────────────────
panel_a_data <- df_ml %>%
  dplyr::filter(metric %in% SUMMARY_METRICS) %>%
  dplyr::mutate(metric_label = METRIC_LABELS[metric],
                metric_label = factor(metric_label, levels = METRIC_LABELS))

mr_hlines <- df_ml %>%
  dplyr::filter(metric %in% SUMMARY_METRICS) %>%
  dplyr::mutate(metric_label = factor(METRIC_LABELS[metric], levels = METRIC_LABELS))

panel_a <- ggplot(panel_a_data,
                  aes(x = fct_relevel(model_label, MODEL_LABELS),
                      y = value, colour = split, shape = split)) +
  geom_hline(data = mr_hlines,
             aes(yintercept = value, colour = split, linetype = split),
             linewidth = 0.6, show.legend = TRUE) +
  geom_point(size = 2.8, alpha = 0.9) +
  geom_line(aes(group = split), linewidth = 0.5, alpha = 0.6) +
  facet_wrap(~metric_label, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = DATASET_COLOURS, name = NULL) +
  scale_shape_manual(values = DATASET_SHAPES, name = NULL) +
  scale_linetype_manual(
    values = c("ML — test" = "blank", "ML — external" = "blank",
               "mRECIST — test" = "dashed", "mRECIST — ext." = "dotted"),
    name = NULL
  ) +
  scale_y_continuous(limits = c(0.1, 1.0), breaks = seq(0.2, 1.0, 0.2),
                     labels = scales::number_format(accuracy = 0.1)) +
  labs(x = NULL, y = "Score") +
  theme_classic(base_size = 11) +
  theme(
    strip.background  = element_blank(),
    strip.text        = element_text(face = "bold", size = 10),
    axis.text.x       = element_text(angle = 35, hjust = 1, size = 9),
    legend.position   = "bottom",
    legend.text       = element_text(size = 9),
    legend.key.width  = unit(1.2, "cm"),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3)
  ) +
  guides(
    colour   = guide_legend(nrow = 1, 
                            override.aes = list(linetype = c("solid","solid"),
                                                shape    = c(16,17))),
    shape    = "none",
    linetype = "none"
  )

# ── 5. Panel B — per-class F1 heatmap ─────────────────────────────────────────
# ML heatmap data (test + ext side by side)
heatmap_ml <- df_ml %>%
  dplyr::filter(metric %in% CLASS_METRICS) %>%
  dplyr::mutate(class_label = CLASS_LABELS[metric],
                class_label = factor(class_label, levels = c("CR","PR","SD","PD", "ND")),
                model_label = factor(model_label, levels = MODEL_LABELS))

# mRECIST reference bars (one value per class per split)
heatmap_mr <- df_ml %>%
  dplyr::filter(metric %in% CLASS_METRICS) %>%
  dplyr::mutate(class_label = CLASS_LABELS[metric],
                class_label = factor(class_label, levels = c("CR","PR","SD","PD", "ND")))

make_heatmap <- function(data, mr_data, split_name, title) {
  d <- data %>% filter(split == split_name)
  mr <- mr_data %>% filter(split == if_else(str_detect(split_name, "test"),
                                            "mRECIST — test", "mRECIST — ext."))
  
  ggplot(d, aes(x = model_label, y = class_label, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", value)), size = 3, colour = "white",
              fontface = "bold") +
    # mRECIST reference column
    geom_tile(data = mr,
              aes(x = "mRECIST", y = class_label, fill = value),
              colour = "white", linewidth = 0.5, inherit.aes = FALSE) +
    geom_text(data = mr,
              aes(x = "mRECIST", y = class_label,
                  label = if_else(is.na(value), "—", sprintf("%.2f", value))),
              size = 3, colour = "white", fontface = "bold", inherit.aes = FALSE) +
    scale_fill_gradient(low = "#B5D4F4", high = "#042C53",
                        na.value = "grey70",
                        limits = c(0.2, 1.0),
                        name = "F1",
                        breaks = c(0.2, 0.5, 0.8, 1.0),
                        labels = scales::number_format(accuracy = 0.1)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x      = element_text(angle = 35, hjust = 1, size = 9),
      axis.text.y      = element_text(size = 10, face = "bold"),
      plot.title       = element_text(size = 10, face = "bold"),
      legend.key.height = unit(0.8, "cm"),
      legend.title     = element_text(size = 9),
      legend.text      = element_text(size = 8),
      panel.border     = element_rect(fill = NA, colour = "grey80")
    )
}

heat_test <- make_heatmap(heatmap_ml, heatmap_mr, "PDXE_Balanced",     "PDXE_Balanced")
heat_ext  <- make_heatmap(heatmap_ml, heatmap_mr, "PDXE_Validation", "PDXE_Validation")

panel_b <- heat_test + heat_ext +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

# ── 6. Assemble and save ───────────────────────────────────────────────────────

fig4 <- cowplot::plot_grid(panel_a, panel_b, ncol=1, 
                           rel_heights = c(1.1, 1), labels = c("A", "B"))

pdf(file.path(outdir, "figure2_pdxai.pdf"),  width = 12, height = 9)
fig4
dev.off()


message("Figure 2 saved.")
#-----------------------------------------####
#--- Fig. 3) SHAP Feature Importance ---- ####
require(shapviz)
library(treeshap)

n_top=15
V <- Vmethods
method='xgboost'
# method='rf'
# method='ensvm'
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)

.demo_xgb <- function(){
  set.seed(1234)
  n <- 500
  X <- data.frame(
    x1 = rnorm(n),
    x2 = runif(n),
    x3 = rbinom(n, 1, 0.4),
    x4 = rnorm(n, mean = 2)
  )
  # Nonlinear target
  y <- with(X, 2 * x1 - 3 * x2 + 1.5 * x3 + sin(x4) + rnorm(n, sd = 0.5))
  dtrain <- xgb.DMatrix(data = as.matrix(X),
                        label = y)
  
  model_fit <- xgb.train(params = list(
    objective = "reg:squarederror",
    max_depth = 3,
    eta = 0.1),
    data = dtrain,
    nrounds = 100,
    verbose = 0)
  shp <- shapviz(model_fit, X_pred = as.matrix(X))
}

for(method in c('rf', 'xgboost', 'ensvm')){
  model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
  if(method == 'rf'){
    X <- dplyr::select(data_grps$train, -mrecist)
    
    rf_imp <- as.data.frame(model_fit$importance) %>%
      tibble::rownames_to_column("Variable") %>%
      dplyr::arrange(desc(MeanDecreaseGini)) 
  } else if (method=='xgboost'){
    X <- hardhat::forge(data_grps$train,
                        blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
    # model_features <- xgboost::xgb.importance(model = model_fit)$Feature
    
    
    shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X))
    names(shp) <- paste0("Class_", levels(data_grps$train$mrecist))
    xgb_imp <- sv_importance(shp, show_numbers = TRUE, kind='no') %>%
      as.data.frame %>%
      tibble::rownames_to_column('Variable')
    # xgb_gg <- sv_importance(shp, show_numbers = TRUE) + 
    #   cowplot::theme_cowplot()
    # sv_importance(shp, kind = "beeswarm")
    # sv_dependence(shp, v = c('slope', 'slope_break5'), share_y = TRUE)  # patchwork object
  } else if (method == 'ensvm'){
    pred_wrapper <- function(object, newdata) {
      pred <- kernlab::predict(object, newdata = newdata)
      factor(pred, levels = levels(X$mrecist))
    }
    
    X <- data_grps$train
    
    ensvm_imp <- vip::vi(
      model_fit,
      method = "permute",
      target = "mrecist",
      metric = "accuracy",
      pred_wrapper = pred_wrapper,
      train = X,
      nsim = 20  # repeat shuffling 20x per feature for stability
    )
  }
}

aggregate_imp <- list(dplyr::select(ensvm_imp, -StDev), 
                      dplyr::mutate(xgb_imp, 
                                    SHAP_Mean = rowMeans(pick(starts_with("Class")), na.rm = TRUE)) %>%
                        dplyr::select(-starts_with("Class")),
                      rf_imp) %>%
  purrr::reduce(., full_join, by='Variable') %>%
  mutate(across(-Variable, dense_rank)) %>%
  mutate(mean_rank = rowMeans(across(-Variable))) %>%
  arrange(desc(mean_rank)) %>%
  slice_head(n = n_top)
feature_order <- aggregate_imp$Variable   # most -> least important, consensus-wise

## 3. PANEL A -- Linear SVM permutation importance (+ SD error bars)
p_svm <- ensvm_imp %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot(aes(x = Importance, y = Variable)) +
  geom_col(fill = "#4477AA", width = 0.7) +
  geom_errorbar(aes(xmin = Importance - StDev, xmax = Importance + StDev),
              width = 0.25, linewidth = 0.4) +
  labs(title = "Linear SVM", x = "Permutation importance\n(accuracy drop)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

## 4. PANEL B -- Random Forest Gini importance
p_rf <- rf_imp %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Variable)) +
  geom_col(fill = "#228833", width = 0.7) +
  labs(title = "Random Forest", x = "Gini importance", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank())

## 5. PANEL C -- XGBoost mean |SHAP| faceted by class
p_xgb <- reshape2::melt(xgb_imp) %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order)),
                variable = gsub("Class_", "", variable)) %>%
  ggplot(aes(x = value, y = Variable, fill = variable)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("CR" = "#CCBB44", "PR" = "#EE6677",
                               "SD" = "#AA3377", "PD" = "#66CCEE",
                               "ND" = "#777777")) +
  labs(title = "XGBoost (SHAP)", x = "|SHAP value|", y = NULL, fill = "Class") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank(),
        legend.position = "bottom")

## 6. COMBINE INTO ONE FIGURE (shared feature order across panels)
feature_figure <- cowplot::plot_grid(
  plotlist = list(p_svm + labs(tag = "A"), 
                  p_rf + labs(tag = "B"), 
                  p_xgb + labs(tag = "C")), 
  align = "h", nrow = 1, 
  #labels = c("A", "B", "C"), label_x = 0, label_y = 1.08,
  rel_widths = c(1.3, 1, 1.4))

pdf(file.path(outdir, "figure3_feature_importance.pdf"), height = 5, width = 9)
feature_figure
dev.off()


#-----------------------------------------####
#--- Fig. 4) Disagreement with Xeva ----- ####
full_preds <- V$rf$full_preds
pred_cols <- paste0(".pred_", full_preds$prediction)
prob_cuts <- c(0, 0.5, 0.7, 0.8, 0.9, 1)
recist_classes <- c("CR","PR","SD","PD")

prob_mat <- as.matrix(full_preds[, paste0(".pred_", recist_classes)])
full_preds2 <- full_preds %>%
  dplyr::mutate(pred_prob = prob_mat[cbind(seq_len(n()),
                                           match(prediction, recist_classes))],
    pcuts = cut(pred_prob, prob_cuts, include.lowest = TRUE))

#---  4.a) Disagreement with cases        ----
mis_pred_rep <- dplyr::filter(full_preds, 
              prediction != reported) %>%
  dplyr::mutate(factor=paste0(prediction, "_", reported)) %>%
  dplyr::filter(!grepl("ND", factor))
top_preds <- mis_pred_rep %>%
  rowwise() %>%
  dplyr::mutate(top_pred = max(c_across(starts_with(".pred_") & !matches("ND")))) %>%
  dplyr::pull(top_pred)
message(round(mean(top_preds),3), " +/- " , round(sd(top_preds),3))
rbind(table(mis_pred_rep$dataset), table(full_preds$dataset))

mis_pred_xeva <- dplyr::filter(full_preds, 
                               prediction != xeva) %>%
  dplyr::mutate(factor=paste0(prediction, "_", xeva)) %>%
  dplyr::filter(!grepl("ND", factor))
rbind(table(mis_pred_xeva$dataset), table(full_preds$dataset))

facet_lvls <- c('CR', 'PR', 'SD', 'PD')
## Predicted vs Reported
gh1 <- .histogramPredProb(mis_pred_rep) +
  ylim(0, 30) +
  theme(plot.margin = unit(c(5, 5, 0, 5), "pt"),
        legend.position = "top")
gg1 <- .getNgg(mis_pred_rep, order_by = '.pred_CR', 
              dfps = dfps, plot = T, n=NA, alpha=0.5, 
              facet_var=as.character(mis_pred_rep$factor)) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "none",
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = unit(c(0, 5, 5, 5), "pt"))
cp_pred_vs_rep <- cowplot::plot_grid(gh1, gg1, ncol=1, align="v", 
                                     labels = c("A", ""), rel_heights = c(1, 1))


## Predicted vs Xeva
gh2 <- .histogramPredProb(mis_pred_xeva) +
  ylim(0, 30) +
  theme(plot.margin = unit(c(5, 5, 0, 5), "pt"),
        legend.position = "none")
gg2 <- .getNgg(mis_pred_xeva, order_by = '.pred_CR', 
               dfps = dfps, plot = T, n=NA, alpha=0.5, 
               facet_var=as.character(mis_pred_xeva$factor)) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "bottom",
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = unit(c(0, 5, 5, 5), "pt"))
cp_pred_vs_xeva <- cowplot::plot_grid(gh2, gg2, ncol=1, align="v", 
                                      labels = c("B", ""), rel_heights = c(1, 1.8))

#---  4.b) SHAP of misclassified Xeva     ----
method='xgboost'

mold <- workflows::extract_mold(Vmethods[[method]]$model)
outcome_levels <- levels(mold$outcomes[[1]])
class_map <- setNames(paste0("Class_", seq_along(outcome_levels)), outcome_levels)
inv_class_map <- setNames(names(class_map), class_map) 
# names(class_lvls) <-paste0("Class_", seq_along(class_lvls))

# Take top example from each misclassified group
examples <- mis_pred_xeva %>%
  dplyr::group_by(factor) %>%
  dplyr::slice_min(order_by = pmax(.pred_CR, .pred_PD, .pred_PR, .pred_SD),
            n = 3) %>%
  ungroup()
# examples <- mis_pred_xeva

# Extract the input matrix values for each example
data_grps2 <- list("balanced"=rbind(data_grps[[1]], data_grps[[2]]),
                   "paclitaxel_byl719"=data_grps[[3]])
example_data <- apply(examples, 1, function(e){
  data_grps2[[e['dataset']]][e['samples'],,drop=F]
}) %>% 
  do.call(rbind, .)

# Extract the SHAP values using XGBoost for the example data
idx <- 9 # paclitaxel_byl719 BYL719.X-1993

X <- hardhat::forge(example_data,
                    blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X[idx,]))
names(shp) <- inv_class_map[names(shp)]

# Plot the curve of interest
gg_example <- .getNgg(examples[idx,,drop=F], order_by = '.pred_CR', 
               dfps = dfps, plot = T, n=NA, alpha=0.5, 
               facet_var=as.character(examples[idx,,drop=F]$factor)) +
  theme(plot.title = element_blank(), 
        plot.subtitle = element_blank(),
        # axis.title = element_blank(),
        legend.position = "none") +
  labs(y="Volume Change", x="Time")
gg_example
t(example_data[idx,c('nadir_nadir_vc', 'nadir_nadir_avg_vc')])


shap_p1 <- .plotAggregateShapWaterfall(shp, remove_category='ND', order_by='PR', max_n=13)

# # Extract the values from the shp waterfall to aggregate them together
# p <- shapviz::sv_waterfall(shp, show_annotation=T)
# # names(p) <- names(shp)
# dat <- p[[1]]$data
# data <- lapply(p, function(i) i$data) %>% 
#   setNames(., names(shp))
# data <- data[-grep("ND", outcome_levels)]
# dat <- map(data, ~ tibble::rownames_to_column(.x, 'feature')) %>%
#   imap_dfr(., ~ dplyr::mutate(.x, name = .y)) 
# 
# order_by = 'PR'
# cr_order <- data[[order_by]]$label[order(data[[order_by]]$i)]
# all_order <- c(setdiff(unique(dat$label), cr_order),
#                cr_order)
# .cleanse <- function(x){ gsub("^nadir_", "", x) %>% gsub("_x", "", .) %>% gsub(" =.*", "", .)}
# 
# max_n = 13
# dat$label <- factor(.cleanse(as.character(dat$label)), 
#                     levels = .cleanse(all_order[(length(all_order)-max_n):length(all_order)]))
# dat <- dat[-which(is.na(dat$label)),]
# 
# 
# # Plot the aggregated waterfall
# height <- grid::unit(1/(1 + 2 * nrow(p[[1]]$data)), "npc")
# contrast = TRUE
# fill_colors = c("#f7d13d", "#a52c60")
# format_shap = getOption("shapviz.format_shap")
# 
# 
# shap_p1 <- ggplot2::ggplot(dat, aes(xmin = from, xmax = to, y = label, 
#                          fill = factor(to < from, levels = c(FALSE, TRUE)))) + 
#   facet_grid(~name) +
#   gggenes::geom_gene_arrow(show.legend = FALSE, 
#                            arrowhead_width = grid::unit(2, "mm"), 
#                            arrowhead_height = height, 
#                            arrow_body_height = height) + 
#   ggfittext::geom_fit_text(ggplot2::aes(label = paste0(ifelse(S > 0, "+", ""), format_shap(S))), 
#                            show.legend = FALSE, contrast = contrast) + 
#   geom_vline(xintercept = 0, linetype = 'dashed', col='grey') +
#   ggplot2::scale_fill_manual(values = fill_colors, drop = FALSE) + 
#   ggplot2::theme_bw() + 
#   ggplot2::theme(panel.border = ggplot2::element_blank(), 
#                  panel.grid.minor = ggplot2::element_blank(), 
#                  panel.grid.major.x = ggplot2::element_blank(), 
#                  axis.line.x = ggplot2::element_line(), 
#                  axis.ticks.y = ggplot2::element_blank()) + 
#   ggplot2::labs(y = NULL, x = "Prediction")

#---  4.c) Plot everything                ----
pdf(file.path(outdir, "figure4_disagreements.pdf"), width = 8, height = 11)
cp1 <- cowplot::plot_grid(plotlist=list(gg_example, shap_p1), nrow=1, 
                          rel_widths = c(1,3), labels=c("C", "D"))
cowplot::plot_grid(plotlist=list(cp_pred_vs_rep, cp_pred_vs_xeva, cp1), ncol=1, 
                   rel_heights = c(1,1,1))
dev.off()

#-----------------------------------------####
#---  Supp.Fig. 3) Edge cases             ----
clid <- 'pred_prob'
grps <- full_preds2 %>% 
  dplyr::mutate(pcuts = cut(!!rlang::sym(clid), prob_cuts, include.lowest=T),
                prediction = factor(as.character(prediction), levels=rev(c('PD', 'SD', 'PR', 'CR'))))

# facet_lvls <- levels(cut(seq(0,1,by=0.05), prob_cuts, include.lowest=T  ))
gg_classes <- .getNgg(grps, order_by = clid, dfps = dfps, plot = T, n=NA, alpha=0.5, 
                      facet_var=NULL, metadata=dplyr::select(grps, c(pcuts, prediction))) +
  facet_grid(rows = vars(prediction),cols = vars(pcuts),drop = FALSE) +
  labs(subtitle='Best prediction mapping', title='',
       x = "Time", y = "Volume change") +
  theme(axis.title = element_blank(),
        legend.position = "bottom")

pdf(file.path(outdir, "Sfigure2_curves_prob_train.pdf"), width = 12, height = 9)
gg_classes
dev.off()

#---  Supp.Fig. 4) Xeva BR Misclass       ----
# Extract the feature matrices for all datasets in mis_pred_xeva
df <- data.frame("dsid"=rep(names(data_grps[1:3]), sapply(data_grps[1:3], nrow)),
                 "samples"=as.character(unlist(sapply(data_grps[1:3], rownames)))) %>%
  dplyr::mutate(dataset=c("train"="balanced", "test"="balanced", "external"="paclitaxel_byl719")[dsid])

aggregate_data_grps <- purrr::reduce(data_grps[1:3], rbind) %>%
  as.data.frame %>% 
  tibble::rownames_to_column("samples") %>%
  dplyr::select(c(samples, nadir_nadir_vc, nadir_nadir_avg_vc)) %>%
  dplyr::mutate(dataset=df$dataset)

mis_xeva_df <- mis_pred_xeva %>% 
  dplyr::select(c(dataset, samples)) %>%
  dplyr::mutate(Concordance = "discordant")
df <- df %>%
  dplyr::left_join(mis_xeva_df, by=c('samples', 'dataset')) %>%
  dplyr::left_join(aggregate_data_grps, by=c('samples', 'dataset'))
df[which(is.na(df$Concordance)),'Concordance'] <- 'concordant'

# vc_thresholds <- c(-70, -30, 30) ## thresholds for features
vc_thresholds <- c(-95, -50, 35)
vc_thresholds2 <- c(-40, -20, 30)
cols <- c(concordant = "grey30",
          discordant = "orange")
gg_scatter <- ggplot(df, aes(x=nadir_nadir_vc, y=nadir_nadir_avg_vc, 
               colour = Concordance, alpha = Concordance, size = Concordance)) +
  geom_point() +
  geom_point(data=dplyr::filter(df, Concordance == 'discordant')) +
  scale_color_manual(values=cols) +
  scale_alpha_manual(values=c('concordant'=0.3, 'discordant'=0.5)) +
  scale_size_manual(values=c('concordant'=2, 'discordant'=3)) +
  cowplot::theme_cowplot() +
  geom_hline(yintercept = vc_thresholds2, linetype='dashed', col='grey30') +
  geom_vline(xintercept = vc_thresholds, linetype='dashed', col='grey30') +
  labs(x = "Best Response",
       y = "Best Average Response")  +
  xlim(-100, 200) + ylim(-100, 150) +
  theme(legend.position = "bottom",
        legend.title = element_blank())
p_top <- ggplot(df, aes(x = nadir_nadir_vc, fill = Concordance)) +
  geom_histogram(bins = 30, position = "identity", alpha = 1) +
  scale_fill_manual(values = cols) +
  scale_x_continuous(limits = c(-100, 200)) +
  cowplot::theme_cowplot() +
  theme(axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "none",
        plot.margin = ggplot2::margin(10, 0, 0, 0))
p_right <- ggplot(df, aes(x = nadir_nadir_avg_vc, fill = Concordance)) +
  geom_histogram(bins = 30, position = "identity", alpha = 1) +
  scale_fill_manual(values = cols) +
  coord_flip() +
  scale_x_continuous(limits = c(-100, 150)) +
  cowplot::theme_cowplot() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.margin = ggplot2::margin(0, 10, 0, 0))

# Step 1: align p_top and gg_scatter so their x-axes (widths) match
aligned_v <- cowplot::align_plots(p_top, gg_scatter, align = "v", axis = "lr")
p_top_a <- aligned_v[[1]]
gg_scatter_a <- aligned_v[[2]]

aligned_h <- cowplot::align_plots(gg_scatter_a, p_right, align = "h", axis = "tb")
gg_scatter_a <- aligned_h[[1]]
p_right_a <- aligned_h[[2]]

# Step 3: assemble everything in ONE plot_grid call (no nesting!)
final_plot <- cowplot::plot_grid(p_top_a, NULL, gg_scatter_a, p_right_a,
                                 ncol = 2, nrow = 2,
                                 rel_widths  = c(5, 1), rel_heights = c(1, 5))


pdf(file.path(outdir, "Sfigure3_misclassifed_xeva_thresholds.pdf"), height = 6, width = 6)
final_plot
dev.off()



#-----------------------------------------####
#--- Fig. 5) Comparison with PDX-McGill   ####
mcgill_pred <- V$rf$pred

# Obtain best avg response for 14-day period
bars <- sapply(dfps$cfi945, function(dfpred){
  # BestAvgResponse was calculated as the minimum of the average of ∆Vt from t = 0 to t for t ≥ 14 days.
  # dfpred = dfps$cfi945[[1]]
  dftreat <- split(dfpred, f=dfpred$exp.type)$treatment
  vc <- Xeva:::.tumorVolumeChange(dftreat$mean)
  avg_resp <- Xeva:::.avgResponse(vc)
  bar <- Xeva:::.getBestResponse(dftreat$time, avg_resp, 
                                 min.time = 14)$value
  return(bar)
})
mcgill_pred$bar <- bars
normalize_bar_by_pred <- function(df, bar_col = "bar", pred_col = "pred") {
  df %>%
    group_by(.data[[pred_col]]) %>%
    mutate(
      bar_norm = (.data[[bar_col]] - min(.data[[bar_col]])) /
        (max(.data[[bar_col]]) - min(.data[[bar_col]]))
    ) %>%
    ungroup()
}

# Extract the PDX sample classifications that dont agree with the Best Average Response
mcgill_pred <- normalize_bar_by_pred(mcgill_pred)
mcgill_pred$pred_prob <- as.numeric(mcgill_pred$pred_prob)

mcgill_pred <- mcgill_pred %>%
  dplyr::mutate(bar_response = ifelse(as.numeric(bar) < 0, 'S', 'R'),
                pdxai = c('SD'='R', 'PD'='R', 'PR'='S', 'CR'='S')[as.character(pred)])
discordant_samples <- mcgill_pred %>% 
  dplyr::filter(.,
                !grepl("Gemcitabine", patient),
                pdxai != bar_response)  %>%
  dplyr::pull(patient)
cat(paste(discordant_samples, collapse="\n"))


split(mcgill_pred, f=(mcgill_pred$bar_response == mcgill_pred$pdxai))
#---   Violin plot of the BAR scores      ####
mcgill_pred <- mcgill_pred %>% rowwise() %>% 
  dplyr::mutate(pred_prob = max(c_across(all_of(prob_cols))),
                pred_prob_RS = max(.pred_CR + .pred_PR, 
                                   .pred_PD + .pred_SD),
                label = gsub("\\.", "\n", patient),
                concordance = if_else(pdxai == bar_response, "Match", "Mismatch"),
                concordance = factor(concordance, levels = c("Match", "Mismatch")))
gg_violin <- ggplot(mcgill_pred, aes(x = pred, y = bar)) +
  geom_violin(fill = "grey85", colour = "grey40", trim = FALSE) +
  ggbeeswarm::geom_quasirandom(aes(colour = concordance),
                               width = 0.22,
                               size = 2.5) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
  scale_colour_manual(values = c(Match = "black",
                                 Mismatch = "#CC79A7"),
                      guide = "none") +
  coord_cartesian(ylim = c(NA, 250)) +
  labs(x = "Predicted Class",
       y = "BAR") +
  theme_classic(base_size = 12)


#---   Plot the discordant curves         ----
## Drug-response curves of discordant samples
pred_i <- mcgill_pred[match(discordant_samples, mcgill_pred$patient),]
facets <- apply(pred_i, 1, function(i) paste0(i['pred'], '; Bar ', round(as.numeric(i['bar']), 2)))
gg_discordant <- ggPlotDrugCurve(obj = dfps, 
                                 dataset = rep('cfi945', length(discordant_samples)), 
                                 sampleid = discordant_samples,
                                 time_unified = time_unified, 
                                 plot.type = 'vc', 
                                 thresholds=c(30, -30, -70),
                                 alpha=1,
                                 facet_var = pred_i$label) +
  theme(plot.title = element_blank(),
        legend.position = 'bottom', 
        legend.direction = 'horizontal',
        strip.background = element_blank(),
        strip.text = element_text(size = 8,
                                  angle = 0,
                                  hjust = 0))


#---   Plot probability of R/S vs BAR     ----
prob_cols <- grep(".pred_[CR|PD|PR|SD]", colnames(pred_i), value=T)
pred_i <-   pred_i %>% rowwise() %>% 
  dplyr::mutate(pred_prob = max(c_across(all_of(prob_cols))),
                pred_prob_RS = max(.pred_CR + .pred_PR, 
                                   .pred_PD + .pred_SD),
                label = gsub("\\.", "\n", patient))

gg_bar_prob <- ggplot(pred_i, aes(x = pred_prob_RS, y = bar, colour = pred)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = label),
                           size = 2.8,
                           max.overlaps = Inf,
                           box.padding = 0.3,
                           point.padding = 0.2,
                           segment.color = "grey70",
                           segment.size = 0.3) +
  scale_colour_manual(values = c(PD = "#9C3F00",
                                 SD = "#F4A261",
                                 PR = "#56B4E9",
                                 CR = "#00507A"),
                      name = "Response") +
  labs(x = "Predicted response probability",
       y = "BAR score") +
  xlim(0.3, 1) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))

message("mean=", round(mean(pred_i$pred_prob), 3), "; median=", round(median(pred_i$pred_prob),3))


cp1 <- cowplot::plot_grid(plotlist = list(gg_violin, gg_bar_prob), nrow=1, 
                          align = 'hv',   labels = c("A", "B"))
pdf(file.path(outdir, "figure5_mcgill.pdf"), height = 8, width = 10)
cowplot::plot_grid(plotlist = list(cp1, gg_discordant), ncol=1,
                   align='h',   labels = c('', "C"))
dev.off()



# dplyr::filter(mcgill_pred, 
#               !grepl("Gemcitabine", patient))  %>%
#   dplyr::arrange(., desc(bar)) %>%
#   split(., f=.$pred) %>% 
#   lapply(., head, n=20)



#### d ####
a <- c('MLtest.Balanced_Accuracy', 'MLtest.Macro_F1', 'MLtest.Kappa')
b <- c('MLext.Balanced_Accuracy', 'MLext.Macro_F1', 'MLext.Kappa')
x = (1-perf_summary[c(a),]) %>%
  apply(., 1, rank) %>%
  rowMeans
y = (1-perf_summary[c(b),]) %>%
  apply(., 1, rank) %>%
  rowMeans

#-----------------------------------------####
#--- Fig. 5) Visualize Incorrect Class ---####
full_preds <- V$rf$full_preds
nonmatch_preds <- V$rf$nonmatching_preds
nonmatch_preds$prediction <- as.character(nonmatch_preds$prediction)
nonmatch_preds$reported <- as.character(nonmatch_preds$reported)
toplot <- nonmatch_preds[which((nonmatch_preds$prediction == 'PD') &
                                 (nonmatch_preds$prediction != nonmatch_preds$reported) &
                                 (nonmatch_preds$prediction != nonmatch_preds$xeva)),]
toplot <- nonmatch_preds[which((nonmatch_preds$xeva == nonmatch_preds$reported) &
                                 (nonmatch_preds$prediction != nonmatch_preds$xeva)),]
toplot <- nonmatch_preds[which((nonmatch_preds$prediction != nonmatch_preds$xeva) &
                                 (nonmatch_preds$reported != nonmatch_preds$prediction) &
                                 (nonmatch_preds$reported != nonmatch_preds$xeva)),]# %>%
  # dplyr::filter(., reported=='PR')
toplot <- dplyr::filter(nonmatch_preds, reported=='PR')
pdxplots <- apply(dplyr::slice_head(toplot, n=30), 1, function(nm_i){
  tryCatch({
    subtitle <- paste0("Pred=", nm_i['prediction'], 
                       "; Given=", nm_i['reported'],
                       "; Xeva=", nm_i['xeva'])
    p1 <- ggPlotDrugCurve(obj = dfps, 
                    dataset = nm_i['dataset'], 
                    sampleid = nm_i['samples'],
                    time_unified = time_unified, 
                    plot.type = 'vc', 
                    subtitle = subtitle, 
                    thresholds=c(30, -30, -70))
    p2 <- ggPlotDrugCurve(obj = dfps, 
                          dataset = nm_i['dataset'], 
                          sampleid = nm_i['samples'],
                          time_unified = time_unified, 
                          plot.type = 'volume', 
                          subtitle = subtitle)
    p1 + p2
    p1
    # Xeva::plotPDX(xeva, 
    #               drug =gsub("\\..*", "", nm_i['samples']), #datasets[[nm_i['dataset']]]$drug, 
    #               vol.normal = TRUE, 
    #               model.id = NULL,
    #               #control.col = "#a6611a",
    #               #treatment.col = "#018571", 
    #               major.line.size = 1, 
    #               patient.id =gsub("^.*\\.", "", nm_i['samples']),
    #               control.name = control_name,
    #               max.time = 60,
    #               SE.plot = "ribbon",
    #               title = paste0(nm_i['dataset'], "_", nm_i['samples'])) +
    #   labs(subtitle=subtitle) +
    #   ylim(-2,8) + xlim(0,60)
  }, error=function(e){NULL})
})

pdf(file.path(outdir, "nonmatching_preds.rf.pdf"), width = 20, height = 20)
cowplot::plot_grid(plotlist=pdxplots)
dev.off()


#############################
#### Plot Single Patient ####
patient_id = datasets$paclitaxel$patient_id[36]
patient_id = datasets$paclitaxel$patient_id[31]

# patient_id='X-1921'
Xeva::plotPDX(xeva, 
              # model.id = NULL, 
              # drug = datasets$paclitaxel$drug,
              patient.id =patient_id)
Xeva::plotPDX(xeva, 
              drug = datasets$paclitaxel$drug, 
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

