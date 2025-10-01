#----------------
#### plotPDX ####
library(zoo)
library(Xeva)
library(tidyverse)
library(openxlsx)
#ML Tools
library(caret)
library(randomForest)

xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")
patient_ids <- readRDS("~/Downloads/Xeva_PDXE_patientid.rds")
drug <- 'binimetinib'
patient_id <- "X-1468"
paclitaxel.truthxlsx <- openxlsx::read.xlsx("~/Downloads/paclitaxel_Stratification.xlsx")
paclitaxel.truthxlsx <- paclitaxel.truthxlsx[-36,]
byl719.truthxlsx <- openxlsx::read.xlsx("~/Downloads/BYL719_Strat.xlsx") %>%
  dplyr::filter(!is.na(X2))
datasets <- list("paclitaxel"=list("drug"="paclitaxel",
                                   "patient_ids"=paclitaxel.truthxlsx$patient.ID,
                                   "classification"=paclitaxel.truthxlsx),
                 "byl719"=list("drug"="BYL719",
                               "patient_ids"=byl719.truthxlsx$patient.ID,
                               "classification"=byl719.truthxlsx))
control_name <- 'untreated'
xeva_subs <- lapply(datasets, function(dsi){
  subsetXeva(xeva, ids = dsi$drug, id.name="drug") %>%
    subsetXeva(., ids = dsi$patient_ids, id.name="patient.id")
})


###################
#### FUNCTIONS ####
source("~/git/PDXai/code/features_general.r")
source("~/git/PDXai/code/features_magnitude.r")
source("~/git/PDXai/code/features_slope.r")

#############################
#### Plot Single Patient ####
patient_id = datasets$paclitaxel$patient_ids[36]
# patient_id='X-5355'
Xeva::plotPDX(xeva_subs$paclitaxel, drug = datasets$paclitaxel$drug, 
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

###############################
#### Create Feature Matrix ####
# time_unified <- seq(0, max(sapply(dfps, function(i) max(i$time))), by=2)
time_unified <- seq(0, 300, by=2)
time_unified <- seq(0, 60, by=2)
features <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
  dfps <- lapply(datasets[[ds_i]]$patient_ids %>% setNames(.,.), function(patient.id){
    getExperiment(object=xeva_subs[[ds_i]], patient.id=patient.id,
                  drug=datasets[[ds_i]]$drug, control.name=control_name)$batch
  })
  idx <- sapply(dfps, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2)
  }) %>% which
  dfps <- dfps[idx] 
  
  a <- setResponse(subsetXeva(xeva_subs[[ds_i]], ids = names(dfps), id.name="patient.id"), 
                   res.measure =  c("mRECIST", "slope", "AUC",  "angle", "abc"), # "TGI"), #, "lmm"),
                   min.time = 0,
                   treatment.only = F,    # Default FALSE. If TRUE, give data for non-zero dose periods only
                   vol.normal = F,        # If TRUE it will will normalize the volume. Default FALSE
                   impute.value = T,
                   concurrent.time = T,   # Default FALSE. If TRUE, cut the batch data such that control and treatment will end at same time point.
                   log.volume = FALSE,    # If TRUE log of the volume will be used for response calculation. Default FALSE
                   verbose = F)
  # sens_dat <- a@sensitivity$model
  # X <- split(sens_dat, f=gsub("\\.[a-zA-Z]*$", "", sens_dat$model.id))
  feature_mat1 <- a@sensitivity$batch %>%
    dplyr::select(-batch.name) %>%
    t
  
  i <- 1
  feature_mat2 <- sapply(dfps, function(dfp_i){
    print(i)
    i <<- i + 1
    .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4)
  })
  feature_mat <- rbind(feature_mat1, feature_mat2)
  feature_mat <- feature_mat2
  return(list("dfps"=dfps, "feature_mat"=feature_mat))
})
feature_mats <- lapply(features, function(i) i$feature_mat)
dfps <- lapply(features, function(i) i$dfps)

#############################
#### Train RF Classifier ####
library(glmnet)
library(e1071)

test_ds_i <- 'paclitaxel'
train_ds_i <- 'byl719'

patterns <- c('^abc', '^dslope', '^trxslope', '^trxauc', '^inflectionsX1', '^inflectionsX2', '^trx_', '^trxCurvature', '^(min|mean)_')
patterns <- c("^(abc|min_|mean_)", "^(abc|dslope|min_|mean_)", "^(abc|dslope|trxslope|min_|mean_)", "^(abc|dslope|trxslope|trxauc|min_|mean_)")
patterns <- c("^(abc|dslope|trxslope|trxauc|min_|mean_)", "^(abc|dslope|trxslope|trxauc|trxCurvature|min_|mean_)", "^(abc|dslope|trxslope|trxauc|trx_|trxCurvature|min_|mean_)")
patterns <- "^(abc|dslope|trxslope|trxauc|min_|mean_)"
patterns <- c("*")
V <- lapply(patterns, function(pattern){
data <- as.data.frame(t(feature_mats[[train_ds_i]]))
{
col_idx <- grep(pattern, colnames(data), ignore.case = T)
data <- data[,col_idx]
rownames(data) <- gsub("\\.[a-zA-Z0-9]*$", "", rownames(data))
data[is.na(data)] <- 0
data[is.infinite(as.matrix(data)) & data < 0] <- -1000
data[is.infinite(as.matrix(data)) & data> 0] <- 1000
truthdf <- datasets[[train_ds_i]]$classification
data$mrecist <- factor(setNames(truthdf$X2, truthdf$patient.ID)[rownames(data)])
  
# t_data<- apply(rbind(data, ext_data), 2, scale)
# data <- t_data[c(1:nrow(data)),] %>%
#   magrittr::set_rownames(rownames(data)) %>%
#   as.data.frame
# ext_data <- t_data[-c(1:nrow(data)),] %>%
#   magrittr::set_rownames(rownames(ext_data)) %>%
#   as.data.frame

ext_data <- as.data.frame(t(feature_mats[[test_ds_i]]))
rownames(ext_data) <- gsub("\\.[a-zA-Z0-9]*$", "", rownames(ext_data))
ext_data <- ext_data[,col_idx]
ext_data[is.na(ext_data)] <- 0
ext_data[is.infinite(as.matrix(ext_data)) & ext_data < 0] <- -1000
ext_data[is.infinite(as.matrix(ext_data)) & ext_data> 0] <- 1000
truthdf <- datasets[[test_ds_i]]$classification
ext_data$mrecist <- factor(setNames(truthdf$X2, truthdf$patient.ID)[rownames(ext_data)])
}

# K-fold train/test split
{
set.seed(123)
train_index <- caret::createDataPartition(data$mrecist, p = 0.8, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]
mrfun.predictions <- sapply(dfps[[train_ds_i]][rownames(test_data)], function(i) {
  il <- split(i, f=i$exp.type)
  mRECIST(time = il[['treatment']]$time, volume = il[['treatment']]$mean, min.time = 0, return.detail = F)
}) %>% factor(., levels=levels(data$mrecist))
ext.mrfun.predictions <- sapply(dfps[[test_ds_i]][rownames(ext_data)], function(i) {
  il <- split(i, f=i$exp.type)
  mRECIST(time = il[['treatment']]$time, volume = il[['treatment']]$mean, min.time = 0, return.detail = F)
}) %>% factor(., levels=levels(ext_data$mrecist))


# Random Forest classifier
run_rf <- FALSE
if(run_rf){
  rf_grid <- expand.grid(mtry = c(2, 4, 6, 8, 10))
  ctrl <- trainControl(method = "repeatedcv",
                       number = 10, # 10-fold cross-validation
                       repeats = 3, # Repeat 3 times
                       classProbs = TRUE)
  model_rf <- train(mrecist ~ ., data = train_data, method = "rf",             # Random Forest classifier
                    trControl = ctrl,
                    tuneGrid = rf_grid)
  model <- model_rf # model_rf # model_en_svm #
}

run_mlogr <- FALSE
if(run_mlogr){
  model_mlr <- train(mrecist ~ ., data = train_data,method = "multinom",        # Multinomial Logistic Regression
                     trControl = ctrl)
  model <- model_mlr
}

run_lda <- FALSE
if(run_lda){
  model_lda <- train(mrecist ~ ., data = train_data, method = "lda",             # Linear Discriminant Analysis
                     trControl = ctrl)
  model <- model_lda # model_rf # model_en_svm #
}

run_nnet <- TRUE
if(run_nnet){
  nnet_grid <- expand.grid(size = c(3, 5, 7, 9),    # Number of hidden units
                           decay = c(0.001, 0.01, 0.1)) # Weight decay (regularization)
  
  model_nnet <- train(mrecist ~ .,  data = train_data,  method = "nnet",             # Neural Network
                      trControl = ctrl,
                      tuneGrid = nnet_grid,
                      # Optional: Set max number of iterations to ensure convergence
                      # Increase 'maxit' if you encounter convergence warnings
                      maxit = 1000, 
                      # Optional: Set 'trace=FALSE' to suppress training output
                      trace = FALSE)
  model <- model_nnet
}

run_xgdboost = FALSE
if(run_xgdboost){
  dtrain <- xgboost::xgb.DMatrix(data = as.matrix(dplyr::select(train_data, -mrecist)), 
                        label = as.integer(dplyr::pull(train_data, mrecist))-1)
  dtest <- xgboost::xgb.DMatrix(data = as.matrix(dplyr::select(test_data, -mrecist)), 
                        label = as.integer(dplyr::pull(test_data, mrecist))-1)
  dext.test <- xgboost::xgb.DMatrix(data = as.matrix(dplyr::select(ext_data, -mrecist)), 
                       label = as.integer(dplyr::pull(ext_data, mrecist))-1)
  
  
  params <- list(
    objective = "multi:softprob", # Multi-class classification
    eval_metric = "mlogloss",     # Multi-class logloss
    num_class = 4,                # Number of classes
    eta = 0.1,                    # Learning rate
    max_depth = 4,                # Maximum depth of a tree
    subsample = 0.8,              # Subsample ratio of the training instance
    colsample_bytree = 0.8        # Subsample ratio of columns when constructing each tree
  )
  
  # Train the model
  bst_model <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = 50, # Number of boosting rounds
    watchlist = list(train = dtrain, test = dtest) # For evaluation during training
  )
  predictions_prob <- t(matrix(predict(bst_model, dtest), byrow = T, ncol=4))
  pred_labels <- max.col(t(predictions_prob)) - 1 # Use max.col and adjust for 0-based indexing
  predictions <- factor(levels(test_data$mrecist)[pred_labels+1])
  confusion_matrix <- confusionMatrix(predictions, test_data$mrecist)
  
  ext.predictions <- t(matrix(predict(bst_model, dext.test), byrow = T, ncol=4))
  ext.pred_labels <- max.col(t(ext.predictions)) - 1 # Use max.col and adjust for 0-based indexing
  predictions_ext <- factor(levels(ext_data$mrecist)[ext.pred_labels+1])
  ext.confusion_matrix <- confusionMatrix(predictions_ext, ext_data$mrecist)
}

run_svm =FALSE
if(run_svm){
  ctrl <- trainControl(method = "repeatedcv",
                       number = 10,
                       repeats = 5,
                       verboseIter = FALSE)
  model_en_svm <- train(mrecist ~ ., data=train_data, method='svmLinear3',     # linear-kernel SVM with elastic NET regularizer
                        trControl = ctrl)
  # model_radial_svm <- train(mrecist ~ ., data=train_data, method='svmRadial',  # RBF-kernel SVM with elastic NET regularizer
  #                         trControl = ctrl)
  # svm_grid <- expand.grid(degree = c(1, 2, 3), # Test different polynomial degrees
  #                         scale = c(0.01, 0.1), # Test different scale values
  #                         C = c(0.01, 0.1, 1, 10, 100)) # Test different cost values
  # model_poly_svm <- train(mrecist ~ ., data=train_data, method='svmPoly',     # polynomial-kernel SVM with elastic NET regularizer
  #                         trControl = ctrl,
  #                         tuneGrid = svm_grid)
}
}

{
# model <- model_lda # model_rf # model_en_svm #
predictions <- predict(model, newdata = test_data)
predictions_ext <- predict(model, newdata = ext_data)

confusion_matrix <- confusionMatrix(predictions, (test_data$mrecist))
ext.confusion_matrix <- confusionMatrix(predictions_ext, (ext_data$mrecist))
mrfun.confusion_matrix <- confusionMatrix(mrfun.predictions, test_data$mrecist)
ext.mrfun.confusion_matrix <- confusionMatrix(ext.mrfun.predictions, ext_data$mrecist)
}

c(confusion_matrix$byClass[,'F1'],
  ext.confusion_matrix$byClass[,'F1'],
  mrfun.confusion_matrix$byClass[,'F1'],
  ext.mrfun.confusion_matrix$byClass[,'F1'])
})

sapply(V, as.matrix) %>% round(., 3) %>%
  write.table(., sep=",", quote=F, row.names = F)

rbind(confusion_matrix$overall,
      ext.confusion_matrix$overall,
      mrfun.confusion_matrix$overall) %>%
  as.data.frame %>% 
  magrittr::set_rownames(c("k-fold.test", "ext-drug.test", "mRECIST"))


############################################
#### Inspect Wrongly Classified Samples ####
# idx <- which(predictions != test_data$mrecist)
# preds_i <- setNames(predictions[idx], rownames(test_data)[idx])
# given_i <- setNames(test_data$mrecist[idx], rownames(test_data)[idx])
idx <- which(predictions_ext == 'PD') # | ext_data$mrecist == 'SD')
idx <- c(sample(which(predictions_ext == 'PD'), size=3),
         sample(which(predictions_ext == 'PR'), size=3),
         sample(which(predictions_ext == 'SD'), size=3))
preds_i <- setNames(predictions_ext[idx], rownames(ext_data)[idx])
given_i <- setNames(ext_data$mrecist[idx], rownames(ext_data)[idx])
mRECIST_i <- setNames(ext.mrfun.predictions[idx], rownames(ext_data)[idx])


pdf("~/Desktop/truth2.pdf", width = 14, height = 14)
lapply(rownames(ext_data[idx,]), function(patient_id){
  print(patient_id)
  tryCatch({
    Xeva::plotPDX(xeva_subs[[test_ds_i]], drug =datasets[[test_ds_i]]$drug, 
                vol.normal = FALSE, 
                model.id = NULL,
                #control.col = "#a6611a",
                #treatment.col = "#018571", 
                major.line.size = 1, 
                patient.id =patient_id,
                control.name = control_name,
                #max.time = 50, 
                SE.plot = "ribbon",
                title = patient_id) +
    labs(subtitle=paste0("Pred=", preds_i[patient_id], "; Given=", given_i[patient_id], "; mRECIST=", mRECIST_i[patient_id]))
  }, error=function(e){NULL})
}) %>%
  cowplot::plot_grid(plotlist=.)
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
##########################
#### Unused FUNCTIONS ####
.compareConcavity <- function(datx){
  polycurves <- sapply(c("x2", "x1"), function(xi){
    daty <- data.frame("time"=x, "x2"=smoothed_y)
    tryCatch({
      model_x <- lm(as.formula(paste0(xi, " ~ poly(time, 3)")), data = daty)
      coefs <- unname(model_x$coefficients)
      second_deriv <- 2 * coefs[3] + 6 * coefs[4] * daty$time
      second_deriv
    }, error=function(e){NA})
  })
  polycurves <- as.data.frame(polycurves)
  polycurves$time <- datx$time
  polycurves <- data.frame(time=daty$time, x2=second_deriv)
  plot(polycurves$time, polycurves$x2)
  return(polycurv_x)
}

.findIntersect(datx){
  # datx <- dat2
  find_intersection <- function(t) {
    f_x1(t) - f_x2(t)
  }
  intersection_time <- uniroot(find_intersection, interval = c(10, 12))$root
}



#--- Plot all controls ----
dfp <- lapply(seq_along(dfps), function(i){
  dfps[[i]] %>% 
    dplyr::filter(exp.type == 'control') %>%
    dplyr::mutate(exp.type = paste0("control", i))
}) %>%
  do.call(rbind, .)
ggplot(dfp, aes(x=time, y=mean, col=exp.type, fil=exp.type))  + 
  geom_line() +
  geom_point() +
  cowplot::theme_cowplot()
