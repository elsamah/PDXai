train_model <- function(train_data, method, test_data=NULL, ctrl=NULL, ...){
  if(!.valid_models(method)) stop("Input an implemented method")
  
  if(is.null(ctrl)){
    ctrl <- trainControl(method = "repeatedcv",
                         number = 10, # 10-fold cross-validation
                         repeats = 3, # Repeat 3 times
                         classProbs = TRUE)
  }
  
  model <- switch(method,
                  "rf"=.rf(train_data, ctrl, ...),
                  "multilogr"=.multilogr(train_data, ctrl),
                  "lda"=.lda(train_data, ctrl),
                  "ensvm"=.svm(train_data, ctrl, "svmLinear3",),
                  "rbfsvm"=.svm(train_data, ctrl, "svmRadial"),
                  "polysvm"=.svm(train_data, ctrl, "svmPoly", ...),
                  "nnet"=.nnet(train_data, ctrl, ...),
                  "xgboost"=.xgboost(train_data, test_data, ...)
  )
  return(model)
}

.valid_models <- function(method){
  validmodels <- c('rf', 'multilogr', 'lda', 'ensvm', 'rbfsvm',
                   'polysvm', 'nnet', 'xgboost')
  check <- method %in% validmodels
  if(!check){
    message(
  "Implemented models:
  rf:        Random Forest  [tuneGrid]
  multilogr: Multinomial logistic regression
  lda:       Linear discriminant analysis
  ensvm:     Elastic net SVM
  rbfsvm:    SVM with a radial basis function kernel
  polysvm:   SVM with a polynomial kernel [tuneGrid]
  nnet:      Simple feedforward neural network  [tuneGrid]
  xgboost:   XGBoost  [params]
  "
  )
  }
  return(check)
}

get_mrecist_confusion_matrix <- function(dfps_i, test_data){
  # dfps_i <- dfps[[train_ds_i]]
  predictions <- sapply(dfps_i[rownames(test_data)], function(i) {
    il <- split(i, f=i$exp.type)
    mRECIST(time = il[['treatment']]$time, volume = il[['treatment']]$mean, min.time = 0, return.detail = F)
  }) %>% factor(., levels=c("CR", "PD","PR","SD"))#levels(data$mrecist))
  
  confusion_matrix <- confusionMatrix(predictions, test_data$mrecist)
  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

get_confusion_matrix <- function(model, test_data, method=NA, get_cm=TRUE){
  if(method=='xgboost'){
    if(all(is.na(test_data$mrecist))) test_data$mrecist <- factor("CR")
    dtest <- .xgboost_formatdata(test_data)
    predictions_prob <- t(matrix(predict(model, dtest), byrow = T, ncol=4))
    pred_labels <- max.col(t(predictions_prob)) - 1 # Use max.col and adjust for 0-based indexing
    predictions <- factor(c("CR", "PD","PR","SD")[pred_labels+1], levels=c("CR", "PD","PR","SD"))
  } else {
    predictions <- predict(model, newdata = test_data)
  }
  
  if(get_cm){
    confusion_matrix <- confusionMatrix(predictions, (test_data$mrecist))
  } else {
    confusion_matrix <- NULL
  }
  
  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

get_perf_metrics <- function(confusionmat, prefix='NA'){
  mets <- c(confusionmat$byClass[,'F1'], 
            confusionmat$overall[c('Accuracy', 'Kappa', 'AccuracyPValue')])
  names(mets) <- paste0(prefix, ".", gsub("Class: ", "F1_", names(mets)))
  return(round(mets, 4))
}

take_aggregate_pred <- function(data, prediction){
  # prediction <- cfi945_pred$prediction
  # data <- pred_data
  sapply(split(prediction, f=gsub("\\.m[0-9]*$", "", rownames(data))), function(i){
    tbl <- table(i)
    max_idx <- which.max(tbl)
    c(paste(names(tbl)[max_idx], collapse="/"),
      paste(round(tbl[max_idx]/sum(tbl),2), collapse="/"),
      tbl)
  }) %>% t %>% as.data.frame %>%
    tibble::rownames_to_column(., "patient")
}

log_nonmatching_preds <- function(pred, data, datasetid){
  idx <- which(pred != data$mrecist)
  
  data.frame("dataset"=datasetid, 
             "samples"=rownames(data)[idx],
             "prediction"=pred[idx],
             "reported"=data$mrecist[idx])
}

.nnet <- function(train_data, ctrl, tuneGrid=NA){
  message("Training a simple neural network...")
  
  if(is.na(tuneGrid)){
    tuneGrid <- expand.grid(size = c(3, 5, 7, 9),        # Number of hidden units
                            decay = c(0.001, 0.01, 0.1)) # Weight decay (regularization)
  }
  
  model_nnet <- train(mrecist ~ .,  data = train_data,  method = "nnet",
                      trControl = ctrl,
                      tuneGrid = tuneGrid,
                      maxit = 1000, 
                      trace = FALSE)
  return(model_nnet)
}

.xgboost_formatdata <- function(data){
  require(xgboost)
  xgboost::xgb.DMatrix(data = as.matrix(dplyr::select(data, -mrecist)), 
                       label = as.integer(dplyr::pull(data, mrecist))-1)
}
.xgboost <- function(train_data, test_data, params=NA){
  require(xgboost)
  message("Training an XGBoost classifier...")
  dtrain <- .xgboost_formatdata(train_data)
  dtest <- .xgboost_formatdata(test_data)
  
  if(is.na(params)){
    params <- list(
      objective = "multi:softprob", # Multi-class classification
      eval_metric = "mlogloss",     # Multi-class logloss
      num_class = 4,                # Number of classes
      eta = 0.1,                    # Learning rate
      max_depth = 4,                # Maximum depth of a tree
      subsample = 0.8,              # Subsample ratio of the training instance
      colsample_bytree = 0.8        # Subsample ratio of columns when constructing each tree
    )
  }
  
  
  # Train the model
  xgb_model <- xgboost::xgb.train(
    params = params,
    data = dtrain,
    nrounds = 50,                                   # Number of boosting rounds
    watchlist = list(train = dtrain, test = dtest)  # For evaluation during training
  )
  return(xgb_model)
}

.svm <- function(train_data, ctrl, method='svmLinear3', tuneGrid=NA,...){
  switch(method,
         "svmLinear3"=message("Training an Linear SVM with elastic net..."),
         "svmRadial"=message("Training a Radial Basis Function SVM..."),
         "svmPoly"=message("Training a Polynomial SVM..."))
  
  if(is.na(tuneGrid) & method == 'svmPoly'){
    tuneGrid <- expand.grid(degree = c(1, 2, 3), # Test different polynomial degrees
                            scale = c(0.01, 0.1), # Test different scale values
                            C = c(0.01, 0.1, 1, 10, 100)) # Test different cost values
  }
  model_svm <- train(mrecist ~ ., data=train_data, method=method,     
                        trControl = ctrl, ...)
  return(model_svm)
}

.lda <- function(train_data, ctrl){
  message("Training a Linear Discriminant Analysis classifier")
  # Linear Discriminant Analysis
  model_lda <- train(mrecist ~ ., data = train_data, method = "lda",             
                     trControl = ctrl)
  return(model_lda)
}

.multilogr <- function(train_data, ctrl){
  message("Training a Multinomial Logistic Regression classifier")
  
  # Multinomial Logistic Regression
  model_mlr <- train(mrecist ~ ., data = train_data, method = "multinom",        
                     trControl = ctrl)
  return(model_mlr)
}

.rf <- function(train_data, ctrl, tuneGrid=NA){
  message("Training a Random Forest classifier")
  
  # Random Forest
  if(is.na(tuneGrid)){
    tuneGrid <- expand.grid(mtry=c(2, 4, 6, 8, 10))
  }
  
  model_rf <- train(mrecist ~ ., data = train_data, method = "rf",             # Random Forest classifier
                    trControl = ctrl,
                    tuneGrid = tuneGrid)
  return(model_rf)
}
