train_model <- function(train_data, method, test_data=NULL, ...){
  if(!.valid_models(method)) stop("Input an implemented method")
  
  
  model <- switch(method,
                  "rf"=.rf(train_data, ...),
                  "multilogr"=.multilogr(train_data),
                  "lda"=.lda(train_data),
                  "ensvm"=.svm(train_data, "linear",),
                  "rbfsvm"=.svm(train_data, "radial"),
                  "polysvm"=.svm(train_data, "poly", ...),
                  "nnet"=.nnet(train_data, ...),
                  "xgboost"=.xgboost(train_data, ...)
  )
  return(model)
}

.train_acquired_resistance <- function(data, features='^nadir', 
                                       method='rf'){
  acqres_data <- data %>%
    dplyr::select(c(grep(features, colnames(.), value=T), 'mrecist'))
  acqres_model <- train_model(.split_mrecist(acqres_data, ret='resistance'), 
                              method=method)$model
  return(acqres_model)
}
.predict_acquired_resistance <- function(data, model){
  acqres_preds <- predict(model, data)$.pred_class
  data$acqres <- acqres_preds
  data$mrecist <- factor(gsub("\\+|\\-", "", data$mrecist), levels=c('CR', 'PD', 'PR', 'SD', 'ND'))
  colnames(data) <- make.names(colnames(data))
  return(data)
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
    mRECIST(time = il[['treatment']]$time, 
            volume = il[['treatment']]$mean,
            min.time = 10, 
            return.detail = F)
  }) %>% factor(., levels=c("CR", "PD","PR","SD"))#levels(data$mrecist))
  
  # data.frame(predictions, test_data$mrecist) %>% table
  confusion_matrix <- confusionMatrix(predictions, test_data$mrecist)
  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

get_confusion_matrix <- function(model, test_data, method=NA, 
                                 get_cm=TRUE, exclude_nd=TRUE){
  # if(method=='xgboost'){
  #   if(all(is.na(test_data$mrecist))) test_data$mrecist <- factor("CR")
  #   dtest <- .xgboost_formatdata(test_data)
  #   predictions_prob <- t(matrix(predict(model, dtest), byrow = T, ncol=4))
  #   pred_labels <- max.col(t(predictions_prob)) - 1 # Use max.col and adjust for 0-based indexing
  #   predictions <- factor(c("CR", "PD","PR","SD")[pred_labels+1], levels=c("CR", "PD","PR","SD"))
  # } else {
  #   predictions <- unlist(predict(model, new_data = test_data))
  # }
  predictions <- cbind(predict(model, new_data = test_data, type = "class"),
                       predict(model, new_data = test_data, type='prob'))
  
  if(get_cm){
    truth <- test_data$mrecist
    pred <- predictions$.pred_class
    if(exclude_nd){
      idx <- unique(sort(c(grep("ND", truth), grep("ND", pred))))
      lvls <- c('CR', 'PR', 'SD', 'PD')
      truth <- factor(as.character(truth[-idx]), levels=lvls)
      pred <- factor(as.character(pred[-idx]), levels=lvls)
    } 
    confusion_matrix <- confusionMatrix(pred, truth)
  } else {
    confusion_matrix <- NULL
  }
  
  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

get_perf_metrics <- function(confusionmat, prefix='NA'){
  byclass <- confusionmat$byClass
  if(any(is.na(byclass))){
    byclass[is.na(byclass)] <- 0
  }
  mets <- c(byclass[,'F1'], 
            'Balanced_Accuracy'=mean(byclass[,'Balanced Accuracy'], na.rm=T),
            'Macro_F1'=mean(byclass[,'F1'], na.rm=T),
            confusionmat$overall[c('Accuracy', 'Kappa', 'AccuracyPValue')])
  names(mets) <- paste0(prefix, ".", gsub("Class: ", "F1_", names(mets)))
  return(round(mets, 4))
}

take_aggregate_pred <- function(data, prediction, use.prob=FALSE){
  prediction$.pred_class <- as.character(prediction$.pred_class)
  
  # prediction <- cfi945_pred$prediction
  # data <- pred_data
  if(!use.prob){
    message("Taking binary votes of predictions")
    prediction <- prediction$.pred_class
    res <- sapply(split(prediction, f=gsub("\\.m[0-9]*$", "", rownames(data))), function(i){
      tbl <- table(i)
      na.idx <- all(tbl==0)
      max_idx <- ifelse(na.idx, NA, which.max(tbl))
      frac <- ifelse(na.idx, NA, round(tbl[max_idx]/sum(tbl),2))
      c(paste(unique(names(tbl)[max_idx]), collapse="/"),
        paste(frac, collapse="/"),
        tbl)
    }) %>% t %>% as.data.frame %>%
      tibble::rownames_to_column(., "patient") %>%
      magrittr::set_colnames(., c("patient", "pred", "proportion"))
  } else {
    prob_cols <- grep(".pred_[CR|PD|PR|SD]", colnames(prediction), value=T)
    
    res <- sapply(split(prediction, f=gsub("\\.m[0-9]*$", "", rownames(data))), function(i){
      ires <- i %>% 
        dplyr::summarise(
          n_replicates = n(),
          across(all_of(prob_cols), mean, .names = "{.col}"),
          .groups = "drop"
        )
      if(ires$n_replicates == 0){
        ires <- ires %>% 
          dplyr::mutate(pred=NA,
                        pred_prob=NA)
      } else {
        ires <- ires %>%
          dplyr::mutate(
            pred = prob_cols[which.max(c_across(all_of(prob_cols)))] %>%
              gsub(".pred_", "", .),
            pred_prob   = max(c_across(all_of(prob_cols)))
          )
      }
      return(unlist(ires))
    }) %>% t %>% as.data.frame %>%
      tibble::rownames_to_column(., "patient")
  }
  return(res)
}

log_nonmatching_preds <- function(pred, data, datasetid, xevamrecist=NULL, ret.full=FALSE){
  res <- data.frame("dataset"=datasetid, 
                    "samples"=rownames(data),
                    "prediction"=as.character(pred$.pred_class),
                    "reported"=as.character(data$mrecist)) %>%
    cbind(., round(dplyr::select(pred, -.pred_class), 4))
  
  
  
  if(!is.null(xevamrecist)){
    res$xeva <- xevamrecist[res$samples]
    idx <- c(which(pred$.pred_class != data$mrecist),
             which(res$xeva != res$reported)) %>%
      sort %>% unique
  } else {
    idx <- which(pred$.pred_class != data$mrecist)
  }
  if(!ret.full){
    res <- res[idx,]
  }
  res
}

.xgboost <- function(train_data, tune_grid = NULL) {
  message("Training an XGBoost classifier...")
  require(tidymodels)
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  # Model spec
  xgb_spec <- boost_tree(
    trees          = tune(),
    learn_rate     = tune(),
    tree_depth     = tune(),
    sample_size    = 0.8
    # mtry           = 0.8
  ) |>
    set_engine("xgboost", verbosity = 0) |>
    set_mode("classification")
  
  # Workflow
  xgb_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(xgb_spec)
  
  # CV folds — equivalent to your ctrl
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  # Tune grid
  tune_grid = NULL
  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      trees      = c(100, 500, 1000),
      learn_rate = c(0.01, 0.1),
      tree_depth = c(3, 6)
    )
  }
  
  # Tune
  xgb_res <- tune_grid(
    xgb_wf,
    resamples = folds,
    grid      = tune_grid,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  # Fit best model on full training data
  best_params <- select_best(xgb_res, metric = "accuracy")
  final_wf    <- finalize_workflow(xgb_wf, best_params)
  final_model <- fit(final_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = xgb_res,
    best_params = best_params
  ))
}

.rf <- function(train_data, tune_grid = NULL) {
  message("Training a Random Forest classifier...")
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  rf_spec <- rand_forest(
    mtry  = tune(),
    trees = 500,        # fixed — equivalent to RF default
    min_n = tune()      # min samples to split, replaces nodesize
  ) |>
    set_engine("randomForest") |>
    set_mode("classification")
  
  rf_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(rf_spec)
  
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      mtry  = c(2, 4, 6, 8, 10),
      min_n = c(1, 5, 10)         # caret's rf fixed this at 1 — now you can tune it
    )
  }
  
  rf_res <- tune_grid(
    rf_wf,
    resamples = folds,
    grid      = tune_grid,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  best_params <- select_best(rf_res, metric = "accuracy")
  final_wf    <- finalize_workflow(rf_wf, best_params)
  final_model <- fit(final_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = rf_res,
    best_params = best_params
  ))
}

.nnet <- function(train_data, tune_grid = NULL) {
  message("Training a simple neural network...")
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  nnet_spec <- mlp(
    hidden_units = tune(),
    penalty      = tune(),   # weight decay equivalent
    epochs       = 1000
  ) |>
    set_engine("nnet", trace = FALSE) |>
    set_mode("classification")
  
  nnet_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(nnet_spec)
  
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      hidden_units = c(3, 5, 7, 9),
      penalty      = c(0.001, 0.01, 0.1)
    )
  }
  
  nnet_res <- tune_grid(
    nnet_wf,
    resamples = folds,
    grid      = tune_grid,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  best_params <- select_best(nnet_res, metric = "accuracy")
  final_wf    <- finalize_workflow(nnet_wf, best_params)
  final_model <- fit(final_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = nnet_res,
    best_params = best_params
  ))
}

.svm <- function(train_data, method = "linear", tune_grid = NULL) {
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  # Build spec based on kernel type
  svm_spec <- switch(method,
                     "linear" = {
                       message("Training a Linear SVM...")
                       svm_linear(cost = tune()) |>
                         set_engine("kernlab") |>
                         set_mode("classification")
                     },
                     "radial" = {
                       message("Training a Radial Basis Function SVM...")
                       svm_rbf(cost = tune(), rbf_sigma = tune()) |>
                         set_engine("kernlab") |>
                         set_mode("classification")
                     },
                     "poly" = {
                       message("Training a Polynomial SVM...")
                       svm_poly(cost = tune(), degree = tune(), scale_factor = tune()) |>
                         set_engine("kernlab") |>
                         set_mode("classification")
                     },
                     stop("method must be one of: 'linear', 'radial', 'poly'")
  )
  
  svm_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(svm_spec)
  
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  if (is.null(tune_grid)) {
    tune_grid <- switch(method,
                        "linear" = expand.grid(
                          cost = c(0.01, 0.1, 1, 10, 100)
                        ),
                        "radial" = expand.grid(
                          cost      = c(0.1, 1, 10, 100),
                          rbf_sigma = c(0.01, 0.05, 0.1)
                        ),
                        "poly" = expand.grid(
                          cost         = c(0.01, 0.1, 1, 10, 100),
                          degree       = c(1, 2, 3),
                          scale_factor = c(0.01, 0.1)
                        )
    )
  }
  
  svm_res <- tune_grid(
    svm_wf,
    resamples = folds,
    grid      = tune_grid,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  best_params <- select_best(svm_res, metric = "accuracy")
  final_wf    <- finalize_workflow(svm_wf, best_params)
  final_model <- fit(final_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = svm_res,
    best_params = best_params
  ))
}

.lda <- function(train_data) {
  message("Training a Linear Discriminant Analysis classifier...")
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  # LDA has no tunable hyperparameters
  lda_spec <- discrim_linear() |>
    set_engine("MASS") |>
    set_mode("classification")
  
  lda_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(lda_spec)
  
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  # fit_resamples instead of tune_grid — nothing to tune
  lda_res <- fit_resamples(
    lda_wf,
    resamples = folds,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  final_model <- fit(lda_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = lda_res,
    best_params = NULL        # no tuning
  ))
}

.multilogr <- function(train_data, tune_grid = NULL) {
  message("Training a Multinomial Logistic Regression classifier...")
  
  train_data$mrecist <- factor(train_data$mrecist)
  
  # penalty = L2 regularization (equivalent to multinom's decay)
  mlr_spec <- multinom_reg(penalty = tune()) |>
    set_engine("nnet", trace = FALSE) |>
    set_mode("classification")
  
  mlr_wf <- workflow() |>
    add_formula(mrecist ~ .) |>
    add_model(mlr_spec)
  
  folds <- vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)
  
  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      penalty = c(0.0001, 0.001, 0.01, 0.1, 1)
    )
  }
  
  mlr_res <- tune_grid(
    mlr_wf,
    resamples = folds,
    grid      = tune_grid,
    metrics   = metric_set(accuracy, roc_auc)
  )
  
  best_params <- select_best(mlr_res, metric = "accuracy")
  final_wf    <- finalize_workflow(mlr_wf, best_params)
  final_model <- fit(final_wf, data = train_data)
  
  return(list(
    model       = final_model,
    tune_result = mlr_res,
    best_params = best_params
  ))
}


# 
# 
# 
# #---- Old Caret methods ####
# .rf <- function(train_data, ctrl, tuneGrid=NA){
#   message("Training a Random Forest classifier")
#   
#   # Random Forest
#   if(is.na(tuneGrid)){
#     tuneGrid <- expand.grid(mtry=c(2, 4, 6, 8, 10))
#   }
#   
#   model_rf <- train(mrecist ~ ., data = train_data, method = "rf",             # Random Forest classifier
#                     trControl = ctrl,
#                     tuneGrid = tuneGrid)
#   return(model_rf)
# }
# 
# .xgboost_formatdata <- function(data){
#   require(xgboost)
#   xgboost::xgb.DMatrix(data = as.matrix(dplyr::select(data, -mrecist)), 
#                        label = as.integer(dplyr::pull(data, mrecist))-1)
# }
# .xgboost <- function(train_data, test_data, ctrl=ctrl, params=NA, tuneGrid=NA){
#   require(xgboost)
#   message("Training an XGBoost classifier...")
#   dtrain <- .xgboost_formatdata(train_data)
#   dtest <- .xgboost_formatdata(test_data)
#   
#   if(is.na(params)){
#     params <- list(
#       objective = "multi:softprob", # Multi-class classification
#       eval_metric = "mlogloss",     # Multi-class logloss
#       num_class = 4,                # Number of classes
#       eta = 0.1,                    # Learning rate
#       max_depth = 4,                # Maximum depth of a tree
#       subsample = 0.8,              # Subsample ratio of the training instance
#       colsample_bytree = 0.8        # Subsample ratio of columns when constructing each tree
#     )
#   }
#   
#   if (all(is.na(tuneGrid))) {
#     tuneGrid <- expand.grid(
#       nrounds          = c(100,  500, 1000),
#       eta              = c(0.01,0.1),
#       max_depth        = c(3,  6),
#       gamma            = 0,           # min loss reduction to split — fix or tune
#       colsample_bytree = 0.8,
#       min_child_weight = 1,
#       subsample        = 0.8
#     )
#   }
#   
#   message("Converting xgboost mrecist to integers...")
#   message(paste0("Mapping: ", paste(paste0(seq_len(4), "=", levels(factor(train_data$mrecist))), collapse= ",")))
#   train_data$mrecist <- factor(train_data$mrecist)
#   
#   xgb_model <- train(
#     mrecist ~ .,
#     data      = train_data,
#     method    = "xgbTree",            # caret's XGBoost wrapper
#     trControl = ctrl,                 # same ctrl object as RF
#     tuneGrid  = tuneGrid
#   )
#   
#   # # Train the model
#   # xgb_model <- xgboost::xgb.train(
#   #   params = params,
#   #   data = dtrain,
#   #   nrounds = 500,                                   # Number of boosting rounds
#   #   watchlist = list(train = dtrain, test = dtest),  # For evaluation during training
#   #   early_stopping_rounds = 50 
#   # )
#   return(xgb_model)
# }
# 
# 
# .nnet <- function(train_data, ctrl, tuneGrid=NA){
#   message("Training a simple neural network...")
#   
#   if(is.na(tuneGrid)){
#     tuneGrid <- expand.grid(size = c(3, 5, 7, 9),        # Number of hidden units
#                             decay = c(0.001, 0.01, 0.1)) # Weight decay (regularization)
#   }
#   
#   model_nnet <- train(mrecist ~ .,  data = train_data,  method = "nnet",
#                       trControl = ctrl,
#                       tuneGrid = tuneGrid,
#                       maxit = 1000, 
#                       trace = FALSE)
#   return(model_nnet)
# }
# 
# .svm <- function(train_data, ctrl, method='svmLinear3', tuneGrid=NA,...){
#   switch(method,
#          "svmLinear3"=message("Training an Linear SVM with elastic net..."),
#          "svmRadial"=message("Training a Radial Basis Function SVM..."),
#          "svmPoly"=message("Training a Polynomial SVM..."))
#   
#   if(is.na(tuneGrid) & method == 'svmPoly'){
#     tuneGrid <- expand.grid(degree = c(1, 2, 3), # Test different polynomial degrees
#                             scale = c(0.01, 0.1), # Test different scale values
#                             C = c(0.01, 0.1, 1, 10, 100)) # Test different cost values
#   }
#   model_svm <- train(mrecist ~ ., data=train_data, method=method,     
#                      trControl = ctrl, ...)
#   return(model_svm)
# }
# 
# .lda <- function(train_data, ctrl){
#   message("Training a Linear Discriminant Analysis classifier")
#   # Linear Discriminant Analysis
#   model_lda <- train(mrecist ~ ., data = train_data, method = "lda",             
#                      trControl = ctrl)
#   return(model_lda)
# }
# 
# .multilogr <- function(train_data, ctrl){
#   message("Training a Multinomial Logistic Regression classifier")
#   
#   # Multinomial Logistic Regression
#   model_mlr <- train(mrecist ~ ., data = train_data, method = "multinom",        
#                      trControl = ctrl)
#   return(model_mlr)
# }
