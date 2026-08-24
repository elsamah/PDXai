#---              train_model                       ----####
#' train_model
#'
#' @description Trains a classification model using one of several supported machine
#' learning methods. Hyperparameters are tuned using repeated 10-fold
#' cross-validation for models with tunable parameters.
#'
#' @param train_data A data frame containing predictor variables and an
#'   `mrecist` response variable.
#' @param method Character string specifying the model to train. Supported
#'   methods are `"rf"` (random forest), `"multilogr"` (multinomial logistic
#'   regression), `"lda"` (linear discriminant analysis), `"ensvm"` (linear
#'   SVM), `"rbfsvm"` (radial basis function SVM), `"polysvm"` (polynomial
#'   SVM), `"nnet"` (neural network), and `"xgboost"` (XGBoost).
#' @param ... Additional arguments passed to the selected model training
#' function.
#'
#' @return A list containing:
#' \describe{
#'   \item{model}{The fitted classification model.}
#'   \item{tune_result}{Cross-validation and hyperparameter tuning results.}
#'   \item{best_params}{The hyperparameters selected during tuning, or
#'   `NULL` for models without tunable parameters.}
#' }
#'
#' @export
#'
#' @examples
#' # Train a random forest classifier
#' model <- train_model(
#'   train_data = example_data,
#'   method = "rf"
#' )
train_model <- function(train_data, method, ...){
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

#---              train_regrowth                    ----####
#' train_regrowth
#'
#' @description Trains a random-forest classifier to predict "Regrowth"
#' from PDX tumor response features. The response variable is derived from
#' the `mrecist` classification in the input data, where classifcations were
#' manually annotated as CR|PR|SD|PD +|-, parsing out the +|- predictor variable
#' using a regular expression.
#'
#' @param data A data frame containing PDX response features and an `mrecist`
#'   column containing tumor response classifications.
#' @param features A regular expression used to select predictor variables
#'   from `data`. Defaults to `'^nadir'`, selecting features whose names
#'   begin with `"nadir"`.
#' @param method Character string specifying the machine learning method to
#'   use. Must be one of the methods supported by [train_model()]. Defaults to `rf`
#'
#' @return A trained classification model returned by [train_model()].
#'
#' @export
#'
#' @examples
#' # Train a random forest using nadir features
#' model <- train_acquired_resistance(
#'   data = example_data,
#'   features = "^nadir",
#'   method = "rf"
#' )
train_regrowth <- function(data, features='^nadir',
                                       method='rf'){
  acqres_data <- data %>%
    dplyr::select(c(grep(features, colnames(.), value=T), 'mrecist'))
  acqres_model <- train_model(.split_mrecist(acqres_data, ret='resistance'),
                              method=method)$model
  return(acqres_model)
}

#---              predict_regrowth                  ----####
#' predict_regrowth
#'
#' @description Applies a trained regrowth classifier to PDX tumor response
#' data and appends the predicted regrowth class to the input
#' data.
#'
#' @param data A data frame containing the predictor variables required by
#'   `model` and an `mrecist` column containing tumor response classifications.
#' @param model A trained classification model, typically returned by
#'   [train_acquired_resistance()].
#'
#' @return The input data frame with an additional `acqres` column containing
#'   predicted acquired resistance classes. The `mrecist` column is converted
#'   to a factor with levels `CR`, `PD`, `PR`, `SD`, and `ND`.
#'
#' @export
#'
#' @examples
#' # Predict acquired resistance using a previously trained model
#' predictions <- predict_acquired_resistance(
#'   data = example_data,
#'   model = model
#' )
predict_regrowth <- function(data, model){
  acqres_preds <- predict(model, data)$.pred_class
  data$acqres <- acqres_preds
  data$mrecist <- factor(gsub("\\+|\\-", "", data$mrecist), levels=c('CR', 'PD', 'PR', 'SD', 'ND'))
  colnames(data) <- make.names(colnames(data))
  return(data)
}

#---              get_mrecist_confusion_matrix      ----####
#' get_mrecist_confusion_matrix
#'
#' @description Calculates PDX-mRECIST classifications using the Xeva package for a set of
#' test samples and compares the predicted classifications with the observed
#' mRECIST classifications.
#'
#' @param dfps_i A list of longitudinal tumor data frames. Each element should
#'   contain an `exp.type` column identifying the experimental group, as well
#'   as `time` and `mean` columns containing tumor measurement information.
#' @param test_data A data frame containing the samples to evaluate. Its row
#'   names must correspond to elements of `dfps_i` and it must contain an
#'   `mrecist` column with the observed mRECIST classifications.
#'
#' @return A list containing:
#' \describe{
#'   \item{confusion}{A confusion matrix comparing predicted and observed
#'   mRECIST classifications.}
#'   \item{predictions}{A factor containing the predicted mRECIST
#'   classifications.}
#' }
#'
#' @export
#'
#' @examples
#' # Calculate mRECIST predictions and a confusion matrix
#' results <- get_mrecist_confusion_matrix(
#'   dfps_i = example_dfps,
#'   test_data = example_test_data
#' )
get_mrecist_confusion_matrix <- function(dfps_i, test_data){
  # dfps_i <- dfps[[train_ds_i]]
  predictions <- sapply(dfps_i[rownames(test_data)], function(i) {
    il <- split(i, f=i$exp.type)
    Xeva::mRECIST(time = il[['treatment']]$time,
                  volume = il[['treatment']]$mean,
                  min.time = 10,
                  return.detail = F)
  }) %>% factor(., levels=c("CR", "PD","PR","SD")) #levels(data$mrecist))

  # data.frame(predictions, test_data$mrecist) %>% table
  confusion_matrix <- caret::confusionMatrix(predictions, test_data$mrecist)
  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

#---              get_confusion_matrix              ----####
#' get_confusion_matrix
#'
#' @description Generates class and class-probability predictions from a trained
#' classification model and, optionally, calculates a confusion matrix
#' against the observed mRECIST classifications.
#'
#' @param model A trained classification model compatible with the
#'   `predict()` interface used by tidymodels.
#' @param test_data A data frame containing the test samples and an `mrecist`
#'   column containing the observed classifications.
#' @param get_cm Logical indicating whether to calculate and return a
#'   confusion matrix. Defaults to `TRUE`.
#' @param exclude_nd Logical indicating whether samples classified as `ND`
#'   (not determined) should be excluded from the confusion matrix.
#'   Defaults to `TRUE`.
#'
#' @return A list containing:
#' \describe{
#'   \item{confusion}{A confusion matrix comparing predicted and observed
#'   mRECIST classifications, or `NULL` if `get_cm = FALSE`.}
#'   \item{predictions}{A data frame containing the predicted class and
#'   class probabilities for each test sample.}
#' }
#'
#' @export
#'
#' @examples
#' # Generate predictions and a confusion matrix
#' results <- get_confusion_matrix(
#'   model = model,
#'   test_data = example_test_data
#' )
get_confusion_matrix <- function(model, test_data,
                                 get_cm=TRUE, exclude_nd=TRUE){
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
    confusion_matrix <- caret::confusionMatrix(pred, truth)
  } else {
    confusion_matrix <- NULL
  }

  return(list("confusion"=confusion_matrix, "predictions"=predictions))
}

#---              get_perf_metrics                  ----####
#' get_perf_metrics
#'
#' @description Extracts class-specific F1 scores and aggregate classification performance
#' metrics from a confusion matrix generated by `caret::confusionMatrix()`.
#' Missing metric values are replaced with zero.
#'
#' @param confusionmat A confusion matrix object returned by
#'   [caret::confusionMatrix()].
#' @param prefix Character string used as a prefix for the names of the
#'   returned metrics. Defaults to `"NA"`.
#'
#' @return A named numeric vector containing class-specific F1 scores,
#'   balanced accuracy, macro F1, overall accuracy, Cohen's kappa, and the accuracy
#'   p-value. Values are rounded to four decimal places.
#'
#' @export
#'
#' @examples
#' # Extract performance metrics from a confusion matrix
#' metrics <- get_perf_metrics(
#'   confusionmat = results$confusion,
#'   prefix = "model"
#' )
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

#---              take_aggregate_pred               ----####
#' take_aggregate_pred
#'
#' @description Aggregates predictions from multiple experimental replicates belonging to
#' the same patient. Predictions can be aggregated either by majority vote
#' or by averaging predicted class probabilities across replicates.
#'
#' Replicate identifiers are expected to end with a pattern such as `.m1`,
#' `.m2`, etc. Replicate suffixes are removed from row names before grouping
#' predictions by patient.
#'
#' @param data A data frame whose row names identify samples or experimental
#'   replicates. Replicate suffixes in the form `.m<number>` are removed when
#'   grouping samples by patient.
#' @param prediction A data frame containing model predictions. Must contain
#'   a `.pred_class` column and, when `use.prob = TRUE`, predicted probability
#'   columns corresponding to the response classes.
#' @param use.prob Logical indicating whether to aggregate predictions using
#'   predicted class probabilities rather than majority voting. Defaults to
#'   `FALSE`.
#'
#' @return A data frame containing one row per patient. When `use.prob = FALSE`,
#'   the returned data frame contains the patient identifier, predicted class,
#'   and proportion of replicates supporting the prediction. When
#'   `use.prob = TRUE`, the returned data frame contains the averaged class
#'   probabilities, predicted class, and probability of the predicted class.
#'
#' @export
#'
#' @examples
#' # Aggregate replicate predictions using majority voting
#' aggregated <- take_aggregate_pred(
#'   data = example_test_data,
#'   prediction = example_predictions
#' )
#'
#' # Aggregate using mean predicted probabilities
#' aggregated_prob <- take_aggregate_pred(
#'   data = example_test_data,
#'   prediction = example_predictions,
#'   use.prob = TRUE
#' )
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
    prob_cols <- grep("\\.pred_[CR|PD|PR|SD]", colnames(prediction), value=T)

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

#---              log_nonmatching_preds             ----####
#' log_nonmatching_preds
#'
#' @description Compares model predictions against reported mRECIST classifications and
#' returns samples for which the predictions do not match the reported
#' classifications. Optionally, classifications generated by Xeva can also
#' be included in the comparison.
#'
#' @param pred A data frame containing model predictions. Must contain a
#'   `.pred_class` column containing the predicted classification.
#' @param data A data frame containing the observed data. Must contain an
#'   `mrecist` column containing the reported mRECIST classification. Row names
#'   must correspond to the samples in `pred`.
#' @param datasetid Character string identifying the dataset. This value is
#'   included in the returned `dataset` column.
#' @param xevamrecist Optional vector containing mRECIST classifications
#'   generated by Xeva, indexed by sample name. If provided, samples for which
#'   the Xeva classification differs from the reported classification are
#'   also included in the results. Defaults to  `NULL`
#' @param ret.full Logical indicating whether to return all samples rather than
#'   only samples with nonmatching classifications. Defaults to `FALSE`.
#'
#' @return A data frame containing the dataset identifier, sample names,
#'   predicted classifications, reported classifications, and predicted class
#'   probabilities. If `xevamrecist` is provided, an additional `xeva` column
#'   contains the Xeva mRECIST classifications. By default, only samples with
#'   mismatched classifications are returned.
#'
#' @export
#'
#' @examples
#' # Return samples where model predictions do not match reported mRECIST
#' mismatches <- log_nonmatching_preds(
#'   pred = predictions,
#'   data = test_data,
#'   datasetid = "test_dataset"
#' )
#'
#' # Return all samples, including matching predictions
#' all_predictions <- log_nonmatching_preds(
#'   pred = predictions,
#'   data = test_data,
#'   datasetid = "test_dataset",
#'   ret.full = TRUE
#' )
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

#---              internal                          ----####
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


