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

  train_data$mrecist <- factor(train_data$mrecist)

  # Model spec
  xgb_spec <- parsnip::boost_tree(
    trees = tune::tune(),
    learn_rate = tune::tune(),
    tree_depth = tune::tune(),
    sample_size = 0.8
    # mtry = 0.8
  ) %>%
    parsnip::set_engine("xgboost", verbosity = 0) %>%
    parsnip::set_mode("classification")

  # Workflow
  xgb_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(xgb_spec)

  # CV folds — equivalent to your ctrl
  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  # Tune grid
  tune_grid = NULL
  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      trees = c(100, 500, 1000),
      learn_rate = c(0.01, 0.1),
      tree_depth = c(3, 6)
    )
  }

  # Tune
  xgb_res <- tune::tune_grid(
    xgb_wf,
    resamples = folds,
    grid = tune_grid,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  # Fit best model on full training data
  best_params <- tune::select_best(xgb_res, metric = "accuracy")
  final_wf <- tune::finalize_workflow(xgb_wf, best_params)
  final_model <- generics::fit(final_wf, data = train_data)

  return(list(
    model = final_model,
    tune_result = xgb_res,
    best_params = best_params
  ))
}

.rf <- function(train_data, tune_grid = NULL) {
  message("Training a Random Forest classifier...")

  train_data$mrecist <- factor(train_data$mrecist)

  rf_spec <- parsnip::rand_forest(
    mtry = tune::tune(),
    trees = 500,        # fixed — equivalent to RF default
    min_n = tune::tune()      # min samples to split, replaces nodesize
  ) %>%
    parsnip::set_engine("randomForest") %>%
    parsnip::set_mode("classification")

  rf_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(rf_spec)

  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(mtry = c(2, 4, 6, 8, 10),
                             min_n = c(1, 5, 10))
  }

  rf_res <- tune::tune_grid(
    rf_wf,
    resamples = folds,
    grid = tune_grid,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  best_params <- tune::select_best(rf_res, metric = "accuracy")
  final_wf <- tune::finalize_workflow(rf_wf, best_params)
  final_model <- generics::fit(final_wf, data = train_data)

  return(list(model = final_model,
              tune_result = rf_res,
              best_params = best_params))
}

.nnet <- function(train_data, tune_grid = NULL) {
  message("Training a simple neural network...")

  train_data$mrecist <- factor(train_data$mrecist)

  nnet_spec <- parsnip::mlp(
    hidden_units = tune::tune(),
    penalty = tune::tune(),   # weight decay equivalent
    epochs = 1000
  ) %>%
    parsnip::set_engine("nnet", trace = FALSE) %>%
    parsnip::set_mode("classification")

  nnet_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(nnet_spec)

  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      hidden_units = c(3, 5, 7, 9),
      penalty = c(0.001, 0.01, 0.1)
    )
  }

  nnet_res <- tune::tune_grid(
    nnet_wf,
    resamples = folds,
    grid = tune_grid,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  best_params <- tune::select_best(nnet_res, metric = "accuracy")
  final_wf <- tune::finalize_workflow(nnet_wf, best_params)
  final_model <- generics::fit(final_wf, data = train_data)

  return(list(
    model = final_model,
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
                       parsnip::svm_linear(cost = tune::tune()) %>%
                         parsnip::set_engine("kernlab") %>%
                         parsnip::set_mode("classification")
                     },
                     "radial" = {
                       message("Training a Radial Basis Function SVM...")
                       parsnip::svm_rbf(cost = tune::tune(), rbf_sigma = tune::tune()) %>%
                         parsnip::set_engine("kernlab") %>%
                         parsnip::set_mode("classification")
                     },
                     "poly" = {
                       message("Training a Polynomial SVM...")
                       parsnip::svm_poly(cost = tune::tune(), degree = tune::tune(), scale_factor = tune::tune()) %>%
                         parsnip::set_engine("kernlab") %>%
                         parsnip::set_mode("classification")
                     },
                     stop("method must be one of: 'linear', 'radial', 'poly'")
  )

  svm_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(svm_spec)

  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  if (is.null(tune_grid)) {
    tune_grid <- switch(method,
                        "linear" = expand.grid(
                          cost = c(0.01, 0.1, 1, 10, 100)
                        ),
                        "radial" = expand.grid(
                          cost = c(0.1, 1, 10, 100),
                          rbf_sigma = c(0.01, 0.05, 0.1)
                        ),
                        "poly" = expand.grid(
                          cost = c(0.01, 0.1, 1, 10, 100),
                          degree = c(1, 2, 3),
                          scale_factor = c(0.01, 0.1)
                        )
    )
  }

  svm_res <- tune::tune_grid(
    svm_wf,
    resamples = folds,
    grid = tune_grid,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  best_params <- tune::select_best(svm_res, metric = "accuracy")
  final_wf <- tune::finalize_workflow(svm_wf, best_params)
  final_model <- generics::fit(final_wf, data = train_data)

  return(list(
    model = final_model,
    tune_result = svm_res,
    best_params = best_params
  ))
}

.lda <- function(train_data) {
  message("Training a Linear Discriminant Analysis classifier...")

  train_data$mrecist <- factor(train_data$mrecist)

  # LDA has no tunable hyperparameters
  lda_spec <- parsnip::discrim_linear() %>%
    parsnip::set_engine("MASS") %>%
    parsnip::set_mode("classification")

  lda_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(lda_spec)

  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  # fit_resamples instead of tune_grid — nothing to tune
  lda_res <- tune::fit_resamples(
    lda_wf,
    resamples = folds,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  final_model <- generics::fit(lda_wf, data = train_data)

  return(list(
    model = final_model,
    tune_result = lda_res,
    best_params = NULL        # no tuning
  ))
}

.multilogr <- function(train_data, tune_grid = NULL) {
  message("Training a Multinomial Logistic Regression classifier...")

  train_data$mrecist <- factor(train_data$mrecist)

  # penalty = L2 regularization (equivalent to multinom's decay)
  mlr_spec <- parsnip::multinom_reg(penalty = tune::tune()) %>%
    parsnip::set_engine("nnet", trace = FALSE) %>%
    parsnip::set_mode("classification")

  mlr_wf <- workflows::workflow() %>%
    workflows::add_formula(mrecist ~ .) %>%
    workflows::add_model(mlr_spec)

  folds <- rsample::vfold_cv(train_data, v = 10, repeats = 3, strata = mrecist)

  if (is.null(tune_grid)) {
    tune_grid <- expand.grid(
      penalty = c(0.0001, 0.001, 0.01, 0.1, 1)
    )
  }

  mlr_res <- tune::tune_grid(
    mlr_wf,
    resamples = folds,
    grid = tune_grid,
    metrics = yardstick::metric_set(yardstick::accuracy, yardstick::roc_auc)
  )

  best_params <- tune::select_best(mlr_res, metric = "accuracy")
  final_wf <- tune::finalize_workflow(mlr_wf, best_params)
  final_model <- generics::fit(final_wf, data = train_data)

  return(list(
    model = final_model,
    tune_result = mlr_res,
    best_params = best_params
  ))
}


