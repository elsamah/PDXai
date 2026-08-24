library(PDXai)

# ------------------------------------------------------------------------------
# 13. Train and validate models
# ------------------------------------------------------------------------------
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
