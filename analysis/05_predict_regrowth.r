library(PDXai)

# ------------------------------------------------------------------------------
# 12. Train and predict regrowth status
# ------------------------------------------------------------------------------
if(file.exists(acqres_f)){
  acqres_model <- readRDS(acqres_f)
} else {
  acqres_model <- train_regrowth(
    data=dplyr::filter(train_data, !grepl("ND|PD$", mrecist))
  )
  saveRDS(acqres_model, file=acqres_f)
}
data_grps <- lapply(data_grps, function(dat, model){
  predict_regrowth(data=dat, model=model)
}, model=acqres_model)
