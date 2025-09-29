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
.getTimepoints <- function(dat, breaks=5, break.size=NULL, time_unified=NULL){
  # dat <- dfp_i
  if(is.null(time_unified)) time_unified <- sort(unique(dat$time))
  
  if(!is.null(break.size)){
    cuts <- ggplot2::cut_width(time_unified, width=break.size, 
                               boundary=min(time_unified))
  } else {
    cuts <- cut(time_unified, breaks=breaks)
  }
  numeric_values <- as.numeric(unlist(strsplit(
    gsub("[\\(\\]\\[\\)]", "", levels(cuts), perl=T),
    ","
  )))
  time_df <- as.data.frame(matrix(numeric_values, ncol = 2, byrow = TRUE)) %>%
    magrittr::set_colnames(c("t1", "t2")) %>% 
    magrittr::set_rownames(paste0("break", seq_along(levels(cuts))))
  return(time_df)
}

.getInterpolation <- function(dat, time_unified=NULL){
  if(is.null(time_unified)) time_unified <- sort(unique(dat$time))
  datl <- dat %>% 
    group_split(exp.type)
  names(datl) <- sapply(datl, function(i) unique(i$exp.type))
  mean_interpolations <- datl %>%
    lapply(., function(i){
      approx(
        x = i$time,
        y = i$mean,
        xout = time_unified
      )$y
    })
  dat_interpolated <- data.frame("time"=time_unified,
                                 "x1"=mean_interpolations[['control']],
                                 "x2"=mean_interpolations[['treatment']])
  return(dat_interpolated)
}

.getMetrics <- function(dat, tbreaks=5, break.size=NULL, time_unified=NULL, window_size=5, max.vol=2000){
  # dat <- dfp_i
  if(is.null(time_unified)) time_unified <- sort(unique(dat$time))
  if(!is.null(break.size) & !is.null(tbreaks)) {
    warning("[tbreaks] and [break.size] were both given, only [break.size] will be use for creating timepoints")
  }
  time_breaks <- .getTimepoints(dat, break.size=break.size, breaks=tbreaks, 
                                time_unified = time_unified)
  dat2 <- .getInterpolation(dat, time_unified)  
  
  ## mRECIST notes:
  # volume.change -  100*((v_t - V_ini)/V_ini) - volume change in proportion to its original size
  # average.response - cumsum(volume.change)/seq_along(volume.change) - average volume change
  # best.response - minimum volume.change observed; default min.time is 10
  # best.response.time - time when best.response is found
  # best.average.response - minimum average.response observed; default min.time is 10
  # best.average.response.time - time when best.average.response is found
  
  # Note: x1=control, x2=treatment
  .piecewise <- function(fun, dat2, time_breaks, ...){
    piecewise_res <- apply(time_breaks, 1, function(tx){
      # Compares x2 to x1
      dat_t12 <-  dat2 %>%
        dplyr::filter(time  > tx['t1'] &
                        time <= tx['t2'])
      fun(dat_t12, ...)    # abc [x2 - x1]
    })
    return(piecewise_res)
  }
  
  .prependname <- function(v, prepend){
    setNames(v, paste0(prepend, "_", names(v)))
  }
  
  # piecewise metrics - Trx vs Ctrl lines
  base_slope <- .get_slope(data.frame("time"=c(0, max(time_unified)),
                                      "X"=c(0, max.vol)), 'X', rolling_window=F)
  base_slope=1
  abc_breaks <- .piecewise(.getABC, dat2=dat2, 
                           time_breaks=time_breaks, normalize=T)
  dslope_breaks <- .piecewise(.getDeltaSlope, dat2=dat2, 
                              time_breaks=time_breaks, window_size=window_size,
                              base_slope=base_slope)
  
  # piecewise metrics - Trx line only
  trxslope_breaks <- .piecewise(.get_slope, dat2=dat2, 
                                time_breaks=time_breaks, 
                                xcols = "x2",
                                window_size=window_size,
                                base_slope=base_slope)
  if(class(trxslope_breaks)[1] == 'list'){
    max.len <- max(sapply(trxslope_breaks, length))
    trxslope_breaks <- lapply(trxslope_breaks, function(i) {length(i) <- max.len; i}) %>%
      do.call(cbind, .) %>%
      magrittr::set_colnames(names(trxslope_breaks))
  } 
  trxslope_breaks <- colMeans(trxslope_breaks, na.rm=T)
  trxauc_breaks <- .piecewise(.getABC, dat2=dat2, 
                              time_breaks=time_breaks, 
                              xcols = "x2", normalize=T)
  inf_breaks <- .piecewise(.getInflection, dat2=dat2, 
                           time_breaks=time_breaks)
  break_idx <- which(colSums(is.na(dslope_breaks)) < 3)
  
  # overall curve metrics
  inflections_full <- .getInflection(dat2)
  dslope_full <- .getDeltaSlope(dat2, window_size = window_size, base_slope=base_slope)  # slope_x2  - slope_x1
  trxslope_full <- .get_slope(dat2, xcols="x2", window_size = window_size, base_slope=base_slope) %>%
    mean(., na.rm=T) %>% setNames("mean_trxslope")
  vc_full <- .getmRecistMetrics(dat2)
  
  # Treatment - Baseline and Nadir [lowest tumor size]
  trx_mrecist <- Xeva::mRECIST(time=dat2$time, volume = dat2$x2, min.time = 0, return.detail = T)
  baseline_nadir <- c('initial_size'=dat2[1,'x2'],
                      'nadir_size'=dat2[1,'x2'] + ((trx_mrecist$best.response/100) * dat2[1,'x2']),
                      'nadir_change'=trx_mrecist$best.response,
                      'nadir_time'=trx_mrecist$best.response.time)
  nadir_idx <- which(dat2$time == baseline_nadir['nadir_time'])
  
  # # Growth and Regression Rate
  # if(nadir_idx == 1) nadir_idx <- nadir_idx + 1
  # trx_slope_t0         <- get_slope(dat=dat2[c(1:2),], 'x2')
  # trx_slope_overall    <- get_slope(dat=dat2, 'x2') / trx_slope_t0
  # trx_slope_t0_nadir   <- get_slope(dat = dat2[c(1:nadir_idx),], 'x2') / trx_slope_t0
  # trx_slope_nadir_tmax <- get_slope(dat = dat2[c(nadir_idx:nrow(dat2)),], 'x2') / trx_slope_t0
  # 
  # max_idx <- max(which(rowSums(is.na(dat2)) == 0))
  # comp_slope_t0_nadir   <- .getDeltaSlope(dat2[c(1:nadir_idx),], window_size = 3, 
  #                                         comp_metric='diff', rolling_window=ifelse(nadir_idx > 3, T, F))
  # comp_slope_nadir_tmax <- .getDeltaSlope(dat2[c(nadir_idx:nrow(dat2)),], window_size = 3, 
  #                                         comp_metric='diff', rolling_window=ifelse(max_idx-nadir_idx > 3, T, F))
  # rates <- c('trx_slope_t0'=trx_slope_t0, 'trx_slope'=trx_slope_overall, 
  #            'trx_slope_t0_nadir'=trx_slope_t0_nadir, 'trx_slope_nadir_tmax'=trx_slope_nadir_tmax,
  #            'comp_slope_t0_nadir'=comp_slope_t0_nadir['mean_slopediff'],
  #            'comp_slope_nadir_tmax'=comp_slope_nadir_tmax['mean_slopediff'])
  # 
  # ## RECIST-derived metrics
  # trx_max_vc_nadir_tmax <- max(trx_mrecist$volume.change[-c(1:nadir_idx)], na.rm=T)
  # trx_doubling_time <- dat2$time[min(which(trx_mrecist$volume.change > 100))]
  # recists <- c('trx_vchange_nadir_tmax'=trx_max_vc_nadir_tmax,
  #              'trx_doubling_time'=trx_doubling_time)

  # Second derivative curvature, kurtosis, skewness
  library(pracma)
  second_derivative <- round(diff(diff(dat2$x2)),3)
  curvature_idx <- c("max"=which.max(second_derivative), "min"=which.min(second_derivative))
  trx_curvatures <- c(unlist(dat2[curvature_idx['max'], c('time', 'x2')]),
                      unlist(dat2[curvature_idx['min'], c('time', 'x2')])) %>%
    setNames(paste0(c(rep("max", 2), rep("min",2)), "_", names(.)))
  curves <- c('trx_skewness' = e1071::skewness(dat2$x2, na.rm=T),
              'trx_kurtosis' = e1071::kurtosis(dat2$x2, na.rm=T))


  # ## Discrete cosine transform and splines
  # library(gsignal)
  # idx <- which(is.na(dat2$x2))[1]-1
  # n.coefs <- 5
  # dct_coeffs <- gsignal::dct(dat2$x2[c(1:idx)])
  # dct_coeffs <- setNames(dct_coeffs[1:n.coefs], paste0("DCT_", 1:n.coefs))
  # # dct_coeffs[n.coefs:length(dct_coeffs)] <- 0
  # # reconstructed_line <- gsignal::idct(dct_coeffs)
  # # cor(dat2$x2[c(1:idx)], reconstructed_line)
  # spline_fit <- smooth.spline(x = dat2$time[c(1:idx)], y=dat2$x2[c(1:idx)], df = 4)
  # spline_params <- spline_fit$fit$coef 
  
  feature_mat <- c(.prependname(abc_breaks, "abc"), 
                   .prependname(dslope_breaks['mean_slopediff',], "dslope"),
                   .prependname(trxslope_breaks, "trxslope"),
                   .prependname(trxauc_breaks, "trxauc"),
                   .prependname(inf_breaks[1,], "inflectionsX1"), 
                   .prependname(inf_breaks[2,], "inflectionsX2"),
                   .prependname(inflections_full, "inflections"),
                   
                   .prependname(baseline_nadir, "trx"),
                   # rates,
                   # recists,
                   .prependname(trx_curvatures, "trxCurvature"),
                   curves,
                   # .prependname(dct_coeffs, "trx"),
                   
                   dslope_full[1:2], 
                   trxslope_full,
                   vc_full)
  feature_mat[is.na(feature_mat)] <- 0
  return(feature_mat)
}

.getmRecistMetrics <- function(datx){
  # datx <- dat2
  r1 <- Xeva::mRECIST(time=datx$time, volume = datx$x1, return.detail = T)
  r2 <- Xeva::mRECIST(time=datx$time, volume = datx$x2, return.detail = T)
  
  ## Smallest log2FC for x2/x1 VC: point where Treatment and Control is largest
  r2vc <- r2$volume.change
  r1vc <- r1$volume.change
  minval <- abs(min(c(r2vc, r1vc), na.rm=T)) + 0.1
  vc_fc <- log2((r2vc + minval)/(r1vc + minval))
  min_fc_idx <- which.min(vc_fc)
  max_time_idx <- max(which(rowSums(is.na(datx)) == 0))
  
  # vc = volume.change
  # fc = log2(fold.change)
  ret_dat <- c("min_vc_fc"=vc_fc[min_fc_idx],             # Smallest log2FC for x2/x1 VC
               "min_vc_fc_time"=datx$time[min_fc_idx],    # Date corresponding to [min_vc_fc]
               "min_vc_x2"=r2$volume.change[min_fc_idx],  # x2 normalized VC at min_vc_fc_time
               "min_vc_x1"=r1$volume.change[min_fc_idx],  # x1 normalized VC at min_vc_fc_time
               "min_vc_fc_timefrac"=round(min_fc_idx/max_time_idx,2)) # Date frac out of all comparable dates corresponding to [min_vc_fc]
  
  return(ret_dat)
}

.getInflection <- function(datx){
  # set.seed(42)
  # x <- 1:100
  # y <- 10 * sin(x/10) + x/15 + rnorm(100, mean=0, sd=0.5)
  # smoothed_y <- smooth.spline(x, y)$y
  # first_der <- diff(smoothed_y)
  # inflection_indices <- which(diff(sign(first_der)) != 0) + 2
  # plot(x, smoothed_y)
  # points(x[inflection_indices], smoothed_y[inflection_indices], col='red', pch=18)
  inf_indices <- sapply(c("x2", "x1"), function(x){
    first_der <- diff(datx[,x])
    inflection_indices <- which(diff(sign(first_der)) != 0) + 1
    # plot(datx[,'time'], datx[,x])
    # points(datx[inflection_indices,'time'], 
    #        datx[inflection_indices,x], col='red', pch=18)
    
    return(length(inflection_indices))
  })
  inf_indices
}

.getABC <- function(datx, xcols=c("x1", "x2"), normalize=F, max.vol=2000){
  # datx <- dat2
  ## Trapezoidal rule to calculate area between linearly interpolated curves
  # y_diff <- abs(datx$x1 - datx$x2)
  datx$x0 <- 0
  if(length(xcols)==1){
    xcols <- c('x0', xcols)
    # datx$x0[which(is.na(datx[,xcols[2]]))] <- NA
  }
  .getauc <- function(datx, xcols){
    y_diff <- (datx[,xcols[2]] - datx[,xcols[1]])
    widths <- diff(datx$time)
    avg_heights <- (y_diff[-length(y_diff)] + y_diff[-1]) / 2
    auc_overlapping_area <- sum(avg_heights * widths, na.rm=T)
    return(auc_overlapping_area)
  }
  auc_overlapping_area <- .getauc(datx, xcols)
  
  if(normalize) {
    # datx$xmax <- NA
    # datx$xmax[which(rowSums(is.na(datx[,xcols])) ==0)] <- max.vol
    datx$xmax <- max.vol
    max_auc <- .getauc(datx, c('x0', 'xmax'))
    auc_overlapping_area <- auc_overlapping_area / max_auc
  }
  return(auc_overlapping_area)
}

.get_slope <- function(dat, xcols, rolling_window=TRUE, window_size=3, base_slope=1) {
  .slope <- function(dat, xi){
    # 'data' is a data frame for the current window
    if(all(is.na(dat[,xi]))){
      m <- NA
    } else {
      model_x <- lm(as.formula(paste0(xi, " ~ time")), data = as.data.frame(dat))
      m <- round(coef(model_x)["time"],2)  
    }
    return(m)
  }
  
  if(rolling_window){
    slopes <- sapply(xcols, function(xi){
      slope_x <- zoo::rollapply(dat, 
                                width = window_size, 
                                FUN = .slope, by.column = FALSE, 
                                align = "right", xi=xi)
      slope_x
    })
  } else {
    slopes <- sapply(xcols, function(xi){
      slope_x <- .slope(dat, xi=xi)
      slope_x
    })
  }
  slopes <- slopes / base_slope
  return(slopes)
}


.getDeltaSlope <- function(datx, window_size=3, base_slope=1, comp_metric='diff', rolling_window=T){
  # datx <- dat2
  slopes <- .get_slope(datx, xcols=c('x1', 'x2'), rolling_window=rolling_window, 
                       window_size=window_size, base_slope=base_slope)
  
  complete.idx <- which(rowSums(is.na(datx)) == 0)
  if(class(slopes)[1]=='numeric') slopes <- magrittr::set_colnames(as.data.frame(t(slopes)), c('x1', 'x2'))
  if (length(complete.idx)<=1){
    res <- c("mean_slopediff"=NA,
             "sd_slopediff"=NA,
             "median_slopediff"=NA)
  } else {
    slope_diff <- if(comp_metric=='diff'){
      apply(slopes, 1, diff) 
    } else if(comp_metric=='fc') {
      apply(slopes, 1, function(i) i['x2'] / i['x1']) 
    }
    res <- c("mean_slopediff"=mean(slope_diff, na.rm=T),
             "sd_slopediff"=sd(slope_diff, na.rm=T),
             "median_slopediff"=median(slope_diff, na.rm=T))
  }
  return(res)
}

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
    .getMetrics(dfp_i, break.size=20, time_unified=time_unified, window_size=3)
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

test_ds_i <- 'byl719'
train_ds_i <- 'paclitaxel'

patterns <- c('^abc', '^dslope', '^trxslope', '^trxauc', '^inflectionsX1', '^inflectionsX2', '^trx_', '^trxCurvature', '^(min|mean)_')
patterns <- c("^(abc|min_|mean_)", "^(abc|dslope|min_|mean_)", "^(abc|dslope|trxslope|min_|mean_)", "^(abc|dslope|trxslope|trxauc|min_|mean_)")
patterns <- c("^(abc|dslope|trxslope|trxauc|min_|mean_)", "^(abc|dslope|trxslope|trxauc|trxCurvature|min_|mean_)", "^(abc|dslope|trxslope|trxauc|trx_|trxCurvature|min_|mean_)")
patterns <- "^(abc|dslope|trxslope|trxauc|min_|mean_)"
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
rf_grid <- expand.grid(mtry = c(2, 4, 6, 8, 10))
ctrl <- trainControl(method = "repeatedcv",
                     number = 10, # 10-fold cross-validation
                     repeats = 3, # Repeat 3 times
                     classProbs = TRUE)
model_rf <- train(mrecist ~ ., data = train_data, method = "rf",             # Random Forest classifier
                  trControl = ctrl,
                  tuneGrid = rf_grid)

run_xgdboost = FALSE
if(run_xgdboost){
  dtrain <- xgb.DMatrix(data = as.matrix(dplyr::select(train_data, -mrecist)), 
                        label = as.integer(dplyr::pull(train_data, mrecist))-1)
  dtest <- xgb.DMatrix(data = as.matrix(dplyr::select(test_data, -mrecist)), 
                        label = as.integer(dplyr::pull(test_data, mrecist))-1)
  dext.test <- xgb.DMatrix(data = as.matrix(dplyr::select(ext_data, -mrecist)), 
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
  bst_model <- xgb.train(
    params = params,
    data = dtrain,
    nrounds = 50, # Number of boosting rounds
    watchlist = list(train = dtrain, test = dtest) # For evaluation during training
  )
  predictions <- t(matrix(predict(bst_model, dtest), byrow = T, ncol=4))
  pred_labels <- max.col(t(predictions)) - 1 # Use max.col and adjust for 0-based indexing
  confusion_matrix <- confusionMatrix(factor(levels(test_data$mrecist)[pred_labels+1]), test_data$mrecist)
  
  ext.predictions <- t(matrix(predict(bst_model, dext.test), byrow = T, ncol=4))
  ext.pred_labels <- max.col(t(ext.predictions)) - 1 # Use max.col and adjust for 0-based indexing
  ext.confusion_matrix <- confusionMatrix(factor(levels(ext_data$mrecist)[ext.pred_labels+1]), ext_data$mrecist)
}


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

{
model <- model_rf # model_rf # model_en_svm #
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
