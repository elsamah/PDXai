## Aides to help set up for feature engineering
.signed_log <- function(x, signs=NULL, e=exp(1)) {
  if(is.null(signs)) signs <- sign(x)
  if(length(signs) != length(x)) signs <- sign(x)
  if(any(is.na(signs)) | !all(abs(signs) != 1)){
    signs[is.na(signs)] <- 1
    signs[abs(signs) != 1] <- 1
  }
  signs * log(abs(x), base = e)
}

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

.normalizeVolume <- function(dat2, xcols=c('x1', 'x2'), 
                             ref_sample='x1', zero.out=TRUE){
  # xcols <- setdiff(colnames(dat2), "time")
  if(zero.out){
    for(ci in xcols){
      dat2[,ci] <- dat2[,ci] - dat2[1,ci]
    }
  }
  
  max_val <- max(abs(dat2[,ref_sample]), na.rm=T)
  for(ci in xcols){
    dat2[,ci] <- dat2[,ci] / max_val
  }
  return(dat2)
}

.fitSpline <- function(dat2, xcols=c('x1', 'x2'), spar=NULL, df=3){
  for(coli in xcols){
    idx <- which(!is.na(dat2[,coli]))
    datx <- dat2[idx,]
    spline.y <- tryCatch({
      spline_fit <- smooth.spline(x = datx$time, y = datx[,coli], spar=spar, df=df)
      spline_fit$y 
    }, error=function(e){
      dat2[idx,coli]
    })
    dat2[idx,coli] <- spline.y
  }
  return(dat2)
}

.forceXevaPlot <- function(dat2, xlim){
  X <- tidyr::pivot_longer(dat2, cols=c(x1, x2)) %>% 
    as.data.frame %>%
    magrittr::set_colnames(., c('time', 'exp.type', 'mean')) %>%
    dplyr::mutate(exp.type=gsub("x1", "control", exp.type) %>%
                    gsub("x2", "treatment", .))
  Xeva:::.plotModelErrorBar(dfp=list("mean"=X))
}

.sanitizeData <- function(dat, factor_cols=NULL){
  numeric_cols <- setdiff(names(dat), factor_cols)
  dat_clean <- dat %>%
    dplyr::mutate(across(all_of(numeric_cols), as.numeric)) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.infinite(.x), NA, .x))) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.nan(.x), NA, .x))) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.na(.x), median(.x, na.rm = TRUE), .x))) %>%
    dplyr::mutate(nadir_mrecist = factor(nadir_mrecist, levels=c('CR', 'PD', 'PR', 'SD')))
  dat_clean$nadir_mrecist[is.na(dat_clean$nadir_mrecist)] <- 'SD'
  
  encoded_factors <- model.matrix(as.formula(paste0("~ ", paste(factor_cols, collapse=" + "), " - 1")), 
                                  data = dat_clean)
  dat_clean <- cbind(dat_clean[, numeric_cols, drop=F],
                     encoded_factors) %>% as.matrix()
  novariance_cols <- apply(dat_clean, 2, function(i) length(unique(i)) == 1)
  if(any(novariance_cols)) dat_clean <- dat_clean[,-which(novariance_cols)]
  
  colnames(dat_clean) <- colnames(dat_clean) %>%
    ifelse(!grepl("^[a-zA-Z]", .), paste0("x_", .), .) %>%
    ifelse(!grepl("[a-zA-Z]$", .), paste0(., "_x"), .) %>%
    gsub("\\(|\\]", "", .) %>% gsub(",", "-to", .)
  return(dat_clean)
}


.validateData <- function(dat, truthdf=NULL, na.val=NA, remove_na=FALSE, 
                          factor_cols = c("nadir_nadir_cuts", "nadir_nadir_avg_cuts", "nadir_mrecist")){
  # dat <- ext_data[,col_idx]
  # truthdf = datasets[[test_ds_i]]
  # remove_na = TRUE
  dat <- as.data.frame(.sanitizeData(dat, factor_cols=factor_cols))
  if(any(is.na(dat))) dat[is.na(dat)] <- na.val
  
  # # if(any(is.infinite(as.matrix(dat))) & max_noninf!= 1000) max_noninf <- max(dat[-is.infinite(as.matrix(dat))])
  # if(max_noninf > 1000) warning(paste0("max_noninf is ", max_noninf))
  # dat[dat < (-1*max_noninf)] <- (-1 * max_noninf)
  # dat[dat > max_noninf] <- (1 * max_noninf)
  
  # truthdf <- datasets[[train_ds_i]]$classification
  if(is.null(truthdf)){
    dat$mrecist <- NA
  } else {
    if('UID' %in% colnames(truthdf)){
      uids <-truthdf$UID
    } else {
      uids <-truthdf$patient_id
    }
    dat$mrecist <- factor(setNames(truthdf$Response, uids)[rownames(dat)])
  }
  if(any(is.na(dat$mrecist)) & remove_na){
    warning("NA's found in the mrecist column, removing entries...")
    dat <- dat[-which(is.na(dat$mrecist)),]
  } 
  return(dat)
}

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


## mRECIST notes:
# volume.change -  100*((v_t - V_ini)/V_ini) - volume change in proportion to its original size
# average.response - cumsum(volume.change)/seq_along(volume.change) - average volume change
# best.response - minimum volume.change observed; default min.time is 10
# best.response.time - time when best.response is found
# best.average.response - minimum average.response observed; default min.time is 10
# best.average.response.time - time when best.average.response is found

.getMetrics <- function(dat, tbreaks=5, break.size=NULL, time_unified=NULL, window_size=5){
  # ids <- names(dfps)
  # dat <- dfps[[ids[3]]]
  if(is.null(time_unified)) time_unified <- sort(unique(dat$time))
  if(!is.null(break.size) & !is.null(tbreaks)) {
    warning("[tbreaks] and [break.size] were both given, only [break.size] will be use for creating timepoints")
  }
  time_breaks <- .getTimepoints(dat, break.size=break.size, 
                                time_unified = time_unified)
  dat_nonNorm <- .getInterpolation(dat, time_unified)  %>%
    .fitSpline(., spar=0.3)
  dat2 <- .getInterpolation(dat, time_unified)  %>%
    .normalizeVolume  %>%
    .fitSpline(., spar=0.3)
  # .forceXevaPlot(dat2) + xlim(0,60)
  # baseline_nadir <- .getNadirMetrics(dat2)
  # baseline_nadir
  
  # Note: x1=control, x2=treatment
  .prependname <- function(v, prepend){
    setNames(v, paste0(prepend, "_", names(v)))
  }
  
  #--- a) AUC / ABC ----
  # piecewise metrics - Trx vs Ctrl lines
  abc_breaks <- .piecewise(.getABC, dat2=dat2, xcols='x1',
                           time_breaks=time_breaks)
  abc_breaks_ctrl <- .piecewise(.getABC, dat2=dat2, xcols='x2',
                                time_breaks=time_breaks)
  abc_breaks_trx <- .piecewise(.getABC, dat2=dat2, xcols=c('x1','x2'),
                               time_breaks=time_breaks)
  abc_overall <- .getABC(dat2, xcols=c('x1','x2'))
  
  #--- b) Trx Slope ----
  slope_breaks_trx <- .piecewise(.get_slope, dat2=dat2, 
                                 time_breaks=time_breaks, 
                                 xcols = "x2",
                                 window_size=window_size, 
                                 retmean=T) %>% cumsum
  slope_overall_trx <- .get_slope(dat2, xcols = "x2",
                                  window_size=window_size, 
                                  retmean=T)
  
  
  #--- c) Trx-Ctrl Delta Slope ----
  dslope_breaks <- .piecewise(.getDeltaSlope, dat2=dat2, 
                              time_breaks=time_breaks, 
                              comp_metric='lfc',
                              window_size=window_size) %>% cumsum
  dslope_overall <- .getDeltaSlope(datx=dat2, window_size=window_size, 
                                   comp_metric='lfc', rolling_window = T)
  
  #--- d) Trx Curvature ----
  rapid_curv <- .get_second_der(dat2, xcols='x2')
  #--- e) mRECIST features ----
  vc_full <- .getmRecistMetrics(dat_nonNorm)
  #--- f) nadir features ----
  baseline_nadir <- .getNadirMetrics(dat_nonNorm)
  
  #--- Assembl ----
  feature_mat <- c(.prependname(abc_breaks, "abc"), 
                   .prependname(abc_breaks_trx, "trxauc"), 
                   .prependname(abc_overall, "abc"),
                   .prependname(slope_breaks_trx, "slope"), 
                   .prependname(slope_overall_trx, "slope"),
                   .prependname(dslope_breaks, "fcslope"), 
                   .prependname(dslope_overall, "fcslope"),
                   .prependname(rapid_curv, "2ndder"),
                   .prependname(vc_full, "vc"),
                   .prependname(baseline_nadir, "nadir"))
  feature_mat[is.na(feature_mat)] <- 0
  return(feature_mat)
}

.getMetrics.old <- function(dat, tbreaks=5, break.size=NULL, time_unified=NULL, window_size=5, max.vol=2000){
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
