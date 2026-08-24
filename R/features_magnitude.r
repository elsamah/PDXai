## Features ABC and AUC
.getauc <- function(datx, xcols){
  ## Trapezoidal rule to calculate area between linearly interpolated curves
  y_diff <- (datx[,xcols[2]] - datx[,xcols[1]])
  widths <- diff(datx$time)
  avg_heights <- (y_diff[-length(y_diff)] + y_diff[-1]) / 2
  auc_overlapping_area <- sum(avg_heights * widths, na.rm=T)
  return(auc_overlapping_area)
}

.getABC <- function(datx, xcols=c("x1", "x2")){
  # datx <- dat2
  # If only one entry is given, compare it the x-axis line
  datx$x0 <- 0
  if(length(xcols)==1){
    xcols <- c('x0', xcols)
  }
  auc_overlapping_area <- .getauc(datx, xcols)
  return(auc_overlapping_area)
}


# get_mrecist_confusion_matrix(dfps[[train_ds_i]], test_data)
# i <- dfps[[train_ds_i]][[1]] %>%
#   dplyr::filter(exp.type == 'treatment')
# time = i$time, 
# volume = i$mean
# min.time=0
# exdf$volume.change <- .tumorVolumeChange(volume)
# br <- Xeva:::.getBestResponse(time, Xeva:::.tumorVolumeChange(volume), min.time = min.time)
# exdf$best.response <- br$value
# bar <- Xeva:::.getBestResponse(time, Xeva:::.avgResponse(exdf$volume.change), 
#                                min.time = min.time)
# exdf$best.average.response <- bar$value


.getmRecistMetrics <- function(datx, epsilon=NULL, normalize.vc=F){
  # datx <- dat2
  r1 <- Xeva::mRECIST(time=datx$time, volume = datx$x1, return.detail = T)
  r2 <- Xeva::mRECIST(time=datx$time, volume = datx$x2, return.detail = T)
  
  ## Smallest log2FC for x2/x1 VC: point where Treatment and Control is largest
  r2vc <- r2$volume.change
  r1vc <- r1$volume.change
  
  # Calculate the raw fold-change between volume changes
  if(is.null(epsilon)) epsilon <- abs(min(c(r2vc, r1vc), na.rm=T)) + 0.1
  
  if(normalize.vc){
    # Normalize each arm to its own scale (percent change from start)
    r2vc_norm <- r2vc / abs(r2vc[which(r2vc != 0)[1]]) * 100
    r1vc_norm <- r1vc / abs(r1vc[which(r1vc != 0)[1]]) * 100
    fc <- r2vc_norm/r1vc_norm
  } else {
    fc <- r2vc/r1vc
    r2vc_norm <- r2vc 
    r1vc_norm <- r1vc
  }
  
  # Calculate signed logFC
  vc_fc <- .signed_log(fc, (abs(r2vc_norm) + epsilon) / (abs(r1vc_norm) + epsilon))
  min_fc_idx <- which.min(vc_fc) # Timepoint with smallest volume-change FC
  max_time_idx <- max(which(rowSums(is.na(datx)) == 0)) ## Last timepoint that is comparable
  
  # vc = volume.change
  # fc = log2(fold.change)
  ret_dat <- c("min_vc_fc"=vc_fc[min_fc_idx],                 # Smallest log2FC for x2/x1 VC
               "min_vc_fc_time"=datx$time[min_fc_idx],        # Date corresponding to [min_vc_fc]
               # "min_vc_x2"=r2$volume.change[min_fc_idx]/100,  # x2 normalized VC at min_vc_fc_time
               # "min_vc_x1"=r1$volume.change[min_fc_idx]/100,  # x1 normalized VC at min_vc_fc_time
               "min_vc_x2"=.signed_log(r2vc_norm[min_fc_idx]),  # x2 logVC at min_vc_fc_time
               "min_vc_x1"=.signed_log(r1vc_norm[min_fc_idx]),  # x1 logVC at min_vc_fc_time
               "min_vc_fc_timefrac"=round(min_fc_idx/max_time_idx,2)) # Date frac out of all comparable dates corresponding to [min_vc_fc]
  
  return(ret_dat)
}

.getNadirMetrics <- function(dat2, xcol='x2', curve.type=0,
                             vc_thresholds=c(-95, -50, 35)){
  trx_mrecist <- Xeva::mRECIST(time=dat2$time, volume = dat2[,xcol], min.time = 10, return.detail = T)
  vc <- trx_mrecist$volume.change
  nadir_time <- trx_mrecist$best.response.time
  if(is.na(nadir_time)) nadir_time <- 0
  n <- nrow(dat2)
  nadir_idx <- ceiling(n*(nadir_time/ max(dat2$time)))
  .set_na_to_zero <- function(xl, attr='best.response'){
    x <- xl[[attr]]
    if(is.na(x)) xl[[attr]] <- 0
    return(xl)
  }
  
  # Classify the nadir point
  trx_mrecist <- .set_na_to_zero(trx_mrecist, 'best.response')
  best_resp_cuts <- cut(trx_mrecist$best.response, 
                        breaks=c(-Inf, vc_thresholds, Inf)) %>% as.character
  trx_mrecist <- .set_na_to_zero(trx_mrecist, 'best.average.response')
  best_avg_resp_cuts <- cut(trx_mrecist$best.average.response, 
                            breaks=c(-Inf, -40, -20, 30, Inf))  %>%
    as.character
  
  
  # levels(cut(0, breaks=c(-Inf, vc_thresholds, Inf)))
  # levels(cut(0, breaks=c(-Inf, -40, -20, 30, Inf)))
  
  # Assign time to nadir within each zone
  post_vc <- vc[nadir_idx:n]
  postnadir_grp <- cut(mean(post_vc), c(-Inf, vc_thresholds, Inf))
  if(curve.type==2){
    # if biphasic curve
    post_t <- dat2[nadir_idx:n, 'time']
    rebound_magnitude <- max(post_vc, na.rm=T) - trx_mrecist$best.response
    lm_rb <- lm(post_vc ~ post_t)
    rebound_slope <- coef(lm_rb)[["post_t"]]
    max_rebound_slope <- max(diff(post_vc) / diff(post_t), na.rm = TRUE)
  } else {
    #if progressive or monotonal decline
    rebound_magnitude <- NA
    rebound_slope <- NA
    max_rebound_slope <- NA
  }
  
  
  
  # Xeva::mRECIST() classification
  # mRecist <- "PD"
  # if (best.response < 35 & best.average.response < 30) mRecist <- "SD"
  # if (best.response < -50 & best.average.response < -20) mRecist <- "PR"
  # if (best.response < -95 & best.average.response < -40) mRecist <- "CR"
    
  
  baseline_nadir <- c('nadir_size'=dat2[1,xcol]* (1+(trx_mrecist$best.response/100)),
                      'nadir_vc'=trx_mrecist$best.response,
                      'nadir_avg_vc'=trx_mrecist$best.average.response,
                      'nadir_time'=trx_mrecist$best.response.time,
                      'nadir_cuts'=best_resp_cuts,
                      'nadir_avg_cuts'=best_avg_resp_cuts,
                      "postnadir_grp"=postnadir_grp,
                      "postnadir_rebound_magnitude"=rebound_magnitude,
                      "postnadir_rebound_slope"=rebound_slope,
                      "postnadir_max_rebound_slope"=max_rebound_slope)#,
                      #"mrecist"=trx_mrecist$mRECIST)
  return(baseline_nadir)
}
