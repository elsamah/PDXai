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
  ret_dat <- c("min_vc_fc"=vc_fc[min_fc_idx],                 # Smallest log2FC for x2/x1 VC
               "min_vc_fc_time"=datx$time[min_fc_idx],        # Date corresponding to [min_vc_fc]
               "min_vc_x2"=r2$volume.change[min_fc_idx]/100,  # x2 normalized VC at min_vc_fc_time
               "min_vc_x1"=r1$volume.change[min_fc_idx]/100,  # x1 normalized VC at min_vc_fc_time
               "min_vc_fc_timefrac"=round(min_fc_idx/max_time_idx,2)) # Date frac out of all comparable dates corresponding to [min_vc_fc]
  
  return(ret_dat)
}

.getNadirMetrics <- function(dat2, xcol='x2'){
  trx_mrecist <- Xeva::mRECIST(time=dat2$time, volume = dat2$x2, min.time = 0, return.detail = T)
  baseline_nadir <- c('initial_size'=dat2[1,xcol],
                      'nadir_size'=dat2[1,xcol] + ((trx_mrecist$best.response/100) * dat2[1,xcol]),
                      'nadir_change'=trx_mrecist$best.response/100,
                      'nadir_time'=trx_mrecist$best.response.time)
  return(baseline_nadir)
}
