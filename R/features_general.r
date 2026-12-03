## mRECIST notes:
# volume.change -  100*((v_t - V_ini)/V_ini) - volume change in proportion to its original size
# average.response - cumsum(volume.change)/seq_along(volume.change) - average volume change
# best.response - minimum volume.change observed; default min.time is 10
# best.response.time - time when best.response is found
# best.average.response - minimum average.response observed; default min.time is 10
# best.average.response.time - time when best.average.response is found

#' @importFrom magrittr %>%
NULL

#---              getPDXaiMetrics                   ----####
#' getPDXaiMetrics
#' @description
#' Calculates a comprehensive set of tumor response features used by PDXai,
#' including area-under-the-curve metrics, treatment slopes, treatment-control
#' slope differences, curvature, mRECIST features, curve classification, and
#' nadir-based features.
#'
#' The input data are interpolated onto a unified time grid and smoothed using
#' a spline before calculating the response metrics. Treatment and control
#' measurements are expected in columns `x2` (Treatment) and `x1` (Control),
#' respectively.
#'
#' @param dat A data frame containing longitudinal tumor measurements. Must
#'   contain at least `time`, `x1`, and `x2` columns, where `x1` represents the
#'   control group and `x2` represents the treatment group. See example data.
#' @param tbreaks Number of time intervals to use when calculating
#'   time-dependent metrics. Currently used to determine time points when
#'   `break.size` is not specified.
#' @param break.size Optional size of each time interval. If specified,
#'   `break.size` is used to define the time points instead of `tbreaks`.
#' @param time_unified Optional numeric vector specifying the time points onto
#'   which the longitudinal data should be interpolated. If `NULL`, the unique
#'   observed time points in `dat$time` are used.
#' @param window_size Size of the rolling window used for calculating slope
#'   and treatment-control slope metrics.
#' @param vc_thresholds Numeric vector of volume-change thresholds used for
#'   calculating nadir-based features. Defaults to `c(-95, -50, 35)`.
#'
#' @returns A named numeric vector containing the calculated PDXai features,
#'   including AUC/ABC, treatment slope, treatment-control slope difference,
#'   curvature, mRECIST, and nadir metrics. Missing feature values are replaced
#'   with zero.
#' @export

getPDXaiMetrics <- function(dat, tbreaks=5, break.size=NULL, time_unified=NULL,
                            window_size=5, vc_thresholds=c(-95, -50, 35)){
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
  dat2 <- dat_nonNorm
  #x1 = control, x2 = treatment
  x1mrecist <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x1,
                             return.detail = T, min.time = 0)
  x2mrecist <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x2,
                             return.detail = T, min.time = 0)
  dat2$x1 <- x1mrecist$volume.change
  dat2$x2 <- x2mrecist$volume.change

  # dat2 <- .getInterpolation(dat, time_unified)  %>%
  #   .normalizeVolume  %>%
  #   .fitSpline(., spar=0.3)

  # .forceXevaPlot(dat2) + xlim(0,60)
  # baseline_nadir <- .getNadirMetrics(dat2)
  # baseline_nadir

  # Note: x1=control, x2=treatment
  .prependname <- function(v, prepend){
    setNames(v, paste0(prepend, "_", names(v)))
  }

  #--- a) AUC / ABC ----
  # piecewise metrics - Trx vs Ctrl lines
  abc_breaks_trx <- .piecewise(.getABC, dat2=dat2, xcols='x2',
                               time_breaks=time_breaks) %>% .signed_log
  abc_breaks_ctrl <- .piecewise(.getABC, dat2=dat2, xcols='x1',
                                time_breaks=time_breaks) %>% .signed_log
  abc_breaks <- .piecewise(.getABC, dat2=dat2, xcols=c('x1','x2'),
                           time_breaks=time_breaks) %>% .signed_log
  abc_overall <- .getABC(dat2, xcols=c('x1','x2')) %>% .signed_log

  #--- b) Trx Slope ----
  slope_breaks_trx <- (.piecewise(.get_slope, dat2=dat2,
                                  time_breaks=time_breaks,
                                  xcols = "x2",
                                  window_size=window_size,
                                  retmean=T) * 10) %>% cumsum
  slope_overall_trx <- .get_slope(dat2, xcols = "x2",
                                  window_size=window_size,
                                  retmean=T) * 10


  #--- c) Trx-Ctrl Delta Slope ----
  dslope_breaks <- (.piecewise(.getDeltaSlope, dat2=dat2,
                               time_breaks=time_breaks,
                               comp_metric='lfc',
                               window_size=window_size)*10) %>% cumsum
  dslope_overall <- .getDeltaSlope(datx=dat2, window_size=window_size,
                                   comp_metric='lfc', rolling_window = T) * 10

  #--- d) Trx Curvature ----
  rapid_curv <- .get_second_der(dat2, xcols='x2')
  #--- e) mRECIST features ----
  vc_full <- .getmRecistMetrics(dat_nonNorm)
  #--- f) Curve classification ----
  curve_class <- .classify_curve(obj=dat2, col='x2',
                                 nadir.time = x2mrecist$best.response.time, is.vc=TRUE)
  #--- g) nadir features ----
  baseline_nadir <- .getNadirMetrics(dat_nonNorm, vc_thresholds=vc_thresholds,
                                     curve.type=curve_class)
  #--- h) VC within thresholds ----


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

#---              validateData                      ----####
# levels(cut(0, breaks=c(-Inf, c(-70, -30, 30), Inf)))
# levels(cut(0, breaks=c(-Inf, -40, -20, 30, Inf)))
#' validateData
#'
#' @description Sanitizes the input dataset, replaces missing values, and adds a
#' classification response (`mrecist`) column derived from a truth dataset.
#'
#' @param dat A data frame
#' @param truthdf Optional data frame containing the ground-truth response
#'   information. If supplied, it must contain either a `UID` or `patient_id`
#'   column and a `Response` column. The response values are matched to
#'   `dat` using the row names of `dat`.
#' @param na.val A value used to replace `NA` values in `dat` after
#'   sanitization. Defaults to `NA`.
#' @param remove_na Logical indicating whether rows with missing values in the
#'   resulting `mrecist` column should be removed. Defaults to `FALSE`.
#' @param factor_levels A list defining the factor levels used during data
#'   sanitization. The default value, `"default"`, uses predefined cut points
#'   for `nadir_nadir_cuts` and `nadir_nadir_avg_cuts`.
#'
#' @returns A data frame containing the sanitized input data with an `mrecist`
#'   column containing the matched ground-truth response. If `truthdf` is
#'   `NULL`, `mrecist` is filled with `NA`. If `remove_na = TRUE`, rows with
#'   missing `mrecist` values are removed.
#'
#' @export
validateData <- function(dat, truthdf=NULL, na.val=NA, remove_na=FALSE,
                         factor_levels = "default"){
  if(factor_levels=='default'){
    factor_levels <- list('nadir_nadir_cuts'=levels(cut(0, breaks=c(-Inf, -70, -30, 30, Inf))),
                          'nadir_nadir_avg_cuts'=levels(cut(0, breaks=c(-Inf, -40, -20, 30, Inf))))#,
    # 'nadir_mrecist'=c('CR', 'PR', 'SD', 'PD', 'ND'))
  }
  # dat <- ext_data[,col_idx]
  # truthdf = datasets[[test_ds_i]]
  # remove_na = TRUE
  dat <- as.data.frame(.sanitizeData(dat, factor_levels=factor_levels))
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

  colnames(dat) <- make.names(colnames(dat))
  return(dat)
}

#---              internal                          ----####
## Aides to help set up for feature engineering
.split_mrecist <- function(df, ret='mrecist'){
  if(ret=='mrecist'){
    df$mrecist <- gsub("\\+|\\-", "", df$mrecist)
  } else {
    df$mrecist <- gsub("CR|PD|SD|PR|ND", "", df$mrecist) %>%
      gsub("\\+", "pos", .) %>%
      gsub("\\-", "neg", .)
  }
  return(df)
}

.signed_log <- function(x, signs=NULL, e=exp(1)) {
  if(is.null(signs)) signs <- sign(x)
  if(length(signs) != length(x)) signs <- sign(x)

  signs[is.na(signs) | abs(signs) != 1] <- 1
  # signs * log(abs(x), base = e)
  signs * (log1p(abs(x)) / log(e))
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
    dplyr::group_split(exp.type)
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

.sanitizeData <- function(dat, factor_levels=NULL){
  factor_cols <- names(factor_levels)
  numeric_cols <- setdiff(names(dat), factor_cols)
  dat_clean <- dat %>%
    dplyr::mutate(across(all_of(numeric_cols), as.numeric)) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.infinite(.x), NA, .x))) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.nan(.x), NA, .x))) %>%
    dplyr::mutate(across(all_of(numeric_cols), ~ifelse(is.na(.x), median(.x, na.rm = TRUE), .x))) #%>%
    # dplyr::mutate(nadir_mrecist = factor(nadir_mrecist, levels=c('CR', 'PD', 'PR', 'SD', 'ND')))
  # if(any(is.na(dat_clean$nadir_mrecist))) dat_clean$nadir_mrecist[is.na(dat_clean$nadir_mrecist)] <- 'SD'

  for(i in factor_cols){
    dat_clean[,i] <- factor(as.character(dat_clean[,i]), factor_levels[[i]])
  }


  encoded_factors <- model.matrix(
    as.formula(paste0("~ ", paste(factor_cols, collapse = " + "), " - 1")),
    data = dat_clean,
    contrasts.arg = setNames(
      lapply(factor_cols, function(x) contrasts(dat_clean[[x]], contrasts = FALSE)),
      factor_cols
    )
  )

  dat_clean <- cbind(dat_clean[, numeric_cols, drop=F],
                     encoded_factors) %>% as.matrix()
  # novariance_cols <- apply(dat_clean, 2, function(i) length(unique(i)) == 1)
  # if(any(novariance_cols)) dat_clean <- dat_clean[,-which(novariance_cols)]

  colnames(dat_clean) <- colnames(dat_clean) %>%
    ifelse(!grepl("^[a-zA-Z]", .), paste0("x_", .), .) %>%
    ifelse(!grepl("[a-zA-Z]$", .), paste0(., "_x"), .) %>%
    gsub("\\(|\\]", "", .) %>% gsub(",", "-to", .)
  return(dat_clean)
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

.classify_curve <- function(obj, col='x2', nadir.time=0, is.vc=TRUE,
                           zero_thresh    = -30,     # vc must go below this to count as a dip
                           rebound_thresh = 10,    # must rise this much post-nadir to not be noise
                           terminal_frac  = 0.85) {# nadir in last X% of timeline = terminal
  # Returns one of: "monotone_declining", "progressive", "biphasic"
  # Logic:
  #   - Find the global minimum (nadir)
  #   - If nadir is the terminal point → monotone_declining
  #   - Else if nadir never went below zero → progressive (rose without dipping)
  #   - Else → biphasic (dipped below zero then rebounded)
  # .classify_curve(dat2, 'x2', x2mrecist$best.response.time, is.vc=TRUE)

  classification <- NULL
  n <- nrow(obj)
  nadir_frac <- nadir.time / max(obj$time)
  nadir_idx <- ceiling(n * nadir_frac)
  if(nadir_idx==0) nadir_idx <- 1


  # Is the nadir effectively at the end?
  is_terminal_nadir <- nadir_frac >= terminal_frac

  # Is there meaningful rebound after the nadir?
  post_vc       <- obj[nadir_idx:n, col]
  rebound_delta <- max(post_vc, na.rm=T) - obj[nadir_idx, col]
  has_rebound   <- rebound_delta >= rebound_thresh


  # Did the curve dip below zero before rebounding?
  dipped_below_zero <- obj[nadir_idx,col] < zero_thresh

  if(is_terminal_nadir | !has_rebound){
    classification <- "monotone_declining"
  } else if (dipped_below_zero){
    classification <- "biphasic"
  } else {
    classification <- 'progressive'
  }
  res <- setNames(switch(classification,
                         monotone_declining = 0L,
                         progressive = 1L,
                         biphasic = 2L),
                  classification)
  return(res)
}
