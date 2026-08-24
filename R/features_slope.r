#---              internal                   ----####
## Slope dynamics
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

.getDeltaSlope <- function(datx, window_size=3, comp_metric='lfc',
                           rolling_window=T, retval='mean_slopediff',
                           epsilon=1e-8){
  # datx <- dat2
  slopes <- .get_slope(datx, xcols=c('x1', 'x2'), rolling_window=rolling_window,
                       window_size=window_size)

  complete.idx <- which(rowSums(is.na(datx)) == 0)
  if(class(slopes)[1]=='numeric') slopes <- magrittr::set_colnames(as.data.frame(t(slopes)), c('x1', 'x2'))

  .fc <- function(n, d, e){
    (n + e) / (d + e)
  }

  if (length(complete.idx)<=1){
    res <- c("mean_slopediff"=NA,
             "sd_slopediff"=NA,
             "median_slopediff"=NA)
  } else {
    slope_diff <- if(comp_metric=='diff'){
      apply(slopes, 1, diff)
    } else if(comp_metric=='fc') {
      apply(slopes, 1, function(i) .fc(i['x2'], i['x1'], epsilon))
    } else if(comp_metric=='lfc'){
       apply(slopes, 1, function(i) {
         fc <- .fc(i['x2'], i['x1'], epsilon)
         sign(fc) * log(abs(fc) + 1)
        })
    }
    res <- c("mean_slopediff"=mean(slope_diff, na.rm=T),
             "sd_slopediff"=sd(slope_diff, na.rm=T),
             "median_slopediff"=median(slope_diff, na.rm=T))
  }

  return(res[retval])
}

.slope <- function(daty, xi){
  # 'data' is a data frame for the current window
  if(all(is.na(daty[,xi]))){
    m <- NA
  } else {
    model_x <- lm(as.formula(paste0(xi, " ~ time")), data = as.data.frame(daty))
    m <- round(coef(model_x)["time"],4)
  }
  return(m)
}

.get_slope <- function(daty, xcols, rolling_window=TRUE,
                       window_size=3, retmean=F) {
  # daty=datx
  if(rolling_window){
    slopes <- sapply(xcols, function(xi){
      slope_x <- zoo::rollapply(daty,
                                width = window_size,
                                FUN = .slope, by.column = FALSE,
                                align = "right", xi=xi)
      slope_x
    })
  } else {
    slopes <- sapply(xcols, function(xi){
      slope_x <- .slope(daty, xi=xi)
      slope_x
    })
  }
  if(retmean) slopes <- mean(slopes, na.rm=T)
  return(slopes)
}

.get_second_der <- function(datx, xcols='x2', run_n=2){
  # datx <- dat2
  # require(pracma)
  if(sum(!is.na(datx[,xcols])) > 4){
    second_derivative <- diff(diff(datx[,xcols]))
    secder_stand <- scale(second_derivative)
    val <- min(2, quantile(abs(secder_stand), 0.95, na.rm=T))
    idx <- which(abs(secder_stand) >= val)


    # Split into continuous run segments
    # idx <- c(4,5,6,8, 9,15,16) => c(4,5,6,8, 9) & c(15,16)
    segment_breaks <- which(diff(idx) > run_n) + 1
    segments_list <- split(idx, cumsum(seq_along(idx) %in% segment_breaks))
    segment_idx <- sapply(segments_list, function(i) ceiling(median(i)))
    rapid_secder <- secder_stand[segment_idx]


    growth_idx <- rapid_secder>0
    growth_cnts <- as.vector(table(factor(growth_idx, levels=c(TRUE, FALSE))))
    res <- setNames(growth_cnts, c('rapid_growth_n', 'rapid_shrink_n'))

    max_growth_idx <- which(growth_idx & which.max(rapid_secder))[1]
    max_shrink_idx <- which(!growth_idx & which.max(-1*rapid_secder))[1]

    res <- c(res,
             c('max_growth'=rapid_secder[ifelse(length(max_growth_idx)==0, NA,max_growth_idx)],
               'max_shrink'=rapid_secder[ifelse(length(max_shrink_idx)==0, NA,max_shrink_idx)]))
  } else {
    res <- setNames(c(0, 0, 0, 0),
                    c('rapid_growth_n', 'rapid_shrink_n',
                      'max_growth', 'max_shrink'))
  }
  # times <- datx$time[segment_idx-1]
  # rapid_times <- setNames(ifelse(growth_idx, 1, -1) * times, rep('rapid_times', length(times)))

  return(res)
}
