ggPlotDrugCurve <- function(obj, dataset, sampleid, time_unified,
                            tbreaks=10, window_size=4, plot.type='vc', subtitle='',
                            thresholds=c(35, -50, -95)){
  # dataset <- train_ds_i
  # sampleid <- sample.id
  # obj <- dfps
  # tbreaks=10
  # window_size=4
  dat <- obj[[dataset]][[sampleid]]
  if(plot.type=='vc'){
    PLOT.COLS <- c('vc1', 'vc2')
    RM.COLS <- c('x1', 'x2')
    LBL <- 'Volume Change'
    MAX.VALS <- c(-250, 250)
  } else {
    PLOT.COLS <- c('x1', 'x2')
    RM.COLS <- c('vc1', 'vc2')
    LBL <- 'Volume'
    MAX.VALS <- c(0, 1000)
  }
  
  time_breaks <- .getTimepoints(dat, break.size=break.size, 
                                time_unified = time_unified)
  dat_nonNorm <- .getInterpolation(dat, time_unified)  %>%
    .fitSpline(., spar=0.3)
  dat_nonNorm$vc1 <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x1, return.detail = T)$volume.change
  dat_nonNorm$vc2 <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x2, return.detail = T)$volume.change
  
  
  dplyr::select(dat_nonNorm, 
                -c(all_of(RM.COLS))) %>%
    tidyr::pivot_longer(
      cols      = all_of(PLOT.COLS),
      names_to  = "group",
      values_to = "volume.change"
    ) %>%
    dplyr::mutate(group=gsub(PLOT.COLS[1], "control", group) %>%
                    gsub(PLOT.COLS[2], "treatment", .),
                  volume.change = pmin(pmax(volume.change, MAX.VALS[1]), MAX.VALS[2])) %>%
    ggplot(., aes(x = time, y = volume.change, color = group, fill = group, group = group)) +
    geom_line(linewidth = 0.8) +
    { 
      if (plot.type == "vc")
        list(
          geom_hline(yintercept = thresholds[1],  linetype = "dashed", color = "grey40", linewidth = 0.5),
          geom_hline(yintercept = thresholds[2], linetype = "dashed", color = "grey40", linewidth = 0.5),
          geom_hline(yintercept = thresholds[3], linetype = "dashed", color = "grey40", linewidth = 0.5)
        )
    } +
    scale_color_manual(name   = "binimetinib",
                       values = c("control" = "#E8474C", "treatment" = "#4A90C4")) +
    labs(title    = paste0(dataset, ": ", sampleid),
         subtitle = subtitle,
         x        = "Time",
         y        = LBL
    )  +
    ylim(MAX.VALS) +
    cowplot::theme_cowplot()
}