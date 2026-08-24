.forceXevaPlot <- function(dat2, xlim){
  X <- tidyr::pivot_longer(dat2, cols=c(x1, x2)) %>%
    as.data.frame %>%
    magrittr::set_colnames(., c('time', 'exp.type', 'mean')) %>%
    dplyr::mutate(exp.type=gsub("x1", "control", exp.type) %>%
                    gsub("x2", "treatment", .))
  Xeva:::.plotModelErrorBar(dfp=list("mean"=X))
}

ggPlotDrugCurve <- function(obj, dataset, sampleid, time_unified,
                            tbreaks=10, window_size=4,
                            plot.type='vc', subtitle='',
                            thresholds=c(35, -50, -95),
                            exp.type=c('treatment', 'control'), alpha=1,
                            facet_var=NULL, metadata=NULL,
                            facet_col = NULL, facet_row = 1,
                            strip.position='top'){
  # dataset <- train_ds_i
  # sampleid <- sample.id
  # obj <- dfps
  # tbreaks=10
  # window_size=4
  dat_nonNorm <- lapply(seq_along(dataset), function(idx){
    dat <- obj[[dataset[idx]]][[sampleid[idx]]]
    dat_nonNorm <- .getInterpolation(dat, time_unified)  %>%
      .fitSpline(., spar=0.3)
    dat_nonNorm$vc1 <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x1, return.detail = T)$volume.change
    dat_nonNorm$vc2 <- Xeva::mRECIST(time=dat_nonNorm$time, volume = dat_nonNorm$x2, return.detail = T)$volume.change
    dat_nonNorm$index <- idx
    if(!is.null(facet_var)) dat_nonNorm$facet <- facet_var[idx]
    if(!is.null(metadata)) dat_nonNorm <- cbind(dat_nonNorm, metadata[idx,])
    return(dat_nonNorm)
  }) %>% do.call(rbind, .)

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

  p <- dplyr::select(dat_nonNorm,
                -c(all_of(RM.COLS))) %>%
    tidyr::pivot_longer(
      cols      = all_of(PLOT.COLS),
      names_to  = "group",
      values_to = "volume.change"
    ) %>%
    dplyr::mutate(group=gsub(PLOT.COLS[1], "control", group) %>%
                    gsub(PLOT.COLS[2], "treatment", .),
                  volume.change = pmin(pmax(volume.change, MAX.VALS[1]), MAX.VALS[2])) %>%
    ggplot(., aes(x = time, y = volume.change, color = group, fill = group, group = interaction(group, index))) +
    geom_line(linewidth = 0.8, alpha = alpha) +
    {
      if (plot.type == "vc")
        list(
          geom_hline(yintercept = thresholds[1],  linetype = "dashed", color = "grey40", linewidth = 0.5),
          geom_hline(yintercept = thresholds[2], linetype = "dashed", color = "grey40", linewidth = 0.5),
          geom_hline(yintercept = thresholds[3], linetype = "dashed", color = "grey40", linewidth = 0.5)
        )
    } +
    scale_color_manual(name = "", values = c("control" = "#E8474C", "treatment" = "#4A90C4")) +
    labs(title    = paste0(dataset, ": ", sampleid),
         subtitle = subtitle,
         x        = "Time",
         y        = LBL
    )  +
    ylim(MAX.VALS) +
    cowplot::theme_cowplot()

  if(!is.null(facet_var)){
    # p <- p + facet_wrap(~facet, labeller = as_labeller(setNames(as.character(unique(facet_var)), unique(facet_var))))
    # simpler alternative if you don't need a custom labeller:
    p <- p + facet_wrap(~ facet,, nrow = facet_row, ncol=facet_col,
                        strip.position=strip.position, drop = FALSE)
  }
  return(p)
}

.getNgg <- function(full_preds, order_by, dfps=NULL,
                    plot=FALSE, n=1, alpha=1,
                    facet_var=NULL, metadata=NULL){
  if(is.na(n)){
    i <- full_preds
  } else {
    i <- slice_max(full_preds, order_by=!!rlang::sym(order_by), n=n) %>%
      head(n)
  }

  if(plot){
    i <- ggPlotDrugCurve(obj = dfps,
                         dataset = i$dataset,
                         sampleid = i$samples,
                         time_unified = time_unified,
                         plot.type = 'vc',
                         subtitle = gsub(".pred_", "", order_by),
                         thresholds=c(30, -30, -70),
                         alpha=alpha,
                         facet_var = facet_var,
                         metadata=metadata)
  }
  return(i)
}

.histogramPredProb <- function(df, verbose=T){
  df2 <- df %>%
    dplyr::mutate(dataset = dplyr::recode(dataset,
                                          "balanced" = "PDXE_Balanced",
                                          "paclitaxel_byl719" = "PDXE_Validation")) %>%
    rowwise() %>%
    dplyr::mutate(pred_prob = max(c_across(all_of(grep(".pred_", colnames(.), value=T)))))

  if(verbose){
    message(round(mean(df2$pred_prob), 3), " +/- ", round(sd(df2$pred_prob), 3))
  }

  df2 %>%
    ggplot(., aes(x = pred_prob, fill=dataset, col=dataset)) +
    facet_wrap(~ factor,, nrow=1, drop=F) +
    geom_histogram(binwidth = 0.05, alpha = 0.85) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(xlim = c(0, 1)) +
    scale_x_continuous(breaks = c(0, 0.5, 1),
                       labels = c(0, 0.5, 1)) +
    scale_fill_manual(values = c("PDXE_Balanced" = "#fc8d62", "PDXE_Validation" = "grey30")) +
    scale_color_manual(values = c("PDXE_Balanced" = "#fc8d62", "PDXE_Validation" = "grey30")) +
    labs(x = "Probability",
         y = "Frequency") +
    theme_classic(base_size = 12, base_family = "sans") +
    theme(legend.position = "top",
          panel.spacing = unit(0, "pt"))
}


.plotAggregateShapWaterfall <- function(shp, remove_category=NULL,
                                           order_by='CR', max_n = 13){
  p <- shapviz::sv_waterfall(shp, show_annotation=T)
  data <- lapply(p, function(i) i$data) %>%
    setNames(., names(shp))
  if(!is.null(remove_category)){
    data <- data[-grep(remove_category, outcome_levels)]
  }

  dat <- map(data, ~ tibble::rownames_to_column(.x, 'feature')) %>%
    imap_dfr(., ~ dplyr::mutate(.x, name = .y))
  cr_order <- data[[order_by]]$label[order(data[[order_by]]$i)]
  all_order <- c(setdiff(unique(dat$label), cr_order),
                 cr_order)
  .cleanse <- function(x){ gsub("^nadir_", "", x) %>% gsub("_x", "", .) %>% gsub(" =.*", "", .)}

  dat$label <- factor(.cleanse(as.character(dat$label)),
                      levels = .cleanse(all_order[(length(all_order)-max_n):length(all_order)]))
  dat <- dat[-which(is.na(dat$label)),]


  # Plot the aggregated waterfall
  height <- grid::unit(1/(1 + 2 * nrow(p[[1]]$data)), "npc")
  contrast = TRUE
  fill_colors = c("#f7d13d", "#a52c60")
  format_shap = getOption("shapviz.format_shap")


  ggplot2::ggplot(dat, aes(xmin = from, xmax = to, y = label,
                           fill = factor(to < from, levels = c(FALSE, TRUE)))) +
    facet_grid(~name) +
    gggenes::geom_gene_arrow(show.legend = FALSE,
                             arrowhead_width = grid::unit(2, "mm"),
                             arrowhead_height = height,
                             arrow_body_height = height) +
    ggfittext::geom_fit_text(ggplot2::aes(label = paste0(ifelse(S > 0, "+", ""), format_shap(S))),
                             show.legend = FALSE, contrast = contrast) +
    geom_vline(xintercept = 0, linetype = 'dashed', col='grey') +
    ggplot2::scale_fill_manual(values = fill_colors, drop = FALSE) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.border = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   axis.line.x = ggplot2::element_line(),
                   axis.ticks.y = ggplot2::element_blank()) +
    ggplot2::labs(y = NULL, x = "Prediction")

}
