#---              ggPlotDrugCurve            ----####
#' ggPlotDrugCurve
#'
#' @description Generates a longitudinal plot of tumor volume or tumor volume change for
#' one or more PDX samples akin to Xeva's plotter. Tumor measurements are interpolated onto a common
#' time grid, spline-smoothed, and converted to mRECIST volume-change values
#' when plotting volume change.
#'
#' Control and treatment trajectories are shown separately and samples can
#' optionally be faceted according to a supplied grouping variable.
#'
#' @param obj A nested list containing longitudinal tumor data. Data for each
#'   sample are accessed using `obj[[dataset]][[sampleid]]`.
#' @param dataset Character vector identifying the dataset(s) containing the
#'   samples to plot.
#' @param sampleid Character vector identifying the sample(s) to plot. Must
#'   correspond to the elements of `dataset`.
#' @param time_unified Numeric vector specifying the common time points onto
#'   which tumor measurements are interpolated.
#' @param plot.type Character string specifying what to plot. `"vc"` plots
#'   tumor volume change relative to baseline, while other values plot raw
#'   tumor volume.
#' @param subtitle Optional character string used as the plot subtitle.
#' @param thresholds Numeric vector of volume-change thresholds to display as
#'   horizontal dashed lines when `plot.type = "vc"`. Defaults to
#'   `c(35, -50, -95)`.
#' @param alpha Numeric transparency value passed to the curve layers.
#' @param facet_var Optional vector defining a grouping variable used to facet
#'   the plot.
#' @param metadata Optional data frame containing additional metadata to append
#'   to the interpolated data before plotting.
#' @param facet_col Optional number of columns for the facet layout.
#' @param facet_row Number of rows for the facet layout. Defaults to `1`.
#' @param strip.position Position of the facet strip labels. Passed to
#'   [ggplot2::facet_wrap()].
#'
#' @return A ggplot object containing the tumor response curves.
#'
#' @export
#'
#' @examples
#' # Plot tumor volume-change curves for selected samples
#' \dontrun{
#' p <- ggPlotDrugCurve(
#'   obj = example_dfps,
#'   dataset = "training",
#'   sampleid = "sample1",
#'   time_unified = seq(0, 60, by = 5)
#' )
#'
#' print(p)
#' }
ggPlotDrugCurve <- function(obj, dataset, sampleid, time_unified,
                            plot.type='vc', subtitle='',
                            thresholds=c(35, -50, -95), alpha=1,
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

#---              getNgg                     ----####
#' getNgg
#'
#' @description Selects samples with the highest values of a specified prediction metric
#' and optionally generates longitudinal tumor response plots for the
#' selected samples.
#'
#' @param full_preds A data frame containing model predictions and associated
#'   sample and dataset identifiers.
#' @param order_by Character string specifying the column in `full_preds` by
#'   which samples should be ranked.
#' @param dfps Optional nested list containing the longitudinal tumor data
#'   required for plotting. Required when `plot = TRUE`.
#' @param plot Logical indicating whether to generate a tumor response plot
#'   for the selected samples. Defaults to `FALSE`.
#' @param n Number of samples to select. If `NA`, all samples are returned.
#' @param tailn Tail n of selected samples. If `NA`, all samples from `n` are returned
#' @param alpha Numeric transparency value passed to the plotting function.
#' @param facet_var Optional vector defining a grouping variable for plot
#'   faceting.
#'
#' @param metadata Optional data frame containing metadata to include in the
#'   plot.
#'
#' @return A data frame containing the selected predictions when `plot = FALSE`,
#'   or a ggplot object when `plot = TRUE`.
#'
#' @export
getNgg <- function(full_preds, order_by, dfps=NULL,
                    plot=FALSE, n=1, alpha=1, tailn=NA,
                    facet_var=NULL, metadata=NULL){
  if(is.na(n)){
    i <- full_preds
  } else {
    i <- dplyr::slice_max(full_preds, order_by=!!rlang::sym(order_by), n=n) %>%
      head(n)
  }
  if(!is.na(tailn)){
    i <- i %>% tail(tailn)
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

#---              histogramPredProb          ----####
#' histogramPredProb
#'
#' @description Calculates the maximum predicted class probability for each sample and
#' displays its distribution as a histogram. Dataset names are converted to
#' human-readable labels for plotting.
#'
#' @param df A data frame containing model prediction probabilities. Columns
#'   beginning with `.pred_` are interpreted as predicted class probabilities.
#'   A `dataset` column is required.
#' @param verbose Logical indicating whether to print the mean and standard
#'   deviation of the maximum prediction probability. Defaults to `TRUE`.
#'
#' @return A ggplot object containing a histogram of maximum prediction
#'   probabilities by dataset.
#'
#' @export
#'
#' @examples
#' # Plot prediction probability distributions
#' \dontrun{
#' p <- histogramPredProb(predictions)
#' print(p)
#' }
histogramPredProb <- function(df, verbose=T){
  df2 <- df %>%
    dplyr::mutate(dataset = dplyr::recode(dataset,
                                          "balanced" = "PDXE_Balanced",
                                          "paclitaxel_byl719" = "PDXE_Validation")) %>%
    rowwise() %>%
    dplyr::mutate(pred_prob = max(dplyr::c_across(all_of(grep(".pred_", colnames(.), value=T)))))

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

#---              plotAggregateShapWaterfall ----####
#' plotAggregateShapWaterfall
#'
#' Generates a faceted waterfall plot showing the contribution of individual
#' features to model predictions across multiple outcomes. SHAP values are
#' extracted using [shapviz::sv_waterfall()] and displayed with feature labels
#' and SHAP contribution values.
#'
#' @param shp A `shapviz` object containing SHAP values for one or more
#'   prediction outcomes.
#' @param remove_category Optional character string identifying a feature
#'   category to remove from the plot.
#' @param order_by Character string specifying the outcome whose feature
#'   ordering should be used as the reference ordering. Defaults to `"CR"`.
#' @param max_n Maximum number of features to display. Defaults to `13`.
#'
#' @return A ggplot object containing the aggregated SHAP waterfall plot,
#'   with separate facets for each prediction outcome.
#'
#' @export
#'
#' @examples
#' # Plot aggregated SHAP feature contributions
#' \dontrun{
#' p <- plotAggregateShapWaterfall(
#'   shp = shap_values,
#'   order_by = "CR",
#'   max_n = 13
#' )
#' print(p)
#' }
plotAggregateShapWaterfall <- function(shp, remove_category=NULL,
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
