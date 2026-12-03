V <- V_cal
full_preds <- V$rf$full_preds

#-----------------------------------------####
#--- Fig. 1) Overview   ----------------- ####

.strip <- function(x) sub("\\.m[0-9]*$", "", as.character(x))
.parse_ids <- function(ids, cohort) {
  ids <- .strip(ids)
  if (cohort == "mcgill") {
    data.frame(id = ids, patient = sub("\\..*", "", ids), drug = sub("^.*\\.", "", ids))
  } else {
    data.frame(id = ids,
               patient = sub("^.*?\\.(X-[0-9]*)", "\\1", ids),
               drug    = sub("^(.*)\\.X[-0-9]*$", "\\1", ids))
  }
}

#---    1.a) Datasets                     ----
mis <- Xeva::modelInfo(xeva)
tissue_map <- setNames(mis$tissue.name, paste(mis$drug, mis$patient.id))
sim_lab <- setNames(as.character(nd_df$Response), .strip(nd_df$UID))     # simulated id -> ND / PD

# one row per post-QC curve: patient, drug, tissue, response, acqres, source
.pdxe_panel <- function(ds_i) {
  ids <- .strip(names(dfps[[ds_i]]))
  ann <- datasets[[ds_i]]; ann$id <- .strip(ann$UID)
  is_sim <- ids %in% names(sim_lab)
  p <- .parse_ids(ids, "pdxe")
  raw <- as.character(ann$Response[match(ids, ann$id)])
  raw[is_sim] <- sim_lab[ids[is_sim]]
  data.frame(id = ids, patient = p$patient, drug = p$drug,
             tissue   = unname(tissue_map[paste(p$drug, p$patient)]),
             response = gsub("[-+]", "", raw),
             acqres   = ifelse(grepl("[-+]", raw) & !is_sim, sub(".*?([-+]).*", "\\1", raw), NA),
             source   = ifelse(is_sim, "simulated", "real"),
             stringsAsFactors = FALSE)
}

# McGill: Sensitive / Resistant from the best average response of the treated arm (as before)
.mcgill_panel <- function(ds_i) {
  # BestAvgResponse = minimum of the average of dVt from t = 0 to t, for t >= 14 days
  bars <- sapply(dfps[[ds_i]], function(dfpred) {
    dftreat <- split(dfpred, f = dfpred$exp.type)$treatment
    vc <- Xeva:::.tumorVolumeChange(dftreat$mean)
    avg_resp <- Xeva:::.avgResponse(vc)
    Xeva:::.getBestResponse(dftreat$time, avg_resp, min.time = 14)$value
  })
  ids <- .strip(names(bars))
  p <- .parse_ids(ids, "mcgill")
  data.frame(id = ids, patient = p$patient, drug = p$drug, tissue = "Breast",
             response = ifelse(bars > 0, "Resistant", "Sensitive"), acqres = NA,
             source = "real", stringsAsFactors = FALSE)
}

panels <- list(PDXE_Balanced   = .pdxe_panel(train_ds_i),
               PDXE_Validation = .pdxe_panel(test_ds_i),
               PDX_McGill      = .mcgill_panel(predict_ds_i))

# ---- check against cohort_tables.csv ("2 curves passing QC") -----------------
ct_f <- file.path(outdir, "cohort_tables.csv")
if (file.exists(ct_f)) {
  ct <- read.csv(ct_f, stringsAsFactors = FALSE)
  for (co in names(panels)) {
    d <- panels[[co]]; d <- d[d$source == "real", ]
    r <- ct[ct$cohort == co & grepl("^2 ", ct$stage), ]
    mine <- c(curves = nrow(d), patients = length(unique(d$patient)), drugs = length(unique(d$drug)),
              tissues = length(unique(d$tissue)))
    if (nrow(r) != 1) { warning(co, ": no unique 'curves passing QC' row in cohort_tables.csv"); next }
    ref <- unlist(r[1, names(mine)])
    bad <- names(mine)[!is.na(ref) & mine != ref]
    if (length(bad)) warning(co, ": Fig. 1 differs from cohort_tables.csv in ", paste(bad, collapse = ", "),
                             " (figure ", paste(mine[bad], collapse = "/"), " vs table ",
                             paste(ref[bad], collapse = "/"), ")")
    else message(co, ": Fig. 1 matches cohort_tables.csv (", paste(names(mine), mine, collapse = ", "), ")")
  }
} else warning("cohort_tables.csv not found in outdir: run 06e_cohort_tables.r first to enable the check")

# ---- one stacked panel pair per cohort ----------------------------------------
ggs_stats <- lapply(names(panels) %>% setNames(., .), function(ds_id) {
  df <- panels[[ds_id]]
  real <- df[df$source == "real", ]

  cnt_a_df <- data.frame(category = c("patient", "drug", "tissue"),
                         n = c(length(unique(real$patient)), length(unique(real$drug)),
                               length(unique(real$tissue)))) %>%
    mutate(category = factor(category, levels = category[order(n)]))

  p_a <- ggplot(cnt_a_df, aes(x = n, y = category)) +
    geom_col(fill = "steelblue", show.legend = FALSE) +
    geom_text(aes(label = n), hjust = -0.15, size = 3.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = NULL, title = ds_id) +
    cowplot::theme_cowplot()

  lv <- rev(c("PD", "SD", "PR", "CR", "ND", "+", "-", "Sensitive", "Resistant"))
  cnt_b_df <- bind_rows(
    df   %>% count(category = response, source) %>% mutate(variable = "response"),
    real %>% count(category = acqres,   source) %>% mutate(variable = "acqres")) %>%
    filter(!is.na(category)) %>%
    mutate(category = factor(category, levels = lv),
           fillv = ifelse(variable == "acqres", "acqres",
                          ifelse(source == "simulated", "response (simulated)", "response (real)")))
  tot <- cnt_b_df %>% group_by(category, variable) %>% summarise(n = sum(n), .groups = "drop")

  p_b <- ggplot(cnt_b_df, aes(x = n, y = category, fill = fillv)) +
    geom_col(position = position_dodge2(preserve = "single"), show.legend = FALSE) +
    scale_fill_manual(values = c("response (real)" = "#fc8d62", "response (simulated)" = "#fdd5c2",
                                 "acqres" = "#66c2a5")) +
    geom_text(aes(label = n), position = position_dodge2(width = 0.9, preserve = "single"),
              hjust = -0.15, size = 3.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Count", y = NULL, title = NULL) +
    cowplot::theme_cowplot()

  p_a / p_b + plot_layout(heights = c(1, 2))
})

cp_stats <- cowplot::plot_grid(plotlist = ggs_stats, ncol = 3, labels = c("B", "C", "D"))


#---    1.b) Example DR-curves            ----
acqres_model <- readRDS(acqres_f)
# acqres_model <- .train_acquired_resistance(train_data)
dat <- train_data
acqres_pred <- predict(acqres_model, dat, type='prob') %>%
  dplyr::mutate("samples"=rownames(dat),
                'dataset'='balanced')
break.size = 10
ggs <- lapply(c('CR', 'PR', 'SD', 'PD', 'ND'), function(order_by){
  getNgg(full_preds, order_by = paste0('.pred_', order_by),
         dfps=dfps, plot=T) +
    theme(legend.position = "none", title = element_blank())
})
ggs[[5]] <- getNgg(full_preds, order_by = paste0('.pred_', 'ND'),
       dfps=dfps, plot=T, n=3, tailn=1) +
  theme(legend.position = "none", title = element_blank())
ggs[[6]] <- getNgg(acqres_pred, order_by='.pred_pos',
                   dfps = dfps, plot=T,
                   n=1) +
  labs(subtitle = "Regrowth") +
  theme(legend.position = "none", title = element_blank())
ggs[[1]] <- ggs[[1]] +
  labs(y="Volume Change", x="") +
  theme(axis.title = element_text(size=13))
ggs[[3]] <- ggs[[3]] +
  labs(x='Time', y="") +
  theme(axis.title = element_text(size=13)) +
  theme(legend.position = "bottom")

cp_curves <- cowplot::plot_grid(plotlist=ggs, nrow=1,
                                labels = c("E", rep("", 5)), align='hv')
pdf(file.path(outdir, "figure1_dataset_curves.pdf"), width = 10, height = 5.5)
cowplot::plot_grid(cp_stats, cp_curves, nrow=2, rel_heights = c(1.2, 1))
dev.off()

#-----------------------------------------####
#--- Supp. Fig. 1) Treatment-Control Arm  ----
data_grps2 <- list("balanced"=rbind(data_grps[[1]], data_grps[[2]]),
                   "paclitaxel_byl719"=data_grps[[3]])
method='rf'
full_preds <- V[[method]]$full_preds
preds_spl <- split(full_preds, f=full_preds$prediction)
x_df <- preds_spl$ND %>% dplyr::filter(dataset != 'balanced')
x_df <- dplyr::arrange(full_preds, desc(.pred_ND)) %>%
  dplyr::mutate(xeva = as.character(xeva)) %>%
  dplyr::filter(reported != "ND") %>%
  dplyr::filter(.pred_ND >= 0.2) %>%
  dplyr::group_by(prediction) %>%
  dplyr::slice_head(n = 3) %>%
  dplyr::ungroup() %>%
  dplyr::group_split(prediction)

names(x_df) <- sapply(x_df, function(i) i$prediction[1])

# p_df <- preds_spl[['CR']]
# idx_matrix <- matrix(sample(seq_len(nrow(p_df))), ncol=2)
# dfps_simulated <- apply(idx_matrix, 1, function(idx_i){
#   .getTrx <- function(dfps, row, set_to_ctrl=FALSE){
#     res <- dfps[[p_df[row,'dataset']]][[p_df[row,'samples']]] %>%
#       dplyr::filter(exp.type=='treatment')
#     if(set_to_ctrl){
#       res <- dplyr::mutate(res, exp.type='control')
#     }
#     return(res)
#   }
#   rbind(.getTrx(dfps, idx_i[1]),
#         .getTrx(dfps, idx_i[2], TRUE)) %>%
#     dplyr::mutate(drug.name = 'Simulated')
# })
# names(dfps_simulated) <- seq_along(dfps_simulated)
#
# feature_simulated <- pblapply(dfps_simulated, function(dfp_i){
#   getPDXaiMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
#               vc_thresholds=c(-70, -30, 30))
# }) %>% setNames(., names(dfps))
# feature_simulated <- do.call(cbind, feature_simulated)
# feature <- .validateData(as.data.frame(t(feature_simulated)), remove_na = FALSE)
#
# acqres_model <- readRDS(acqres_f)
# feature <- .predict_acquired_resistance(data=feature, model=acqres_model)
#
# get_confusion_matrix(V$rf$model, feature, method='rf')
# ggPlotDrugCurve(list("sim"=dfps_simulated), dataset='sim', sampleid = '1', time_unified)


#
# X <- hardhat::forge(data_grps2[[row['dataset']]][row['samples'],,drop=F],
#                     blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
# model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
# shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X))
# names(shp) <- inv_class_map[names(shp)]
# shap_p <- .plotAggregateShapWaterfall(shp, order_by='PD', max_n=13)
# shap_p

build_prob_plot <- function(row, show_ylab=FALSE){
  probs <- as.data.frame(t(row)) %>%
    dplyr::select(starts_with(".pred_")) %>%
    tidyr::pivot_longer(everything(), names_to = "class", values_to = "prob") %>%
    dplyr::mutate(class = factor(gsub("^\\.pred_", "", class),
                                 levels=c('CR','PR', 'SD', 'PD', 'ND')),
                  prob = as.numeric(prob))

  p <- ggplot2::ggplot(probs, aes(x = class, y = prob, fill=class)) +
    geom_bar(stat = "identity", width = 0.8) +
    scale_fill_manual(values = c("CR" = "#1F4E79", "PR" = "#5B9BD5",
                                 "SD" = "#F4A6A6", "PD" = "#C00000", "ND" = "#7F7F7F")) +
    # geom_text(aes(label = round(prob, 1)), vjust = -0.4,size = 3) +
    scale_y_continuous(labels = c(0, 0.5, 1), breaks=c(0, 0.5, 1),
                       limits = c(0, 1.05), expand = c(0, 0)) +
    labs(x = NULL, y = "Probability") +
    cowplot::theme_cowplot() +
    theme(legend.position = 'none')
  # axis.text.y = element_blank(),
  # axis.ticks.y = element_blank(),
  if(show_ylab){
    p <- p + labs(y = "Probability")
  } else {
    p <- p + theme(axis.title.y = element_blank())
  }
  p


}
build_label_strip <- function(row){
  lab <- sprintf("P:%s | R:%s | X:%s",
                 row['prediction'], row['reported'], row['xeva'])
  ggdraw() +
    draw_label(lab, size = 9, fontface = "bold")
}
build_curve_plot <- function(row, dfps, time_unified, show_ylab=FALSE){
  p <- ggPlotDrugCurve(dfps, dataset = row['dataset'],
                       sampleid = row['samples'], time_unified)
  p <- p +
    labs(title = NULL, x = NULL, y = NULL) +
    theme(
      plot.title = element_blank(),
      axis.title.x = element_blank(),
      legend.position = "none"
    )
  if(show_ylab){
    p <- p + labs(y = "Volume Change")
  } else {
    p <- p + labs(y = NULL) + theme(axis.title.y = element_blank())
  }
  p
}
build_group_grid <- function(df_group, dfps, time_unified, show_ylab=TRUE){
  n <- nrow(df_group)
  ggs <- lapply(seq_len(n), function(rowidx){
    row <- unlist(df_group[rowidx, ])
    cowplot::plot_grid(
      build_prob_plot(row, show_ylab = (rowidx == 1 & show_ylab)),
      build_label_strip(row),
      build_curve_plot(row, dfps, time_unified, show_ylab = (rowidx == 1 & show_ylab)),
      ncol = 1, align = 'v',
      rel_heights = c(0.35, 0.08, 0.57)
    )
  })
  cowplot::plot_grid(plotlist = ggs, nrow = 1)
}

group_order <- setNames(c("ND", "PD", "PR", "SD"), LETTERS[1:4])
group_grids <- lapply(seq_along(group_order), function(gidx){
  g <- group_order[gidx]
  lab <- names(group_order)[gidx]
  show_ylab <- !(gidx %in% c(2, 4))
  build_group_grid(x_df[[g]], dfps, time_unified,
                   show_ylab=show_ylab) + labs(tag=lab)
})

gg <- cowplot::plot_grid(plotlist = group_grids,
                         ncol = 2,
                         rel_widths = c(2,3,2,3),
                         label_size = 14)

x_lab <- ggdraw() + draw_label("Time", size = 14)
legend_source <- ggPlotDrugCurve(dfps, dataset = x_df[[1]]$dataset[1],
                                 sampleid = x_df[[1]]$samples[1], time_unified) +
  theme(legend.position = "bottom")
shared_legend <- cowplot::get_legend(legend_source)


gg_final <- plot_grid(gg, x_lab, shared_legend,  ncol = 1, rel_heights = c(1, 0.05, 0.05))
pdf(file.path(outdir, "Sfigure1_NC_classification.pdf"), height = 8, width = 10)
gg_final
dev.off()


#--- Supp. Fig. X) Unused - Feature distributions  ####
time_unified <- seq(0, 60, by=2)
dataset <- 'balanced'
control_name <- 'untreated'
min_timepoints <- 2

# Extract Drug-sample UIDs
if("UID" %in% colnames(datasets[[dataset]])) {
  uids <- datasets[[dataset]]$UID
} else {
  uids <- datasets[[dataset]]$patient_id
}

# Get the Drug-response curve data for the dataset from Xeva
dfps <- apply(datasets[[dataset]], 1, function(ds_row_i){
  Xeva::getExperiment(object=xeva,
                      patient.id=ds_row_i['patient_id'],
                      drug=ds_row_i['drug'],
                      control.name=control_name)$batch
}) %>%
  setNames(., uids)
idx <- sapply(dfps, function(dfp_i){
  # Ensure treatment and control; Ensure > 2 timepoints
  (length(unique(dfp_i$exp.type))  == 2 &
     all(table(dfp_i$exp.type) > min_timepoints))
}) %>% which
dfps <- dfps[idx]


feature_mat <- pblapply(dfps, function(dfp_i){
  getPDXaiMetrics(dat=dfp_i, break.size=10, time_unified=time_unified, window_size=4)
}) %>% setNames(., names(dfps))
feature_mat <- do.call(cbind, feature_mat)


feature_melt <- reshape2::melt(feature_mat) %>%
  magrittr::set_colnames(., c("Feature", "UID", "value"))
patterns <- c('^abc', '^trxauc', '^slope', '^fcslope', '^2ndder', '^vc', '^nadir') %>%
  setNames(., gsub("\\^", "", .))

# Build one ridgeline panel per feature group
plots <- lapply(names(patterns), function(group_name) {
  print(group_name)
  pattern_i <- patterns[group_name]
  df <- feature_melt %>%
    dplyr::filter(grepl(pattern_i, Feature)) %>%
    dplyr::mutate(value = as.numeric(value))

  # Scale values within each feature to z-scores so all ridges
  # share one x-axis — key to compactness
  df2 <- df %>%
    dplyr::group_by(Feature) %>%
    dplyr::mutate(value_scaled = (value - mean(value, na.rm=TRUE)) /
                    sd(value, na.rm=TRUE)) %>%
    dplyr::ungroup()


  # ggplot2::ggplot(df, aes(x = value_scaled, y = Feature, fill = after_stat(x))) +
  # x <- names(which(table(df$Feature) > 0))[10]
  # dplyr::filter(df, Feature == x) %>%
  if(any(is.infinite(df$value))) df$value[which(is.infinite(df$value))] <- NA
  ggplot2::ggplot(df, aes(x = value, y = Feature, fill = after_stat(x))) +
    ggridges::geom_density_ridges_gradient(
      scale = 1.5,          # overlap between ridges; increase for more compact
      rel_min_height = 0.01 # trims tiny tails
    ) +
    scale_fill_viridis_c(option = "mako", direction = -1) +
    labs(title = group_name,
         x = "Score",
         y = NULL) +
    cowplot::theme_cowplot() +
    ggridges::theme_ridges(font_size = 9) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 10),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 7))
})

# Combine all panels into one figure
pdf(file.path(outdir, "SFig1.features_ridgeline.pdf"), width = 8.5, height = 11) # US Letter
cowplot::plot_grid(
  plotlist = plots,
  ncol = 2,       # 2 columns of groups fits well on a page
  align = "hv"
)
dev.off()



#-----------------------------------------####
#--- Fig. 2) Performance metrics -------- ####
## Replaces the old Fig. 2 section of 07_generate_figures.r.
## Reads the corrected scores from 12_performance.r (source it first):
##   perf_ci  : per method x dataset x metric, with 95% stratified-bootstrap CIs
##   support  : per-class reference counts (and exact recall CIs)
##   nd       : ND detection (sensitivity / specificity with exact CIs)
## All methods, including PDX-mRECIST, are scored over the four mRECIST classes only
## (curves with an ND reference label are excluded; ND is reported in panel C).
library(tidyverse)
library(patchwork)

stopifnot("run 12_performance.r first" = exists("perf_ci") && exists("support") && exists("nd"))
nd_det <- nd                                           # avoid clashing with other uses of `nd`

# ── 1. Config ──────────────────────────────────────────────────────────────────
ML_MODELS    <- c("mRECIST", "multilogr", "lda", "ensvm", "rbfsvm", "polysvm", "rf", "xgboost", "nnet")
MODEL_LABELS <- setNames(c("PDX-mRECIST", "Multilog", "LDA", "Linear-SVM", "RBF-SVM",
                           "Poly-SVM", "RF", "XGBoost", "NNet"), ML_MODELS)

SUMMARY_METRICS <- c("Balanced_Accuracy", "Macro_F1", "Accuracy", "Kappa")
METRIC_LABELS   <- setNames(c("Balanced accuracy", "Macro F1", "Overall accuracy", "Cohen's kappa"),
                            SUMMARY_METRICS)
CLASS_METRICS <- c("F1_CR", "F1_PR", "F1_SD", "F1_PD")
CLASS_LABELS  <- setNames(c("CR", "PR", "SD", "PD"), CLASS_METRICS)
SMALL_N <- 10                                          # classes with fewer reference curves are flagged

COL_TEST <- "#185FA5"; COL_EXT <- "#5DCAA5"
DATASET_NAMES <- c(balanced = "PDXE_Balanced", paclitaxel_byl719 = "PDXE_Validation")
DATASET_COLOURS_PLAIN <- setNames(c(COL_TEST, COL_EXT), DATASET_NAMES)

# dataset labels carry the number of curves in the four-class evaluation set
ds_n <- perf_ci %>% distinct(dataset, n_eval) %>%
  slice(match(names(DATASET_NAMES), dataset)) %>%
  mutate(split = DATASET_NAMES[dataset], split_lab = paste0(split, " (n = ", n_eval, ")"))
DATASET_COLOURS <- setNames(c(COL_TEST, COL_EXT), ds_n$split_lab)
DATASET_SHAPES  <- setNames(c(16, 17), ds_n$split_lab)

# ── 2. Tidy ────────────────────────────────────────────────────────────────────
df_perf <- perf_ci %>%
  filter(method %in% ML_MODELS) %>%
  left_join(select(ds_n, dataset, split, split_lab), by = "dataset") %>%
  mutate(model_label = factor(MODEL_LABELS[as.character(method)], levels = MODEL_LABELS),
         split_lab   = factor(split_lab, levels = ds_n$split_lab))

# ── 3. Panel A — summary metrics with 95% CIs ─────────────────────────────────
panel_a_data <- df_perf %>%
  filter(metric %in% SUMMARY_METRICS) %>%
  mutate(metric_label = factor(METRIC_LABELS[metric], levels = METRIC_LABELS))
dodge <- position_dodge(width = 0.5)

panel_a <- ggplot(panel_a_data, aes(model_label, estimate, colour = split_lab, shape = split_lab,
                                    group = split_lab)) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.5, alpha = 0.8) +
  geom_line(position = dodge, linewidth = 0.4, alpha = 0.5) +
  geom_point(size = 2.6, position = dodge) +
  # reference lines go AFTER the data layers so the discrete axis is created first
  geom_vline(xintercept = 1.5, colour = "grey80", linewidth = 0.4) +      # baseline | ML models
  facet_wrap(~metric_label, ncol = 2) +
  scale_colour_manual(values = DATASET_COLOURS, name = NULL) +
  scale_shape_manual(values = DATASET_SHAPES, name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.2), labels = scales::number_format(accuracy = 0.1)) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "Score (95% bootstrap CI)") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_text(angle = 35, hjust = 1, size = 9),
        legend.position = "bottom", legend.text = element_text(size = 9),
        panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

# ── 4. Panel B — per-class F1 heatmap (four classes; ND is not a class here) ──
n_ref <- support %>% distinct(dataset, class, n_reference)
heat_data <- df_perf %>%
  filter(metric %in% CLASS_METRICS) %>%
  mutate(class = CLASS_LABELS[metric]) %>%
  left_join(n_ref, by = c("dataset", "class")) %>%
  mutate(n_reference = replace_na(n_reference, 0L))

make_heatmap <- function(split_name, show_caption = FALSE) {
  d <- heat_data %>% filter(split == split_name)
  lab <- d %>% distinct(class, n_reference) %>%
    mutate(class = factor(class, levels = CLASS_LABELS)) %>% arrange(class) %>%
    mutate(lab = paste0(class, "\n(n = ", n_reference, ")"))
  d <- d %>%
    mutate(class_lab = factor(lab$lab[match(class, lab$class)], levels = rev(lab$lab)),
           txt = if_else(is.na(estimate), "n/a",
                         paste0(sprintf("%.2f", estimate), if_else(n_reference < SMALL_N, "*", ""))),
           txt_col = if_else(is.na(estimate) | estimate < 0.55, "grey20", "white"))
  ggplot(d, aes(model_label, class_lab, fill = estimate)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = txt, colour = txt_col), size = 3, fontface = "bold") +
    geom_vline(xintercept = 1.5, colour = "black", linewidth = 0.4) +
    scale_colour_identity() +
    scale_fill_gradient(low = "#B5D4F4", high = "#042C53", na.value = "grey85",
                        limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1), name = "F1",
                        labels = scales::number_format(accuracy = 0.1)) +
    labs(x = NULL, y = NULL, title = paste0(split_name, " (n = ", ds_n$n_eval[ds_n$split == split_name], ")"),
         caption = if (show_caption) paste0("* reference class with n < ", SMALL_N, " curves: estimate is unreliable") else NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 9),
          axis.text.y = element_text(size = 9, face = "bold"),
          plot.title = element_text(size = 10, face = "bold"),
          plot.caption = element_text(size = 7.5, hjust = 0), plot.caption.position = "plot",
          legend.key.height = unit(0.8, "cm"), legend.title = element_text(size = 9),
          legend.text = element_text(size = 8), panel.border = element_rect(fill = NA, colour = "grey80"))
}
heat_test <- make_heatmap("PDXE_Balanced", show_caption = FALSE)
heat_ext  <- make_heatmap("PDXE_Validation")
panel_b <- heat_test + heat_ext + plot_layout(guides = "collect") & theme(legend.position = "right")

# ── 5. Panel C — ND detection, reported separately ────────────────────────────
nd_long <- bind_rows(
  nd_det %>% transmute(dataset, method, measure = "Sensitivity", est = sensitivity, lo = sens_lo, hi = sens_hi),
  nd_det %>% transmute(dataset, method, measure = "Specificity", est = specificity, lo = spec_lo, hi = spec_hi)) %>%
  filter(!is.na(est), method %in% ML_MODELS) %>%
  mutate(split = DATASET_NAMES[dataset],
         model_label = factor(MODEL_LABELS[as.character(method)], levels = rev(MODEL_LABELS)))
n_nd <- nd_det$n_ND_reference[nd_det$dataset == "balanced"][1]
panel_c <- ggplot(nd_long, aes(est, model_label, colour = split)) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), na.rm = TRUE) +
  geom_point(position = position_dodge(width = 0.6), size = 1.6) +
  geom_hline(yintercept = length(MODEL_LABELS) - 0.5, colour = "grey80", linewidth = 0.4) +
  facet_wrap(~measure) +
  scale_colour_manual(values = DATASET_COLOURS_PLAIN, name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  labs(x = "ND detection (exact 95% CI)", y = NULL, title = "ND detection") + #,
       # caption = paste0("Sensitivity requires ND reference curves (PDXE_Balanced: n = ", n_nd, ");\nPDX-mRECIST cannot output ND")) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
        plot.title = element_text(size = 10, face = "bold"), axis.text.y = element_text(size = 9),
        plot.caption = element_text(size = 7.5, hjust = 0), plot.caption.position = "plot",
        legend.position = "none")

# ── 6. Assemble and save ───────────────────────────────────────────────────────
bottom <- cowplot::plot_grid(panel_b, panel_c, nrow = 1, rel_widths = c(2.3, 1), labels = c("B", "C"))
fig2 <- cowplot::plot_grid(panel_a, bottom, ncol = 1, rel_heights = c(1.1, 1), labels = c("A", ""))

pdf(file.path(get0("outdir", ifnotfound = "."), "figure2_pdxai.pdf"), width = 13, height = 10)
print(fig2)
dev.off()
message("Figure 2 saved.")
#-----------------------------------------####
#--- Fig. 3) SHAP Feature Importance ---- ####
require(shapviz)
library(treeshap)

n_top=15
V <- Vmethods
method='xgboost'
# method='rf'
# method='ensvm'
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)

.demo_xgb <- function(){
  set.seed(1234)
  n <- 500
  X <- data.frame(
    x1 = rnorm(n),
    x2 = runif(n),
    x3 = rbinom(n, 1, 0.4),
    x4 = rnorm(n, mean = 2)
  )
  # Nonlinear target
  y <- with(X, 2 * x1 - 3 * x2 + 1.5 * x3 + sin(x4) + rnorm(n, sd = 0.5))
  dtrain <- xgb.DMatrix(data = as.matrix(X),
                        label = y)

  model_fit <- xgb.train(params = list(
    objective = "reg:squarederror",
    max_depth = 3,
    eta = 0.1),
    data = dtrain,
    nrounds = 100,
    verbose = 0)
  shp <- shapviz(model_fit, X_pred = as.matrix(X))
}

for(method in c('rf', 'xgboost', 'ensvm')){
  model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
  if(method == 'rf'){
    X <- dplyr::select(data_grps$train, -mrecist)

    rf_imp <- as.data.frame(model_fit$importance) %>%
      tibble::rownames_to_column("Variable") %>%
      dplyr::arrange(desc(MeanDecreaseGini))
  } else if (method=='xgboost'){
    X <- hardhat::forge(data_grps$train,
                        blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
    # model_features <- xgboost::xgb.importance(model = model_fit)$Feature


    shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X))
    names(shp) <- paste0("Class_", levels(data_grps$train$mrecist))
    xgb_imp <- sv_importance(shp, show_numbers = TRUE, kind='no') %>%
      as.data.frame %>%
      tibble::rownames_to_column('Variable')
    # xgb_gg <- sv_importance(shp, show_numbers = TRUE) +
    #   cowplot::theme_cowplot()
    # sv_importance(shp, kind = "beeswarm")
    # sv_dependence(shp, v = c('slope', 'slope_break5'), share_y = TRUE)  # patchwork object
  } else if (method == 'ensvm'){
    pred_wrapper <- function(object, newdata) {
      pred <- kernlab::predict(object, newdata = newdata)
      factor(pred, levels = levels(X$mrecist))
    }

    X <- data_grps$train

    ensvm_imp <- vip::vi(
      model_fit,
      method = "permute",
      target = "mrecist",
      metric = "accuracy",
      pred_wrapper = pred_wrapper,
      train = X,
      nsim = 20  # repeat shuffling 20x per feature for stability
    )
  }
}

aggregate_imp <- list(dplyr::select(ensvm_imp, -StDev),
                      dplyr::mutate(xgb_imp,
                                    SHAP_Mean = rowMeans(pick(starts_with("Class")), na.rm = TRUE)) %>%
                        dplyr::select(-starts_with("Class")),
                      rf_imp) %>%
  purrr::reduce(., full_join, by='Variable') %>%
  mutate(across(-Variable, dense_rank)) %>%
  mutate(mean_rank = rowMeans(across(-Variable))) %>%
  arrange(desc(mean_rank)) %>%
  slice_head(n = n_top)
feature_order <- .cleanse(aggregate_imp$Variable)   # most -> least important, consensus-wise

## 3. PANEL A -- Linear SVM permutation importance (+ SD error bars)
p_svm <- ensvm_imp %>%
  dplyr::mutate(Variable = .cleanse(Variable)) %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot2::ggplot(aes(x = Importance, y = Variable)) +
  geom_col(fill = "#4477AA", width = 0.7) +
  geom_errorbar(aes(xmin = Importance - StDev, xmax = Importance + StDev),
                width = 0.25, linewidth = 0.4) +
  labs(title = "Linear SVM", x = "Permutation importance\n(accuracy drop)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

## 4. PANEL B -- Random Forest Gini importance
p_rf <- rf_imp %>%
  dplyr::mutate(Variable = .cleanse(Variable)) %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot2::ggplot(aes(x = MeanDecreaseGini, y = Variable)) +
  geom_col(fill = "#228833", width = 0.7) +
  labs(title = "Random Forest", x = "Gini importance", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank())

## 5. PANEL C -- XGBoost mean |SHAP| faceted by class
p_xgb <- reshape2::melt(xgb_imp) %>%
  dplyr::mutate(Variable = .cleanse(Variable)) %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order)),
                variable = gsub("Class_", "", variable)) %>%
  ggplot2::ggplot(aes(x = value, y = Variable, fill = variable)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("CR" = "#CCBB44", "PR" = "#EE6677",
                               "SD" = "#AA3377", "PD" = "#66CCEE",
                               "ND" = "#777777")) +
  labs(title = "XGBoost (SHAP)", x = "|SHAP value|", y = NULL, fill = "Class") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank(),
        legend.position = "bottom")

## 6. COMBINE INTO ONE FIGURE (shared feature order across panels)
feature_figure <- cowplot::plot_grid(
  plotlist = list(p_svm + labs(tag = "A"),
                  p_rf + labs(tag = "B"),
                  p_xgb + labs(tag = "C")),
  align = "h", nrow = 1,
  #labels = c("A", "B", "C"), label_x = 0, label_y = 1.08,
  rel_widths = c(1.3, 1, 1.4))

pdf(file.path(outdir, "figure3_feature_importance.pdf"), height = 5, width = 9)
feature_figure
dev.off()


#-----------------------------------------####
#--- Fig. 4) Disagreement with Xeva ----- ####
full_preds <- V$rf$full_preds
pred_cols <- paste0(".pred_", full_preds$prediction)
prob_cuts <- c(0, 0.5, 0.7, 0.8, 0.9, 1)
recist_classes <- c("CR","PR","SD","PD")

prob_mat <- as.matrix(full_preds[, paste0(".pred_", recist_classes)])
full_preds2 <- full_preds %>%
  dplyr::mutate(pred_prob = prob_mat[cbind(seq_len(n()),
                                           match(prediction, recist_classes))],
                pcuts = cut(pred_prob, prob_cuts, include.lowest = TRUE))

#---  4.a) Disagreement with cases        ----
mis_pred_rep <- dplyr::filter(full_preds,
                              prediction != reported) %>%
  dplyr::mutate(factor=paste0(prediction, "_", reported)) %>%
  dplyr::filter(!grepl("ND", factor))
top_preds <- mis_pred_rep %>%
  dplyr::rowwise() %>%
  dplyr::mutate(top_pred = max(dplyr::c_across(starts_with(".pred_") & !matches("ND")))) %>%
  dplyr::pull(top_pred)
message(round(mean(top_preds),3), " +/- " , round(sd(top_preds),3))
# 0.751 +/- 0.143
rbind(table(mis_pred_rep$dataset), table(full_preds$dataset))
# balanced paclitaxel_byl719
# [1,]        6                15
# [2,]      145               248

mis_pred_xeva <- dplyr::filter(full_preds,
                               prediction != xeva) %>%
  dplyr::mutate(factor=paste0(prediction, "_", xeva)) %>%
  dplyr::filter(!grepl("ND", factor))
rbind(table(mis_pred_xeva$dataset), table(full_preds$dataset))
# balanced paclitaxel_byl719
# [1,]       30                86
# [2,]      145               248

facet_lvls <- c('CR', 'PR', 'SD', 'PD')
## Predicted vs Reported
gh1 <- histogramPredProb(mis_pred_rep) +
  ylim(0, 30) +
  theme(plot.margin = unit(c(5, 5, 0, 5), "pt"),
        legend.position = "top")
gg1 <- getNgg(mis_pred_rep, order_by = '.pred_CR',
              dfps = dfps, plot = T, n=NA, alpha=0.5,
              # time_unified=time_unfied,
              facet_var=as.character(mis_pred_rep$factor)) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "none",
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = unit(c(0, 5, 5, 5), "pt"))
cp_pred_vs_rep <- cowplot::plot_grid(gh1, gg1, ncol=1, align="v",
                                     labels = c("A", ""), rel_heights = c(1, 1))


## Predicted vs Xeva
gh2 <- histogramPredProb(mis_pred_xeva) +
  ylim(0, 30) +
  theme(plot.margin = unit(c(5, 5, 0, 5), "pt"),
        legend.position = "none")
gg2 <- getNgg(mis_pred_xeva, order_by = '.pred_CR',
              dfps = dfps, plot = T, n=NA, alpha=0.5,
              # time_unified=time_unfied,
              facet_var=as.character(mis_pred_xeva$factor)) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "bottom",
        strip.text = element_blank(),
        strip.background = element_blank(),
        plot.margin = unit(c(0, 5, 5, 5), "pt"))
cp_pred_vs_xeva <- cowplot::plot_grid(gh2, gg2, ncol=1, align="v",
                                      labels = c("B", ""), rel_heights = c(1, 1.8))

#---  4.b) SHAP of misclassified Xeva     ----
method='xgboost'

mold <- workflows::extract_mold(Vmethods[[method]]$model)
outcome_levels <- levels(mold$outcomes[[1]])
class_map <- setNames(paste0("Class_", seq_along(outcome_levels)), outcome_levels)
inv_class_map <- setNames(names(class_map), class_map)
# names(class_lvls) <-paste0("Class_", seq_along(class_lvls))

# Take top example from each misclassified group
# examples <- mis_pred_xeva %>%
#   dplyr::group_by(factor) #%>%
# dplyr::slice_min(order_by = pmax(.pred_CR, .pred_PD, .pred_PR, .pred_SD),
#                  n = 3) %>%
#   ungroup()
examples <- mis_pred_xeva

# Extract the input matrix values for each example
data_grps2 <- list("balanced"=rbind(data_grps[[1]], data_grps[[2]]),
                   "paclitaxel_byl719"=data_grps[[3]])
example_data <- apply(examples, 1, function(e){
  data_grps2[[e['dataset']]][e['samples'],,drop=F]
}) %>%
  do.call(rbind, .)

# Extract the SHAP values using XGBoost for the example data
idx <- 0 #balanced BYL719 + LEE011.X-5975; paclitaxel_byl719 BYL719.X-1993
idx <- grep("LEE011.X-1835", examples$samples) # balanced LEE011.X-1835
X <- hardhat::forge(example_data,
                    blueprint = workflows::extract_mold(Vmethods[[method]]$model)$blueprint)$predictors
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X[idx,]))
names(shp) <- inv_class_map[names(shp)]

# Plot the curve of interest
gg_example <- getNgg(examples[idx,,drop=F], order_by = '.pred_CR',
                     dfps = dfps, plot = T, n=NA, alpha=0.5,
                     # time_unified=time_unfied,
                     facet_var=as.character(examples[idx,,drop=F]$factor)) +
  theme(plot.title = element_blank(),
        plot.subtitle = element_blank(),
        # axis.title = element_blank(),
        legend.position = "none") +
  labs(y="Volume Change", x="Time")
gg_example
t(example_data[idx,c('nadir_nadir_vc', 'nadir_nadir_avg_vc')]) #    NAdir VC and avg VC
# LEE011.X-1835
# nadir_nadir_vc        -62.354395
# nadir_nadir_avg_vc     -4.126083

shap_p1 <- plotAggregateShapWaterfall(shp, remove_category='ND', order_by='PR', max_n=13)

# # Extract the values from the shp waterfall to aggregate them together
# p <- shapviz::sv_waterfall(shp, show_annotation=T)
# # names(p) <- names(shp)
# dat <- p[[1]]$data
# data <- lapply(p, function(i) i$data) %>%
#   setNames(., names(shp))
# data <- data[-grep("ND", outcome_levels)]
# dat <- map(data, ~ tibble::rownames_to_column(.x, 'feature')) %>%
#   imap_dfr(., ~ dplyr::mutate(.x, name = .y))
#
# order_by = 'PR'
# cr_order <- data[[order_by]]$label[order(data[[order_by]]$i)]
# all_order <- c(setdiff(unique(dat$label), cr_order),
#                cr_order)
# .cleanse <- function(x){ gsub("^nadir_", "", x) %>% gsub("_x", "", .) %>% gsub(" =.*", "", .)}
#
# max_n = 13
# dat$label <- factor(.cleanse(as.character(dat$label)),
#                     levels = .cleanse(all_order[(length(all_order)-max_n):length(all_order)]))
# dat <- dat[-which(is.na(dat$label)),]
#
#
# # Plot the aggregated waterfall
# height <- grid::unit(1/(1 + 2 * nrow(p[[1]]$data)), "npc")
# contrast = TRUE
# fill_colors = c("#f7d13d", "#a52c60")
# format_shap = getOption("shapviz.format_shap")
#
#
# shap_p1 <- ggplot2::ggplot(dat, aes(xmin = from, xmax = to, y = label,
#                          fill = factor(to < from, levels = c(FALSE, TRUE)))) +
#   facet_grid(~name) +
#   gggenes::geom_gene_arrow(show.legend = FALSE,
#                            arrowhead_width = grid::unit(2, "mm"),
#                            arrowhead_height = height,
#                            arrow_body_height = height) +
#   ggfittext::geom_fit_text(ggplot2::aes(label = paste0(ifelse(S > 0, "+", ""), format_shap(S))),
#                            show.legend = FALSE, contrast = contrast) +
#   geom_vline(xintercept = 0, linetype = 'dashed', col='grey') +
#   ggplot2::scale_fill_manual(values = fill_colors, drop = FALSE) +
#   ggplot2::theme_bw() +
#   ggplot2::theme(panel.border = ggplot2::element_blank(),
#                  panel.grid.minor = ggplot2::element_blank(),
#                  panel.grid.major.x = ggplot2::element_blank(),
#                  axis.line.x = ggplot2::element_line(),
#                  axis.ticks.y = ggplot2::element_blank()) +
#   ggplot2::labs(y = NULL, x = "Prediction")

#---  4.c) Plot everything                ----
pdf(file.path(outdir, "figure4_disagreements.pdf"), width = 8, height = 11)
cp1 <- cowplot::plot_grid(plotlist=list(gg_example, shap_p1), nrow=1,
                          rel_widths = c(1,3), labels=c("C", "D"))
cowplot::plot_grid(plotlist=list(cp_pred_vs_rep, cp_pred_vs_xeva, cp1), ncol=1,
                   rel_heights = c(1,1,1))
dev.off()

#-----------------------------------------####
#--- Supp.Fig. 2) Edge cases              ----
full_preds <- V$rf$full_preds
pred_cols <- paste0(".pred_", full_preds$prediction)
prob_cuts <- c(0, 0.5, 0.7, 0.8, 0.9, 1)
recist_classes <- c("CR","PR","SD","PD")

prob_mat <- as.matrix(full_preds[, paste0(".pred_", recist_classes)])
full_preds2 <- full_preds %>%
  dplyr::mutate(pred_prob = prob_mat[cbind(seq_len(n()),
                                           match(prediction, recist_classes))],
                pcuts = cut(pred_prob, prob_cuts, include.lowest = TRUE))

clid <- 'pred_prob'
grps <- full_preds2 %>%
  dplyr::filter(prediction != 'ND') %>%
  dplyr::mutate(pcuts = cut(!!rlang::sym(clid), prob_cuts, include.lowest=T),
                prediction = factor(as.character(prediction), levels=rev(c('PD', 'SD', 'PR', 'CR'))))

# facet_lvls <- levels(cut(seq(0,1,by=0.05), prob_cuts, include.lowest=T  ))
gg_classes <- getNgg(grps, order_by = clid, dfps = dfps, plot = T, n=NA, alpha=0.5,
                     facet_var=NULL, metadata=dplyr::select(grps, c(pcuts, prediction))) +
  facet_grid(rows = vars(prediction),cols = vars(pcuts),drop = FALSE) +
  labs(subtitle='Best prediction mapping', title='',
       x = "Time", y = "Volume change") +
  theme(axis.title = element_blank(),
        legend.position = "bottom")

pdf(file.path(outdir, "Sfigure2_curves_prob_train.pdf"), width = 12, height = 9)
gg_classes
dev.off()

#--- Supp.Fig. 3) Xeva BR Misclass        ----
# Extract the feature matrices for all datasets in mis_pred_xeva
df <- data.frame("dsid"=rep(names(data_grps[1:3]), sapply(data_grps[1:3], nrow)),
                 "samples"=as.character(unlist(sapply(data_grps[1:3], rownames)))) %>%
  dplyr::mutate(dataset=c("train"="balanced", "test"="balanced", "external"="paclitaxel_byl719")[dsid])

aggregate_data_grps <- purrr::reduce(data_grps[1:3], rbind) %>%
  as.data.frame %>%
  tibble::rownames_to_column("samples") %>%
  dplyr::select(c(samples, nadir_nadir_vc, nadir_nadir_avg_vc)) %>%
  dplyr::mutate(dataset=df$dataset)

mis_xeva_df <- mis_pred_xeva %>%
  dplyr::select(c(dataset, samples)) %>%
  dplyr::mutate(Concordance = "discordant")
df <- df %>%
  dplyr::left_join(mis_xeva_df, by=c('samples', 'dataset')) %>%
  dplyr::left_join(aggregate_data_grps, by=c('samples', 'dataset'))
df[which(is.na(df$Concordance)),'Concordance'] <- 'concordant'

# vc_thresholds <- c(-70, -30, 30) ## thresholds for features
vc_thresholds <- c(-95, -50, 35)
vc_thresholds2 <- c(-40, -20, 30)
cols <- c(concordant = "grey30",
          discordant = "orange")
gg_scatter <- ggplot(df, aes(x=nadir_nadir_vc, y=nadir_nadir_avg_vc,
                             colour = Concordance, alpha = Concordance, size = Concordance)) +
  geom_point() +
  geom_point(data=dplyr::filter(df, Concordance == 'discordant')) +
  scale_color_manual(values=cols) +
  scale_alpha_manual(values=c('concordant'=0.3, 'discordant'=0.5)) +
  scale_size_manual(values=c('concordant'=2, 'discordant'=3)) +
  cowplot::theme_cowplot() +
  geom_hline(yintercept = vc_thresholds2, linetype='dashed', col='grey30') +
  geom_vline(xintercept = vc_thresholds, linetype='dashed', col='grey30') +
  labs(x = "Best Response",
       y = "Best Average Response")  +
  xlim(-100, 200) + ylim(-100, 150) +
  theme(legend.position = "bottom",
        legend.title = element_blank())
p_top <- ggplot(df, aes(x = nadir_nadir_vc, fill = Concordance)) +
  geom_histogram(bins = 30, position = "identity", alpha = 1) +
  scale_fill_manual(values = cols) +
  scale_x_continuous(limits = c(-100, 200)) +
  cowplot::theme_cowplot() +
  theme(axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "none",
        plot.margin = ggplot2::margin(10, 0, 0, 0))
p_right <- ggplot(df, aes(x = nadir_nadir_avg_vc, fill = Concordance)) +
  geom_histogram(bins = 30, position = "identity", alpha = 1) +
  scale_fill_manual(values = cols) +
  coord_flip() +
  scale_x_continuous(limits = c(-100, 150)) +
  cowplot::theme_cowplot() +
  theme(axis.title = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.margin = ggplot2::margin(0, 10, 0, 0))

# Step 1: align p_top and gg_scatter so their x-axes (widths) match
aligned_v <- cowplot::align_plots(p_top, gg_scatter, align = "v", axis = "lr")
p_top_a <- aligned_v[[1]]
gg_scatter_a <- aligned_v[[2]]

aligned_h <- cowplot::align_plots(gg_scatter_a, p_right, align = "h", axis = "tb")
gg_scatter_a <- aligned_h[[1]]
p_right_a <- aligned_h[[2]]

# Step 3: assemble everything in ONE plot_grid call (no nesting!)
final_plot <- cowplot::plot_grid(p_top_a, NULL, gg_scatter_a, p_right_a,
                                 ncol = 2, nrow = 2,
                                 rel_widths  = c(5, 1), rel_heights = c(1, 5))


pdf(file.path(outdir, "Sfigure3_misclassifed_xeva_thresholds.pdf"), height = 6, width = 6)
final_plot
dev.off()



#-----------------------------------------####
#--- Fig. 5) Comparison with PDX-McGill   ####
mcgill_pred <- V$rf$pred
prob_cols <- grep(".pred_[CR|PD|PR|SD]", colnames(mcgill_pred), value=T)
class_cols <- c(PD = "#9C3F00", SD = "#F4A261",
                PR = "#56B4E9", CR = "#00507A")

# Obtain best avg response for 14-day period
bars <- sapply(dfps$cfi945, function(dfpred){
  # BestAvgResponse was calculated as the minimum of the average of ∆Vt from t = 0 to t for t ≥ 14 days.
  # dfpred = dfps$cfi945[[1]]
  dftreat <- split(dfpred, f=dfpred$exp.type)$treatment
  vc <- Xeva:::.tumorVolumeChange(dftreat$mean)
  avg_resp <- Xeva:::.avgResponse(vc)
  bar <- Xeva:::.getBestResponse(dftreat$time, avg_resp,
                                 min.time = 14)$value
  return(bar)
})
mcgill_pred$bar <- bars
mcgill_pred <- mcgill_pred %>%
  dplyr::filter(pred != 'ND') %>%
  dplyr::select(-.pred_ND)
normalize_bar_by_pred <- function(df, bar_col = "bar", pred_col = "pred") {
  df %>%
    group_by(.data[[pred_col]]) %>%
    mutate(
      bar_norm = (.data[[bar_col]] - min(.data[[bar_col]])) /
        (max(.data[[bar_col]]) - min(.data[[bar_col]]))
    ) %>%
    ungroup()
}

# Extract the PDX sample classifications that dont agree with the Best Average Response
mcgill_pred <- normalize_bar_by_pred(mcgill_pred)
mcgill_pred$pred_prob <- as.numeric(mcgill_pred$pred_prob)

mcgill_pred <- mcgill_pred %>%
  dplyr::mutate(bar_response = ifelse(as.numeric(bar) < 0, 'S', 'R'),
                pdxai = c('SD'='R', 'PD'='R', 'PR'='S', 'CR'='S')[as.character(pred)]) %>%
  dplyr::filter(!grepl("Gemcitabine", patient))

discordant_samples <- mcgill_pred %>%
  dplyr::filter(pdxai != bar_response)  %>%
  dplyr::pull(patient)
cat(paste(discordant_samples, collapse="\n"))


split(mcgill_pred, f=(mcgill_pred$bar_response == mcgill_pred$pdxai))
#---   Violin plot of the BAR scores      ####
mcgill_pred <- mcgill_pred %>% dplyr::rowwise() %>%
  dplyr::mutate(pred_prob = max(dplyr::c_across(all_of(prob_cols))),
                pred_prob_RS = max(.pred_CR + .pred_PR,
                                   .pred_PD + .pred_SD),
                label = gsub("\\.", "\n", patient),
                concordance = if_else(pdxai == bar_response, "Match", "Mismatch"),
                concordance = factor(concordance, levels = c("Match", "Mismatch")))
gg_violin <- ggplot(mcgill_pred, aes(x = pred, y = bar)) +
  geom_violin(fill = "grey85", colour = "grey40", trim = FALSE) +
  ggbeeswarm::geom_quasirandom(aes(colour = concordance),
                               width = 0.22,
                               size = 2.5) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey30") +
  scale_colour_manual(values = c(Match = "black",
                                 Mismatch = "#CC79A7")) +
  coord_cartesian(ylim = c(NA, 250)) +
  labs(x = "Predicted Class",
       y = "BAR") +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        legend.direction = "horizontal")


#---   Plot the discordant curves         ----
## Drug-response curves of discordant samples
pred_i <- mcgill_pred[match(discordant_samples, mcgill_pred$patient),]
pred_i <- pred_i[order(-as.numeric(pred_i$bar)), ]          # highest BAR first
discordant_samples_ordered <- pred_i$patient                # keep sample order in sync

facets <- apply(pred_i, 1, function(i) paste0(i['pred'], '; Bar ', round(as.numeric(i['bar']), 2)))
pred_i$label <- factor(pred_i$label, levels = pred_i$label)  # lock facet order to BAR order

gg_discordant <- ggPlotDrugCurve(obj = dfps,
                                 dataset = rep('cfi945', length(discordant_samples_ordered)),
                                 sampleid = discordant_samples_ordered,
                                 time_unified = time_unified,
                                 plot.type = 'vc',
                                 thresholds=c(30, -30, -70),
                                 alpha=1,
                                 facet_var = pred_i$label,
                                 facet_col=1, facet_row=NULL, strip.position = 'right') +
  theme(plot.title = element_blank(),
        legend.position = 'bottom',
        legend.direction = 'horizontal',
        strip.background = element_blank(),
        strip.text = element_text(size = 8, angle = 0, hjust = 0))


#---   Plot probability of R/S vs BAR     ----
pred_i <-   pred_i %>% dplyr::rowwise() %>%
  dplyr::mutate(pred_prob = max(dplyr::c_across(all_of(prob_cols))),
                pred_prob_RS = max(.pred_CR + .pred_PR,
                                   .pred_PD + .pred_SD),
                label = gsub("\\.", "\n", patient))
label_df <- pred_i %>%
  dplyr::filter(patient %in% discordant_samples_ordered) %>%
  dplyr::mutate(patient = factor(patient, levels = rev(discordant_samples_ordered))) %>%
  dplyr::arrange(patient) %>%
  dplyr::mutate(label_x = 0.9)
label_df$label_y <- rev(seq(from = 0.95 * max(label_df$bar),
                            to = 0.95 * min(label_df$bar),
                            length.out = nrow(label_df)))

gg_bar_prob <- ggplot(pred_i, aes(x = pred_prob_RS, y = bar, colour = pred)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey70") +
  geom_point(size = 3) +
  # Connecting lines
  geom_segment(data = label_df, aes(x = pred_prob_RS, y = bar,
                                    xend = label_x, yend = label_y,
                                    colour=pred),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = label_df, aes(x = label_x, y = label_y,
                                 label = label, colour=pred),
            inherit.aes = FALSE, hjust = 0, size = 2.8) +
  # ggrepel::geom_text_repel(aes(label = label),
  #                          size = 2.8,
  #                          max.overlaps = Inf,
  #                          box.padding = 0.3,
  #                          point.padding = 0.2,
  #                          segment.color = "grey70",
  #                          segment.size = 0.3) +
  scale_colour_manual(values = class_cols, name="Response") +
  labs(x = "Predicted response probability",
       y = "BAR score") +
  xlim(0.3, 1) +
  theme_classic(base_size = 12) +
  theme(legend.position = "top",
        axis.title = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))

message("mean=", round(mean(pred_i$pred_prob), 3), "; median=", round(median(pred_i$pred_prob),3))
# mean=0.651; median=0.656

left_col <- cowplot::plot_grid(gg_violin, gg_bar_prob, ncol = 1,
                               align = 'v', labels = c("A", "B"))

pdf(file.path(outdir, "figure5_mcgill.pdf"), height = 9, width = 8)
cowplot::plot_grid(left_col, gg_discordant, ncol = 2,
                   rel_widths = c(1.3, 1),   # adjust if C needs more/less horizontal room
                   align = 'h', labels = c('', "C"))
dev.off()



# dplyr::filter(mcgill_pred,
#               !grepl("Gemcitabine", patient))  %>%
#   dplyr::arrange(., desc(bar)) %>%
#   split(., f=.$pred) %>%
#   lapply(., head, n=20)



