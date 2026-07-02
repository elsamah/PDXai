#----------------
#### plotPDX ####
library(zoo)
library(Xeva)
library(tidyverse)
library(openxlsx)
library(pbapply)
#ML Tools
library(caret)
library(randomForest)
library(glmnet)
library(e1071)
library(pbapply)
library(xgboost)
library(tidymodels)
library(discrim)



####################
#### Parameters ####
## For CFI-945:
# 'batch' to use the average across replicates, or 
# 'model' to use each replicate and aggregate afterwards
exp_use <- 'model' 

## Checks to make sure the control and treatment arm both have at least
# these many timepoint measurements
min_timepoints <- 2

# Organize dataset train/test/external
train_ds_i <- 'balanced'
test_ds_i <- 'paclitaxel_byl719'
predict_ds_i <- 'cfi945'

# ML methods and feature patterns
method <- 'xgboost'
pattern <- '*'
patterns <- paste0("^", c("abc", "trxauc", "slope", "fcslope", "2ndder", "vc", "nadir", ".*"), "_")
methods <- c('multilogr', 'lda', 'ensvm', 'rbfsvm',
             'polysvm', 'rf', 'xgboost', 'nnet')

pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
outdir <- file.path(pdir, 'results')
modelsdir <- file.path(pdir, 'models')

###################
#### FUNCTIONS ####
source("~/git/PDXai/code/features_general.r")
source("~/git/PDXai/code/features_magnitude.r")
source("~/git/PDXai/code/features_slope.r")
source("~/git/PDXai/code/classifier.r")

##############################################
#-----------------------------------------####
#--- Raw data ----------------------------####
xeva <- readRDS("~/Downloads/Xeva_PDXE.rds")

xeva_945 <- readRDS("~/Downloads/UHN_TNBC_ALL_202507_v1_DrugResponse.rds")
batch.id <- xeva_945@sensitivity$batch$batch.name
batch <- grep("^[a-zA-Z0-9]*.CFI-400945$", batch.id, value=TRUE)
patient.id <- gsub("\\..*", "", batch)
batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)


patient_ids <- readRDS("~/Downloads/Xeva_PDXE_patientid.rds")
paclitaxel.truthxlsx <- openxlsx::read.xlsx("~/Downloads/paclitaxel_Stratification.xlsx")
paclitaxel.truthxlsx <- paclitaxel.truthxlsx[-36,]

byl719.truthxlsx <- openxlsx::read.xlsx("~/Downloads/BYL719_Strat.xlsx") %>%
  dplyr::filter(!is.na(X2))

training_anno <- read.table(file="~/git/PDXai/ref/balanced_training_ids_3.csv",
                            sep=",", header=T) %>%
  dplyr::mutate(UID=paste0(drug, ".", patient_id))
training_anno <- read.table(file="~/git/PDXai/ref/balanced_training_ids_4.csv",
                            sep=",", header=T) %>%
  magrittr::set_colnames(., c("dataset", "UID", "Response")) %>%
  dplyr::mutate("patient_id"=gsub("^.*?\\.(.*)", "\\1", UID),
                "drug"=gsub("^(.*?)\\..*", "\\1", UID))
  dplyr::mutate(UID=paste0(drug, ".", patient_id))
# ta <- dplyr::full_join(x = dplyr::select(training_anno, c(UID, Response)),
#                        y = dplyr::select(training_anno2, c(UID, Response)), 
#                        by = 'UID')
# table(ta$Response, ta$x1)

datasets <- list("balanced"=training_anno,
                 "paclitaxel_byl719"=rbind(
                   data.frame("drug"="paclitaxel",
                              "patient_id"=paclitaxel.truthxlsx$patient.ID,
                              "UID"=paste0('paclitaxel.', paclitaxel.truthxlsx$patient.ID),
                              "Response"=paclitaxel.truthxlsx$X2),
                   data.frame("drug"="BYL719",
                              "patient_id"=byl719.truthxlsx$patient.ID,
                              "UID"=paste0('BYL719.', byl719.truthxlsx$patient.ID),
                              "Response"=byl719.truthxlsx$X2)),
                 'cfi945'=list('drug'='CFI-400945', 
                               'batch.patients'=batch.patient.map))

#-----------------------------------------####
#--- Data Setup --------------------------####
time_unified <- seq(0, 60, by=2)
features <- lapply(names(datasets) %>% setNames(.,.), function(ds_i){
  if(ds_i == 'cfi945'){
    dfps <- apply(datasets[[ds_i]]$batch.patients, 1, function(bpid){
      if(exp_use=='model'){
        model_tmp <- getExperiment(object=xeva_945, 
                                   patient.id=bpid['patient'], 
                                   batch=bpid['batch'],
                                   drug=datasets[[ds_i]]$drug, control.name='H2O')$model %>%
          dplyr::select(c(model.id, time, volume, exp.type)) %>%
          dplyr::mutate(drug.name = datasets[[ds_i]]$drug,
                        upper=NA,
                        lower=NA,
                        patient=bpid['patient']) %>%
          magrittr::set_colnames(., c('model.id', 'time', 'mean', 'exp.type', 
                                      'drug.name', 'upper', 'lower', 'patient'))
        model_dfps <- split(model_tmp,f=gsub("^.*\\.", "", model_tmp$model.id)) 
        keep_idx <- which(sapply(model_dfps, function(i) length(unique(i$exp.type))==2))
        model_dfps[keep_idx]
      } else if(exp_use == 'batch'){
        getExperiment(object=xeva_945, 
                      patient.id=bpid['patient'], 
                      batch=bpid['batch'],
                      drug=datasets[[ds_i]]$drug, control.name='H2O')$batch %>%
          dplyr::mutate(drug.name = datasets[[ds_i]]$drug)
      }
    }) %>% setNames(., batch.patient.map$patient)
    if(exp_use=='model') dfps <- unlist(dfps, recursive = F)
  } else {
    if("UID" %in% colnames(datasets[[ds_i]])) {
      uids <- datasets[[ds_i]]$UID
    } else {
      uids <- datasets[[ds_i]]$patient_id
    }
    dfps <- apply(datasets[[ds_i]], 1, function(ds_row_i){
      getExperiment(object=xeva, patient.id=ds_row_i['patient_id'],
                    drug=ds_row_i['drug'], control.name=control_name)$batch 
    }) %>% 
      setNames(., uids)
  }
  
  # Filter for only samples that have a minimum timepoint
  idx <- sapply(dfps, function(dfp_i){
    (length(unique(dfp_i$exp.type))  == 2 &
       all(table(dfp_i$exp.type) > min_timepoints))
  }) %>% which
  dfps <- dfps[idx]
  # lapply(names(dfps), function(nm){
  #   dfps[[nm]] %>%
  #     dplyr::mutate(ID = nm) %>%
  #     dplyr::select(-c(upper, lower, drug.name))
  # }) %>% do.call(rbind, .) %>%
  #   write.table(., file="~/Desktop/volumes.csv",
  #               sep=",", quote=F, col.names = T, row.names = F)
  
  # idx <- 1
  feature_mat <- pblapply(dfps, function(dfp_i){
    # print(idx)
    # idx <<- idx + 1
    .getMetrics(dfp_i, break.size=10, time_unified=time_unified, window_size=4,
                vc_thresholds=c(-70, -30, 30))
  }) %>% setNames(., names(dfps))
  feature_mat <- do.call(cbind, feature_mat)
  # feature_mat <- feature_mat2
  return(list("dfps"=dfps, "feature_mat"=feature_mat))
})
feature_mats <- lapply(features, function(i) i$feature_mat)
dfps <- lapply(features, function(i) i$dfps)

## Assemble your datasets
data <- as.data.frame(t(feature_mats[[train_ds_i]]))
ext_data <- as.data.frame(t(feature_mats[[test_ds_i]]))
pred_data <- as.data.frame(t(feature_mats[[predict_ds_i]]))
col_idx <- grep(pattern, colnames(data), ignore.case = T)   # Prune number of features to use
data <- .validateData(data[,col_idx], truthdf = datasets[[train_ds_i]], remove_na = TRUE)
ext_data <- .validateData(ext_data[,col_idx], truthdf = datasets[[test_ds_i]])
pred_data <- .validateData(pred_data[,col_idx])

## Split training data into 80/20 split
set.seed(1234)
train_index <- caret::createDataPartition(data$mrecist, p = 0.8, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]

#-----------------------------------------####
#--- Train Classifiers -------------------####
Vmethods_f <- file.path(modelsdir, "Vmethods.rds")
outf <- 'Vmethods_performance'
data_grps <- list("train"=train_data,
                  "test"=test_data,
                  "external"=ext_data,
                  "predict"=pred_data)

if(file.exists(Vmethods_f)){
  Vmethods <- readRDS(file=file.path(modelsdir, "Vmethods.rds"))
} else {
  acqres_model <- .train_acquired_resistance(train_data)
  data_grps <- lapply(data_grps, function(dat, model){
    .predict_acquired_resistance(data=dat, model=model)
  }, model=acqres_model)
  
  Vmethods <- lapply(methods, function(method){
    ## Train ML classifier
    model <- train_model(.split_mrecist(data_grps$train, ret='mrecist'), method=method)$model
    
    ## Report the performance metrics for our classifier and mRECIST
    tdata_res <- get_confusion_matrix(model, data_grps$test, method=method)
    edata_res <- get_confusion_matrix(model, data_grps$external, method=method)
    tdata_mr_res <- get_mrecist_confusion_matrix(dfps[[train_ds_i]], data_grps$test)
    edata_mr_res <- get_mrecist_confusion_matrix(dfps[[test_ds_i]], data_grps$external)
    cfi945_pred <- get_confusion_matrix(model, data_grps$predict, method=method, get_cm = FALSE)
    # cbind(test_data[,c('nadir_mrecist', 'mrecist')], data.frame("x"=tdata_mr_res$predictions)) %>% View
    
    if(exp_use == 'model') {
      pred <- take_aggregate_pred(data = data_grps$predict, 
                                  prediction = cfi945_pred$predictions,
                                  use.prob=T)
    } else {
      pred <- data.frame("patient"=rownames(pred_data),
                         "pred"=cfi945_pred$predictions)
    }
    
    list("perf"=c(get_perf_metrics(tdata_res$confusion, 'MLtest'),
                  get_perf_metrics(edata_res$confusion, 'MLext'),
                  get_perf_metrics(tdata_mr_res$confusion, 'mRtest'),
                  get_perf_metrics(edata_mr_res$confusion, 'mRext')),
         "pred"=pred,
         "model"=model,
         "full_preds"=rbind(
           log_nonmatching_preds(tdata_res$predictions, data_grps$test, train_ds_i,
                                 tdata_mr_res$predictions, ret.full=T), #datasets[[train_ds_i]]$drug),
           log_nonmatching_preds(edata_res$predictions, data_grps$external, test_ds_i,
                                 edata_mr_res$predictions, ret.full=T)    #datasets[[test_ds_i]]$drug)))
         ),
         "nonmatching_preds"=rbind(
           log_nonmatching_preds(tdata_res$predictions, data_grps$test, train_ds_i,
                                 tdata_mr_res$predictions), #datasets[[train_ds_i]]$drug),
           log_nonmatching_preds(edata_res$predictions, data_grps$external, test_ds_i,
                                 edata_mr_res$predictions)    #datasets[[test_ds_i]]$drug)))                     
           )   
         ) 
  })
  names(Vmethods) <- methods
  saveRDS(Vmethods, file=Vmethods_f)
}

message("Analyzing classifier methodology")
V <- Vmethods
perf_summary <- sapply(V, function(i) as.matrix(i$perf)) %>% round(., 3) %>%
  magrittr::set_colnames(names(V)) %>% 
  magrittr::set_rownames(names(V[[1]]$perf))
write.table(perf_summary, sep=",", quote=F, row.names = T, col.names = T)
write.table(perf_summary, file=file.path(outdir, paste0(outf, ".csv")), 
            sep=",", quote=F, row.names = T, col.names = T)

preds <- lapply(V, function(i) dplyr::select(i$pred, c(patient, pred))) %>%
  purrr::reduce(., left_join, by='patient') %>%
  tibble::column_to_rownames('patient') %>%
  magrittr::set_colnames(names(V))
preds_df <- apply(preds, 1, function(i){
  table(factor(i, levels=c('CR', 'PR', 'SD', 'PD')))
}) %>% t %>% as.data.frame
V$xgboost$pred %>% head

#-----------------------------------------####
#--- Supp. Fig. 1)  Feature distributions ####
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
  .getMetrics(dat=dfp_i, break.size=10, time_unified=time_unified, window_size=4)
}) %>% setNames(., names(dfps))
feature_mat <- do.call(cbind, feature_mat)


feature_melt <- reshape2::melt(feature_mat) %>% 
  magrittr::set_colnames(., c("Feature", "UID", "value"))
patterns <- c('^abc', '^trxauc', '^slope', '^fcslope', '^2ndder', '^vc', '^nadir') %>%
  setNames(., gsub("\\^", "", .))

# Build one ridgeline panel per feature group
plots <- lapply(names(patterns), function(group_name) {
  pattern_i <- patterns[group_name]
  df <- feature_melt %>%
    dplyr::filter(grepl(pattern_i, Feature))
  
  # Scale values within each feature to z-scores so all ridges
  # share one x-axis — key to compactness
  df <- df %>%
    group_by(Feature) %>%
    mutate(value_scaled = (value - mean(value, na.rm=TRUE)) / 
             sd(value, na.rm=TRUE)) %>%
    ungroup()
  
  # ggplot(df, aes(x = value_scaled, y = Feature, fill = after_stat(x))) +
  ggplot(df, aes(x = value, y = Feature, fill = after_stat(x))) +
    ggridges::geom_density_ridges_gradient(
      scale = 1.5,          # overlap between ridges; increase for more compact
      rel_min_height = 0.01 # trims tiny tails
    ) +
    scale_fill_viridis_c(option = "mako", direction = -1) +
    labs(
      title = group_name,
      x = "Score",
      y = NULL
    ) +
    cowplot::theme_cowplot() +
    ggridges::theme_ridges(font_size = 9) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 10),
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 7)
    )
})

# Combine all panels into one figure
pdf("~/Desktop/features_ridgeline.pdf", width = 8.5, height = 11) # US Letter
cowplot::plot_grid(
  plotlist = plots,
  ncol = 2,       # 2 columns of groups fits well on a page
  align = "hv"
)
dev.off()



#-----------------------------------------####
#--- Fig. 3) Performance metrics ----
library(tidyverse)
library(patchwork)
library(ggtext)

V <- Vmethods
perf_summary <- sapply(V, function(i) as.matrix(i$perf)) %>% round(., 3) %>%
  magrittr::set_colnames(names(V)) %>% 
  magrittr::set_rownames(names(V[[1]]$perf))

# ── 1. Config ──────────────────────────────────────────────────────────────────

ML_MODELS <- c("xeva", "multilogr", "lda", "ensvm", "rbfsvm", "polysvm", "rf", "xgboost", "nnet")

MODEL_LABELS <- c(
  xeva      = "Xeva",
  multilogr = "Multilog",
  lda       = "LDA",
  ensvm     = "EN-SVM",
  rbfsvm    = "RBF-SVM",
  polysvm   = "Poly-SVM",
  rf        = "RF",
  xgboost   = "XGBoost",
  nnet      = "NNet"
)

SUMMARY_METRICS <- c("Balanced_Accuracy", "Macro_F1", "Accuracy", "Kappa")

METRIC_LABELS <- c(
  Balanced_Accuracy = "Balanced accuracy",
  Macro_F1          = "Macro F1",
  Accuracy          = "Overall accuracy",
  Kappa             = "Cohen's kappa"
)

CLASS_METRICS <- c("F1_CR", "F1_PR", "F1_SD", "F1_PD")

CLASS_LABELS <- c(
  F1_CR = "CR",
  F1_PR = "PR",
  F1_SD = "SD",
  F1_PD = "PD"
)

# Colour scheme
COL_TEST    <- "#185FA5"   # blue  — ML test
COL_EXT     <- "#5DCAA5"   # teal  — ML external

DATASET_COLOURS <- c(
  "ML — test"      = COL_TEST,
  "ML — external"  = COL_EXT
)

DATASET_SHAPES <- c(
  "ML — test"      = 16,
  "ML — external"  = 17
)

# ── 2. Tidy the dataframe ──────────────────────────────────────────────────────

tidy_perf <- function(df) {
  df %>%
    rownames_to_column("row_key") %>%
    separate(row_key, into = c("dataset", "metric"), sep = "\\.", extra = "merge") %>%
    pivot_longer(cols = all_of(ML_MODELS[-1]), names_to = "model", values_to = "value")
}

df_long <- tidy_perf(as.data.frame(perf_summary)) 
df_long_spl <- split(df_long, f=df_long$dataset %in% c('MLtest', 'MLext'))
tmp <- df_long_spl[['FALSE']] %>% 
  dplyr::filter(model=="lda") %>%
  dplyr::mutate(model = "xeva",
                dataset=gsub("mR", "ML", dataset))
df_long <- rbind(df_long_spl[['TRUE']], tmp)

# ── 3. Separate ML vs mRECIST and extract one value per mRECIST row ───────────

df_ml <- df_long %>%
  mutate(
    split   = if_else(str_detect(dataset, "test"), "ML — test", "ML — external"),
    model   = factor(model, levels = ML_MODELS),
    model_label = MODEL_LABELS[model]
  )

# ── 4. Panel A — summary metrics dot plot ─────────────────────────────────────

panel_a_data <- df_ml %>%
  dplyr::filter(metric %in% SUMMARY_METRICS) %>%
  dplyr::mutate(metric_label = METRIC_LABELS[metric],
                metric_label = factor(metric_label, levels = METRIC_LABELS))

mr_hlines <- df_ml %>%
  dplyr::filter(metric %in% SUMMARY_METRICS) %>%
  dplyr::mutate(metric_label = factor(METRIC_LABELS[metric], levels = METRIC_LABELS))

panel_a <- ggplot(panel_a_data,
                  aes(x = fct_relevel(model_label, MODEL_LABELS),
                      y = value, colour = split, shape = split)) +
  geom_hline(data = mr_hlines,
             aes(yintercept = value, colour = split, linetype = split),
             linewidth = 0.6, show.legend = TRUE) +
  geom_point(size = 2.8, alpha = 0.9) +
  geom_line(aes(group = split), linewidth = 0.5, alpha = 0.6) +
  facet_wrap(~metric_label, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = DATASET_COLOURS, name = NULL) +
  scale_shape_manual(values = DATASET_SHAPES, name = NULL) +
  scale_linetype_manual(
    values = c("ML — test" = "blank", "ML — external" = "blank",
               "mRECIST — test" = "dashed", "mRECIST — ext." = "dotted"),
    name = NULL
  ) +
  scale_y_continuous(limits = c(0.1, 1.0), breaks = seq(0.2, 1.0, 0.2),
                     labels = scales::number_format(accuracy = 0.1)) +
  labs(x = NULL, y = "Score") +
  theme_classic(base_size = 11) +
  theme(
    strip.background  = element_blank(),
    strip.text        = element_text(face = "bold", size = 10),
    axis.text.x       = element_text(angle = 35, hjust = 1, size = 9),
    legend.position   = "bottom",
    legend.text       = element_text(size = 9),
    legend.key.width  = unit(1.2, "cm"),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3)
  ) +
  guides(
    colour   = guide_legend(nrow = 2, 
                            override.aes = list(linetype = c("solid","solid"),
                                                shape    = c(16,17))),
    shape    = "none",
    linetype = "none"
  )

# ── 5. Panel B — per-class F1 heatmap ─────────────────────────────────────────

# ML heatmap data (test + ext side by side)
heatmap_ml <- df_ml %>%
  filter(metric %in% CLASS_METRICS) %>%
  mutate(
    class_label = CLASS_LABELS[metric],
    class_label = factor(class_label, levels = c("CR","PR","SD","PD")),
    model_label = factor(model_label, levels = MODEL_LABELS)
  )

# mRECIST reference bars (one value per class per split)
heatmap_mr <- df_ml %>%
  filter(metric %in% CLASS_METRICS) %>%
  mutate(
    class_label = CLASS_LABELS[metric],
    class_label = factor(class_label, levels = c("CR","PR","SD","PD"))
  )

make_heatmap <- function(data, mr_data, split_name, title) {
  d <- data %>% filter(split == split_name)
  mr <- mr_data %>% filter(split == if_else(str_detect(split_name, "test"),
                                            "mRECIST — test", "mRECIST — ext."))
  
  ggplot(d, aes(x = model_label, y = class_label, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", value)), size = 3, colour = "white",
              fontface = "bold") +
    # mRECIST reference column
    geom_tile(data = mr,
              aes(x = "mRECIST", y = class_label, fill = value),
              colour = "white", linewidth = 0.5, inherit.aes = FALSE) +
    geom_text(data = mr,
              aes(x = "mRECIST", y = class_label,
                  label = if_else(is.na(value), "—", sprintf("%.2f", value))),
              size = 3, colour = "white", fontface = "bold", inherit.aes = FALSE) +
    scale_fill_gradient(low = "#B5D4F4", high = "#042C53",
                        na.value = "grey70",
                        limits = c(0.2, 1.0),
                        name = "F1",
                        breaks = c(0.2, 0.5, 0.8, 1.0),
                        labels = scales::number_format(accuracy = 0.1)) +
    scale_x_discrete(limits = c(MODEL_LABELS, "mRECIST")) +
    labs(x = NULL, y = NULL, title = title) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x      = element_text(angle = 35, hjust = 1, size = 9),
      axis.text.y      = element_text(size = 10, face = "bold"),
      plot.title       = element_text(size = 10, face = "bold"),
      legend.key.height = unit(0.8, "cm"),
      legend.title     = element_text(size = 9),
      legend.text      = element_text(size = 8),
      panel.border     = element_rect(fill = NA, colour = "grey80")
    )
}

heat_test <- make_heatmap(heatmap_ml, heatmap_mr, "ML — test",     "Test dataset")
heat_ext  <- make_heatmap(heatmap_ml, heatmap_mr, "ML — external", "External dataset")

panel_b <- heat_test + heat_ext +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

# ── 6. Assemble and save ───────────────────────────────────────────────────────

fig4 <- (panel_a) / (panel_b) +
  plot_layout(heights = c(1.1, 1)) +
  plot_annotation(
    tag_levels = "A"#,
    # theme = theme(plot.margin = margin(8, 8, 8, 8))
  )

pdf(file.path(outdir, "figure4_pdxai.pdf"),  width = 12, height = 11)
fig4
dev.off()


message("Figure 4 saved.")
#-----------------------------------------####
#--- Fig. 4) SHAP Feature Importance -----####
require(shapviz)
library(treeshap)

n_top=15
V <- Vmethods
# method='xgboost'
# method='rf'
method='ensvm'
model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)

for(method in c('rf', 'xgboost', 'ensvm')){
  model_fit <- hardhat::extract_fit_engine(Vmethods[[method]]$model)
  if(method == 'rf'){
    X <- dplyr::select(train_data, -mrecist)
    colnames(X) <- colnames(X) %>%
      gsub("^(2ndder.*)$", "`\\1`", .) %>%
      gsub("^(nadir.*x)$", "`\\1`", .) %>%
      gsub("-", ".", .) %>%
      gsub("^`", "X...", .) %>%
      gsub("`$", "...", .)
    
    rf_imp <- as.data.frame(model_fit$importance) %>%
      tibble::rownames_to_column("Variable") %>%
      dplyr::arrange(desc(MeanDecreaseGini)) 
  } else if (method=='xgboost'){
    X <- dplyr::select(train_data, -mrecist)
    colnames(X) <- colnames(X) %>%
      gsub("^(2ndder.*)$", "`\\1`", .) %>%
      gsub("^(nadir.*x)$", "`\\1`", .)
    
    shp <- shapviz::shapviz(model_fit, X_pred=as.matrix(X))
    names(shp) <- paste0("Class_", levels(train_data$mrecist))
    xgb_imp <- sv_importance(shp, show_numbers = TRUE, kind='no') %>%
      as.data.frame %>%
      tibble::rownames_to_column('Variable')
    # xgb_gg <- sv_importance(shp, show_numbers = TRUE) + 
    #   cowplot::theme_cowplot()
    # sv_importance(shp, kind = "beeswarm")
    # sv_dependence(shp, v = c('slope', 'slope_break5'), share_y = TRUE)  # patchwork object
  } else if (method == 'ensvm'){
    pred_wrapper <- function(object, newdata) {
      kernlab::predict(object, newdata = newdata)
    }
    
    X <- train_data
    colnames(X) <- colnames(X) %>%
      gsub("^(2ndder.*)$", "`\\1`", .) %>%
      gsub("^(nadir.*x)$", "`\\1`", .)
    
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
feature_order <- aggregate_imp$Variable   # most -> least important, consensus-wise

## 3. PANEL A -- Linear SVM permutation importance (+ SD error bars)
p_svm <- ensvm_imp %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot(aes(x = Importance, y = Variable)) +
  geom_col(fill = "#4477AA", width = 0.7) +
  geom_errorbar(aes(xmin = Importance - StDev, xmax = Importance + StDev),
              width = 0.25, linewidth = 0.4) +
  labs(title = "Linear SVM", x = "Permutation importance\n(accuracy drop)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11))

## 4. PANEL B -- Random Forest Gini importance
p_rf <- rf_imp %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order))) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Variable)) +
  geom_col(fill = "#228833", width = 0.7) +
  labs(title = "Random Forest", x = "Gini importance", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank())

## 5. PANEL C -- XGBoost mean |SHAP| faceted by class
p_xgb <- reshape2::melt(xgb_imp) %>%
  dplyr::filter(Variable %in% feature_order) %>%
  dplyr::mutate(Variable = factor(Variable, levels = rev(feature_order)),
                variable = gsub("Class_", "", variable)) %>%
  ggplot(aes(x = value, y = Variable, fill = variable)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = c("CR" = "#CCBB44", "PR" = "#EE6677",
                               "SD" = "#AA3377", "PD" = "#66CCEE")) +
  labs(title = "XGBoost (SHAP)", x = "|SHAP value|", y = NULL, fill = "Class") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11),
        axis.text.y = element_blank(),
        legend.position = "bottom")

## 6. COMBINE INTO ONE FIGURE (shared feature order across panels)
feature_figure <- p_svm + p_rf + p_xgb +
  plot_layout(widths = c(1.3, 1, 1.4)) +
  plot_annotation(
    title = "Feature importance across model types",
    theme = theme(plot.title = element_text(face = "bold", size = 13))
  )



#### d ####
a <- c('MLtest.Balanced_Accuracy', 'MLtest.Macro_F1', 'MLtest.Kappa')
b <- c('MLext.Balanced_Accuracy', 'MLext.Macro_F1', 'MLext.Kappa')
x = (1-perf_summary[c(a),]) %>%
  apply(., 1, rank) %>%
  rowMeans
y = (1-perf_summary[c(b),]) %>%
  apply(., 1, rank) %>%
  rowMeans

#-----------------------------------------####
#--- Fig. 5) Visualize Incorrect Class ---####
full_preds <- V$rf$full_preds
nonmatch_preds <- V$rf$nonmatching_preds
nonmatch_preds$prediction <- as.character(nonmatch_preds$prediction)
nonmatch_preds$reported <- as.character(nonmatch_preds$reported)
toplot <- nonmatch_preds[which((nonmatch_preds$prediction == 'PD') &
                                 (nonmatch_preds$prediction != nonmatch_preds$reported) &
                                 (nonmatch_preds$prediction != nonmatch_preds$xeva)),]
toplot <- nonmatch_preds[which((nonmatch_preds$xeva == nonmatch_preds$reported) &
                                 (nonmatch_preds$prediction != nonmatch_preds$xeva)),]
toplot <- nonmatch_preds[which((nonmatch_preds$prediction != nonmatch_preds$xeva) &
                                 (nonmatch_preds$reported != nonmatch_preds$prediction) &
                                 (nonmatch_preds$reported != nonmatch_preds$xeva)),]# %>%
  # dplyr::filter(., reported=='PR')
toplot <- dplyr::filter(nonmatch_preds, reported=='PR')
pdxplots <- apply(dplyr::slice_head(toplot, n=30), 1, function(nm_i){
  tryCatch({
    subtitle <- paste0("Pred=", nm_i['prediction'], 
                       "; Given=", nm_i['reported'],
                       "; Xeva=", nm_i['xeva'])
    p1 <- ggPlotDrugCurve(obj = dfps, 
                    dataset = nm_i['dataset'], 
                    sampleid = nm_i['samples'],
                    time_unified = time_unified, 
                    plot.type = 'vc', 
                    subtitle = subtitle, 
                    thresholds=c(30, -30, -70))
    p2 <- ggPlotDrugCurve(obj = dfps, 
                          dataset = nm_i['dataset'], 
                          sampleid = nm_i['samples'],
                          time_unified = time_unified, 
                          plot.type = 'volume', 
                          subtitle = subtitle)
    p1 + p2
    p1
    # Xeva::plotPDX(xeva, 
    #               drug =gsub("\\..*", "", nm_i['samples']), #datasets[[nm_i['dataset']]]$drug, 
    #               vol.normal = TRUE, 
    #               model.id = NULL,
    #               #control.col = "#a6611a",
    #               #treatment.col = "#018571", 
    #               major.line.size = 1, 
    #               patient.id =gsub("^.*\\.", "", nm_i['samples']),
    #               control.name = control_name,
    #               max.time = 60,
    #               SE.plot = "ribbon",
    #               title = paste0(nm_i['dataset'], "_", nm_i['samples'])) +
    #   labs(subtitle=subtitle) +
    #   ylim(-2,8) + xlim(0,60)
  }, error=function(e){NULL})
})

pdf(file.path(outdir, "nonmatching_preds.rf.pdf"), width = 20, height = 20)
cowplot::plot_grid(plotlist=pdxplots)
dev.off()


#############################
#### Plot Single Patient ####
patient_id = datasets$paclitaxel$patient_id[36]
patient_id = datasets$paclitaxel$patient_id[31]

# patient_id='X-1921'
Xeva::plotPDX(xeva, 
              # model.id = NULL, 
              # drug = datasets$paclitaxel$drug,
              patient.id =patient_id)
Xeva::plotPDX(xeva, 
              drug = datasets$paclitaxel$drug, 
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

idx <- c(1:30)
bpids <- datasets[['cfi945']]$batch.patients#[idx,]
bpids$pred <- cfi945_pred$predictions
pdf("~/Desktop/x.pdf", height = 20, width = 20)
lapply(idx, function(i){
  Xeva::plotPDX(xeva_945, drug = 'CFI-400945', 
                vol.normal = T, 
                model.id = NULL,
                #control.col = "#a6611a",
                #treatment.col = "#018571", 
                major.line.size = 1, 
                patient.id =bpids$patient[i],
                batch=bpids$batch[i],
                control.name = 'H2O',
                max.time = 60,
                SE.plot = "ribbon",
                title = paste0(bpids$patient[i], " - ", cfi945_pred$predictions[i])) +
    ylim(-2,8)
}) %>%
  cowplot::plot_grid(plotlist=.)

dev.off()



###############################
#### Create Feature Matrix ####
# time_unified <- seq(0, max(sapply(dfps, function(i) max(i$time))), by=2)

