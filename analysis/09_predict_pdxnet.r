library(PDXai)

## ------------------------------------------------------------------------------
## 09. Predict response classes for the PDXNet (HCI) batches
## ------------------------------------------------------------------------------
git_data_dir <- "~/git/PDXai/data-raw"

max_timepoints <- get0("max_timepoints", ifnotfound = 60)
time_unified   <- seq(0, max_timepoints, by = 2)
data_dir       <- get0("data_dir",   ifnotfound = ".")
outdir         <- get0("outdir",     ifnotfound = ".")
Vmethods_f     <- get0("Vmethods_f", ifnotfound = "models/Vmethods.mcgill.rds")
acqres_f       <- get0("acqres_f",   ifnotfound = "models/acqres.mcgill.rds")
pred_method    <- get0("pred_method", ifnotfound = "rf")   # figures in 07 use rf; also try xgboost

# "batch": one averaged control + treatment curve per model x drug (22 curves)
# "model": one curve pair per treated mouse, predictions aggregated back to the batch
exp_use <- get0("exp_use", ifnotfound = "model")
if (exp_use == "model") {
  if (!exists("pdxnet_dfps_mouse")) {
    tmp <- readRDS(file.path(gsub("-raw", "", git_data_dir), "pdxnet_dfps_mouse.rds"))
    pdxnet_dfps_mouse <- tmp$dfps; pdxnet_anno_mouse <- tmp$annotation
  }
  curves <- pdxnet_dfps_mouse
} else {
  if (!exists("pdxnet_dfps")) {
    tmp <- readRDS(file.path(gsub("-raw", "", git_data_dir), "pdxnet_dfps.reps.rds"))
    pdxnet_dfps <- tmp$dfps; pdxnet_anno <- tmp$annotation
  }
  curves <- pdxnet_dfps
}

# ---- 1. features---------------
feature_mats <- calculatePDXaiFeatures(
  dfps = list(pdxnet = curves),
  break.size = 10,
  time_unified = time_unified,
  window_size = 4,
  vc_thresholds = c(-70, -30, 30)
)
pdxnet_features <- as.data.frame(t(feature_mats$pdxnet))

# ---- 2. clean ----------
pdxnet_data <- validateData(pdxnet_features)          # no truth labels -> mrecist = NA

# ---- 3. regrowth (+/-) prediction-------------------
acqres_model <- readRDS(acqres_f)
pdxnet_data  <- predict_regrowth(data = pdxnet_data, model = acqres_model)

# ---- 4. response-class prediction -------------
Vmethods <- readRDS(Vmethods_f)
model    <- Vmethods[[pred_method]]$model

needed  <- names(workflows::extract_mold(model)$blueprint$ptypes$predictors)
missing <- setdiff(needed, colnames(pdxnet_data))
if (length(missing)) stop("Features missing vs. trained model: ", paste(missing, collapse = ", "))

pred <- get_confusion_matrix(model, pdxnet_data, get_cm = FALSE)$predictions
pred$pred_prob <- apply(pred[, grep("^\\.pred_(CR|PR|SD|PD|ND)$", colnames(pred))], 1, max)

# ---- 5. Xeva mRECIST  ---------------------
xeva_mrecist <- vapply(curves, function(d) {
  trx <- d[d$exp.type == "treatment", ]
  as.character(Xeva::mRECIST(time = trx$time, volume = trx$mean,
                             min.time = 10, return.detail = FALSE))
}, character(1))

prob_cols <- grep("^\\.pred_(CR|PR|SD|PD|ND)$", colnames(pred), value = TRUE)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ---- 6a. per-curve table  ---------
per_curve <- data.frame(sample = rownames(pdxnet_data),
                        pdxai = as.character(pred$.pred_class),
                        pred_prob = round(pred$pred_prob, 3),
                        regrowth = as.character(pdxnet_data$acqres),
                        xeva_mrecist = xeva_mrecist[rownames(pdxnet_data)],
                        round(pred[, prob_cols], 3), row.names = NULL)

if (exp_use == "model") {
  per_curve <- merge(pdxnet_anno_mouse, per_curve, by = "sample", sort = FALSE)
  per_curve$agree <- per_curve$pdxai == per_curve$xeva_mrecist
  write.csv(per_curve, file.path(outdir, paste0("pdxnet_pdxai_predictions_mouse_", pred_method, ".csv")),
            row.names = FALSE)

  # ---- 6b. aggregate to model x drug: mean class probabilities across mice ----
  agg <- do.call(rbind, lapply(split(per_curve, per_curve$batch), function(d) {
    p <- colMeans(d[, prob_cols, drop = FALSE])
    cls <- sub("^\\.pred_", "", names(p)[which.max(p)])
    votes <- table(d$pdxai)
    data.frame(batch = d$batch[1], model = d$model[1], drug = d$drug[1],
               n_mice = nrow(d), pdxai_meanprob = cls, pred_prob = round(max(p), 3),
               pdxai_vote = names(votes)[which.max(votes)],
               vote_frac = round(max(votes) / sum(votes), 2),
               xeva_mrecist_mouse_vote = names(sort(table(d$xeva_mrecist), decreasing = TRUE))[1],
               round(t(p), 3), row.names = NULL, check.names = FALSE)
  }))
  results <- agg
  write.csv(results, file.path(outdir, paste0("pdxnet_pdxai_predictions_batch_", pred_method, ".csv")),
            row.names = FALSE)
  print(per_curve[, c("sample", "pdxai", "pred_prob", "regrowth", "xeva_mrecist")])
  print(results[, c("batch", "n_mice", "pdxai_meanprob", "pred_prob", "pdxai_vote", "vote_frac")])
} else {
  results <- merge(pdxnet_anno, setNames(per_curve, sub("^sample$", "batch", names(per_curve))),
                   by = "batch", sort = FALSE)
  write.csv(results, file.path(outdir, paste0("pdxnet_pdxai_predictions_batch_", pred_method, ".csv")),
            row.names = FALSE)
  print(results[, c("batch", "pdxai", "pred_prob", "regrowth", "xeva_mrecist")])
  print(table(PDXai = results$pdxai, Xeva = results$xeva_mrecist))
}



# ---- 7. Plot the curves with their predicted class --------------------------
library(ggplot2)
plot_dfps <- if (exp_use == "model") pdxnet_dfps_mouse else pdxnet_dfps
plot_tbl  <- if (exp_use == "model") per_curve else results      # one row per plotted curve
plot_ids  <- if (exp_use == "model") plot_tbl$sample else plot_tbl$batch
plot_pred <- plot_tbl$pdxai
plot_prob <- plot_tbl$pred_prob

# 7a. One panel per curve (per mouse when exp_use = "model"), labelled with the call.
#     Panels follow the order of `plot_tbl`; sort it first to group them, e.g. by batch.
ord   <- order(plot_tbl$batch, plot_ids)
lbl   <- paste0(plot_ids, "\n", plot_pred, " (", plot_prob, ")")[ord]
p_curves <- ggPlotDrugCurve(obj = list(pdxnet = plot_dfps),
                            dataset  = rep("pdxnet", length(ord)),
                            sampleid = plot_ids[ord],
                            time_unified = time_unified,
                            facet_var = factor(lbl, levels = unique(lbl)),   # keep panel order
                            facet_row = NULL, facet_col = 6,
                            thresholds = c(30, -30, -70)) +
  theme(plot.title = element_blank(), legend.position = "bottom",
        strip.text = element_text(size = 7))
ggsave(file.path(outdir, paste0("pdxnet_curves_per_", if (exp_use == "model") "mouse" else "batch", ".pdf")),
       p_curves, width = 14, height = 2.3 * ceiling(length(ord) / 6), limitsize = FALSE)

# 7b. (exp_use = "model" only) One panel per model x drug: the control curve used for the
#     analysis (solid black) plus every treated mouse, coloured by its PDXai call.
#     With pairing = "control_mean" there is one control line; with "index" each
#     treated mouse's own control mouse is drawn.
plotPDXaiBatches <- function(dfps_mouse, per_curve, batch_summary = NULL,
                             time_unified = seq(0, 60, by = 2), ncol = 4,
                             thresholds = c(30, -30, -70), ylim = c(-110, 250),
                             class_cols = c(CR = "#00507A", PR = "#56B4E9", SD = "#F4A261",
                                            PD = "#9C3F00", ND = "#7F7F7F")) {
  .pf <- function(n) if (exists(n, mode = "function")) get(n, mode = "function") else getFromNamespace(n, "PDXai")
  .interp <- .pf(".getInterpolation"); .spl <- .pf(".fitSpline")
  .vc <- function(d) {                                   # same processing as the features
    x <- .spl(.interp(d, time_unified), spar = 0.3)
    x$vc1 <- Xeva::mRECIST(time = x$time, volume = x$x1, return.detail = TRUE)$volume.change
    x$vc2 <- Xeva::mRECIST(time = x$time, volume = x$x2, return.detail = TRUE)$volume.change
    x
  }
  per_curve$pdxai <- factor(per_curve$pdxai, levels = names(class_cols))

  rows <- lapply(seq_len(nrow(per_curve)), function(i) {
    r <- per_curve[i, ]; x <- .vc(dfps_mouse[[r$sample]])
    ckey <- if ("control_mouse" %in% names(r) && !is.na(r$control_mouse)) r$control_mouse else "mean"
    list(trx = data.frame(batch = r$batch, sample = r$sample, pdxai = r$pdxai,
                          time = x$time, vc = x$vc2),
         ctl = data.frame(batch = r$batch, ckey = ckey, time = x$time, vc = x$vc1))
  })
  trx <- do.call(rbind, lapply(rows, `[[`, "trx"))
  ctl <- do.call(rbind, lapply(rows, `[[`, "ctl"))
  ctl <- ctl[!duplicated(ctl[, c("batch", "ckey", "time")]), ]

  if (!is.null(batch_summary)) {                         # panel titles with the aggregated call
    ttl <- setNames(paste0(batch_summary$batch, "\n", batch_summary$pdxai_meanprob, " (",
                           batch_summary$pred_prob, "); vote ", batch_summary$pdxai_vote, " ",
                           batch_summary$vote_frac, "; n=", batch_summary$n_mice),
                    batch_summary$batch)
  } else ttl <- setNames(unique(per_curve$batch), unique(per_curve$batch))
  lv <- unname(ttl[unique(per_curve$batch)])
  trx$panel <- factor(ttl[trx$batch], levels = lv); ctl$panel <- factor(ttl[ctl$batch], levels = lv)

  ggplot() +
    geom_hline(yintercept = thresholds, linetype = "dashed", colour = "grey70", linewidth = 0.4) +
    geom_line(data = ctl, aes(time, vc, group = interaction(panel, ckey), linetype = "control"),
              colour = "black", linewidth = 0.9) +
    geom_line(data = trx, aes(time, vc, group = sample, colour = pdxai), linewidth = 0.7, alpha = 0.85) +
    facet_wrap(~panel, ncol = ncol, drop = FALSE) +
    scale_colour_manual(values = class_cols, name = "PDXai (treated)", drop = FALSE) +
    scale_linetype_manual(values = c(control = "solid"), name = NULL) +
    coord_cartesian(ylim = ylim) +
    labs(x = "Time (days)", y = "Volume change (%)") +
    theme_classic(base_size = 11) +
    theme(strip.text = element_text(size = 7), strip.background = element_blank(),
          legend.position = "bottom")
}

if (exp_use == "model") {
  p_batch <- plotPDXaiBatches(pdxnet_dfps_mouse, per_curve, batch_summary = results,
                              time_unified = time_unified, ncol = 4)
  ggsave(file.path("~/Downloads", "pdxnet_curves_per_batch_by_prediction.pdf"),
         p_batch, width = 12, height = 2.8 * ceiling(nrow(results) / 4), limitsize = FALSE)
}





