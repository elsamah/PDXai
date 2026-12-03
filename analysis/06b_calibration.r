## ------------------------------------------------------------------------------
## 06b. Calibration of PDXai class probabilities
## ------------------------------------------------------------------------------
## Reviewer: "posterior probabilities are called confidence scores ... calibration is
## never assessed. Add a reliability diagram, Brier score or ECE, and recalibrate if
## needed; otherwise do not describe the outputs as confidence estimates."
##
##  1. Top-label reliability diagram
##  2. ECE (equal-width and equal-mass bins), log-loss, with
##     patient-clustered bootstrap CIs
##  3. Recalibration by temperature scaling


library(dplyr)
library(ggplot2)

CAL_METHODS <- get0("CAL_METHODS", ifnotfound = c("rf", "xgboost"))   # models shown in the figure
tau_grid    <- c(0.5, 0.6, 0.7, 0.8, 0.9)
n_boot      <- 2000
cal_seed    <- 1234

# ---- helpers ----------------------------------------------------------------
.prep <- function(fp) {
  pc <- grep("^\\.pred_(CR|PR|SD|PD|ND)$", colnames(fp), value = TRUE)
  P  <- as.matrix(fp[, pc]); colnames(P) <- sub("^\\.pred_", "", pc)
  P  <- P / rowSums(P)                                   # probs were rounded to 4 dp
  y  <- factor(as.character(fp$reported), levels = colnames(P))
  ok <- !is.na(y)
  list(P = P[ok, , drop = FALSE], y = y[ok], meta = fp[ok, c("dataset", "samples")])
}
.onehot  <- function(y, cls) outer(as.character(y), cls, `==`) * 1
.conf    <- function(P) apply(P, 1, max)
.correct <- function(P, y) colnames(P)[max.col(P, ties.method = "first")] == as.character(y)
.patient <- function(s) ifelse(grepl("X-[0-9]+", s), sub(".*(X-[0-9]+).*", "\\1", s), s)

# brier   <- function(P, y) mean(rowSums((P - .onehot(y, colnames(P)))^2))          # multiclass, range 0-2
logloss <- function(P, y) -mean(log(pmax(rowSums(P * .onehot(y, colnames(P))), 1e-6)))
ece <- function(conf, ok, bins = 10, scheme = c("width", "mass")) {
  scheme <- match.arg(scheme)
  br <- if (scheme == "width") seq(0, 1, length.out = bins + 1) else
    unique(quantile(conf, seq(0, 1, length.out = bins + 1)))
  b <- cut(conf, br, include.lowest = TRUE)
  d <- data.frame(b, conf, ok) |> group_by(b) |>
    summarise(n = n(), c = mean(conf), a = mean(ok), .groups = "drop")
  sum(d$n / sum(d$n) * abs(d$a - d$c))
}
metrics <- function(P, y) c(n = nrow(P), accuracy = mean(.correct(P, y)), mean_conf = mean(.conf(P)),
                            ECE = ece(.conf(P), .correct(P, y)),
                            ECE_mass = ece(.conf(P), .correct(P, y), scheme = "mass"), # Brier = brier(P, y),
                            LogLoss = logloss(P, y))

# temperature scaling: p_k ∝ p_k^(1/T). T > 1 softens (model was overconfident), T < 1 sharpens.
.temp_apply <- function(P, T) {
  L <- log(pmax(P, 1e-6)) / T; L <- L - apply(L, 1, max); E <- exp(L); E / rowSums(E)
}
.fit_T <- function(P, y) {
  Y <- .onehot(y, colnames(P))
  nll <- function(lT) -mean(log(pmax(rowSums(.temp_apply(P, exp(lT)) * Y), 1e-12)))
  exp(optimize(nll, c(log(0.05), log(20)))$minimum)
}
# cross-fit by patient: every curve is recalibrated with a T learned WITHOUT its patient
.crossfit <- function(P, y, groups, k = 10, seed = cal_seed) {
  set.seed(seed)
  g <- unique(groups); k <- min(k, length(g))
  fold <- setNames(sample(rep_len(seq_len(k), length(g))), g)[groups]
  Q <- P; Ts <- rep(NA_real_, k)
  for (i in seq_len(k)) {
    te <- fold == i; if (!any(te) || all(te)) next
    Ts[i] <- .fit_T(P[!te, , drop = FALSE], y[!te])
    Q[te, ] <- .temp_apply(P[te, , drop = FALSE], Ts[i])
  }
  list(Q = Q, T = Ts)
}
.boot_ci <- function(P, y, groups, fun, B = n_boot, seed = cal_seed) {      # cluster bootstrap
  set.seed(seed); g <- unique(groups); idx <- split(seq_along(groups), groups)
  v <- replicate(B, { s <- sample(g, replace = TRUE); i <- unlist(idx[s]); fun(P[i, , drop = FALSE], y[i]) })
  quantile(v, c(0.025, 0.975), na.rm = TRUE)
}
.wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n
  c(lo = (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    hi = (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d)
}
rel_bins <- function(P, y, bins = 10) {
  conf <- .conf(P); ok <- .correct(P, y)
  b <- cut(conf, seq(0, 1, length.out = bins + 1), include.lowest = TRUE)
  d <- data.frame(b, conf, ok) |> group_by(b) |>
    summarise(n = n(), conf = mean(conf), acc = mean(ok), k = sum(ok), .groups = "drop")
  ci <- t(mapply(.wilson, d$k, d$n)); d$lo <- ci[, "lo"]; d$hi <- ci[, "hi"]; d
}

# ---- run --------------------------------------------------------------------
sim_ids <- if (exists("nd_df")) as.character(nd_df$UID) else character()   # simulated ND curves
ds_lab  <- c(balanced = "PDXE_Balanced (held-out test)", paclitaxel_byl719 = "PDXE_Validation (external)")

res <- list(); relb <- list(); thr <- list(); scalers <- list()
for (m in names(Vmethods)) {
  d <- .prep(Vmethods[[m]]$full_preds)
  use <- !d$meta$samples %in% sim_ids                     # real curves only: simulated ND is trivially easy
  P <- d$P[use, , drop = FALSE]; y <- d$y[use]; meta <- d$meta[use, ]
  grp <- .patient(meta$samples)
  cf  <- .crossfit(P, y, grp)
  scalers[[m]] <- .fit_T(P, y)                            # final scaler, fit on all labelled held-out data

  for (ver in c("Raw", "Recalibrated")) {
    Q <- if (ver == "Raw") P else cf$Q
    for (ds in c(unique(meta$dataset), "Pooled")) {
      i <- if (ds == "Pooled") rep(TRUE, nrow(Q)) else meta$dataset == ds
      mt <- metrics(Q[i, , drop = FALSE], y[i])
      ci_e <- .boot_ci(Q[i, , drop = FALSE], y[i], grp[i], function(p, yy) ece(.conf(p), .correct(p, yy)))
      # ci_b <- .boot_ci(Q[i, , drop = FALSE], y[i], grp[i], brier)
      res[[length(res) + 1]] <- data.frame(method = m, version = ver, dataset = ds, t(round(mt, 4)),
                                           ECE_lo = ci_e[1], ECE_hi = ci_e[2],row.names = NULL)
                                           # Brier_lo = ci_b[1], Brier_hi = ci_b[2], row.names = NULL)
      if (m %in% CAL_METHODS && ds != "Pooled") {
        relb[[length(relb) + 1]] <- cbind(method = m, version = ver, dataset = ds, rel_bins(Q[i, , drop = FALSE], y[i]))
        cf_i <- .conf(Q[i, , drop = FALSE]); ok_i <- .correct(Q[i, , drop = FALSE], y[i])
        for (tau in tau_grid) {
          fl <- cf_i < tau
          thr[[length(thr) + 1]] <- data.frame(method = m, version = ver, dataset = ds, tau = tau,
                                               n = length(fl), n_flagged = sum(fl), frac_flagged = round(mean(fl), 3),
                                               acc_flagged = if (any(fl)) round(mean(ok_i[fl]), 3) else NA,
                                               acc_unflagged = if (any(!fl)) round(mean(ok_i[!fl]), 3) else NA)
        }
      }
    }
  }
  message(m, ": fitted temperature T = ", round(scalers[[m]], 2),
          if (scalers[[m]] > 1) " (raw probabilities overconfident)" else " (raw probabilities underconfident)")
}
cal_metrics <- bind_rows(res); cal_bins <- bind_rows(relb); cal_thresholds <- bind_rows(thr)
print(cal_metrics |> filter(method %in% CAL_METHODS), row.names = FALSE)

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.csv(cal_metrics,    file.path(outdir, "calibration_metrics.csv"),    row.names = FALSE)
write.csv(cal_thresholds, file.path(outdir, "calibration_thresholds.csv"), row.names = FALSE)
saveRDS(scalers, file.path(outdir, "temperature_scalers.rds"))

# ---- reliability diagram ----------------------------------------------------
cal_bins$dataset_lab <- ifelse(cal_bins$dataset %in% names(ds_lab), ds_lab[cal_bins$dataset], cal_bins$dataset)
cal_bins$version <- factor(cal_bins$version, levels = c("Raw", "Recalibrated"))
mk_rel <- function(meth) {
  b <- filter(cal_bins, method == meth)
  r <- ggplot(b, aes(conf, acc)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.015, colour = "grey55") +
    geom_line(colour = "#185FA5") + geom_point(aes(size = n), colour = "#185FA5") +
    facet_grid(version ~ dataset_lab) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_size_area(max_size = 4, name = "curves / bin") +
    labs(x = "Predicted probability of top class", y = "Observed accuracy", title = meth) +
    theme_classic(base_size = 10) + theme(strip.background = element_blank(), legend.position = "right")
  h <- ggplot(b, aes(conf, n)) + geom_col(width = 0.08, fill = "grey60", position = "identity") +
    facet_grid(version ~ dataset_lab, scales = "free_y") + xlim(0, 1) +
    labs(x = "Predicted probability of top class", y = "Curves") +
    theme_classic(base_size = 9) + theme(strip.text = element_blank(), strip.background = element_blank())
  cowplot::plot_grid(r, h, ncol = 1, rel_heights = c(2.2, 1), align = "v", axis = "lr")
}
for (m in CAL_METHODS) {
  pdf(file.path(outdir, paste0("calibration_reliability_", m, ".pdf")), width = 8, height = 10)
  print(mk_rel(m)); dev.off()
}

# recalibrate_preds <- function(pred, method = "rf",
#                               scalers=NULL, scalers_f=NULL, outdir=NULL) {
#   .temp_apply <- function(P, T) {
#     L <- log(pmax(P, 1e-6)) / T
#     L <- L - apply(L, 1, max)
#     E <- exp(L)
#     E / rowSums(E)
#   }
#   if(is.null(scalers) & is.null(scalers_f)){
#     if(file.exists(file.path(outdir, "temperature_scalers.rds"))){
#       scalers <- readRDS(file.path(outdir, "temperature_scalers.rds"))
#     }
#   }
#
#   pc <- grep("^\\.pred_(CR|PR|SD|PD|ND)$", colnames(pred), value = TRUE)
#   Q  <- .temp_apply(as.matrix(pred[, pc]), scalers[[method]])
#   pred[, pc] <- Q
#   pred$.pred_class <- factor(sub("^\\.pred_", "", pc[max.col(Q, ties.method = "first")]),
#                              levels = levels(pred$.pred_class))
#   pred$pred_prob <- apply(Q, 1, max)
#   pred
# }
