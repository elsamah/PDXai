## ------------------------------------------------------------------------------
## 12. Performance scoring: PDXai vs PDX-mRECIST
## ------------------------------------------------------------------------------
## Reviewer points addressed
##  (a) four-class comparison (CR/PR/SD/PD); curves whose reference label is ND are
##      excluded from it, and ND detection is reported separately
##  (b) ONE metric function applied identically to every method, including mRECIST
##  (c) 95% CIs (bootstrap stratified by reference class) and paired tests
##  (d) full confusion matrices
##
## METRIC DEFINITIONS
##   Evaluation set : curves whose reference label is CR, PR, SD or PD.
##   TP_k, FP_k, FN_k : per class k of those four, from the confusion matrix.
##   F1_k           = 2 TP_k / (2 TP_k + FP_k + FN_k); NA if class k has no reference curves.
##   Macro-F1       = unweighted mean of F1_k over the classes
##   Balanced acc.  = mean per-class recall over the same classes.
##   Accuracy       = correct / all evaluation curves.
##   Kappa          = (acc - pe) / (1 - pe); pe from the row/column marginals.
##   nd_pred_rule   = "error"   : an ML call of ND on a real (non-ND) curve is a misclassification
##                  = "forced4" : sensitivity analysis; ML class = argmax over the four classes

CLS <- c("CR", "PR", "SD", "PD")
ALL <- c(CLS, "ND")
DS  <- c(balanced = "test", paclitaxel_byl719 = "ext")      # -> MLtest / MLext naming used by Fig. 2
n_boot       <- get0("n_boot", ifnotfound = 2000)
seed         <- get0("seed", ifnotfound = 1234)
nd_pred_rule <- get0("nd_pred_rule", ifnotfound = "error")
primary      <- get0("primary", ifnotfound = "rf")          # the model reported as "PDXai"
n_top        <- 3                                           # top models to compare with each other
outdir       <- get0("outdir", ifnotfound = ".")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
V <- V_cal
# ---- 1. align every method's calls to the same curves ------------------------
key <- function(fp) paste(fp$dataset, fp$samples, sep = "||")
fp0 <- V[[1]]$full_preds
master <- data.frame(key = key(fp0), dataset = as.character(fp0$dataset),
                     truth = as.character(fp0$reported), mrecist = as.character(fp0$xeva),
                     stringsAsFactors = FALSE)
.calls <- function(fp, rule) {
  i <- match(master$key, key(fp)); stopifnot(!anyNA(i))
  if (rule == "forced4")
    CLS[max.col(as.matrix(fp[i, paste0(".pred_", CLS)]), ties.method = "first")]
  else as.character(fp$prediction[i])
}

# experiments that don't have enough time after day10 to perform mRECIST
bad <- V[[1]]$full_preds$samples[which(is.na(V[[1]]$full_preds$xeva))]
bad <- c("paclitaxel.X-1869","paclitaxel.X-1499","paclitaxel.X-1442",
         "BYL719.X-1499","BYL719.X-1934","BYL719.X-1329")
# d   <- dfps[["paclitaxel_byl719"]][[bad[3]]]
# trx <- d[d$exp.type == "treatment", ]
# range(trx$time)
# Xeva::mRECIST(trx$time, trx$mean, min.time = 10, return.detail = TRUE)

pred_orig <- sapply(V, function(v) .calls(v$full_preds, "error"))     # as predicted (may be ND)
pred_eval <- sapply(V, function(v) .calls(v$full_preds, nd_pred_rule))
nonna_idx <- which(!is.na(master$mrecist))
master <- master[nonna_idx,]
pred_orig <- cbind(pred_orig[nonna_idx,], mRECIST = master$mrecist)
pred_eval <- cbind(pred_eval[nonna_idx,], mRECIST = master$mrecist)
stopifnot(!anyNA(pred_orig), !anyNA(pred_eval))

methods_all <- colnames(pred_eval)

# ---- 2. the single metric function -------------------------------------------
perf <- function(truth, pred) {
  truth <- factor(truth, levels = CLS); pred <- factor(pred, levels = ALL)
  Tb <- table(truth, pred)
  n <- sum(Tb); sup <- rowSums(Tb)
  tp <- diag(Tb[, CLS, drop = FALSE]); predn <- colSums(Tb)[CLS]
  fp <- predn - tp; fn <- sup - tp
  f1 <- 2 * tp / (2 * tp + fp + fn); f1[sup == 0] <- NA
  has <- sup > 0
  acc <- sum(tp) / n
  pe  <- sum(sup * predn) / n^2
  c(setNames(f1, paste0("F1_", CLS)),
    Balanced_Accuracy = mean((tp / sup)[has]),
    Macro_F1 = mean(f1[has]),
    Accuracy = acc,
    Kappa = if (pe < 1) (acc - pe) / (1 - pe) else NA_real_)
}
boot_idx <- function(truth, B) {
  # stratified by reference class
  replicate(B, unlist(lapply(split(seq_along(truth), truth), function(i) {
    i[sample.int(length(i), replace = TRUE)]
    })), simplify = FALSE)
}

.q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))

# ---- 3. four-class scoring with stratified bootstrap CIs ----------------------
set.seed(seed)
res <- list(); boots <- list(); idxs <- list(); evalrows <- list()
for (ds in names(DS)) {
  e <- which(master$dataset == ds & master$truth %in% CLS); evalrows[[ds]] <- e
  truth <- master$truth[e]
  idxs[[ds]] <- boot_idx(truth, n_boot)
  for (m in methods_all) {
    p <- pred_eval[e, m]
    est <- perf(truth, p)
    bt  <- t(vapply(idxs[[ds]], function(i) perf(truth[i], p[i]), numeric(length(est))))
    boots[[paste(ds, m, sep = "|")]] <- bt
    res[[length(res) + 1]] <- data.frame(dataset = ds, method = m, metric = names(est), n_eval = length(e),
                                         estimate = est, lo = apply(bt, 2, .q, 0.025), hi = apply(bt, 2, .q, 0.975),
                                         row.names = NULL)
  }
}
perf_ci <- do.call(rbind, res)
write.csv(perf_ci, file.path(outdir, "performance_4class_ci.csv"), row.names = FALSE)

# per-class support + exact (Clopper-Pearson) CI on recall. The bootstrap is degenerate at
# F1 = 1.00 (CI [1,1]); the exact interval is the honest statement for small classes.
support <- do.call(rbind, lapply(names(DS), function(ds) {
  e <- evalrows[[ds]]; truth <- master$truth[e]
  do.call(rbind, lapply(methods_all, function(m) do.call(rbind, lapply(CLS, function(k) {
    n <- sum(truth == k); if (n == 0) return(NULL)
    x <- sum(pred_eval[e, m][truth == k] == k); ci <- binom.test(x, n)$conf.int
    data.frame(dataset = ds, method = m, class = k, n_reference = n, n_correct = x,
               recall = x / n, recall_lo = ci[1], recall_hi = ci[2])
  }))))
}))
write.csv(support, file.path(outdir, "performance_per_class_support.csv"), row.names = FALSE)

# ---- 4. paired comparisons ----------------------------------------------------
mf <- aggregate(estimate ~ method, perf_ci[perf_ci$metric == "Macro_F1" & perf_ci$method != "mRECIST", ], mean)
top <- head(mf$method[order(-mf$estimate)], n_top)
contrasts <- unique(c(lapply(unique(c(primary, top)), function(a) c(a, "mRECIST")),     # each vs mRECIST
                      if (length(top) > 1) split(t(combn(top, 2)), seq_len(nrow(t(combn(top, 2)))))))
contrasts <- Filter(function(z) length(z) == 2, contrasts)
cmp <- list()
for (ds in names(DS)) {
  e <- evalrows[[ds]]; truth <- master$truth[e]
  for (cc in contrasts) {
    A <- cc[1]; B <- cc[2]
    ok <- pred_eval[e, A] == truth; ok2 <- pred_eval[e, B] == truth
    b <- sum(ok & !ok2); c_ <- sum(!ok & ok2)                                   # discordant pairs
    p_mc <- if (b + c_ == 0) 1 else binom.test(b, b + c_, 0.5)$p.value            # exact McNemar
    for (met in c("Macro_F1", "Accuracy")) {
      d <- boots[[paste(ds, A, sep = "|")]][, met] - boots[[paste(ds, B, sep = "|")]][, met]
      d0 <- perf_ci$estimate[perf_ci$dataset == ds & perf_ci$method == A & perf_ci$metric == met] -
        perf_ci$estimate[perf_ci$dataset == ds & perf_ci$method == B & perf_ci$metric == met]
      cmp[[length(cmp) + 1]] <- data.frame(dataset = ds, A = A, B = B, metric = met, delta = d0,
                                           lo = .q(d, 0.025), hi = .q(d, 0.975),
                                           p_boot = min(1, 2 * (1 + min(sum(d <= 0), sum(d >= 0))) / (n_boot + 1)),
                                           A_only_correct = b, B_only_correct = c_, p_mcnemar = if (met == "Accuracy") p_mc else NA)
    }
  }
}
paired <- do.call(rbind, cmp)
paired$p_boot_holm    <- p.adjust(paired$p_boot, "holm")
paired$p_mcnemar_holm <- NA; i <- !is.na(paired$p_mcnemar); paired$p_mcnemar_holm[i] <- p.adjust(paired$p_mcnemar[i], "holm")
write.csv(paired, file.path(outdir, "performance_paired_tests.csv"), row.names = FALSE)

# ---- 5. ND detection, reported separately ------------------------------------
nd <- do.call(rbind, lapply(names(DS), function(ds) {
  r <- master$dataset == ds; isnd <- master$truth[r] == "ND"
  do.call(rbind, lapply(methods_all, function(m) {
    calledND <- pred_orig[r, m] == "ND"
    tp <- sum(calledND & isnd); fn <- sum(!calledND & isnd); fp <- sum(calledND & !isnd); tn <- sum(!calledND & !isnd)
    ci <- function(x, n) if (n > 0) binom.test(x, n)$conf.int else c(NA, NA)
    data.frame(dataset = ds, method = m, n_ND_reference = sum(isnd), n_other = sum(!isnd),
               sensitivity = if (sum(isnd)) tp / sum(isnd) else NA, sens_lo = ci(tp, sum(isnd))[1], sens_hi = ci(tp, sum(isnd))[2],
               specificity = tn / sum(!isnd), spec_lo = ci(tn, sum(!isnd))[1], spec_hi = ci(tn, sum(!isnd))[2],
               precision = if (tp + fp) tp / (tp + fp) else NA,
               F1_ND = if (sum(isnd) > 0) 2 * tp / (2 * tp + fp + fn) else NA)   # undefined without ND references
  }))
}))
# mRECIST has no ND output, so its sensitivity (0) and specificity (1) hold by construction:
# there is nothing to estimate, so no interval is reported for it.
nd$note <- ifelse(nd$method == "mRECIST", "mRECIST has no ND output (sensitivity 0 by construction)", "")
nd[nd$method == "mRECIST", c("sens_lo", "sens_hi", "spec_lo", "spec_hi")] <- NA

write.csv(nd, file.path(outdir, "performance_ND_detection.csv"), row.names = FALSE)

# ---- 6. confusion matrices for the supplement --------------------------------
.conf_long <- function(truth, pred, lv_t, lv_p, ds, m) {
  t <- as.data.frame(table(reference = factor(truth, levels = lv_t), predicted = factor(pred, levels = lv_p)),
                     responseName = "n"); cbind(dataset = ds, method = m, t)
}
conf_all <- do.call(rbind, lapply(names(DS), function(ds) {                      # all curves, as predicted, incl. ND
  r <- master$dataset == ds
  do.call(rbind, lapply(methods_all, function(m) .conf_long(master$truth[r], pred_orig[r, m], ALL, ALL, ds, m)))
}))
conf_4 <- do.call(rbind, lapply(names(DS), function(ds) {                        # the four-class evaluation set
  e <- evalrows[[ds]]
  do.call(rbind, lapply(methods_all, function(m) .conf_long(master$truth[e], pred_eval[e, m], CLS, ALL, ds, m)))
}))
write.csv(conf_all, file.path(outdir, "confusion_all_curves_long.csv"), row.names = FALSE)
write.csv(conf_4,   file.path(outdir, "confusion_4class_eval_long.csv"), row.names = FALSE)
conf_wide <- function(method, dataset, which = c("4class", "all")) {            # for printing a table
  d <- if (match.arg(which) == "4class") conf_4 else conf_all
  d <- d[d$method == method & d$dataset == dataset, ]
  xtabs(n ~ reference + predicted, d)
}

# ---- 7. drop-in `perf_summary` for the existing Fig. 2 code ------------------
# Same layout as before (rows "MLtest.F1_CR", ..., "mRext.Kappa"; columns = ML methods), so
# the panel A/B code in 07_generate_figures.r runs unchanged but with the corrected scores.
mets <- c(paste0("F1_", CLS), "Balanced_Accuracy", "Macro_F1", "Accuracy", "Kappa")
.val <- function(ds, m) setNames(perf_ci$estimate[perf_ci$dataset == ds & perf_ci$method == m], perf_ci$metric[perf_ci$dataset == ds & perf_ci$method == m])[mets]
perf_summary <- sapply(names(V), function(m)
  c(setNames(.val("balanced", m), paste0("MLtest.", mets)), setNames(.val("paclitaxel_byl719", m), paste0("MLext.", mets)),
    setNames(.val("balanced", "mRECIST"), paste0("mRtest.", mets)), setNames(.val("paclitaxel_byl719", "mRECIST"), paste0("mRext.", mets))))
perf_summary <- round(perf_summary, 3)

# ---- 8. console summary -------------------------------------------------------
fmt <- function(ds, m, met) { r <- perf_ci[perf_ci$dataset == ds & perf_ci$method == m & perf_ci$metric == met, ]
sprintf("%.3f [%.3f-%.3f]", r$estimate, r$lo, r$hi) }
tab <- do.call(rbind, lapply(names(DS), function(ds) data.frame(dataset = ds, method = methods_all,
                                                                n = length(evalrows[[ds]]), Macro_F1 = sapply(methods_all, function(m) fmt(ds, m, "Macro_F1")),
                                                                Accuracy = sapply(methods_all, function(m) fmt(ds, m, "Accuracy")),
                                                                Kappa = sapply(methods_all, function(m) fmt(ds, m, "Kappa")), row.names = NULL)))
print(tab, row.names = FALSE)
message("\nPaired tests (", paste(top, collapse = ", "), " + ", primary, " vs mRECIST):")
print(paired[paired$metric == "Accuracy", c("dataset", "A", "B", "delta", "lo", "hi", "A_only_correct", "B_only_correct", "p_mcnemar_holm")], row.names = FALSE)
message("\nND detection:"); print(nd[nd$method %in% c(primary, "mRECIST"), -ncol(nd)], row.names = FALSE)
