# ------------------------------------------------------------------------------
# 14. Recalibrate classification probabilites
# ------------------------------------------------------------------------------
message("Recalibrating classification probabilities")
scalers <- readRDS(file.path(outdir, "temperature_scalers.rds"))
V_cal <- Vmethods
for (m in names(Vmethods)) {
  V_cal[[m]]$full_preds <- recalibrate_preds(Vmethods[[m]]$full_preds, m,
                                             scalers = scalers)
  V_cal[[m]]$pred       <- recalibrate_preds(Vmethods[[m]]$pred, m,
                                             scalers = scalers)
}
