library(PDXai)

# ------------------------------------------------------------------------------
# Calculate PDXai features
# ------------------------------------------------------------------------------
time_unified <- seq(0, max_timepoints, by = 2)

feature_mats <- calculatePDXaiFeatures(
  dfps = dfps,
  break.size = 10,
  time_unified = time_unified,
  window_size = 4,
  vc_thresholds = c(-70, -30, 30)
)

saveRDS(feature_mats, file = file.path(data_dir, "feature_matrices.rds"))
