## ------------------------------------------------------------------------------
## 08. Build PDXai-format curves from the PDXNet PDTC export
## ------------------------------------------------------------------------------
## Output: `pdxnet_dfps`, a named list with one element per model x drug study
## (a "batch" in Xeva terms). Each element is a data.frame with the same columns
## Xeva::getExperiment(...)$batch returns and PDXai consumes:
##     time, mean, upper, lower, exp.type ('control' | 'treatment'), drug.name
## so it can be dropped in wherever `dfps$cfi945` is used. No Xeva object is needed:
## PDXai only reads these data.frames (Xeva is still needed for Xeva::mRECIST()).
##
##   `mouse.id` is unique within a model x drug study and
##   control / treated mice are NOT one-to-one (e.g. 6 control vs 3 treated), so
##   there is no per-mouse pairing.

buildPDXNetCurves <- function(csv,
                              max_time = 60,
                              min_timepoints = 2,
                              split_followup = TRUE,
                              followup_gap = 7) {
  raw <- utils::read.csv(csv, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c("PDXNet_Model_ID", "Patient_ID", "AgentName", "Study_by_drug",
            "mouse.id", "OBS_DAY", "TUMOR_VOL", "Type",
            "Dose.Level", "Route", "Frequency")
  miss <- setdiff(need, names(raw))
  if (length(miss)) stop("CSV is missing columns: ", paste(miss, collapse = ", "))

  raw$TUMOR_VOL <- suppressWarnings(as.numeric(raw$TUMOR_VOL))
  n_na <- sum(is.na(raw$TUMOR_VOL))
  raw <- raw[!is.na(raw$TUMOR_VOL), ]          # unmeasured visits carry no information
  message(n_na, " rows with missing tumor volume dropped.")

  raw$exp.type <- ifelse(tolower(raw$Type) == "control", "control", "treatment")
  studies <- split(raw, paste(raw$PDXNet_Model_ID, raw$Study_by_drug, sep = "|"))

  .arm_curve <- function(d, day0) {
    if (!nrow(d)) return(NULL)
    d$time <- d$OBS_DAY - day0
    agg <- do.call(rbind, lapply(split(d, d$time), function(x) {
      data.frame(time = x$time[1], mean = mean(x$TUMOR_VOL),
                 sd = if (nrow(x) > 1) stats::sd(x$TUMOR_VOL) else NA_real_,
                 n = nrow(x))
    }))
    agg[order(agg$time), ]
  }

  dfps <- list()
  ann  <- list()
  dropped <- character()

  for (s in studies) {
    model <- s$PDXNet_Model_ID[1]
    drug  <- s$AgentName[1]
    day0  <- min(s$OBS_DAY)                    # baseline -> time 0 (PDXE/Xeva curves start at 0)
    ctrl  <- s[s$exp.type == "control", ]
    trx   <- s[s$exp.type == "treatment", ]

    # Optional: treated mice followed far past the last control measurement
    # (HCI-023 / Birinapant has 5 such mice to day 145). Mixing them into the same
    # daily mean changes the cohort composition from day to day, so split them out.
    trx_groups <- list(main = trx)
    if (split_followup && nrow(ctrl) && nrow(trx)) {
      last_day <- tapply(trx$OBS_DAY, trx$mouse.id, max)
      ext_mice <- names(last_day)[last_day > max(ctrl$OBS_DAY) + followup_gap]
      if (length(ext_mice) && length(ext_mice) < length(last_day)) {
        trx_groups <- list(main = trx[!trx$mouse.id %in% ext_mice, ],
                           ext  = trx[trx$mouse.id %in% ext_mice, ])
      }
    }

    for (g in names(trx_groups)) {
      bid <- paste0(model, ".", drug, if (g == "ext") "-ext" else "")
      cc  <- .arm_curve(ctrl[ctrl$OBS_DAY - day0 <= max_time, ], day0)
      tc  <- .arm_curve(trx_groups[[g]][trx_groups[[g]]$OBS_DAY - day0 <= max_time, ], day0)

      if (is.null(cc) || is.null(tc) ||
          nrow(cc) <= min_timepoints || nrow(tc) <= min_timepoints) {
        dropped <- c(dropped, paste0(bid, " (too few timepoints / missing arm)")); next
      }
      if (cc$mean[1] <= 0 || tc$mean[1] <= 0) {
        dropped <- c(dropped, paste0(bid, " (zero baseline volume)")); next
      }

      mk <- function(a, type) data.frame(time = a$time, mean = a$mean,
                                         upper = a$mean + a$sd, lower = a$mean - a$sd,
                                         exp.type = type, drug.name = drug,
                                         stringsAsFactors = FALSE)
      dfps[[bid]] <- rbind(mk(cc, "control"), mk(tc, "treatment"))
      rownames(dfps[[bid]]) <- NULL

      t1 <- trx_groups[[g]][1, ]
      ann[[bid]] <- data.frame(
        batch = bid, model = model, patient_id = t1$Patient_ID, drug = drug,
        dose = t1$Dose.Level, route = t1$Route, frequency = t1$Frequency,
        n_control = max(cc$n), n_treated = max(tc$n),
        last_day_control = max(cc$time), last_day_treated = max(tc$time),
        cohort = g, stringsAsFactors = FALSE)
    }
  }
  if (length(dropped)) message("Dropped batches:\n  ", paste(dropped, collapse = "\n  "))
  list(dfps = dfps, annotation = do.call(rbind, ann))
}

## ------------------------------------------------------------------------------
## Mouse-level curves (the exp_use = "model" analogue)
## ------------------------------------------------------------------------------
## One control/treatment pair per TREATED mouse, named "<model>.<drug>.m<k>"
##   pairing = "control_mean": each treated mouse is paired with the mean curve of
##             its study's control mice.
##   pairing = "index":        treated mouse k is paired with control mouse k (by
##             order of mouse.id), pairing is arbitrary due to no real match
buildPDXNetMouseCurves <- function(csv, max_time = 60, min_timepoints = 2,
                                   pairing = c("control_mean", "index"),
                                   split_followup = TRUE, followup_gap = 7) {
  pairing <- match.arg(pairing)
  raw <- utils::read.csv(csv, check.names = FALSE, stringsAsFactors = FALSE)
  raw$TUMOR_VOL <- suppressWarnings(as.numeric(raw$TUMOR_VOL))
  raw <- raw[!is.na(raw$TUMOR_VOL), ]
  raw$exp.type <- ifelse(tolower(raw$Type) == "control", "control", "treatment")
  studies <- split(raw, paste(raw$PDXNet_Model_ID, raw$Study_by_drug, sep = "|"))

  .mean_curve <- function(d) {
    a <- do.call(rbind, lapply(split(d, d$time), function(x)
      data.frame(time = x$time[1], mean = mean(x$TUMOR_VOL))))
    a[order(a$time), ]
  }
  .mouse_curve <- function(d) { d <- d[order(d$time), ]; data.frame(time = d$time, mean = d$TUMOR_VOL) }
  .mk <- function(a, type, drug) data.frame(time = a$time, mean = a$mean, upper = NA_real_,
                                            lower = NA_real_, exp.type = type,
                                            drug.name = drug, stringsAsFactors = FALSE)

  dfps <- list(); ann <- list(); dropped <- character()
  for (s in studies) {
    model <- s$PDXNet_Model_ID[1]; drug <- s$AgentName[1]
    s$time <- s$OBS_DAY - min(s$OBS_DAY)
    s <- s[s$time <= max_time, ]
    ctrl <- s[s$exp.type == "control", ]; trx <- s[s$exp.type == "treatment", ]
    if (!nrow(ctrl) || !nrow(trx)) next

    ext_mice <- character()
    if (split_followup) {
      last_day <- tapply(trx$OBS_DAY, trx$mouse.id, max)
      ext <- names(last_day)[last_day > max(ctrl$OBS_DAY) + followup_gap]
      if (length(ext) && length(ext) < length(last_day)) ext_mice <- ext
    }
    ctrl_mice <- sort(unique(ctrl$mouse.id))
    cmean <- .mean_curve(ctrl)

    for (g in c("main", "ext")) {
      mice <- sort(unique(trx$mouse.id)); mice <- if (g == "ext") intersect(mice, ext_mice) else setdiff(mice, ext_mice)
      if (!length(mice)) next
      bid <- paste0(model, ".", drug, if (g == "ext") "-ext" else "")
      for (k in seq_along(mice)) {
        tc <- .mouse_curve(trx[trx$mouse.id == mice[k], ])
        if (pairing == "control_mean") {
          cc <- cmean; cmouse <- NA_character_
        } else {
          if (k > length(ctrl_mice)) { dropped <- c(dropped, paste0(bid, " ", mice[k], " (no control mouse at index ", k, ")")); next }
          cmouse <- ctrl_mice[k]; cc <- .mouse_curve(ctrl[ctrl$mouse.id == cmouse, ])
        }
        id <- paste0(bid, ".m", k)
        if (nrow(tc) <= min_timepoints || nrow(cc) <= min_timepoints || tc$mean[1] <= 0 || cc$mean[1] <= 0) {
          dropped <- c(dropped, paste0(id, " (", mice[k], "; too few timepoints or non-positive baseline)")); next
        }
        dfps[[id]] <- rbind(.mk(cc, "control", drug), .mk(tc, "treatment", drug))
        ann[[id]] <- data.frame(sample = id, batch = bid, model = model,
                                patient_id = trx$Patient_ID[1], drug = drug,
                                treated_mouse = mice[k], control_mouse = cmouse,
                                pairing = pairing, stringsAsFactors = FALSE)
      }
    }
  }
  if (length(dropped)) message("Dropped mouse curves:\n  ", paste(dropped, collapse = "\n  "))
  list(dfps = dfps, annotation = do.call(rbind, ann))
}

# ------------------------------------------------------------------------------
# Run
# ------------------------------------------------------------------------------
git_data_dir <- "~/git/PDXai/data-raw"

pdxnet_csv <- file.path(git_data_dir, "PDXNet-PDTC-Export-20260619-142216.csv")
res <- buildPDXNetCurves(pdxnet_csv,
                         max_time       = get0("max_timepoints", ifnotfound = 60),
                         min_timepoints = get0("min_timepoints", ifnotfound = 2))
pdxnet_dfps <- res$dfps
pdxnet_anno <- res$annotation
message(length(pdxnet_dfps), " control/treatment batches built.")
saveRDS(list(dfps = pdxnet_dfps, annotation = pdxnet_anno),
        file=file.path(gsub("-raw", "", git_data_dir), "pdxnet_dfps.reps.rds"))

# ---- mouse-level (exp_use = "model") ---------------------------------------
pdxnet_pairing <- get0("pdxnet_pairing", ifnotfound = "control_mean")
resm <- buildPDXNetMouseCurves(pdxnet_csv, max_time = get0("max_timepoints", ifnotfound = 60),
                               min_timepoints = get0("min_timepoints", ifnotfound = 2),
                               pairing = pdxnet_pairing)
pdxnet_dfps_mouse <- resm$dfps
pdxnet_anno_mouse <- resm$annotation
message(length(pdxnet_dfps_mouse), " mouse-level control/treatment curves built (pairing = ", pdxnet_pairing, ").")
saveRDS(list(dfps = pdxnet_dfps_mouse, annotation = pdxnet_anno_mouse),
        file.path(gsub("-raw", "", git_data_dir), "pdxnet_dfps_mouse.rds"))
