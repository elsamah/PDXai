## ------------------------------------------------------------------------------
## 06e. Cohort accounting tables
## ------------------------------------------------------------------------------
##
## Definitions:
##   curve      = one control/treatment pair (batch-averaged when exp_use = "batch")
##   real curve = a curve from a measured PDX experiment
##   simulated  = a curve in nd_df.
##   patient    = patient.id of the donor tumour
##   drug       = treatment arm
##   model      = PDX model ID. In PDXE, patient.id IS the model ID
## Outputs: cohort_tables.csv, cohort_composition.csv, cohort_dropped_ids.csv

library(dplyr)

.strip <- function(x) sub("\\.m[0-9]*$", "", as.character(x))      # strip replicate suffix (exp_use = "model")

.parse_ids <- function(ids, cohort) {
  ids <- .strip(ids)
  if (cohort == "mcgill") {
    data.frame(id = ids, patient = sub("\\..*", "", ids), drug = sub("^.*\\.", "", ids))
  } else {                                                  # PDXE-style "<drug>.X-1234"
    data.frame(id = ids,
               patient = sub("^.*?\\.(X-[0-9]*)", "\\1", ids),
               drug    = sub("^(.*)\\.X[-0-9]*$", "\\1", ids))
  }
}

.count_row <- function(cohort, stage, ids, kind = "mcgill", simulated = NULL, tissue_map = NULL) {
  ids <- as.character(ids)
  if (!is.null(simulated)) ids <- ids[!.strip(ids) %in% simulated]   # real curves only
  p <- .parse_ids(ids, kind)
  tissue <- if (!is.null(tissue_map)) length(unique(tissue_map[paste(p$drug, p$patient)])) else NA
  data.frame(cohort = cohort, stage = stage,
             curves = length(ids),
             models = length(unique(p$patient)),            # == patients for PDXE (see note above)
             patients = length(unique(p$patient)),
             drugs = length(unique(p$drug)),
             tissues = tissue)
}

# a row that only reports a number of curves
.n_row <- function(cohort, stage, n)
  data.frame(cohort = cohort, stage = stage, curves = n, models = NA, patients = NA, drugs = NA, tissues = NA)

# tissue lookup for PDXE (drug + patient -> tissue)
mis <- Xeva::modelInfo(xeva)
tissue_map <- setNames(mis$tissue.name, paste(mis$drug, mis$patient.id))

# ---- simulated curves: ids and reference labels (ND or PD) -------------------
stopifnot("nd_df must have UID and Response" = all(c("UID", "Response") %in% colnames(nd_df)))
sim_lab <- setNames(as.character(nd_df$Response), .strip(nd_df$UID))   # simulated id -> "ND" / "PD"
sim_ids <- names(sim_lab)
message("Simulated curves in nd_df: ", paste(names(table(sim_lab)), table(sim_lab), sep = " = ", collapse = ", "))

tr_ids <- .strip(rownames(data_grps$train)); te_ids <- .strip(rownames(data_grps$test))
n_sim <- function(ids, lab) sum(ids %in% sim_ids[sim_lab == lab])
rows <- list()

# ---- Training cohort (balanced PDXE) ----------------------------------------
ann <- datasets[[train_ds_i]]$UID
rows$bal <- rbind(
  .count_row("PDXE_Balanced", "1 annotated (real)",            ann, "pdxe", sim_ids, tissue_map),
  .count_row("PDXE_Balanced", "2 curves passing QC (real)",    names(dfps[[train_ds_i]]), "pdxe", sim_ids, tissue_map),
  .count_row("PDXE_Balanced", "3 labelled & featurised, train + test (real)",
             c(rownames(data_grps$train), rownames(data_grps$test)), "pdxe", sim_ids, tissue_map),
  .count_row("PDXE_Balanced", "4a training split (real)",      rownames(data_grps$train), "pdxe", sim_ids, tissue_map),
  .count_row("PDXE_Balanced", "4b held-out test split (real)", rownames(data_grps$test),  "pdxe", sim_ids, tissue_map),
  # simulated curves, by split and by reference label (these are NOT real curves)
  .n_row("PDXE_Balanced", "5a simulated, label ND, training split", n_sim(tr_ids, "ND")),
  .n_row("PDXE_Balanced", "5b simulated, label PD, training split", n_sim(tr_ids, "PD")),
  .n_row("PDXE_Balanced", "5c simulated, label ND, test split",     n_sim(te_ids, "ND")),
  .n_row("PDXE_Balanced", "5d simulated, label PD, test split",     n_sim(te_ids, "PD")),
  .n_row("PDXE_Balanced", "6 all test-split curves (real + simulated)", length(te_ids)))

# ---- External validation (PDXE paclitaxel / BYL719; no simulated curves) -----
rows$ext <- rbind(
  .count_row("PDXE_Validation", "1 annotated",          datasets[[test_ds_i]]$UID, "pdxe", tissue_map = tissue_map),
  .count_row("PDXE_Validation", "2 curves passing QC",  names(dfps[[test_ds_i]]),  "pdxe", tissue_map = tissue_map),
  .count_row("PDXE_Validation", "3 evaluated",          rownames(data_grps$external), "pdxe", tissue_map = tissue_map))
if (any(.strip(rownames(data_grps$external)) %in% sim_ids))
  warning("simulated curves found in the external validation set")

# ---- McGill (prediction only) -----------------------------------------------
bp <- datasets[[predict_ds_i]]$batch.patients
rows$mcgill <- rbind(
  .count_row("PDX_McGill", "1 batches in Xeva object",       bp$batch, "mcgill"),
  .count_row("PDX_McGill", "2 curves passing QC",            names(dfps[[predict_ds_i]]), "mcgill"),
  .count_row("PDX_McGill", "3 predicted",                    rownames(data_grps$predict), "mcgill"),
  .count_row("PDX_McGill", "4 shown in Fig. 5 (no Gemcitabine)",
             grep("Gemcitabine", rownames(data_grps$predict), invert = TRUE, value = TRUE), "mcgill"))

# ---- PDXNet (HCI) -----------------------------------------------------------
if (exists("pdxnet_anno_mouse")) {
  a <- pdxnet_anno_mouse
  rows$pdxnet <- data.frame(
    cohort = "PDXNet_HCI",
    stage = c("batch curves (model x drug)", "mouse-level curves (treated mice)"),
    curves = c(length(unique(a$batch)), nrow(a)),
    models = length(unique(a$model)), patients = length(unique(a$patient_id)),
    drugs = length(unique(a$drug)), tissues = 1)
}

cohort_tables <- bind_rows(rows)
print(as.data.frame(cohort_tables), row.names = FALSE)
write.csv(cohort_tables, file.path(outdir, "cohort_tables.csv"), row.names = FALSE)

# ---- Composition of the held-out sets by source and reference label ----------
# This is the table that explains the number of curves behind each Fig. 2 estimate.
# It needs the reference labels, which live in Vmethods (06).
if (exists("Vmethods")) {
  fp <- Vmethods[[get0("primary", ifnotfound = names(Vmethods)[1])]]$full_preds
  fp$source <- ifelse(.strip(fp$samples) %in% sim_ids, "simulated", "real")
  composition <- as.data.frame(table(dataset = fp$dataset, source = fp$source, reference = fp$reported),
                               responseName = "curves", stringsAsFactors = FALSE)
  composition <- composition[composition$curves > 0, ]
  composition$in_four_class_set <- composition$reference %in% c("CR", "PR", "SD", "PD")
  print(composition, row.names = FALSE)
  write.csv(composition, file.path(outdir, "cohort_composition.csv"), row.names = FALSE)
  nsimPD <- sum(composition$curves[composition$dataset == "balanced" & composition$source == "simulated" &
                                     composition$reference == "PD"])
  message("PDXE_Balanced test: ", sum(composition$curves[composition$dataset == "balanced" & composition$source == "real"]),
          " real curves; ", nsimPD, " simulated PD curves are inside the four-class evaluation set (see 12_performance.r).")
}

# ---- What was lost at each step  -------
.dropped <- function(cohort, ids)                    # a cohort with nothing dropped contributes no rows
  if (length(ids)) data.frame(cohort = cohort, step = "failed QC (arms / timepoints)", id = ids) else NULL
dropped <- bind_rows(
  .dropped("PDXE_Balanced",   setdiff(.strip(ann[!.strip(ann) %in% sim_ids]), .strip(names(dfps[[train_ds_i]])))),
  .dropped("PDXE_Validation", setdiff(.strip(datasets[[test_ds_i]]$UID), .strip(names(dfps[[test_ds_i]])))),
  .dropped("PDX_McGill",      setdiff(bp$batch, .strip(names(dfps[[predict_ds_i]])))))
if (nrow(dropped) == 0) dropped <- data.frame(cohort = character(), step = character(), id = character())
write.csv(dropped, file.path(outdir, "cohort_dropped_ids.csv"), row.names = FALSE)
