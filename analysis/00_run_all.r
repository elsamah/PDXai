# Load package
library(PDXai)

# ------------------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------------------
# Experimental replicate handling:
#   "model" = use individual experimental replicates and aggregate predictions
#             downstream
#   "batch" = use the batch-level average across replicates
exp_use <- "batch"
control_name <- 'untreated'
seed <- 1234

# Minimum number of timepoints required for both control and treatment arms.
min_timepoints <- 2
# Maximum timepoint to consider when retrieving tumor growth curves.
max_timepoints <- 60
# Common time grid used for interpolation and feature calculation.
time_unified <- seq(0, max_timepoints, by = 2)

# Dataset assignments
train_ds_i   <- "balanced"
test_ds_i    <- "paclitaxel_byl719"
predict_ds_i <- "cfi945"

# Machine learning configuration
method  <- "xgboost"
pattern <- "*"

# Feature groups available for model training
patterns <- paste0("^", c("abc", "trxauc", "slope", "fcslope", "2ndder", "vc", "nadir", ".*"), "_")
# Models to evaluate
methods <- c('multilogr', 'lda', 'ensvm', 'rbfsvm', 'polysvm', 'rf', 'xgboost', 'nnet')
# Add a simulated non-discriminatory (ND) cohort to the balanced training set
add_balanced_nd_cohort <- TRUE

# Path to Xeva objects
path_to_xeva_pdxe <- "~/Downloads/Xeva_PDXE.rds"
path_to_xeva_mcgill <- "~/Downloads/Xeva_McGill.rds"

# Project directories
pdir <- '/Users/rquevedo/Projects/mcgaha/pdxai'
data_dir <- file.path(pdir, "data")
outdir <- file.path(pdir, "results")
modelsdir <- file.path(pdir, "models")
Vmethods_f <- file.path(modelsdir, "Vmethods.mcgill.rds")
acqres_f <- file.path(modelsdir, "acqres.mcgill.rds")
outf <- 'Vmethods_performance'

# ------------------------------------------------------------------------------
# Run Pipeline
# ------------------------------------------------------------------------------
# Run analysis pipeline
for(d in c(data_dir, outdir, modelsdir)) dir.create(d, recursive = T, showWarnings = F)
setwd("~/git/PDXai/")
source("analysis/01_load_data.r")
source("analysis/02_build_dfps.r")
source("analysis/03_calculate_features.r")
source("analysis/04_assemble_data.r")
source("analysis/05_predict_regrowth.r")
source("analysis/06_train_and_score_models.r")
# source("analysis/06b_calibration.r")
source("analysis/06c_recalibration.r")
source("analysis/06d_performance_scoring.r")
source("analysis/06e_cohort_tables.r")
source("analysis/07_generate_figures.r")
