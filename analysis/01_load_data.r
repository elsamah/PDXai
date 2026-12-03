library(PDXai)

# ------------------------------------------------------------------------------
# 4. Load Raw Data
# ------------------------------------------------------------------------------
# Load Xeva objects containing longitudinal tumor growth data.
xeva <- readRDS(path_to_xeva_pdxe)
xeva_pred <- readRDS(path_to_xeva_mcgill)

# # Patient IDs associated with the PDXE dataset.
# patient_ids <- readRDS("~/path/to/Xeva_PDXE_patientid.rds")

# Extract batch-to-patient mappings for the external PDX_McGill
batch <- xeva_pred@sensitivity$batch$batch.name
batch.patient.map <- data.frame(
  batch   = batch,
  patient = gsub("\\..*", "", batch)
)

# ------------------------------------------------------------------------------
# 5. Load Dataset Annotations
# ------------------------------------------------------------------------------
patient.id <- gsub("\\..*", "", batch)
batch.patient.map <- data.frame("batch"=batch, "patient"=patient.id)

data("external_anno", package="PDXai")
data("training_anno", package="PDXai")
data("dfps_nd", package="PDXai")
data("dfps", package="PDXai")

# ------------------------------------------------------------------------------
# 6. Define Datasets
# ------------------------------------------------------------------------------

datasets <- list(
  balanced = training_anno,
  paclitaxel_byl719 = external_anno,
  cfi945 = list(drug = "Gemcit.Doxo.Cispl.Pacli",
                batch.patients = batch.patient.map))

