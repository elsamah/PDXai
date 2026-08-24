#---              internal                          ----####
#---              buildPDXData                      ----####

buildPDXaiData <- function(xeva, datasets, max_timepoints=60,
                         min_timepoints=2, exp_use='batch'){
  # Validate input arguments
  if (!exp_use %in% c("batch", "model")) {
    stop("`exp_use` must be either 'batch' or 'model'.")
  }

  if (is.null(names(datasets)) || any(names(datasets) == "")) {
    stop("`datasets` must be a named list.")
  }

  dfps <- lapply(names(datasets), function(ds_i) {
    dataset <- datasets[[ds_i]]
    if (!is.null(dataset$batch.patients)) {
      if (is.null(dataset$drug)) {
        stop("Dataset '", ds_i, "' contains `batch.patients` but no `drug` entry.")
      }

      dfps_i <- apply(dataset$batch.patients, 1, function(bpid) {
        patient_id <- bpid[["patient"]]
        batch_id   <- bpid[["batch"]]

        if (exp_use == "model") {

          model_tmp <- Xeva::getExperiment(object = xeva,
                                           patient.id = patient_id,
                                           batch = batch_id,
                                           drug = dataset$drug,
                                           control.name = control_name)$model |>
            dplyr::select(model.id, time, volume, exp.type) |>
            dplyr::mutate(drug.name = dataset$drug,
                          upper = NA,
                          lower = NA,
                          patient = patient_id) |>
            magrittr::set_colnames(c("model.id", "time", "mean", "exp.type", "drug.name",
                                     "upper", "lower", "patient"))

          # Split individual model replicates
          model_dfps <- split(model_tmp, f = gsub("^.*\\.", "", model_tmp$model.id))

          # Retain only models containing both control and treatment arms
          model_dfps[vapply(model_dfps, function(x) length(unique(x$exp.type)) == 2,logical(1))]
        } else {
          Xeva::getExperiment(object = xeva,
                              patient.id = patient_id,
                              batch = batch_id,
                              drug = dataset$drug,
                              control.name = control_name,
                              max.time = max_timepoints)$batch |>
            dplyr::mutate(drug.name = dataset$drug)
        }
      })

      # Name experiments by batch
      names(dfps_i) <- dataset$batch.patients[, "batch"]

      # ------------------------------------------------------------------------
      # Standard patient/drug dataset
      # ------------------------------------------------------------------------

    } else {

      if ("UID" %in% colnames(dataset)) {
        uids <- dataset$UID
      } else if ("patient_id" %in% colnames(dataset)) {
        uids <- dataset$patient_id
      } else {
        stop("Dataset '", ds_i,"' must contain either `UID` or `patient_id`.")
      }

      dfps_i <- apply(dataset, 1, function(ds_row_i) {
        Xeva::getExperiment(object = xeva,
                            patient.id = ds_row_i[["patient_id"]],
                            drug = ds_row_i[["drug"]],
                            control.name = control_name,
                            max.time = max_timepoints)$batch
      })

      names(dfps_i) <- uids
    }

    # ------------------------------------------------------------------------
    # Filter experiments by arm and minimum number of time points
    # ------------------------------------------------------------------------

    keep <- vapply(dfps_i, function(dfp_i) {
      length(unique(dfp_i$exp.type)) == 2 &&
        all(table(dfp_i$exp.type) > min_timepoints)
      }, logical(1))
    dfps_i[keep]
  })

  names(dfps) <- names(datasets)
  return(dfps)
}
# saveRDS(dfps, file="~/git/PDXai/data/dfps.rds"

#---              addBalancedND                     ----####
#' addBalancedND
#'
#' @description Adds a simulated non-discriminatory (ND) cohort to the balanced PDX
#' dataset. The ND experiments are extracted from a supplied collection of
#' tumor growth curves and appended to the existing `balanced` dataset.
#'
#' Response labels for the added experiments are assigned based on their
#' sample identifiers: samples whose identifiers begin with `"PD"` are
#' assigned `"PD"`, while all other samples are assigned `"ND"`.
#'
#' @param dfps A named list of PDX tumor growth curve datasets. The list must
#'   contain a `balanced` element to which the ND cohort will be added.
#' @param dfps_nd A list containing the tumor growth curve data used to
#'   construct the additional non-discriminatory cohort.
#'
#' @returns A list containing two elements:
#' \describe{
#'   \item{dfps}{The input `dfps` object with the ND cohort appended to the
#'   `balanced` dataset.}
#'   \item{nd_df}{A data frame containing the annotations for the added
#'   experiments, including dataset, sample identifier, response label,
#'   patient identifier, and drug.}
#' }
#'
#' @details
#' The added cohort is intended to provide examples of non-discriminatory
#' tumor responses during model training. The simulated samples are assigned
#' the drug label `"Simulated"`.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' result <- addBalancedND(
#'   dfps = dfps,
#'   dfps_nd = dfps_nd
#' )
#'
#' dfps <- result$dfps
#' nd_annotations <- result$nd_df
#' }
addBalancedND <- function(dfps, dfps_nd){
  dfps_nds <- unlist(dfps_nd, recursive=F)
  dfps_nds<- dfps_nds[which(!sapply(dfps_nds, is.null))]
  # sapply(dfps_nds, dim) |> do.call(rbind, .)
  dfps$balanced <- c(dfps$balance, dfps_nds)
  nd_df <- data.frame(dataset='balanced',
                      UID=names(dfps_nds),
                      Response=ifelse(grepl("^PD", names(dfps_nds)), "PD", "ND"),
                      patient_id=seq_along(dfps_nds),
                      drug="Simulated")
  return(list("dfps"=dfps, "nd_df"=nd_df))
}

#---              calculatePDXaiFeatures                      ----####
#' calculatePDXaiFeatures
#'
#' @description Calculates the complete set of PDXai response features for a collection
#' of tumor growth curve experiments.
#'
#' Each experiment is processed using [getPDXaiMetrics()], and the resulting
#' feature vectors are combined into a feature matrix. Processing is performed
#' independently for each dataset in `dfps`.
#'
#' @param dfps A named list of datasets containing tumor growth curve
#'   experiments. Each experiment should contain the measurements required by
#'   [getPDXaiMetrics()].
#' @param break.size Size of the time intervals used for calculating
#'   piecewise features such as area-based and slope-based measurements.
#'   Defaults to `10`.
#' @param time_unified Numeric vector defining the common time points used to
#'   interpolate tumor growth curves. If `NULL`, time points are determined
#'   automatically by [getPDXaiMetrics()].
#' @param window_size Number of time points used for rolling-window slope
#'   calculations. Defaults to `4`.
#' @param vc_thresholds Numeric vector of volume-change thresholds used for
#'   deriving nadir and response-related features. Defaults to
#'   `c(-70, -30, 30)`.
#'
#' @returns A named list of feature matrices, with one matrix corresponding
#'   to each dataset in `dfps`. Rows correspond to individual experiments and
#'   columns correspond to PDXai features.
#'
#' @details
#' Features include measurements describing tumor burden, treatment response,
#' growth and response slopes, treatment-control slope differences, curvature,
#' volume-change response, and nadir characteristics.
#'
#' Feature calculation is performed using parallelized progress reporting via
#' [pbapply::pblapply()].
#'
#' @seealso
#' [getPDXaiMetrics()]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' time_unified <- seq(0, 60, by = 2)
#'
#' feature_matrices <- calculatePDXaiFeatures(
#'   dfps = dfps,
#'   break.size = 10,
#'   time_unified = time_unified,
#'   window_size = 4,
#'   vc_thresholds = c(-70, -30, 30)
#' )
#' }
calculatePDXaiFeatures <- function(dfps,
                                   break.size = 10,
                                   time_unified = NULL,
                                   window_size = 4,
                                   vc_thresholds = c(-70, -30, 30)) {

  lapply(dfps, function(dfps_i) {
    feature_mat <- pbapply::pblapply(
      dfps_i,
      function(dfp_i) {

        getPDXaiMetrics(dat = dfp_i,
                        break.size = break.size,
                        time_unified = time_unified,
                        window_size = window_size,
                        vc_thresholds = vc_thresholds)
      }
    )

    feature_mat <- do.call(cbind, feature_mat)

    feature_mat
  })
}

