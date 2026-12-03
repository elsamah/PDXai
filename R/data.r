#' PDXai Longitudinal Tumor Dataset
#'
#' Longitudinal tumor growth data used by PDXai.
#'
#' @format A list containing longitudinal tumor growth measurements.
#' @source Internal PDXai dataset.
"dfps"

#' Non-Discriminatory PDX Dataset
#'
#' Simulated non-discriminatory tumor response curves used for model training.
#' Generated using analysis/create_nd_cohort.r.
#'
#' @format A list containing longitudinal tumor growth measurements.
#' @source Internal PDXai dataset.
"dfps_nd"

#' External Validation Annotations
#'
#' Response annotations for the external validation datasets.
#'
#' @format A data frame containing dataset identifiers and response labels.
#' @source Internal PDXai dataset.
"external_anno"

#' Training Dataset Annotations
#'
#' Response annotations for the PDXai training dataset.
#'
#' @format A data frame containing sample identifiers and response labels.
#' @source Internal PDXai dataset.
"training_anno"
