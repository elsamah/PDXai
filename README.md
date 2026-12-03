# PDXai

PDXai is an R package and machine-learning framework that classifies patient-derived xenograft (PDX) drug-response curves into **CR, PR, SD or PD**, and returns a calibrated probability for each call. It also flags experiments in which the treated and control curves do not separate (a simulated **ND**, non-discriminatory, class) and predicts tumour **regrowth** after the best response.

PDXai is built on [Xeva](https://github.com/bhklab/Xeva) and the PDX-mRECIST criteria. PDX-mRECIST scores the treated arm alone from two numbers, the best response and the best average response. PDXai starts from the same curves and adds features that describe the whole trajectory and the control arm. It is intended as a **correction and decision-support layer on top of PDX-mRECIST**, to make response classification within PDX experiments more consistent. It is not a predictor of clinical response.

## Contents

- [How it works](#how-it-works)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Reproducing the manuscript analysis](#reproducing-the-manuscript-analysis)
- [Data in this repository](#data-in-this-repository)
- [Repository layout](#repository-layout)
- [Known issues and notes](#known-issues-and-notes)
- [Citation](#citation)
- [License](#license)

## How it works

1. **Curves.** For each experiment, the mean volumes of the control and treatment arms are linearly interpolated onto a common time grid (0 to 60 days in 2-day steps in the analysis scripts) and smoothed with a cubic smoothing spline (`spar = 0.3`). Values beyond an arm's last observation are left missing, not extrapolated. An experiment needs more than `min_timepoints` observations in both arms.
2. **Volume change.** Smoothed volumes are converted with `Xeva::mRECIST()` to percentage volume change from baseline.
3. **Features** (`getPDXaiMetrics()`, `calculatePDXaiFeatures()`), in groups named by prefix:

   | Prefix | Group |
   | --- | --- |
   | `abc_` | Signed-log area between the control and treatment arms, over the whole curve and in 10-day windows |
   | `trxauc_` | Signed-log area between the treatment arm and baseline, in 10-day windows |
   | `slope_` | Rolling-window slope of the treatment arm, as cumulative piecewise values and an overall mean |
   | `fcslope_` | Signed log fold-change between treatment and control slopes |
   | `2ndder_` | Counts and sizes of rapid growth and shrinkage segments, from the second derivative of the treatment arm |
   | `vc_` | Minimum signed-log ratio of treatment to control volume change, when it occurs, and the volume change of each arm at that time |
   | `nadir_` | Best response, best average response, nadir size and time, threshold bins, and post-nadir rebound features for biphasic curves |

   Features that compare the treatment arm with the control arm use only the period in which both arms are observed. Treatment-only features use the full treatment curve.

4. **Inputs derived from PDX-mRECIST.** The best response, best average response and their threshold bins come from Xeva's mRECIST implementation and are model inputs. The analysis scripts bin the best response at −70, −30 and +30% and the best average response at −40, −20 and +30%. The categorical mRECIST call (CR, PR, SD, PD) is **not** a model input. PDXai therefore sees the quantities PDX-mRECIST is built on, together with trajectory and control-arm features.
5. **Models.** `train_model()` supports `rf` (random forest), `xgboost`, `multilogr`, `lda`, `ensvm`, `rbfsvm`, `polysvm` and `nnet`. Hyperparameters are tuned with repeated 10-fold cross-validation. `train_regrowth()` trains a random forest for the regrowth call.
6. **Calibration.** `recalibrate_preds()` applies per-model temperature scaling to the class probabilities. Temperature scaling does not change which class has the highest probability.
7. **Evaluation.** `get_confusion_matrix()` and `get_perf_metrics()` return confusion matrices, class-wise F1, balanced accuracy, Macro-F1, accuracy and kappa. `get_mrecist_confusion_matrix()` scores PDX-mRECIST on the same curves.

## Installation

```r
# install.packages("remotes")
remotes::install_github("elsamah/PDXai")
```

PDXai needs [Xeva](https://github.com/bhklab/Xeva) (it is available from Bioconductor) and a set of CRAN packages for modelling and plotting. They are listed under `Imports` in `DESCRIPTION` and include `tidymodels` components (`parsnip`, `tune`, `workflows`, `rsample`, `yardstick`), `caret`, `randomForest`, `xgboost`, `kernlab`, `MASS`, `nnet`, `discrim`, `zoo`, `shapviz` and `ggplot2`.

## Quick start

The package ships curve data and annotations (see [Data in this repository](#data-in-this-repository)). The sketch below follows the analysis scripts. It has not been run as written, so check argument names against the function documentation (`?calculatePDXaiFeatures`, `?validateData`, `?train_model`).

```r
library(PDXai)
data("dfps")           # named list of datasets of curves
data("training_anno")  # reference labels for the balanced training set

# 1. Features for every curve of every dataset (one feature matrix per dataset)
feature_mats <- calculatePDXaiFeatures(
  dfps          = dfps,
  break.size    = 10,
  time_unified  = seq(0, 60, by = 2),
  window_size   = 4,
  vc_thresholds = c(-70, -30, 30)
)

# 2. Samples-by-features data frame with the reference label attached
train <- as.data.frame(t(feature_mats[["balanced"]]))
train <- validateData(train, truthdf = training_anno, remove_na = TRUE)

# 3. Train a model (tuning can take a while), then predict on new curves
fit   <- train_model(PDXai:::.split_mrecist(train, ret = "mrecist"), method = "rf")$model
new   <- validateData(as.data.frame(t(feature_mats[["cfi945"]])))
preds <- get_confusion_matrix(fit, new, get_cm = FALSE)$predictions   # .pred_class and .pred_* probabilities
```

No pretrained models are stored in the repository, so you need to train them.

To plot a curve with the mRECIST threshold lines, use `ggPlotDrugCurve()`. `getNgg()` selects and plots the curves with the highest probability for a class.

## Reproducing the manuscript analysis

The `analysis/` scripts run the whole pipeline in order. `analysis/00_run_all.r` sets the configuration and sources the others.

| Script | Step |
| --- | --- |
| `00_run_all.r` | Configuration (paths, time grid, models, dataset roles) and the run order |
| `01_load_data.r` | Load the Xeva objects and the annotations; define the datasets |
| `02_build_dfps.r` | Build the curves from the Xeva objects and add the simulated ND cohort (`addBalancedND()`) |
| `03_calculate_features.r` | Compute the features for every dataset |
| `04_assemble_data.r` | Build training, test, external-validation and prediction data; 80/20 split |
| `05_predict_regrowth.r` | Train and apply the regrowth classifier |
| `06_train_and_score_models.r` | Train the eight classifiers and score them |
| `06b_calibration.r` | Reliability diagrams, ECE, Brier score and log-loss; fits the temperature scalers |
| `06c_recalibration.r` | Apply the temperature scalers to all predictions |
| `06d_performance_scoring.r` | Four-class scoring of every method with 95% CIs, paired tests, confusion matrices and ND detection |
| `06e_cohort_tables.r` | Cohort accounting tables (models, patients, drugs, curves) |
| `07_generate_figures.r` | Manuscript figures |
| `08_build_pdxnet_dfps.r`, `09_predict_pdxnet.r` | Build curves from a PDXNet export and predict their classes |
| `create_nd_cohort.r` | Build the simulated ND cohort from treatment arms of unrelated experiments |
| `rshiny_annotate.r`, `rshiny_review.r` | Shiny apps to annotate curves and to review an annotation file |
| `select_random_samples.r` | Select drug-patient pairs for manual annotation |

You need to supply the Xeva objects, which are not in this repository: the PDXE Xeva object and the McGill Xeva object (the paths are set in `00_run_all.r`).

## Data in this repository

| Object or file | Contents |
| --- | --- |
| `data/dfps.rda` | Curves as a named list of datasets: `balanced` (581 curves), `paclitaxel_byl719` (248) and `cfi945` (112). Each curve is a data frame with `time`, `mean`, `upper`, `lower`, `exp.type` (control or treatment) and `drug.name`. |
| `data/dfps_nd.rda` | 157 simulated curves for the non-discriminatory cohort. Each is built from the treatment arms of two unrelated experiments (one as treatment, one as control). 117 are labelled ND and 40 PD. |
| `data/training_anno.rda` | 588 reference annotations for the balanced training set: CR, PR, SD or PD with a regrowth suffix (`+` or `-`) |
| `data/external_anno.rda` | 248 reference annotations for the paclitaxel and BYL719 validation set |
| `data/pdxnet_dfps*.rds` | Curves built from a PDXNet (HCI) export |
| `data-raw/` | Source files used to build the data above, including `balanced_training_ids_5.csv`, `BYL719_Paclitaxel_ids.csv` and the PDXNet export |

The training set has 588 annotated experiments, and 581 of them have curves that pass the quality filter.

## Repository layout

```
R/            package source (features, models, classifier, visualisation, calibration, data documentation)
man/          generated documentation
data/         package data (see above)
data-raw/     source data and the files used to build it
analysis/     manuscript analysis scripts
bin/          earlier standalone scripts (create_dfps.r, pdxai_945.r, pdxai_figures.r)
```

## Citation

If you use PDXai, please cite the manuscript: [authors, title, journal, year, DOI]. Please also cite Xeva and the PDX-mRECIST criteria.

## License

MIT. See `LICENSE` and `LICENSE.md`.

## Contact

[Name and email, or open an issue on this repository.]
