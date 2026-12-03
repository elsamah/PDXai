library(PDXai)

# ------------------------------------------------------------------------------
# 10. Assemble Training, Validation, and Prediction Datasets
# ------------------------------------------------------------------------------
# Convert feature matrices to sample-by-feature data frames
data <- as.data.frame(t(feature_mats[[train_ds_i]]))
ext_data <- as.data.frame(t(feature_mats[[test_ds_i]]))
pred_data <- as.data.frame(t(feature_mats[[predict_ds_i]]))

# Select features according to the specified pattern
col_idx <- grep(pattern, colnames(data), ignore.case = T)   # Prune number of features to use
data <- validateData(data[,col_idx],
                     truthdf = datasets[[train_ds_i]],
                     remove_na = TRUE)
ext_data <- validateData(ext_data[,col_idx], truthdf = datasets[[test_ds_i]])
pred_data <- validateData(pred_data[,col_idx])

# ------------------------------------------------------------------------------
# 11. Split Training Data
# ------------------------------------------------------------------------------
## Split training data into 80/20 split
set.seed(seed)
train_index <- caret::createDataPartition(data$mrecist, p = 0.8, list = FALSE)
train_data <- data[train_index, ]
test_data <- data[-train_index, ]


data_grps <- list("train"=train_data,
                  "test"=test_data,
                  "external"=ext_data,
                  "predict"=pred_data)
