# Load the complete-case data saved by Script 1.
model_data <- readRDS(
  file.path("data", "processed", "metabric_esr1_complete_cases.rds")
)

# Create ten groups for cross-validation.
set.seed(123)
outer_folds <- sample(rep(1:10, length.out = nrow(model_data)))

# Check the number of samples in each group.
table(outer_folds)

# Set aside space to store each model's prediction error.
reference_mse <- numeric(10)
aic_mse <- numeric(10)
lasso_mse <- numeric(10)

# Use the same predictors as the reference model in Script 3.
reference_formula <- ESR1_expression ~
  ER_IHC + PR_STATUS + HER2_STATUS +
  AGE_AT_DIAGNOSIS + GRADE + TUMOR_SIZE +
  LYMPH_NODES_EXAMINED_POSITIVE + CELLULARITY

# Fit and evaluate the reference model in each round.
for (i in 1:10) {
  training_data <- model_data[outer_folds != i, ]
  testing_data <- model_data[outer_folds == i, ]
  
  reference_fold_model <- lm(
    reference_formula,
    data = training_data)
  
  reference_predictions <- predict(
    reference_fold_model,
    newdata = testing_data)
  
  reference_mse[i] <- mean(
    (testing_data$ESR1_expression - reference_predictions)^2)
}

reference_mse

# Fit and evaluate the AIC-selected model in each round.
for (i in 1:10) {
  training_data <- model_data[outer_folds != i, ]
  testing_data <- model_data[outer_folds == i, ]
  
  aic_fold_model <- MASS::stepAIC(
    lm(reference_formula, data = training_data),
    direction = "backward",
    trace = 0 )
  
  aic_predictions <- predict(
    aic_fold_model,
    newdata = testing_data)
  
  aic_mse[i] <- mean((testing_data$ESR1_expression - aic_predictions)^2)
}

aic_mse
mean(aic_mse)

# Load glmnet for LASSO cross-validation.
library(glmnet)

# Make the LASSO tuning folds repeatable.
set.seed(123)

# Fit and evaluate LASSO in each round.
for (i in 1:10) {
  training_data <- model_data[outer_folds != i, ]
  testing_data <- model_data[outer_folds == i, ]
  
  # Convert the predictors to numeric columns for glmnet.
  lasso_x_train <- model.matrix(
    reference_formula,
    data = training_data )[, -1]
  
  lasso_x_test <- model.matrix(
    reference_formula,
    data = testing_data )[, -1]
  
  # Create folds to choose the LASSO penalty using training data only.
  inner_folds <- sample(rep(1:10, length.out = nrow(training_data)))
  
  lasso_fold_model <- cv.glmnet(
    lasso_x_train,
    training_data$ESR1_expression,
    alpha = 1,
    foldid = inner_folds,
    standardize = TRUE,
    type.measure = "mse")
  
  lasso_predictions <- predict(
    lasso_fold_model,
    newx = lasso_x_test,
    s = "lambda.min")
  
  lasso_mse[i] <- mean(
    (testing_data$ESR1_expression - as.numeric(lasso_predictions))^2)
}

# Display the LASSO error from each round and its average.
lasso_mse
mean(lasso_mse)

# Compare the average cross-validation MSE for each model.
cv_results <- data.frame(
  Model = c("Reference", "AIC-selected", "LASSO"),
  Mean_MSE = c(
    mean(reference_mse),
    mean(aic_mse),
    mean(lasso_mse))
)

cv_results

# Save the model comparison table.
write.csv(
  cv_results,
  file.path("data", "processed", "metabric_esr1_cv_results.csv"),
  row.names = FALSE
)