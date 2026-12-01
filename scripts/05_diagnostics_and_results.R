# Load the complete-case data and AIC-selected model.
model_data <- readRDS(
  file.path("data", "processed", "metabric_esr1_complete_cases.rds"))

aic_model <- readRDS(
  file.path("data", "processed", "metabric_esr1_aic_model.rds"))

# Review the selected model before checking its assumptions.
summary(aic_model)

# Save the standard diagnostic plots for the AIC-selected model.
png(
  filename = file.path("figures", "esr1_aic_diagnostics.png"),
  width = 1200,
  height = 900,
  res = 150
)

# Arrange the four plots in a 2-by-2 layout.
par(mfrow = c(2, 2))

# Create the standard diagnostic plots for the AIC-selected model.
plot(aic_model)
dev.off()

# Check whether the residuals are normally distributed.
shapiro.test(residuals(aic_model))

# Check whether the residual variance is constant.
lmtest::bptest(aic_model, studentize = TRUE)

# Calculate rule-of-thumb cutoffs for leverage and Cook's distance.
leverage_cutoff <- 2 * length(coef(aic_model)) / nrow(model_data)
cook_cutoff <- 4 / nrow(model_data)

# List observations above the leverage cutoff.
which(hatvalues(aic_model) > leverage_cutoff)

# List observations above the Cook's distance cutoff.
which(cooks.distance(aic_model) > cook_cutoff)

# Store rows above each rule-of-thumb cutoff.
high_leverage <- which(hatvalues(aic_model) > leverage_cutoff)
high_cook <- which(cooks.distance(aic_model) > cook_cutoff)

# Count the rows flagged by each cutoff.
length(high_leverage)
length(high_cook)

# Find the row with the largest Cook's distance.
which.max(cooks.distance(aic_model))
max(cooks.distance(aic_model))

# Calculate and save 95% confidence intervals for the model coefficients.
coefficient_intervals <- confint.default(aic_model, level = 0.95)

write.csv(
  coefficient_intervals,
  file.path("data", "processed", "esr1_aic_coefficient_intervals.csv")
)

# Check for multicollinearity among the selected model's predictors.
library(car)
vif(aic_model)