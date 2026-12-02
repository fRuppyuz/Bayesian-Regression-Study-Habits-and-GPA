# ============================================================
# GROUP 04-P | SDS 207: BAYESIAN STATISTICS
# PERSON 2: BAYESIAN MODEL & PRIOR SELECTION
# STUDENT: MYRZAGALI AKSLU
# ============================================================

set.seed(207)

data <- read.csv("Group04P_Data_Cleaned.csv")

# Check the dataset and required variables
dim(data)
names(data)

required_vars <- c("GPA", "Study_Hours_Per_Week", "Sleep_Hours_Per_Day")
stopifnot(all(required_vars %in% names(data)))

# Keep complete observations for the three variables used in this model
model_data <- data[, required_vars]
model_data <- na.omit(model_data)

gpa   <- model_data$GPA
study <- model_data$Study_Hours_Per_Week
sleep <- model_data$Sleep_Hours_Per_Day

cat("Number of complete observations:", nrow(model_data), "\n")
cat("Observed GPA mean:", mean(gpa), "\n")
cat("Observed GPA SD:", sd(gpa), "\n")
cat("Observed GPA range:", range(gpa), "\n")

# 1. STANDARDIZE PREDICTORS ----------------------------------

# Weekly study hours are used because this variable is available
# in the cleaned group dataset. It was derived from daily hours
# by multiplying by 7; it is not a new independent measurement.
Z_study <- as.numeric(scale(study))
Z_sleep <- as.numeric(scale(sleep))

cat("\nStandardization checks\n")
cat("Study: mean =", mean(Z_study), " SD =", sd(Z_study), "\n")
cat("Sleep: mean =", mean(Z_sleep), " SD =", sd(Z_sleep), "\n")

# 2. BAYESIAN MODEL SPECIFICATION ----------------------------

# GPA_i | beta0, beta1, beta2, sigma ~ Normal(mu_i, sigma)
#
# mu_i = beta0 + beta1 * Z_study_i + beta2 * Z_sleep_i
#
# beta0: expected GPA when both standardized predictors equal 0
# beta1: expected GPA change for a 1-SD increase in study hours,
#        holding sleep constant
# beta2: expected GPA change for a 1-SD increase in sleep hours,
#        holding study constant
# sigma: residual standard deviation

# 3. PRIOR DISTRIBUTIONS -------------------------------------

# The intercept prior is centred on the mean GPA reported in the EDA.
# Therefore, this is a data-informed prior and should be described as such.

beta0_prior_mean <- 3.116
beta0_prior_sd   <- 0.30

beta1_prior_mean <- 0
beta1_prior_sd   <- 0.15

beta2_prior_mean <- 0
beta2_prior_sd   <- 0.15

sigma_prior_scale <- 0.30  # Half-Normal scale

prior_table <- data.frame(
  Parameter = c("beta0 (intercept)", "beta1 (study)", "beta2 (sleep)", "sigma"),
  Distribution = c("Normal", "Normal", "Normal", "Half-Normal"),
  Location = c(beta0_prior_mean, beta1_prior_mean,
               beta2_prior_mean, 0),
  Scale_SD = c(beta0_prior_sd, beta1_prior_sd,
               beta2_prior_sd, sigma_prior_scale)
)

print(prior_table)
write.csv(prior_table, "Person2_Prior_Parameters.csv", row.names = FALSE)

# 4. VISUALIZE THE PRIORS ------------------------------------

png("Person2_Prior_Distributions.png", width = 1200, height = 900, res = 130)
par(mfrow = c(2, 2))

curve(
  dnorm(x, mean = beta0_prior_mean, sd = beta0_prior_sd),
  from = 2.0, to = 4.2,
  main = expression(beta[0] ~ " prior"),
  xlab = expression(beta[0]), ylab = "Density"
)

curve(
  dnorm(x, mean = beta1_prior_mean, sd = beta1_prior_sd),
  from = -0.6, to = 0.6,
  main = expression(beta[1] ~ " (study) prior"),
  xlab = expression(beta[1]), ylab = "Density"
)

curve(
  dnorm(x, mean = beta2_prior_mean, sd = beta2_prior_sd),
  from = -0.6, to = 0.6,
  main = expression(beta[2] ~ " (sleep) prior"),
  xlab = expression(beta[2]), ylab = "Density"
)

curve(
  2 * dnorm(x, mean = 0, sd = sigma_prior_scale),
  from = 0, to = 1.2,
  main = expression(sigma ~ " Half-Normal prior"),
  xlab = expression(sigma), ylab = "Density"
)

par(mfrow = c(1, 1))
dev.off()

# 5. PRIOR PREDICTIVE CHECK ----------------------------------

# Draw parameters from the priors BEFORE conditioning on observed GPA.
# For each draw, generate a GPA value for each observed predictor profile.

B <- 1000
n <- length(gpa)

prior_predictive <- matrix(NA_real_, nrow = B, ncol = n)

for (b in seq_len(B)) {

  beta0_draw <- rnorm(1, mean = beta0_prior_mean, sd = beta0_prior_sd)
  beta1_draw <- rnorm(1, mean = beta1_prior_mean, sd = beta1_prior_sd)
  beta2_draw <- rnorm(1, mean = beta2_prior_mean, sd = beta2_prior_sd)

  # Half-Normal(0, 0.30): absolute value of Normal(0, 0.30)
  sigma_draw <- abs(rnorm(1, mean = 0, sd = sigma_prior_scale))

  mu_draw <- beta0_draw +
    beta1_draw * Z_study +
    beta2_draw * Z_sleep

  prior_predictive[b, ] <- rnorm(
    n = n,
    mean = mu_draw,
    sd = sigma_draw
  )
}

prior_values <- as.vector(prior_predictive)

# Summary of prior predictive distribution
prior_predictive_summary <- data.frame(
  Mean = mean(prior_values),
  SD = sd(prior_values),
  Minimum = min(prior_values),
  Maximum = max(prior_values),
  Percent_below_0 = mean(prior_values < 0) * 100,
  Percent_above_4 = mean(prior_values > 4) * 100,
  Percent_outside_0_4 = mean(prior_values < 0 | prior_values > 4) * 100
)

print(prior_predictive_summary)
write.csv(
  prior_predictive_summary,
  "Person2_Prior_Predictive_Summary.csv",
  row.names = FALSE
)

# 6. PRIOR PREDICTIVE GRAPH ----------------------------------

png("Person2_Prior_Predictive.png", width = 1200, height = 800, res = 130)

hist(
  prior_values,
  breaks = 60,
  probability = TRUE,
  col = "lightblue",
  border = "white",
  main = "Prior Predictive Distribution of GPA",
  xlab = "Simulated GPA"
)

# Show valid GPA boundaries
abline(v = 0, lty = 2, lwd = 2)
abline(v = 4, lty = 2, lwd = 2)

# Show observed GPA distribution for reference
lines(density(gpa), lwd = 2, col = "red")

legend(
  "topright",
  legend = c("Observed GPA density", "GPA boundaries: 0 and 4"),
  col = c("red", "black"),
  lty = c(1, 2),
  lwd = 2,
  bty = "n"
)

dev.off()

# 7. MODEL ASSUMPTIONS TO DOCUMENT ---------------------------

# The model assumes:
# 1. A linear relationship between each standardized predictor and
#    expected GPA, conditional on the other predictor.
# 2. Independent student-level observations.
# 3. Normally distributed residual variation around mu_i.
# 4. A common residual standard deviation sigma.
# 5. No severe multicollinearity between predictors.
#
# Limitation: GPA is bounded between 0 and 4, while a Normal likelihood
# can generate values outside this range. Report the prior predictive
# percentage outside 0-4 and discuss this limitation with Person 4.

cat("\nPERSON 2 ANALYSIS COMPLETED.\n")
cat("Files saved: prior parameters, prior plots, predictive summary,",
    "and prior predictive plot.\n")
