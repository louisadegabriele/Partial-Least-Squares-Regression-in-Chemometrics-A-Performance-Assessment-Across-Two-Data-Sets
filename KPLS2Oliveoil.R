# Load required libraries
library(pls)
library(parallel)
library(writexl)

# Load dataset
data(oliveoil)
oliveoil_data <- oliveoil

# Define predictors and responses
X <- oliveoil_data$chemical
Y <- oliveoil_data$sensory

# Train-test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]
Y_train <- Y[train_idx, ]
X_test <- X[-train_idx, ]
Y_test <- Y[-train_idx, ]

# Scale X and center Y
X_train_scaled <- scale(X_train)
train_mean_X <- attr(X_train_scaled, "scaled:center")
train_sd_X <- attr(X_train_scaled, "scaled:scale")
X_test_scaled <- scale(X_test, center = train_mean_X, scale = train_sd_X)

Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# KernelPLS2 CV
pls_model <- plsr(Y_train_centered ~ X_train_scaled, method = "kernelpls", scale = FALSE, validation = "CV", segments = 10)
summary(pls_model)
validationplot(pls_model, val.type = "RMSEP", main = "Cross-validation (RMSEP)")

# Optimal components
rmsep_values <- RMSEP(pls_model)
response_count <- dim(rmsep_values$val)[2]
optimal_components <- numeric(response_count)
for (i in 1:response_count) {
  rmsep_response <- rmsep_values$val[1, i, 2:6]
  optimal_components[i] <- which.min(rmsep_response)
}
final_optimal_components <- max(optimal_components)
cat("Final optimal number of components:", final_optimal_components, "\n")

# ——— Compute Q² (CV R²) per response and component ———
q2_vals <- R2(pls_model, estimate = "CV")$val[1, , -1]

# 1) Print per‐response Q² at each component
cat("\nQ² values (per response × component):\n")
print(round(q2_vals, 4))

# 2) Mean Q² curve across all responses
mean_q2  <- colMeans(q2_vals)
cat("\nMean Q² across components:\n")
print(round(mean_q2, 4))
cat("Mean Q² at optimal components:", round(mean_q2[final_optimal_components], 4), "\n\n")

# Final model (re-fitted)
pls_model_final <- plsr(Y_train_centered ~ X_train_scaled, method = "kernelpls", ncomp = final_optimal_components, scale = FALSE)

# Residuals and MAE
fitted_values_train <- predict(pls_model_final, ncomp = final_optimal_components)

# -------------------- RMSEP on TEST SET (for each component) ------------------------

max_components <- final_optimal_components  

# Store RMSEP values for each response and component
rmsep_test_matrix <- matrix(NA, nrow = ncol(Y), ncol = max_components)
rownames(rmsep_test_matrix) <- colnames(Y)
colnames(rmsep_test_matrix) <- paste0("Comp_", 1:max_components)

# Loop over each component
for (d in 1:max_components) {
  predicted_test_d <- predict(pls_model_final,
                              newdata = X_test_scaled,
                              ncomp = d)[,,1]
  squared_errors_d <- (Y_test_centered - predicted_test_d)^2
  rmsep_test_matrix[, d] <- sqrt(colMeans(squared_errors_d))
}

# Print results
cat("\n--- RMSEP on TEST set (per response × component) ---\n")
print(round(rmsep_test_matrix, 4))



residuals_train <- Y_train_centered - fitted_values_train[, , 1]
mae_train <- mean(abs(residuals_train))
cat("MAE (Training):", mae_train, "\n")

# Score plot
scoreplot(pls_model_final, main = "Score Plot")

# Explained variance
explvar_values <- explvar(pls_model_final)
barplot(explvar_values, main = "Explained Variance by Component", xlab = "Component", ylab = "% Explained Variance")

# Observed vs Predicted and R²
cat("\nObserved vs Predicted and R²:\n")
for (i in 1:ncol(Y_train_centered)) {
  observed <- Y_train_centered[, i]
  predicted <- fitted_values_train[, i, 1]
  plot(observed, predicted,
       main = paste("Observed vs Predicted:", colnames(Y_train)[i]),
       xlab = "Observed", ylab = "Predicted", col = "blue", pch = 16)
  abline(0, 1, col = "red", lwd = 2)
  slope <- coef(lm(predicted ~ observed))[2]
  R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  cat(colnames(Y_train)[i], "- Slope:", round(slope, 3), "R²:", round(R2, 4), "\n")
}

# VIP
calc_vip <- function(pls_obj) {
  W <- pls_obj$loading.weights
  T <- pls_obj$scores
  Q <- pls_obj$Yloadings
  P <- pls_obj$loadings
  
  cat("W matrix:\n")
  print(round(W, 4))
  
  cat("T matrix:\n")
  print(round(T, 4))
  
  cat("Q matrix:\n")
  print(round(Q, 4))
  
  cat("P matrix:\n")
  print(round(P, 4))
  
  p <- ncol(W)
  h <- ncol(T)
  SS <- colSums(T^2) * colSums(Q^2)
  VIP <- sqrt(p * rowSums((W^2 %*% diag(SS)) / sum(SS)))
  names(VIP) <- colnames(X)
  
  cat("VIP Scores:\n")
  print(round(VIP, 4))  
  
  return(VIP)
}

# Calculate VIP and show matrices
vip_scores <- calc_vip(pls_model_final)
barplot(sort(vip_scores, decreasing = TRUE),
        horiz = TRUE, las = 1, col = "skyblue",
        main = "Variable Importance in Projection (VIP)", xlab = "VIP Score")

# Coefficients (for model equation)
coefs <- coef(pls_model_final)
predictor_names <- colnames(X)
response_names <- colnames(Y)

# Output model equations
cat("\nModel Equations:\n")
for (j in 1:dim(coefs)[2]) {
  beta_j <- round(coefs[, j, 1], 4)
  terms <- paste0(beta_j, "*", predictor_names)
  eq <- paste(response_names[j], "=", paste(terms, collapse = " + "))
  cat(eq, "\n\n")
}

# ----- Outlier Detection with Jackknife and Hotelling's T² -----

# Extract score matrix
scores <- pls_model_final$scores

# Hotelling's T² distance
T2_values <- apply(scores, 1, function(x) sum((x / apply(scores, 2, sd))^2))
T2_threshold <- quantile(T2_values, 0.95)

# Jackknife Distance (simplified as sum of z-scores)
jackknife_dist <- apply(scores, 2, function(t) abs((t - mean(t)) / sd(t)))
jackknife_dist_total <- rowSums(jackknife_dist)
jackknife_threshold <- quantile(jackknife_dist_total, 0.95)

# Plot T²
plot(T2_values, main = "Hotelling's T² Distance", ylab = "T²", col = "darkgreen", pch = 16)
abline(h = T2_threshold, col = "red", lty = 2)
legend("topright", legend = "95% Threshold", col = "red", lty = 2)

# Plot Jackknife Distance
plot(jackknife_dist_total, main = "Jackknife Distance", ylab = "Sum of Normalised Deviations",
     col = "darkblue", pch = 16)
abline(h = jackknife_threshold, col = "red", lty = 2)
legend("topright", legend = "95% Threshold", col = "red", lty = 2)

# Outlier indices
outlier_idx_T2 <- which(T2_values > T2_threshold)
outlier_idx_JK <- which(jackknife_dist_total > jackknife_threshold)

cat("Hotelling's T² outliers at rows:", outlier_idx_T2, "\n")
cat("Jackknife outliers at rows:", outlier_idx_JK, "\n")
