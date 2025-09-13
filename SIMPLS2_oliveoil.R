# Load required library
library(pls)
library(parallel)
library(writexl)

# Load the dataset
data(oliveoil)
oliveoil_data <- oliveoil

# Define the predictors (X) and response (Y) variables
X <- oliveoil_data$chemical
Y <- oliveoil_data$sensory

# Train/test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]
Y_train <- Y[train_idx, ]
X_test <- X[-train_idx, ]
Y_test <- Y[-train_idx, ]

# Standardize X; center Y
X_train_scaled <- scale(X_train)
train_mean_X <- attr(X_train_scaled, "scaled:center")
train_sd_X <- attr(X_train_scaled, "scaled:scale")
X_test_scaled <- scale(X_test, center = train_mean_X, scale = train_sd_X)

Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# SIMPLS cross-validation
pls_model <- plsr(Y_train_centered ~ X_train_scaled, method = "simpls", scale = FALSE, validation = "CV", segments = 10)
summary(pls_model)
validationplot(pls_model, val.type = "RMSEP", main = "Cross-validation for PLS components (RMSEP)")

# RMSEP-based component selection
rmsep_values <- RMSEP(pls_model)
response_count <- dim(rmsep_values$val)[2]
optimal_components <- numeric(response_count)
for (i in 1:response_count) {
  rmsep_response <- rmsep_values$val[1, i, -1]  
  optimal_components[i] <- which.min(rmsep_response)
  cat("Optimal number of components for", colnames(Y)[i], ":", optimal_components[i], "\n")
}
final_optimal_components <- max(optimal_components)
cat("Final optimal number of components (max across responses):", final_optimal_components, "\n")

# Final model
pls_model_final <- plsr(Y_train_centered ~ X_train_scaled, ncomp = final_optimal_components, method = "simpls", scale = FALSE)

# Predict and residuals
fitted_values_train <- predict(pls_model_final, ncomp = final_optimal_components)
predicted_response_test <- predict(pls_model_final, newdata = X_test_scaled, ncomp = final_optimal_components)
residuals_train <- Y_train_centered - fitted_values_train[, , 1]


# -------------------- RMSEP on TEST SET (per response × component) ------------------------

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



# MAE
mae_train <- mean(abs(residuals_train))
cat("Mean Absolute Error (MAE):", mae_train, "\n")

# Score plot
scoreplot(pls_model_final, main = "Score Plot for PLS Components")

# Explained variance
explvar_values <- explvar(pls_model_final)
barplot(explvar_values, main = "Explained Variance by Component", xlab = "Component", ylab = "% Explained Variance")

# Observed vs Predicted and R²
cat("\nObserved vs Predicted and R²:\n")
for (i in 1:ncol(Y_train_centered)) {
  observed <- Y_train_centered[, i]
  predicted <- fitted_values_train[, i, 1]
  plot(observed, predicted, main = paste("Observed vs Predicted:", colnames(Y)[i]),
       xlab = "Observed", ylab = "Predicted", col = "blue", pch = 16)
  abline(0, 1, col = "red", lwd = 2)
  slope <- coef(lm(predicted ~ observed))[2]
  R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  cat(colnames(Y)[i], "- Slope:", round(slope, 3), "R²:", round(R2, 4), "\n")
}

# extract cross‐validated R² per component 
q2_vals <- R2(pls_model, estimate="CV")$val[1,1, -1]
# or, if you want all responses at once:
#   q2_vals <- R2(pls_model, estimate="CV")$val[1, , -1]

# then pick your final component
final_q2 <- q2_vals[final_optimal_components]
cat("Q² per component:\n", round(q2_vals,4), "\n")
cat("Q² at optimal components:", round(final_q2,4), "\n")


# VIP function
calc_vip <- function(pls_obj) {
  if (is.null(pls_obj$loading.weights)) {
    stop("VIP calculation failed: loading.weights (W) is NULL. Cannot compute VIP.")
  }
  W <- pls_obj$loading.weights
  T <- pls_obj$scores
  Q <- pls_obj$Yloadings
  h <- ncol(W)
  p <- nrow(W)
  T <- as.matrix(T[, 1:h])
  Q <- as.matrix(Q[, 1:h])
  SS <- colSums(T^2) * colSums(Q^2)
  W_norm <- W^2
  VIP <- sqrt(p * rowSums(W_norm %*% diag(SS / sum(SS))))
  names(VIP) <- colnames(X)
  return(VIP)
}


# Plot VIP 
vip_scores <- tryCatch({
  vip <- calc_vip(pls_model_final)
  cat("VIP Scores:\n")
  print(round(vip, 3))
  barplot(sort(vip, decreasing = TRUE), horiz = TRUE, las = 1,
          col = "skyblue", main = "Variable Importance in Projection (VIP)",
          xlab = "VIP Score")
  vip  # return the VIP object
}, error = function(e) {
  cat("VIP could not be computed:", e$message, "\n")
  NULL  # return NULL so rest of code can continue
})


W <- pls_model_final$loading.weights
W
T <- pls_model_final$scores
T
Q <- pls_model_final$Yloadings
Q
P <- pls_model_final$loadings
P

# Regression equations
cat("\nPLS Regression Equations:\n")
coefs <- coef(pls_model_final)
predictor_names <- colnames(X)
response_names <- colnames(Y)
for (j in 1:dim(coefs)[2]) {
  terms <- paste0(round(coefs[, j, 1], 4), "*", predictor_names)
  eq <- paste(response_names[j], "=", paste(terms, collapse = " + "))
  cat(eq, "\n\n")
}

# Outlier Detection: Jackknife and Hotelling's T²
scores <- pls_model_final$scores

T2_values <- apply(scores, 1, function(x) sum((x / apply(scores, 2, sd))^2))
T2_threshold <- quantile(T2_values, 0.95)

jackknife_dist <- apply(scores, 2, function(t) abs((t - mean(t)) / sd(t)))
jackknife_dist_total <- rowSums(jackknife_dist)
jackknife_threshold <- quantile(jackknife_dist_total, 0.95)

plot(T2_values, main = "Hotelling's T² Distance", ylab = "T²", col = "darkgreen", pch = 16)
abline(h = T2_threshold, col = "red", lty = 2)
legend("topright", legend = "95% Threshold", col = "red", lty = 2)

plot(jackknife_dist_total, main = "Jackknife Distance", ylab = "Sum of Normalised Deviations", col = "darkblue", pch = 16)
abline(h = jackknife_threshold, col = "red", lty = 2)
legend("topright", legend = "95% Threshold", col = "red", lty = 2)

outlier_idx_T2 <- which(T2_values > T2_threshold)
outlier_idx_JK <- which(jackknife_dist_total > jackknife_threshold)
cat("Hotelling's T² outliers at rows:", outlier_idx_T2, "\n")
cat("Jackknife outliers at rows:", outlier_idx_JK, "\n")
