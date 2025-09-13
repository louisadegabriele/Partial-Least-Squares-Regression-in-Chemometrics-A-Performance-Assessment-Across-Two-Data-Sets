# Load required libraries
library(pls)
library(parallel)

# Load the dataset
data(oliveoil)
oliveoil_data <- oliveoil

# Define X and Y
X <- oliveoil_data$chemical
Y <- oliveoil_data$sensory

# Train-test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]; X_test <- X[-train_idx, ]
Y_train <- Y[train_idx, ]; Y_test <- Y[-train_idx, ]

# Standardize X; Center Y
X_train_scaled <- scale(X_train)
train_mean_X <- attr(X_train_scaled, "scaled:center")
train_sd_X <- attr(X_train_scaled, "scaled:scale")
X_test_scaled <- scale(X_test, center = train_mean_X, scale = train_sd_X)

Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# Loop through each response
response_count <- ncol(Y_train_centered)

for (i in 1:response_count) {
  response_name <- colnames(Y)[i]
  Y_train_current <- Y_train_centered[, i, drop = FALSE]
  training_data <- data.frame(Y = Y_train_current, X_train_scaled)
  
  # Fit model using formula interface
  pls_model <- plsr(Y ~ ., data = training_data, method = "kernelpls", scale = FALSE, validation = "CV", segments = 10)
  summary(pls_model)
  
  # Cross-validation plot
  validationplot(pls_model, val.type = "RMSEP", main = paste("CV RMSEP -", response_name))
  
  # Cross-validation RMSEP values
  rmsep_vals <- RMSEP(pls_model)$val[1, 1, -1]  # drop intercept
  optimal_comp <- which.min(rmsep_vals)
  
  cat("\n--- Response:", response_name, "---\n")
  cat("Optimal components:", optimal_comp, "\n")
  cat("RMSEP values across components:\n")
  print(round(rmsep_vals, 4))
  cat("RMSEP at optimal component:", round(rmsep_vals[optimal_comp], 4), "\n")
  
  # Q² (CV R²) per component
  Q2_vals <- R2(pls_model, estimate = "CV")$val[1, 1, -1]
  cat("Q² values across components:\n")
  print(round(Q2_vals, 4))
  cat("Q² at optimal component:", round(Q2_vals[optimal_comp], 4), "\n\n")
  
  # Final model
  pls_model_final <- plsr(Y ~ ., data = training_data, method = "kernelpls", ncomp = optimal_comp, scale = FALSE)
  
  # Predictions and residuals
  fitted_values_train <- predict(pls_model_final, ncomp = optimal_comp)[,,1]
  residuals_train <- Y_train_current - fitted_values_train
  mae_train <- mean(abs(residuals_train))
  cat("MAE (Training):", mae_train, "\n")
  
  # R² and slope
  observed <- as.numeric(Y_train_current)
  predicted <- as.numeric(fitted_values_train)
  R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  slope <- coef(lm(predicted ~ observed))[2]
  cat("Slope of best-fit line:", round(slope, 3), ", R²:", round(R2, 4), "\n")
  
  # Score plot
  scoreplot(pls_model_final, main = paste("Score Plot -", response_name))
  
  # Explained variance
  explvar_values <- explvar(pls_model_final)
  barplot(explvar_values, main = paste("Explained Variance -", response_name), xlab = "Component", ylab = "% Explained Variance")
  
  # Observed vs Predicted
  plot(observed, predicted,
       main = paste("Observed vs Predicted -", response_name),
       xlab = "Observed", ylab = "Predicted", col = "blue", pch = 16)
  abline(0, 1, col = "red", lwd = 2)
  
  # Predict on test set using matrix interface
  predicted_test <- predict(pls_model_final, newdata = X_test_scaled, ncomp = optimal_comp)[,,1]
  actual_test <- as.numeric(Y_test_centered[, i])
  
  # Compute RMSEP directly
  squared_errors <- (actual_test - predicted_test)^2
  rmsep_test_final <- sqrt(mean(squared_errors))
  
  # Output
  cat("Test RMSEP (final model with", optimal_comp, "components):", round(rmsep_test_final, 4), "\n")
  
  
  # Regression equation
  coefs <- coef(pls_model_final, ncomp = optimal_comp)[, , 1]
  terms <- paste0(round(coefs, 4), "*", colnames(X))
  eq <- paste(response_name, "=", paste(terms, collapse = " + "))
  cat("Equation for", response_name, ":\n", eq, "\n\n")
  
  # VIP calculation
  W <- pls_model_final$loading.weights
  T <- pls_model_final$scores
  Q <- pls_model_final$Yloadings
  P <- pls_model_final$loadings
  
  comp_avail <- min(optimal_comp, ncol(W), ncol(T), ncol(P))  # safest bound
  
  # Print summaries to console
  cat("W matrix (loading weights):\n")
  print(round(W[, 1:comp_avail, drop = FALSE], 4))
  
  cat("T matrix (scores):\n")
  print(round(T[, 1:comp_avail, drop = FALSE], 4))
  
  cat("P matrix (loadings):\n")
  print(round(P[, 1:comp_avail, drop = FALSE], 4))
  
  cat("Q matrix (loadings):\n")
  print(round(Q[, 1:comp_avail, drop = FALSE], 4))
  
  if (!is.null(W) && !is.null(T) && !is.null(Q) &&
      ncol(W) >= optimal_comp && ncol(T) >= optimal_comp && nrow(Q) >= optimal_comp) {
    
    W <- as.matrix(W[, 1:optimal_comp, drop = FALSE])
    T <- as.matrix(T[, 1:optimal_comp, drop = FALSE])
    Q <- as.matrix(Q[1:optimal_comp, , drop = FALSE])
    
    p <- nrow(W)
    h <- ncol(W)
    SS <- colSums(T^2) * colSums(Q^2)
    
    VIP <- rep(0, p)
    for (j in 1:p) {
      weighted_sum <- sum(SS * (W[j, ]^2))
      VIP[j] <- sqrt(p * weighted_sum / sum(SS))
    }
    names(VIP) <- colnames(X)
    
    cat("VIP scores for", response_name, ":\n")
    print(round(VIP, 3))
    
    barplot(sort(VIP, decreasing = TRUE),
            horiz = TRUE,
            las = 1,
            col = "skyblue",
            main = paste("VIP Scores -", response_name),
            xlab = "VIP Score")
  } else {
    cat("VIP scores not available for", response_name, "\n")
  }
  
  # Outlier Detection: Jackknife and Hotelling's T²
  scores <- pls_model_final$scores
  T2_values <- apply(scores, 1, function(x) sum((x / apply(scores, 2, sd))^2))
  T2_threshold <- quantile(T2_values, 0.95)
  
  jackknife_dist <- apply(scores, 2, function(t) abs((t - mean(t)) / sd(t)))
  jackknife_dist_total <- rowSums(jackknife_dist)
  jackknife_threshold <- quantile(jackknife_dist_total, 0.95)
  
  plot(T2_values, main = paste("Hotelling's T² -", response_name), ylab = "T²", col = "darkgreen", pch = 16)
  abline(h = T2_threshold, col = "red", lty = 2)
  legend("topright", legend = "95% Threshold", col = "red", lty = 2)
  
  plot(jackknife_dist_total, main = paste("Jackknife Distance -", response_name), ylab = "Sum of Normalised Deviations", col = "darkblue", pch = 16)
  abline(h = jackknife_threshold, col = "red", lty = 2)
  legend("topright", legend = "95% Threshold", col = "red", lty = 2)
  
  outlier_idx_T2 <- which(T2_values > T2_threshold)
  outlier_idx_JK <- which(jackknife_dist_total > jackknife_threshold)
  cat("Hotelling's T² outliers:", outlier_idx_T2, "\n")
  cat("Jackknife outliers:", outlier_idx_JK, "\n")
}
