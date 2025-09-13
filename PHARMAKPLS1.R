# Load required libraries
library(readxl)
library(pls)
library(parallel)
library(psych)

# File path
file_path <- "C:/Users/louis/Documents/Louisa/University/Dissertation/DATASETS/Pharma dataset.xlsx"
df <- read_excel(file_path)

# Define variable names
x_vars <- c("Aniline", "Arene", "Azaarene", "Benzene ring", "Heteroarene", "Phenol", "Alkene",
            "Amidine", "Aminal", "Amine, primary", "Amine, secondary", "Amine, tertiary",
            "Enamine", "Guanidine", "Hydrozone", "Iminyl", "Nitirle",
            "N-acylcarbamate or urea (mixed imide)", "Alkoxylamine", "Carbamate",
            "Carboxamide, primary", "Carboxamide, secondary", "Carboxamide, tertiary",
            "Enamide", "Hemiaminal ether", "Hydroxamic acid", "Imide", "Lactam",
            "Nitrate ester", "Nitro", "Oxime ether", "Urea", "Acetal", "Aldehyde",
            "Alkanol", "α,β-unsaturated carbonyl", "Carbonyl", "Carboxylic acid",
            "1,2-diol", "Enol", "Ester (carboxylate ester)", "Ether", "Hemiacetal",
            "Ketone", "Lactol", "Lactone", "Alkyl bromide", "Alkyl chloride",
            "Alkyl fluoride", "Aryl chloride", "Aryl fluoride", "Aryl iodide",
            "C(sp3)-leaving group", "Leaving group", "Disulfide", "Sulfide",
            "Sulfonamide", "Sulfonate ester", "Thioester", "Thiol")

y_vars <- c("Density", "Total SA", "Polar SA", "Log P", "MW", "No of atoms")

# Extract and preprocess data
X <- as.matrix(df[, x_vars])
Y <- as.matrix(df[, y_vars])
X <- ifelse(X > 0, 1, 0)  

# Train/test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]; X_test <- X[-train_idx, ]
Y_train <- Y[train_idx, ]; Y_test <- Y[-train_idx, ]

# Center Y
Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# Loop through each response
response_count <- ncol(Y_train_centered)
for (i in 1:response_count) {
  response_name <- colnames(Y)[i]
  Y_train_current <- Y_train_centered[, i, drop = FALSE]
  
  # KernelPLS model with CV
  pls_model <- plsr(Y_train_current ~ X_train, method = "kernelpls", scale = FALSE,
                    validation = "CV", segments = 10)
  summary(pls_model)
  
  # CV Plot
  plot(RMSEP(pls_model), main = paste("CV RMSEP -", response_name), legendpos = "topright")
  
  # Summary + find optimal number of components
  rmsep_vals <- RMSEP(pls_model)$val
  rmse_vector <- rmsep_vals[1, 1, -1]  
  optimal_comp <- which.min(rmse_vector)
  
  cat("\n--- Response:", response_name, "---\n")
  cat("Optimal components selected from CV:", optimal_comp, "\n")
  cat("RMSEP values across components:\n")
  print(round(rmse_vector, 4))
  cat("RMSEP at optimal:", round(rmse_vector[optimal_comp], 4), "\n")
  
  # Final model
  pls_model_final <- plsr(Y_train_current ~ X_train, method = "kernelpls",
                          ncomp = optimal_comp, scale = FALSE)
  
  # --- TEST SET RMSEP ---
  predicted_test <- predict(pls_model_final, newdata = X_test, ncomp = optimal_comp)[,,1]
  actual_test <- Y_test_centered[, i]
  test_rmsep <- sqrt(mean((actual_test - predicted_test)^2))
  cat("Test Set RMSEP:", round(test_rmsep, 4), "\n")
  
  
  # Predictions and MAE
  fitted_train <- predict(pls_model_final, ncomp = optimal_comp)[,,1]
  residuals_train <- Y_train_current - fitted_train
  mae <- mean(abs(residuals_train))
  cat("MAE (Train):", mae, "\n")
  
  # R² and slope
  observed <- as.numeric(Y_train_current)
  predicted <- as.numeric(fitted_train)
  R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  slope <- coef(lm(predicted ~ observed))[2]
  cat("Slope of regression line:", round(slope, 3), ", R²:", round(R2, 4), "\n")
  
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
  
  # Regression Equation
  coefs <- coef(pls_model_final, ncomp = optimal_comp)[, 1, 1]
  eq_terms <- paste0(round(coefs, 4), "*", colnames(X))
  eq <- paste(response_name, "=", paste(eq_terms, collapse = " + "))
  cat("Regression Equation:\n", eq, "\n")
  
  # VIP Calculation
  W <- pls_model_final$loading.weights
  T <- pls_model_final$scores
  Q <- pls_model_final$Yloadings
  P <- pls_model_final$loadings
  
  comp_avail <- min(optimal_comp, ncol(W), ncol(T), ncol(P), ncol(Q))  
  
  # Print summaries to console
  cat("W matrix (loading weights):\n")
  print(round(W[, 1:comp_avail, drop = FALSE], 4))
  
  cat("T matrix (scores):\n")
  print(round(T[, 1:comp_avail, drop = FALSE], 4))
  
  cat("P matrix (loadings):\n")
  print(round(P[, 1:comp_avail, drop = FALSE], 4))
  
  cat("Q matrix (loadings):\n")
  print(round(Q[, 1:comp_avail, drop = FALSE], 4))
  
  # --- Q² Calculation per component ---
  q2_vals <- numeric(optimal_comp)
  for (d in 1:optimal_comp) {
    y_obs <- Y_train_current[, 1]
    y_pred <- predict(pls_model, ncomp = d)[, 1, 1]
    q2_vals[d] <- 1 - sum((y_obs - y_pred)^2) / sum((y_obs - mean(y_obs))^2)
  }
  q2_df <- data.frame(Component = 1:optimal_comp, Q2 = round(q2_vals, 4))
  write.csv(q2_df, paste0("KPLS1_q2_", response_name, ".csv"))
  cat("Q² values across components for", response_name, ":\n")
  print(q2_df)
  if (!is.null(W) && !is.null(T) && !is.null(Q)) {
    h <- ncol(W)
    SS <- colSums(T^2) * colSums(Q^2)
    W_sq <- W[, 1:h, drop = FALSE]^2
    VIP <- sqrt(ncol(W) * (W_sq %*% matrix(SS, ncol = 1)) / sum(SS))
    VIP <- as.vector(VIP)
    names(VIP) <- colnames(X)
    cat("VIP Scores for", response_name, ":\n")
    print(round(VIP, 3))
    barplot(sort(VIP, decreasing = TRUE),
            horiz = TRUE, las = 1, col = "skyblue",
            main = paste("VIP -", response_name), xlab = "VIP Score")
  } else {
    cat("VIP not available.\n")
  }
  
  # Outlier Detection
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
  
  # ---------------------------
  # Outlier Removal and Refit
  # ---------------------------
  outlier_indices_combined <- unique(c(outlier_idx_T2, outlier_idx_JK))
  cat("Total unique outliers to be removed:", length(outlier_indices_combined), "\n")
  
  if (length(outlier_indices_combined) < (nrow(X_train) - 2)) {
    # Remove outliers
    X_train_clean <- X_train[-outlier_indices_combined, ]
    Y_train_current_clean <- Y_train_current[-outlier_indices_combined, , drop = FALSE]
    
    # Center Y again
    Y_train_current_clean_centered <- scale(Y_train_current_clean, center = TRUE, scale = FALSE)
    mean_Y_clean <- attr(Y_train_current_clean_centered, "scaled:center")
    
    # Refit model
    pls_model_clean <- plsr(Y_train_current_clean_centered ~ X_train_clean, method = "kernelpls", scale = FALSE, validation = "CV", segments = 10)
    rmsep_vals_clean <- RMSEP(pls_model_clean)$val
    rmse_vector_clean <- rmsep_vals_clean[1, 1, -1]
    optimal_comp_clean <- which.min(rmse_vector_clean)
    
    cat("Optimal components (cleaned):", optimal_comp_clean, "\n")
    
    # Final refitted model
    pls_model_final_clean <- plsr(Y_train_current_clean_centered ~ X_train_clean, method = "kernelpls", ncomp = optimal_comp_clean, scale = FALSE)
    
    # Predict on test
    predicted_test_clean <- predict(pls_model_final_clean, newdata = X_test, ncomp = optimal_comp_clean)[,,1]
    actual_test_clean <- Y_test_centered[, i]
    rmsep_test_clean <- sqrt(mean((actual_test_clean - predicted_test_clean)^2))
    cat("Test Set RMSEP (cleaned):", round(rmsep_test_clean, 4), "\n")
    
    # MAE (train)
    fitted_train_clean <- predict(pls_model_final_clean, ncomp = optimal_comp_clean)[,,1]
    residuals_clean <- Y_train_current_clean_centered - fitted_train_clean
    mae_clean <- mean(abs(residuals_clean))
    cat("MAE (train, cleaned):", mae_clean, "\n")
    
    # R² and slope (cleaned)
    observed_clean <- as.numeric(Y_train_current_clean_centered)
    predicted_clean <- as.numeric(fitted_train_clean)
    R2_clean <- 1 - sum((observed_clean - predicted_clean)^2) / sum((observed_clean - mean(observed_clean))^2)
    slope_clean <- coef(lm(predicted_clean ~ observed_clean))[2]
    cat("Slope (cleaned):", round(slope_clean, 3), ", R² (cleaned):", round(R2_clean, 4), "\n")
    
    # Observed vs Predicted plot (cleaned)
    plot(observed_clean, predicted_clean,
         main = paste("Observed vs Predicted (Cleaned) -", response_name),
         xlab = "Observed", ylab = "Predicted", col = "purple", pch = 16)
    abline(0, 1, col = "red", lwd = 2)
    
    # Regression equation (cleaned)
    coefs_clean <- coef(pls_model_final_clean, ncomp = optimal_comp_clean)[, 1, 1]
    eq_terms_clean <- paste0(round(coefs_clean, 4), "*", colnames(X))
    eq_clean <- paste(response_name, "=", paste(eq_terms_clean, collapse = " + "))
    cat("Cleaned Regression Equation:\n", eq_clean, "\n")
    
    # Loadings etc. (cleaned)
    W_clean <- pls_model_final_clean$loading.weights
    T_clean <- pls_model_final_clean$scores
    Q_clean <- pls_model_final_clean$Yloadings
    P_clean <- pls_model_final_clean$loadings
    
    comp_avail_clean <- min(optimal_comp_clean, ncol(W_clean), ncol(T_clean), ncol(P_clean), ncol(Q_clean))
    
    cat("Cleaned W matrix:\n"); print(round(W_clean[, 1:comp_avail_clean, drop = FALSE], 4))
    cat("Cleaned T matrix:\n"); print(round(T_clean[, 1:comp_avail_clean, drop = FALSE], 4))
    cat("Cleaned P matrix:\n"); print(round(P_clean[, 1:comp_avail_clean, drop = FALSE], 4))
    cat("Cleaned Q matrix:\n"); print(round(Q_clean[, 1:comp_avail_clean, drop = FALSE], 4))
    
    # Q² (cleaned)
    q2_clean <- numeric(optimal_comp_clean)
    for (d in 1:optimal_comp_clean) {
      y_obs <- Y_train_current_clean_centered[, 1]
      y_pred <- predict(pls_model_clean, ncomp = d)[, 1, 1]
      q2_clean[d] <- 1 - sum((y_obs - y_pred)^2) / sum((y_obs - mean(y_obs))^2)
    }
    q2_df_clean <- data.frame(Component = 1:optimal_comp_clean, Q2 = round(q2_clean, 4))
    write.csv(q2_df_clean, paste0("KPLS1_clean_q2_", response_name, ".csv"))
    cat("Cleaned Q² values for", response_name, ":\n")
    print(q2_df_clean)
    
    # VIP (cleaned)
    if (!is.null(W_clean) && !is.null(T_clean) && !is.null(Q_clean)) {
      h <- ncol(W_clean)
      SS <- colSums(T_clean^2) * colSums(Q_clean^2)
      W_sq <- W_clean[, 1:h, drop = FALSE]^2
      VIP_clean <- sqrt(ncol(W_clean) * (W_sq %*% matrix(SS, ncol = 1)) / sum(SS))
      VIP_clean <- as.vector(VIP_clean)
      names(VIP_clean) <- colnames(X)
      cat("VIP Scores (Cleaned):\n")
      print(round(VIP_clean, 3))
      barplot(sort(VIP_clean, decreasing = TRUE), horiz = TRUE, las = 1,
              col = "plum", main = paste("VIP (Cleaned) -", response_name), xlab = "VIP Score")
    }
  } else {
    cat("Too many outliers to refit cleaned model for", response_name, "\n")
  }
  
}

