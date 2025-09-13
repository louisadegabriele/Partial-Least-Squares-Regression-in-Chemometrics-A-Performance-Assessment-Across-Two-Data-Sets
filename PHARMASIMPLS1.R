# Load required libraries
library(readxl)
library(pls)
library(parallel)
library(psych)

# File path and sheet
file_path <- "C:/Users/louis/Documents/Louisa/University/Dissertation/DATASETS/Pharma dataset.xlsx"
df <- read_excel(file_path, sheet = "data with pc3")

# Define X and Y variables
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

# Train-test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]; X_test <- X[-train_idx, ]
Y_train <- Y[train_idx, ]; Y_test <- Y[-train_idx, ]

# Center Y 
Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# Loop through each response variable
for (i in 1:ncol(Y)) {
  response_name <- colnames(Y)[i]
  Y_train_current <- Y_train_centered[, i, drop = FALSE]
  training_data <- data.frame(Y = as.vector(Y_train_current), X_train)
  
  # Fit initial model
  pls_model <- plsr(Y ~ ., data = training_data, method = "simpls", scale = FALSE, validation = "CV", segments = 10)
  summary(pls_model)
  
  # Cross-validation plot
  validationplot(pls_model, val.type = "RMSEP", main = paste("CV RMSEP -", response_name))
  
  # Select optimal number of components
  pls_cv <- crossval(pls_model, segments = 10)
  rmsep_vals <- MSEP(pls_cv)$val[1, 1, -1]
  optimal_comp <- which.min(rmsep_vals)
  
  cat("\n--- Response:", response_name, "---\n")
  cat("Optimal number of components:", optimal_comp, "\n")
  cat("(min RMSEP):", round(rmsep_vals[optimal_comp], 4), "\n")
  cat("RMSEP values across components:\n")
  print(round(rmsep_vals, 4))
  
  # Final model
  pls_model_final <- plsr(Y ~ ., data = training_data, method = "simpls", ncomp = optimal_comp, scale = FALSE)
  
  # Predictions and evaluation
  fitted_train <- predict(pls_model_final, ncomp = optimal_comp)[,,1]
  residuals_train <- Y_train_current - fitted_train
  mae <- mean(abs(residuals_train))
  cat("MAE:", mae, "\n")
  
  # R² and slope
  observed <- as.numeric(Y_train_current)
  predicted <- as.numeric(fitted_train)
  R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
  slope <- coef(lm(predicted ~ observed))[2]
  cat("Slope:", round(slope, 3), "R²:", round(R2, 4), "\n")
  
  
  X_test_df <- data.frame(X_test)
  colnames(X_test_df) <- make.names(colnames(X_test_df))  
  
  
  # --- TEST SET RMSEP ---
  predicted_test <- predict(pls_model_final, newdata = X_test_df, ncomp = optimal_comp)[,,1]
  actual_test <- Y_test_centered[, i]
  test_rmsep <- sqrt(mean((actual_test - predicted_test)^2))
  cat("Test Set RMSEP:", round(test_rmsep, 4), "\n")
  

  
  # Score and explained variance plots
  scoreplot(pls_model_final, main = paste("Score Plot -", response_name))
  explvar_values <- explvar(pls_model_final)
  barplot(explvar_values, main = paste("Explained Variance -", response_name), xlab = "Component", ylab = "% Explained Variance")
  
  # Observed vs Predicted plot
  plot(Y_train_current, fitted_train,
       main = paste("Observed vs Predicted -", response_name),
       xlab = "Observed", ylab = "Predicted", col = "blue", pch = 16)
  abline(0, 1, col = "red", lwd = 2)
  
  # --- Equation ---
  coefs <- coef(pls_model_final, ncomp = optimal_comp)[, 1, 1]
  terms <- paste0(round(coefs, 4), "*", colnames(X))
  eq <- paste(response_name, "=", paste(terms, collapse = " + "))
  cat("Regression equation for", response_name, ":\n", eq, "\n")
  
  
  # --- VIP Calculation ---
  # Extract W, T, Q, P
  W <- pls_model_final$loading.weights
  T <- pls_model_final$scores
  P <- pls_model_final$loadings
  Q <- pls_model_final$Yloadings
  
  if (!is.null(T) && !is.null(P)) {
    comp_avail <- min(optimal_comp, ncol(T), ncol(P), ncol(Q))
    T_mat <- as.matrix(T)[, 1:comp_avail, drop = FALSE]
    P_mat <- as.matrix(P)[, 1:comp_avail, drop = FALSE]
    Q_mat <- as.matrix(Q)[, 1:comp_avail, drop = FALSE]
    
    # Output scores and loadings
    cat("T matrix (scores):\n")
    print(round(T_mat, 4))
    cat("P matrix (loadings):\n")
    print(round(P_mat, 4))
    cat("Q matrix (loadings):\n")
    print(round(Q_mat, 4))
    
    # Save to CSV
    write.csv(T_mat, paste0("SIMPLS1_T_", response_name, ".csv"))
    write.csv(P_mat, paste0("SIMPLS1_P_", response_name, ".csv"))
    write.csv(Q_mat, paste0("SIMPLS1_Q_", response_name, ".csv"))
    
  } else {
    cat("T, P and Q matrix is NULL — skipping scores/loadings output for", response_name, "\n")
  }
  
  if (!is.null(W)) {
    comp_avail_w <- min(optimal_comp, ncol(W))
    W_mat <- as.matrix(W)[, 1:comp_avail_w, drop = FALSE]
    cat("W matrix (loading weights):\n")
    print(round(W_mat, 4))
    write.csv(W_mat, paste0("SIMPLS1_W_", response_name, ".csv"))
  } else {
    cat("W matrix is NULL — skipping weights output for", response_name, "\n")
  }
  
  
  
  # --- Q² Calculation per component ---
  q2_vals <- numeric(optimal_comp)
  for (d in 1:optimal_comp) {
    y_obs <- Y_train_current[, 1]
    y_pred <- predict(pls_model, ncomp = d)[, 1, 1]
    q2_vals[d] <- 1 - sum((y_obs - y_pred)^2) / sum((y_obs - mean(y_obs))^2)
  }
  q2_df <- data.frame(Component = 1:optimal_comp, Q2 = round(q2_vals, 4))
  write.csv(q2_df, paste0("SIMPLS1_q2_", response_name, ".csv"))
  cat("Q² values across components for", response_name, ":\n")
  print(q2_df)
  
  if (!is.null(W) && !is.null(T) && !is.null(Q) && optimal_comp > 0) {
    W <- as.matrix(W[, 1:optimal_comp, drop = FALSE])
    T <- as.matrix(T[, 1:optimal_comp, drop = FALSE])
    Q <- as.matrix(Q[1:optimal_comp, , drop = FALSE])
    p <- nrow(W)
    SS <- colSums(T^2) * colSums(Q^2)
    
    VIP <- rep(0, p)
    for (j in 1:p) {
      weighted_sum <- sum(SS * (W[j, ]^2))
      VIP[j] <- sqrt(p * weighted_sum / sum(SS))
    }
    
    names(VIP) <- colnames(X)
    cat("VIP scores:\n")
    print(round(VIP, 3))
    
    barplot(sort(VIP, decreasing = TRUE),
            horiz = TRUE, las = 1, col = "skyblue",
            main = paste("VIP Scores -", response_name),
            xlab = "VIP Score")
  } else {
    cat("VIP could not be calculated.\n")
  }
  
  # --- Outlier Detection ---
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
  
  # --- Refit model without outliers ---
  combined_outliers <- union(outlier_idx_T2, outlier_idx_JK)
  if (length(combined_outliers) > 0) {
    cat("Refitting model after removing outliers:", combined_outliers, "\n")
    
    # Remove outliers
    X_train_clean <- X_train[-combined_outliers, ]
    Y_train_clean <- Y_train_current[-combined_outliers, , drop = FALSE]
    
    # Re-center Y
    Y_train_clean_centered <- scale(Y_train_clean, center = TRUE, scale = FALSE)
    clean_mean_Y <- attr(Y_train_clean_centered, "scaled:center")
    
    # Refit model
    clean_data <- data.frame(Y = as.vector(Y_train_clean_centered), X_train_clean)
    pls_model_clean <- plsr(Y ~ ., data = clean_data, method = "simpls", ncomp = optimal_comp, scale = FALSE)
    cat("Cleaned model uses", optimal_comp, "component(s)\n")
    
    # --- Test RMSEP ---
    predicted_test_clean <- predict(pls_model_clean, newdata = X_test_df, ncomp = optimal_comp)[,,1]
    test_rmsep_clean <- sqrt(mean((actual_test - predicted_test_clean)^2))
    cat("Cleaned Test RMSEP:", round(test_rmsep_clean, 4), "\n")
    
    # --- Slope and R² ---
    fitted_clean <- predict(pls_model_clean, ncomp = optimal_comp)[,,1]
    observed_clean <- Y_train_clean_centered[, 1]
    predicted_clean <- as.numeric(fitted_clean)
    
    slope_clean <- coef(lm(predicted_clean ~ observed_clean))[2]
    R2_clean <- 1 - sum((observed_clean - predicted_clean)^2) / sum((observed_clean - mean(observed_clean))^2)
    cat("Cleaned Slope:", round(slope_clean, 3), ", Cleaned R²:", round(R2_clean, 4), "\n")
    
    # --- MAE for Cleaned Model ---
    residuals_clean <- observed_clean - predicted_clean
    mae_clean <- mean(abs(residuals_clean))
    cat("Cleaned MAE:", round(mae_clean, 4), "\n")
    
    # --- Observed vs Predicted (Cleaned) ---
    plot(observed_clean, predicted_clean,
         main = paste("Observed vs Predicted (Cleaned) -", response_name),
         xlab = "Observed", ylab = "Predicted", col = "purple", pch = 16)
    abline(0, 1, col = "red", lwd = 2)
    
    # --- T, P, Q, W Matrices ---
    W <- pls_model_clean$loading.weights
    T <- pls_model_clean$scores
    P <- pls_model_clean$loadings
    Q <- pls_model_clean$Yloadings
    
    comp_avail <- min(optimal_comp, ncol(T), ncol(P), ncol(Q))
    
    if (!is.null(T) && !is.null(P) && !is.null(Q)) {
      T_mat <- as.matrix(T)[, 1:comp_avail, drop = FALSE]
      P_mat <- as.matrix(P)[, 1:comp_avail, drop = FALSE]
      Q <- as.matrix(Q)
      if (nrow(Q) < comp_avail) {
        comp_avail <- nrow(Q)
      }
      Q_mat <- Q[1:comp_avail, , drop = FALSE]
      
      
      cat("Cleaned T matrix (scores):\n")
      print(round(T_mat, 4))
      cat("Cleaned P matrix (loadings):\n")
      print(round(P_mat, 4))
      cat("Cleaned Q matrix (Y-loadings):\n")
      print(round(Q_mat, 4))
      
      write.csv(T_mat, paste0("SIMPLS1_CLEANED_T_", response_name, ".csv"))
      write.csv(P_mat, paste0("SIMPLS1_CLEANED_P_", response_name, ".csv"))
      write.csv(Q_mat, paste0("SIMPLS1_CLEANED_Q_", response_name, ".csv"))
    }
    
    if (!is.null(W)) {
      W_mat <- as.matrix(W)[, 1:optimal_comp, drop = FALSE]
      cat("Cleaned W matrix (weights):\n")
      print(round(W_mat, 4))
      write.csv(W_mat, paste0("SIMPLS1_CLEANED_W_", response_name, ".csv"))
    }
    
    # --- Regression Equation (Cleaned) ---
    coefs_clean <- coef(pls_model_clean, ncomp = optimal_comp)[, 1, 1]
    terms_clean <- paste0(round(coefs_clean, 4), "*", colnames(X))
    eq_clean <- paste(response_name, "=", paste(terms_clean, collapse = " + "))
    cat("Cleaned Regression Equation for", response_name, ":\n", eq_clean, "\n")
    
    # --- Cleaned Q² Calculation ---
    q2_vals_clean <- numeric(optimal_comp)
    for (d in 1:optimal_comp) {
      y_obs_clean <- Y_train_clean_centered[, 1]
      y_pred_clean <- predict(pls_model, ncomp = d)[-combined_outliers, 1, 1]
      q2_vals_clean[d] <- 1 - sum((y_obs_clean - y_pred_clean)^2) / sum((y_obs_clean - mean(y_obs_clean))^2)
    }
    q2_df_clean <- data.frame(Component = 1:optimal_comp, Q2 = round(q2_vals_clean, 4))
    write.csv(q2_df_clean, paste0("SIMPLS1_CLEANED_q2_", response_name, ".csv"))
    cat("Cleaned Q² values across components for", response_name, ":\n")
    print(q2_df_clean)
    
    # --- Cleaned VIP ---
    if (!is.null(W) && !is.null(T) && !is.null(Q)) {
      p <- nrow(W)
      SS_clean <- colSums(T^2) * colSums(Q^2)
      VIP_clean <- rep(0, p)
      for (j in 1:p) {
        VIP_clean[j] <- sqrt(p * sum(SS_clean * W[j, ]^2) / sum(SS_clean))
      }
      names(VIP_clean) <- colnames(X)
      cat("Cleaned VIP scores:\n")
      print(round(VIP_clean, 3))
      
      barplot(sort(VIP_clean, decreasing = TRUE),
              horiz = TRUE, las = 1, col = "skyblue",
              main = paste("Cleaned VIP Scores -", response_name),
              xlab = "VIP Score")
    } else {
      cat("Cleaned VIP could not be calculated.\n")
    }
  }
  
  
}

