# Load required libraries
library(readxl)
library(pls)
library(parallel)
library(psych)

# Load dataset
file_path <- "C:/Users/louis/Documents/Louisa/University/Dissertation/DATASETS/Pharma dataset.xlsx"
df <- read_excel(file_path)

# Define X (binary) and Y (continuous) variables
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

# Extract and process data
X <- ifelse(as.matrix(df[, x_vars]) > 0, 1, 0)
Y <- as.matrix(df[, y_vars])

# Train/test split
set.seed(123)
train_idx <- sample(1:nrow(X), size = 0.8 * nrow(X))
X_train <- X[train_idx, ]; Y_train <- Y[train_idx, ]
X_test <- X[-train_idx, ]; Y_test <- Y[-train_idx, ]

# Center Y 
Y_train_centered <- scale(Y_train, center = TRUE, scale = FALSE)
train_mean_Y <- attr(Y_train_centered, "scaled:center")
Y_test_centered <- scale(Y_test, center = train_mean_Y, scale = FALSE)

# Cross-validation
pls_model <- plsr(Y_train_centered ~ X_train, method = "kernelpls", scale = FALSE, validation = "CV", segments = 10)
summary(pls_model)
validationplot(pls_model, val.type = "RMSEP", main = "Cross-validation for KernelPLS2 Components (RMSEP)")

# Optimal components per response
rmsep_array <- RMSEP(pls_model)$val
rmsep_matrix <- rmsep_array["CV", , , drop = FALSE][1,,]
optimal_per_response <- apply(rmsep_matrix, 1, which.min)
final_optimal_components <- max(optimal_per_response)
cat("Final optimal number of components (max across responses):", final_optimal_components, "\n")

# Final model
pls_model_final <- plsr(Y_train_centered ~ X_train, method = "kernelpls", ncomp = final_optimal_components, scale = FALSE)

# Predict on train and test
fitted_values_train <- predict(pls_model_final, ncomp = final_optimal_components)
predicted_response_test <- predict(pls_model_final, newdata = X_test, ncomp = final_optimal_components)

# Compute RMSEP per response on test set
rmsep_test <- numeric(ncol(Y_test_centered))
names(rmsep_test) <- colnames(Y_test_centered)

for (i in 1:ncol(Y_test_centered)) {
  actual  <- Y_test_centered[, i]
  pred    <- predicted_response_test[, i, 1]
  rmsep_test[i] <- sqrt(mean((actual - pred)^2))
}

cat("\nTest RMSEP per response (based on final model):\n")
print(round(rmsep_test, 4))



# Residuals and MAE
residuals_train <- Y_train_centered - fitted_values_train[, , 1]
mae_train <- mean(abs(residuals_train))
cat("MAE (Training):", mae_train, "\n")

# Score plot
scoreplot(pls_model_final, main = "Score Plot for KernelPLS2")

# Explained variance
explvar_values <- explvar(pls_model_final)
barplot(explvar_values, main = "Explained Variance by Component", xlab = "Component", ylab = "% Explained Variance")

# Observed vs Predicted plots with slope and R²
for (i in 1:ncol(Y_train_centered)) {
  observed <- as.numeric(Y_train_centered[, i])
  predicted <- as.numeric(fitted_values_train[, i, 1])
  
  if(length(observed) == length(predicted)) {
    plot(observed, predicted,
         main = paste("Observed vs Predicted (", colnames(Y_train)[i], ")"),
         xlab = "Observed", ylab = "Predicted", col = "blue", pch = 16)
    abline(0, 1, col = "red", lwd = 2)
    fit_line <- lm(predicted ~ observed)
    slope <- coef(fit_line)[2]
    R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
    cat("Slope for", colnames(Y_train)[i], ":", round(slope, 3), "R²:", round(R2, 4), "\n")
  }
}

# TRUE Q² calculation using cross-validated predictions
q2_matrix <- matrix(NA, nrow = ncol(Y_train_centered), ncol = final_optimal_components)
rownames(q2_matrix) <- colnames(Y_train)
colnames(q2_matrix) <- paste0("Comp_", 1:final_optimal_components)

for (j in 1:ncol(Y_train_centered)) {
  for (d in 1:final_optimal_components) {
    y_obs <- Y_train_centered[, j]
    y_pred <- predict(pls_model, ncomp = d)[, j, 1]
    q2_val <- 1 - sum((y_obs - y_pred)^2) / sum((y_obs - mean(y_obs))^2)
    q2_matrix[j, d] <- q2_val
  }
}

cat("Q² matrix (per response × component):\n")
print(round(q2_matrix, 4))

# Regression Equations
cat("\nRegression Equations for Centered Y:\n")
coefs <- coef(pls_model_final, ncomp = final_optimal_components)
predictor_names <- colnames(X_train)
response_names <- colnames(Y_train)

for (j in 1:dim(coefs)[2]) {
  terms <- paste0(round(coefs[, j, 1], 4), "*", predictor_names)
  eq <- paste(response_names[j], "=", paste(terms, collapse = " + "))
  cat(eq, "\n\n")
}

# VIP Calculation
W <- pls_model_final$loading.weights
W
T <- pls_model_final$scores
T
Q <- pls_model_final$Yloadings
if (!is.null(W) && !is.null(T) && !is.null(Q)) {
  h <- ncol(T)
  p <- ncol(X_train)
  SS <- colSums(T^2) * colSums(Q^2)
  VIP <- sqrt(p * rowSums((W^2 %*% diag(SS)) / sum(SS)))
  names(VIP) <- colnames(X_train)
  cat("VIP scores:\n")
  print(round(VIP, 3))
  
  barplot(sort(VIP, decreasing = TRUE), horiz = TRUE, las = 1,
          col = "skyblue", main = "VIP Scores (KernelPLS2)", xlab = "VIP Score")
} else {
  cat("VIP calculation not available.\n")
}

P <- pls_model_final$loadings     
P
Q

# Outlier Detection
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
cat("Hotelling's T² outliers:", outlier_idx_T2, "\n")
cat("Jackknife outliers:", outlier_idx_JK, "\n")
    
# ---------------------------
# Outlier Removal and Refit
# ---------------------------

# Combine indices and remove duplicates
outlier_indices_combined <- unique(c(outlier_idx_T2, outlier_idx_JK))
cat("Total unique outliers to be removed:", length(outlier_indices_combined), "\n")

# Remove outliers from training data
X_train_clean <- X_train[-outlier_indices_combined, ]
Y_train_clean <- Y_train[-outlier_indices_combined, ]

# Center cleaned Y
Y_train_clean_centered <- scale(Y_train_clean, center = TRUE, scale = FALSE)
train_mean_Y_clean <- attr(Y_train_clean_centered, "scaled:center")

# Refit KPLS2 on cleaned data
pls_model_clean <- plsr(Y_train_clean_centered ~ X_train_clean, method = "kernelpls", scale = FALSE, validation = "CV", segments = 10)

# Determine optimal number of components on cleaned data
rmsep_array_clean <- RMSEP(pls_model_clean)$val
rmsep_matrix_clean <- rmsep_array_clean["CV", , , drop = FALSE][1,,]
optimal_per_response_clean <- apply(rmsep_matrix_clean, 1, which.min)
final_optimal_components_clean <- max(optimal_per_response_clean)
cat("Optimal components after outlier removal:", final_optimal_components_clean, "\n")

# Final model with cleaned data
pls_model_final_clean <- plsr(Y_train_clean_centered ~ X_train_clean, method = "kernelpls", ncomp = final_optimal_components_clean, scale = FALSE)

# Predict on test set
predicted_clean_test <- predict(pls_model_final_clean, newdata = X_test, ncomp = final_optimal_components_clean)
rmsep_test_clean <- numeric(ncol(Y_test_centered))
names(rmsep_test_clean) <- colnames(Y_test_centered)

for (i in 1:ncol(Y_test_centered)) {
  actual <- Y_test_centered[, i]
  pred <- predicted_clean_test[, i, 1]
  rmsep_test_clean[i] <- sqrt(mean((actual - pred)^2))
}

cat("\nTest RMSEP after outlier removal:\n")
print(round(rmsep_test_clean, 4))

# Recompute MAE on training data
fitted_clean_train <- predict(pls_model_final_clean, ncomp = final_optimal_components_clean)
residuals_clean_train <- Y_train_clean_centered - fitted_clean_train[, , 1]
mae_clean_train <- mean(abs(residuals_clean_train))
cat("MAE (Training, cleaned):", mae_clean_train, "\n")

# Observed vs Predicted for cleaned model
for (i in 1:ncol(Y_train_clean_centered)) {
  observed <- as.numeric(Y_train_clean_centered[, i])
  predicted <- as.numeric(fitted_clean_train[, i, 1])
  
  if(length(observed) == length(predicted)) {
    plot(observed, predicted,
         main = paste("Observed vs Predicted (Cleaned -", colnames(Y_train)[i], ")"),
         xlab = "Observed", ylab = "Predicted", col = "purple", pch = 16)
    abline(0, 1, col = "red", lwd = 2)
    fit_line <- lm(predicted ~ observed)
    slope <- coef(fit_line)[2]
    R2 <- 1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
    cat("Slope (Cleaned) for", colnames(Y_train)[i], ":", round(slope, 3), "R²:", round(R2, 4), "\n")
  }
}

# ---------------------------
# Additional Outputs for Cleaned Model
# ---------------------------

# Regression Equations (Cleaned)
cat("\nRegression Equations for Centered Y (Cleaned Model):\n")
coefs_clean <- coef(pls_model_final_clean, ncomp = final_optimal_components_clean)
for (j in 1:dim(coefs_clean)[2]) {
  terms <- paste0(round(coefs_clean[, j, 1], 4), "*", predictor_names)
  eq <- paste(response_names[j], "=", paste(terms, collapse = " + "))
  cat(eq, "\n\n")
}

# VIP Calculation (Cleaned)
W_clean <- pls_model_final_clean$loading.weights
T_clean <- pls_model_final_clean$scores
Q_clean <- pls_model_final_clean$Yloadings
if (!is.null(W_clean) && !is.null(T_clean) && !is.null(Q_clean)) {
  h_clean <- ncol(T_clean)
  p_clean <- ncol(X_train_clean)
  SS_clean <- colSums(T_clean^2) * colSums(Q_clean^2)
  VIP_clean <- sqrt(p_clean * rowSums((W_clean^2 %*% diag(SS_clean)) / sum(SS_clean)))
  names(VIP_clean) <- colnames(X_train_clean)
  cat("VIP scores (Cleaned):\n")
  print(round(VIP_clean, 3))
  
  barplot(sort(VIP_clean, decreasing = TRUE), horiz = TRUE, las = 1,
          col = "orchid", main = "VIP Scores (Cleaned KernelPLS2)", xlab = "VIP Score")
} else {
  cat("VIP calculation not available for cleaned model.\n")
}

# Loadings (P) and Y Loadings (Q) for Cleaned Model
P_clean <- pls_model_final_clean$loadings
Q_clean <- pls_model_final_clean$Yloadings
W_clean  # weights
P_clean  # X loadings
Q_clean  # Y loadings
T_clean  # scores

# TRUE Q² calculation for cleaned model
q2_matrix_clean <- matrix(NA, nrow = ncol(Y_train_clean_centered), ncol = final_optimal_components_clean)
rownames(q2_matrix_clean) <- colnames(Y_train)
colnames(q2_matrix_clean) <- paste0("Comp_", 1:final_optimal_components_clean)

for (j in 1:ncol(Y_train_clean_centered)) {
  for (d in 1:final_optimal_components_clean) {
    y_obs <- Y_train_clean_centered[, j]
    y_pred <- predict(pls_model_clean, ncomp = d)[, j, 1]
    q2_val <- 1 - sum((y_obs - y_pred)^2) / sum((y_obs - mean(y_obs))^2)
    q2_matrix_clean[j, d] <- q2_val
  }
}
cat("Q² matrix (Cleaned model):\n")
print(round(q2_matrix_clean, 4))
