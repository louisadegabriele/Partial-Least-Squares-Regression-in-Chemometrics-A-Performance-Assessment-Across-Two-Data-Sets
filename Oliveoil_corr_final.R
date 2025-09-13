# Load necessary libraries
library(pls)
library(writexl)

# Load the oliveoil data
data(oliveoil)

# Separate predictors (X) and responses (Y)
X <- oliveoil$chemical
Y <- oliveoil$sensory

# Helper function to safely perform Shapiro-Wilk test
safe_shapiro <- function(x) {
  if (length(x) >= 3 && length(x) <= 5000) {
    return(shapiro.test(x)$p.value)
  } else {
    return(NA)
  }
}

# Normality test results for X variables
normality_X <- apply(X, 2, safe_shapiro)
normality_Y <- apply(Y, 2, safe_shapiro)

# Determine global methods
global_method_xx <- if (all(normality_X > 0.05, na.rm = TRUE)) "pearson" else "spearman"
global_method_yy <- if (all(normality_Y > 0.05, na.rm = TRUE)) "pearson" else "spearman"
global_method_xy <- if (global_method_xx == "pearson" && global_method_yy == "pearson") "pearson" else "spearman"

cat("\nSelected method for X vs X:", global_method_xx)
cat("\nSelected method for Y vs Y:", global_method_yy)
cat("\nSelected method for X vs Y:", global_method_xy, "\n")

# Correlation matrices
x_x_cor <- cor(X, method = global_method_xx, use = "pairwise.complete.obs")
y_y_cor <- cor(Y, method = global_method_yy, use = "pairwise.complete.obs")
x_y_cor <- cor(X, Y, method = global_method_xy, use = "pairwise.complete.obs")

# Convert results to data frames
x_x_cor_df <- as.data.frame(x_x_cor)
y_y_cor_df <- as.data.frame(y_y_cor)
x_y_cor_df <- as.data.frame(x_y_cor)
colnames(x_y_cor_df) <- colnames(Y)
rownames(x_y_cor_df) <- colnames(X)

# Add rownames as a proper first column for Excel output
x_x_cor_df_out <- cbind(Variable = rownames(x_x_cor_df), x_x_cor_df)
y_y_cor_df_out <- cbind(Variable = rownames(y_y_cor_df), y_y_cor_df)
x_y_cor_df_out <- cbind(Variable = rownames(x_y_cor_df), x_y_cor_df)

# Save all outputs into an Excel file
output_path <- "C:/Users/louis/Documents/Louisa/University/Thesis/OUTPUTS FINAL/OLIVEOIL/correlation_analysis_olive_FINAL3.xlsx"

write_xlsx(list(
  "X vs X Correlation" = x_x_cor_df_out,
  "Y vs Y Correlation" = y_y_cor_df_out,
  "X vs Y Correlation" = x_y_cor_df_out
), output_path)

cat("\n✅ Correlation analysis completed and results saved to Excel.\n")
