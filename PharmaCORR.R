# ---- Packages ----
library(readxl)
library(writexl)
library(psych)

# ---- File paths ----
file_path   <- "C:/Users/louis/Documents/Louisa/University/Dissertation/DATASETS/Pharma dataset.xlsx"
output_path <- "C:/Users/louis/Documents/Louisa/University/Dissertation/OUTPUTS FINAL/Correlation_Analysis_Claude_final.xlsx"

# ensure output directory exists
out_dir <- dirname(output_path)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- Load the data ----
df <- read_excel(file_path)

# ---- Define variables  ----
x_vars <- c(
  "Aniline", "Arene", "Azaarene", "Benzene ring", "Heteroarene", "Phenol", "Alkene",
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
  "Sulfonamide", "Sulfonate ester", "Thioester", "Thiol"
)

y_vars <- c("Density", "Total SA", "Polar SA", "Log P", "MW", "No of atoms")

# ---- Select relevant columns ----
binary_vars     <- df[, x_vars, drop = FALSE] 
continuous_vars <- df[, y_vars, drop = FALSE] 

# ---- Initialize correlation matrices ----
num_x <- ncol(binary_vars)
num_y <- ncol(continuous_vars)
cor_matrix    <- matrix(NA_real_, nrow = num_x, ncol = num_y)
p_matrix      <- matrix(NA_real_, nrow = num_x, ncol = num_y)
method_matrix <- matrix(NA_character_, nrow = num_x, ncol = num_y)

# ---- Compute correlation coefficients and p-values between X and Y ----
for (i in seq_len(num_x)) {
  for (j in seq_len(num_y)) {
    x_data <- binary_vars[[i]]
    y_data <- continuous_vars[[j]]
    
    if (length(unique(x_data)) > 1 && length(unique(y_data)) > 1) {
      shapiro_result <- try(shapiro.test(y_data), silent = TRUE)
      y_normal <- !inherits(shapiro_result, "try-error") && shapiro_result$p.value > 0.05
      
      if (all(x_data %in% c(0, 1))) {
        if (y_normal) {
          test_result <- cor.test(x_data, y_data, method = "pearson")
          method_used <- "pearson"
        } else {
          test_result <- cor.test(x_data, y_data, method = "spearman")
          method_used <- "spearman"
        }
      } else {
        if (y_normal) {
          test_result <- cor.test(x_data, y_data, method = "pearson")
          method_used <- "pearson"
        } else {
          test_result <- cor.test(x_data, y_data, method = "spearman")
          method_used <- "spearman"
        }
      }
      
      cor_matrix[i, j]    <- unname(test_result$estimate)
      p_matrix[i, j]      <- test_result$p.value
      method_matrix[i, j] <- method_used
    }
  }
}

# ---- Correlation among X variables ----
x_cor_matrix <- cor(binary_vars, method = "pearson", use = "pairwise.complete.obs")

# ---- Correlation among Y variables ----
normality_results_y <- apply(continuous_vars, 2, function(y) shapiro.test(y)$p.value)
if (all(normality_results_y > 0.05, na.rm = TRUE)) {
  y_cor_matrix <- cor(continuous_vars, method = "pearson", use = "pairwise.complete.obs")
  y_method <- "pearson"
} else {
  y_cor_matrix <- cor(continuous_vars, method = "spearman", use = "pairwise.complete.obs")
  y_method <- "spearman"
}

# ---- Convert matrices to data frames ----
colnames(cor_matrix)    <- colnames(continuous_vars)
rownames(cor_matrix)    <- colnames(binary_vars)
colnames(p_matrix)      <- colnames(continuous_vars)
rownames(p_matrix)      <- colnames(binary_vars)
colnames(method_matrix) <- colnames(continuous_vars)
rownames(method_matrix) <- colnames(binary_vars)

cor_df     <- as.data.frame(cor_matrix)
p_df       <- as.data.frame(p_matrix)
method_df  <- as.data.frame(method_matrix)
x_cor_df   <- as.data.frame(x_cor_matrix)
y_cor_df   <- as.data.frame(y_cor_matrix)

# Add rownames as first column for Excel
cor_df_out    <- cbind(Variable = rownames(cor_df),    cor_df,    row.names = NULL)
p_df_out      <- cbind(Variable = rownames(p_df),      p_df,      row.names = NULL)
method_df_out <- cbind(Variable = rownames(method_df), method_df, row.names = NULL)
x_cor_df_out  <- cbind(Variable = rownames(x_cor_df),  x_cor_df,  row.names = NULL)
y_cor_df_out  <- cbind(Variable = rownames(y_cor_df),  y_cor_df,  row.names = NULL)

# =============================================================================
#  Filtered correlation tables and histograms
# =============================================================================

upper_tri_long <- function(M, nm) {
  k <- ncol(M)
  idx <- upper.tri(M, diag = FALSE)
  data.frame(
    Var1 = rep(nm, each = k)[idx],
    Var2 = rep(nm, times = k)[idx],
    r    = M[idx],
    stringsAsFactors = FALSE
  )
}

# X vs Y long form
xy_long <- data.frame(
  X = rownames(cor_matrix)[row(cor_matrix)],
  Y = colnames(cor_matrix)[col(cor_matrix)],
  r = as.vector(cor_matrix),
  stringsAsFactors = FALSE
)
xy_long <- xy_long[!is.na(xy_long$r), ]

# X vs X (upper) and Y vs Y (upper)
xx_long <- upper_tri_long(x_cor_matrix, colnames(x_cor_matrix))
yy_long <- upper_tri_long(y_cor_matrix, colnames(y_cor_matrix))
xx_long <- xx_long[!is.na(xx_long$r), ]
yy_long <- yy_long[!is.na(yy_long$r), ]

# Filters
xy_gt_05    <- subset(xy_long, r > 0.5)
xy_absgt_05 <- subset(xy_long, abs(r) > 0.5)
xx_absgt_05 <- subset(xx_long, abs(r) > 0.5)
yy_absgt_05 <- subset(yy_long, abs(r) > 0.5)

# ---- Write to Excel (base sheets)
wb <- list(
  "Correlation Coefficients" = cor_df_out,
  "P-values"                 = p_df_out,
  "Methods Used"             = method_df_out,
  "X vs X Correlation"       = x_cor_df_out,
  "Y vs Y Correlation"       = y_cor_df_out,
  "XvsY r>0.5"               = xy_gt_05,
  "XvsY |r|>0.5"             = xy_absgt_05,
  "XvsX upper |r|>0.5"       = xx_absgt_05
)

# YvsY filtered sheet
yy_name <- sprintf("YvsY upper |r|>0.5 (%s)", y_method)
wb[[yy_name]] <- yy_absgt_05

# Write Excel
write_xlsx(wb, output_path)

# ---- Histograms (PNG) saved next to Excel ----
png(file.path(out_dir, "hist_XvsY_r.png"), width = 1200, height = 900, res = 150)
hist(xy_long$r, breaks = 30, main = "Correlation Distribution: X vs Y", xlab = "Correlation (r)")
dev.off()

png(file.path(out_dir, "hist_XvsX_r_upper.png"), width = 1200, height = 900, res = 150)
hist(xx_long$r, breaks = 30, main = "Correlation Distribution: X vs X (upper triangle)", xlab = "Correlation (r)")
dev.off()

png(file.path(out_dir, "hist_YvsY_r_upper.png"), width = 1200, height = 900, res = 150)
hist(yy_long$r, breaks = 30, main = sprintf("Correlation Distribution: Y vs Y (upper triangle) [%s]", y_method), xlab = "Correlation (r)")
dev.off()

# ---- Console summaries ----
print("Correlation matrix (X vs Y):"); print(cor_df)
print("P-values matrix (X vs Y):");   print(p_df)
print("Methods used matrix (X vs Y):"); print(method_df)
print("Correlation matrix (X vs X):"); print(x_cor_df)
print(sprintf("Correlation matrix (Y vs Y) [%s]:", y_method)); print(y_cor_df)

cat("\nFiltered sheets added:\n  - 'XvsY r>0.5'\n  - 'XvsY |r|>0.5'\n  - 'XvsX upper |r|>0.5'\n  - '", yy_name, "'\n", sep = "")
cat(sprintf("\nHistograms saved:\n  %s\n  %s\n  %s\n",
            file.path(out_dir, "hist_XvsY_r.png"),
            file.path(out_dir, "hist_XvsX_r_upper.png"),
            file.path(out_dir, "hist_YvsY_r_upper.png")))
