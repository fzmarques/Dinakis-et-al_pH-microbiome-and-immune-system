# 3 June 2025
# Author: Evany Dinakis
########################################################################
### Metagenomic analyses - Scripts
########################################################################

################################################################################################################################################
# Spearman's correlation analysis (with FDR and co-variate adjustments)
################################################################################################################################################

library(ggplot2)
library(data.table)
library(dplyr)

metadata <- fread() #Replace with metadata file name 

# Define the variable of interest
variable1_name <- "xx"  # Replace with continuous variable of interest

if (!(variable1_name %in% colnames(metadata))) {
  stop("Error: The variable ", variable1_name, " is not found in metadata.")
}

var1 <- metadata[[variable1_name]]

# Function to remove outliers based on 1.5*IQR
remove_outliers <- function(x) {
  Q1 <- quantile(x, 0.25, na.rm = TRUE)
  Q3 <- quantile(x, 0.75, na.rm = TRUE)
  IQR <- Q3 - Q1
  lower <- Q1 - 1.5 * IQR
  upper <- Q3 + 1.5 * IQR
  x[x >= lower & x <= upper]
}

# Create a dataframe with outliers removed (single column)
clean_df <- data.frame(
  Night_24h_mean_DBP =
    remove_outliers(metadata[[variable1_name]])
)

# View
clean_df

fwrite(
  clean_df,
  paste0(variable1_name, "_outliers_removed.csv")
)



# ----------------------------------------------------
# Result containers
# ----------------------------------------------------
correlation_results <- data.frame(
  Variable1 = character(),
  Variable2 = character(),
  Correlation_Coefficient = numeric(),
  P_Value = numeric(),
  Method = character(),
  stringsAsFactors = FALSE
)

regression_results <- data.frame(
  Variable1 = character(),
  Variable2 = character(),
  Beta = numeric(),
  Std_Error = numeric(),
  P_Value = numeric(),
  stringsAsFactors = FALSE
)

# Loop through columns of interest (replace xx:yy with column indices)
for (i in c(xx:yy)) {
  
  var2_name <- colnames(metadata)[i]
  var2 <- metadata[[var2_name]]
  
  if (!is.numeric(var1) | !is.numeric(var2)) {
    cat("Skipping non-numeric variable:", var2_name, "\n")
    next
  }
  
  # Remove missing values first
  complete_data <- na.omit(data.frame(var1, var2))
  
  # Skip if insufficient data
  if (nrow(complete_data) < 3) {
    cat("Skipping:", var2_name, "due to insufficient non-missing data\n")
    next
  }
  
  # Remove outliers for both variables
  non_outlier_idx <- complete_data$var1 %in% remove_outliers(complete_data$var1) &
    complete_data$var2 %in% remove_outliers(complete_data$var2)
  clean_data <- complete_data[non_outlier_idx, ]
  
  # Skip if too few points remain
  if (nrow(clean_data) < 3) {
    cat("Skipping:", var2_name, "after outlier removal due to too few points\n")
    next
  }
  
  # Spearman correlation on cleaned data
  correlation_result <- cor.test(clean_data$var1, clean_data$var2, method = "spearman")
  
  # Store results
  correlation_results <- rbind(correlation_results, data.frame(
    Variable1 = variable1_name,
    Variable2 = var2_name,
    Correlation_Coefficient = correlation_result$estimate,
    P_Value = correlation_result$p.value,
    Method = "spearman"
  ))
}

# ---------------- Linear regression (adjusted) ----------------
lm_data <- metadata %>%
  select(all_of(c(variable1_name, var2_name, "Age", "Sex", "BMI"))) %>%
  na.omit()

if (nrow(lm_data) < 5) {
  cat("Skipping regression for:", var2_name, "\n")
  next
}

lm_formula <- as.formula(
  paste(variable1_name, "~", var2_name, "+ Age + Sex + BMI")
)

lm_fit <- lm(lm_formula, data = lm_data)
lm_summary <- summary(lm_fit)

regression_results <- rbind(
  regression_results,
  data.frame(
    Variable1 = variable1_name,
    Variable2 = var2_name,
    Beta = lm_summary$coefficients[var2_name, "Estimate"],
    Std_Error = lm_summary$coefficients[var2_name, "Std. Error"],
    P_Value = lm_summary$coefficients[var2_name, "Pr(>|t|)"]
  )
)


# ----------------------------------------------------
# FDR correction for correlations
# ----------------------------------------------------
correlation_results$FDR_q_value <- p.adjust(
  correlation_results$P_Value,
  method = "BH"
)

# ----------------------------------------------------
# Output
# ----------------------------------------------------
output_dir <- file.path(getwd(), variable1_name)
if (!dir.exists(output_dir)) dir.create(output_dir)

write.csv(
  correlation_results,
  file.path(output_dir, "correlation_results_FDR.csv"),
  row.names = FALSE
)

write.csv(
  regression_results,
  file.path(output_dir, "linear_regression_adjusted.csv"),
  row.names = FALSE
)