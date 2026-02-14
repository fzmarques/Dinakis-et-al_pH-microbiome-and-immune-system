# 29 April 2025
# Author: Leticia Camargo Tavares 
# Edits: Evany Dinakis
########################################################################
### Metagenomic analyses - Scripts
########################################################################

################################################################################################################################################
# Differential Abundance Analysis (Maalin2): Taxonomic profiling
################################################################################################################################################


#### Install required packages and load
# Define the required packages
required_packages <- c("Maaslin2", "data.table", "tidyverse", "chemometrics")  # Add your packages here
# Function to check and install missing packages
install_if_missing <- function(packages) {
  missing_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
  if (length(missing_packages) > 0) {
    install.packages(missing_packages, dependencies = TRUE)
  }
}
# Check and install packages
install_if_missing(required_packages)
# Load the packages
lapply(required_packages, library, character.only = TRUE)

#### Set the working directory (this is the folder where you are doing your analysis)
setwd()

#### Load input data
input_relative <- fread() # Ensure only levels up to species are included (remove t__); format should be columns as taxonomy, rows as abundance of each class
metadata <- fread()


# Metadata: re-order ID numbers numerically & make them the row names 
metadata <- as.data.frame(metadata)
metadata <- metadata[order(metadata$microba_ID), ]
rownames(metadata) <- metadata$microba_ID
metadata$microba_ID <- NULL  # remove the column after setting as rownames

# input_relative: re-order ID numbers numerically & make them the row names
input_relative <- as.data.frame(input_relative)
input_relative <- input_relative[order(input_relative$Name), ]
rownames(input_relative) <- input_relative$Name
input_relative$Name <- NULL  # remove the column after setting as rownames

#Factorise any binary variable and set levels
# example:
metadata$Sex_female <- factor(metadata$Sex_female, levels=c("Male","Female"))


#### Check if the order of rownames bewteen Metaphlan Table (Species) and Metadata is matching
table(rownames(input_relative) == rownames(metadata))


## Maaslin2 function ##
# The function below will return default maaslin and custom-made outputs (statistics, tables, etc)
maaslin2_model <- function(df_input, covariate_list, pheno, min_prev=0.05, norm_method="CLR", transf_method="NONE", model="CLR"){
  
  dir.create( paste0("./maaslin2_output_", pheno), showWarnings = FALSE)
  output_path <- paste0("./maaslin2_output_", pheno)
  
  # maaslin2 model
  fit_data = Maaslin2(
    input_data = df_input,
    input_metadata = metadata,
    min_prevalence = min_prev,
    min_abundance = 0,
    analysis_method = 'LM',
    normalization = norm_method,
    transform= transf_method,
    correction="BH",
    standardize = FALSE,
    fixed_effects = covariate_list,
    output = output_path)
  
  assoc <- as.data.table(fit_data$results)
  
  # FDR adjustment for the phenotype of interest ("pheno") only
  length_comparisons <- assoc[metadata==pheno, .N]
  assoc <- assoc[metadata==pheno, ]
  assoc <- assoc %>% 
    .[, "FDR" := p.adjust(pval, method="fdr", n=length_comparisons)] %>%
    .[, "sig_FDR":= ifelse(FDR<0.05, 1, 0) ] %>%
    .[, "model" := model]
  fwrite(assoc, paste0(output_path,"/DAA_maaslin2_", model, "_", pheno, "_FDR.txt"), sep="\t")
  
  # Barplot (FDR<0.05)
  assoc_sig_FDR <- assoc[metadata==pheno & FDR<0.05 & order(coef),]
  assoc_sig_FDR$feature <- factor(assoc_sig_FDR$feature, 
                                  levels = assoc_sig_FDR[order(-coef), feature])
  plot_FDR <- ggplot(assoc_sig_FDR, aes(x=coef, y=feature, fill=pheno)) +
    geom_bar(stat="identity") +
    labs(x="coefficient", 
         y="", 
         title="Significant taxa (FDR<0.05)", 
         fill="") +
    theme_bw() +
    theme(axis.text.x=element_text(size=10),
          axis.text.y=element_text(size=6),
          axis.title=element_text(size=10))
  ggsave(plot=plot_FDR, filename=paste0(output_path,"/DAA_maaslin2_",model, "_", pheno, "_FDR.pdf"), width=7, height=7)
  
  # Summary table
  table <- data.frame(
    "phenotype"=pheno,
    "model"=model,
    "N comparisons"=length_comparisons,
    "FDR<0.05"= assoc[metadata==pheno & pval<0.05 & FDR<0.05 & order(coef), .N])
  fwrite(table, paste0(output_path,"/DAA_maaslin2_",model, "_", pheno, "_summary.txt"), sep="\t")
  
  print(table)
}

column_indices <- xx:yy  # use this if you are analysing more than one variable at a time

# Loop through each column in the specified range
for (col_index in column_indices) {
  # Get the column name dynamically
  pheno_name <- colnames(metadata)[col_index]
  
  # Print the selected column name for debugging
  cat("Running analysis for:", pheno_name, "\n")
  
  # Run Maaslin2 model using the dynamically selected column
  result <- maaslin2_model(
    df_input = input_relative,
    covariate_list = c(pheno_name, "Age", "Sex", "BMI"),  # Use extracted column name
    pheno = pheno_name
  )
}