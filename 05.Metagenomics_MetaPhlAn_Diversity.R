# 12 March 2025
# Author: Leticia Camargo Tavares 
# Edits: Evany Dinakis
########################################################################
### Metagenomic analyses - Scripts
########################################################################

################################################################################################################################################
# Alpha and beta diversity analyses 
################################################################################################################################################

#### Load input data
# --> What do you need?
# i) SGB phylogenetic tree (file: mpa_vJun23_CHOCOPhlAnSGB_202307.nwk)
# ii) metaphlan table: relative abundances for all levels (only leave clade names with "t__", which contains information of Species Genome Bins - SGB)
#     Obs: clade_names should be in the 1st column (original table - not transposed)
# iii) metadata
mpa_tree <- ape::read.tree("mpa_vJun23_CHOCOPhlAnSGB_202307.nwk")
input_relative_SGB <- fread("metaphlan_SGB_rel.txt")
metadata <- fread("metadata.txt")


############################################################
# 1.1 Metaphlan Table and Metadata formatting

#### Metaphlan Table
# Obs: clade_names should be in the 1st column (original table, not transposed)


#### Metadata
# Adding rownames to metadata
# !! Note: in this script, I name the column with sample IDs as "microba_ID"
metadata <- as.data.frame(metadata)
rownames(metadata) <- metadata$microba_ID

## Factorise any metadata and set levels
metadata$sex <- factor(metadata$sex, levels=c("Male","Female"))


############################################################
# 1.2 Diversity metrics calculation (alpha and beta diversity)
# !!!NOTE: Metrics are calculated per SGB (defined in '|t__SGB')
# The function below will calculate diversity metrics:
# --> alpha diversity: shannon and simpsom
# --> beta diversity: unifrac (weighted and unweighted)
diversity_calculation <- function(mpa_table) {
  
  ##### Formatting
  # Extract only the SGB number, removing "_group" if present
  mpa_table[,1] <- gsub(".*;t__SGB", "", mpa_table[,1])
  
  # Extract only the SGB number, removing "_group" if present
  > mpa_table[,1] <- gsub(".*;t__SGB(\\d+)(_group)?", "\\1", mpa_table[,1])
  
  mpa_table[,1] <- gsub("_group$", "", mpa_table[,1])
  rownames(mpa_table) <- mpa_table[,1]
  mpa_table <- mpa_table[,-1]
  
  #######################################################################################
  ### Beta diversity - Unifrac
  #######################################################################################
  # remove SGB not present in the tree
  removed <- setdiff(rownames(mpa_table), mpa_tree$tip.label)
  fwrite(as.data.frame(removed), "removed_SGB_diversity.txt", sep="\t", row.names=F, col.names=F)
  filt_tree <- ape::keep.tip(mpa_tree, setdiff(rownames(mpa_table), removed))
  filt_mpa_table <- mpa_table[filt_tree$tip.label,]
  
  # beta diversity - unifrac calculation
  mat_weighted_unifrac <- rbiom::beta.div(as.matrix(filt_mpa_table), tree=filt_tree, method="unifrac", weighted=TRUE)
  mat_unweighted_unifrac <- rbiom::beta.div(as.matrix(filt_mpa_table), tree=filt_tree, method="unifrac", weighted=FALSE)
  
  # Save tables
  write.table(as.matrix(mat_weighted_unifrac), "./metaphlan_weighted_unifrac_beta.tsv", sep = '\t', quote = FALSE, col.names=NA)
  write.table(as.matrix(mat_unweighted_unifrac), "./metaphlan_unweighted_unifrac_beta.tsv", sep = '\t', quote = FALSE, col.names=NA)
  
  #######################################################################################
  ### Alpha diversity - Shannon and Simpsom
  #######################################################################################
  
  # alpha diversity - calculation
  mat_shannon <- microbiome::alpha(mpa_table, index = c("diversity_shannon"))
  mat_simpsom <- microbiome::alpha(mpa_table, index = c("diversity_gini_simpson"))
  
  write.table(as.matrix(mat_shannon), "./metaphlan_shannon_alpha.tsv", sep = '\t', quote = FALSE, col.names=NA)
  write.table(as.matrix(mat_simpsom ),"./metaphlan_simpsom_alpha.tsv", sep = '\t', quote = FALSE, col.names=NA)
  
  
  #######################################################################################
  # Saving SGB list in tree (mpa_tree) used for alpha and beta diversity calculation
  sgb_tree <- rownames(filt_mpa_table)
  sgb_tree <- paste0("SGB", sgb_tree)
  # Save table
  fwrite(as.data.frame(sgb_tree), 
         "./included_SGB_diversity.txt",
         sep="\t", col.names=F, row.names=F)
  paste0(length(sgb_tree), " SGB were included for diversity metrics calculation!")
  
  ############################################################
  # 1.3 Diversity statistical analyses and plots
  
  ###############################################
  ########### 1.3 A) Alpha diversity ###########
  ###############################################
  
  #### Load the alpha diversity metrics tables saved in the previous step
  # Alpha diversity
  shannon_mat <- fread("./metaphlan_shannon_alpha.tsv", header=T)
  colnames(shannon_mat) <- c("microba_ID", "shannon")  # set colnames
  simpsom_mat <- fread("./metaphlan_simpsom_alpha.tsv", header=T)
  colnames(simpsom_mat) <- c("microba_ID", "simpsom")  # set colnames
  
  #### Merge alpha diversity data with metadata (based on the column "microba_ID")
  alpha_mat <- merge(shannon_mat, simpsom_mat, by="microba_ID")
  rownames(alpha_mat) <- alpha_mat$microba_ID
  # Assuming the columns in alpha_mat are in the same order as metadata rows
  meta_alpha <- cbind(metadata, alpha_mat[, c("shannon", "simpsom")])
  
  # set alpha metrics as numeric
  meta_alpha$shannon <- as.numeric(meta_alpha$shannon)
  meta_alpha$simpsom <- as.numeric(meta_alpha$simpsom)
  # save the metadata combined with alpha diversity metrics if you need in the future
  fwrite( as.data.frame(meta_alpha), "metadata_alpha.txt", sep="\t")
  
  #### Statistical analyses
  # The function below will return a summary statistics table with coefficients and p-values for each statistical test, based on:
  # --> wilcoxon test for binary variables (with two groups)
  # --> linear regression for continuous variables (after log-transformation of alpha diversity metrics)
  alpha_summary <- function(df, factor_columns, cont_columns) {
    
    df <- as.data.table(df)
    
    ########################################################
    # Apply the wilcoxon function to each binary column
    ####### P-values for binary variables
    # factor_columns - group columns (e.g., phenotype=HTN versus NM, sex=Female vs Males, etc)
    
    p_binary_shannon <- apply(df[, ..factor_columns], 2, function(x) wilcox.test(df$shannon ~ x)$p.value)
    p_binary_shannon <- as.data.frame(unlist(p_binary_shannon))
    colnames(p_binary_shannon) <- "p_shannon"
    
    p_binary_simpsom <- apply(df[, ..factor_columns], 2, function(x) wilcox.test(df$simpsom ~ x)$p.value)
    p_binary_simpsom <- as.data.frame(unlist(p_binary_simpsom))
    colnames(p_binary_simpsom) <- "p_simpsom"
    
    # join
    p_binary <- cbind(p_binary_shannon, 
                      p_binary_simpsom)
    p_binary$"variable" <- factor_columns
    
    
    ### stat (W) and median diff - shannon
    coeff_binary_shannon <- apply(df[, ..factor_columns], 2, function(x) wilcox.test(df$shannon ~ x)$statistic)
    coeff_binary_shannon <- as.data.frame(unlist(coeff_binary_shannon))
    colnames(coeff_binary_shannon) <- "coeff_shannon"
    
    mediandiff_binary_shannon <- sapply(factor_columns, function(x) {
      group_medians <- tapply(df$shannon, df[[x]], median, na.rm=TRUE)
      median_difference <- diff(group_medians)
      return(median_difference) }
    )
    mediandiff_binary_shannon <- as.data.frame(mediandiff_binary_shannon)
    colnames(mediandiff_binary_shannon) <- "diff_shannon"
    
    ### stat (W) and median diff - simpsom
    coeff_binary_simpsom <- apply(df[, ..factor_columns], 2, function(x) wilcox.test(df$simpsom ~ x)$statistic)
    coeff_binary_simpsom <- as.data.frame(unlist(coeff_binary_simpsom))
    colnames(coeff_binary_simpsom) <- "coeff_simpsom"
    
    mediandiff_binary_simpsom <- sapply(factor_columns, function(x) {
      group_medians <- tapply(df$simpsom, df[[x]], median, na.rm=TRUE)
      median_difference <- diff(group_medians)
      return(median_difference) }
    )
    mediandiff_binary_simpsom <- as.data.frame(mediandiff_binary_simpsom)
    colnames(mediandiff_binary_simpsom) <- "diff_simpsom"
    
    rownames(mediandiff_binary_shannon) <- rownames(coeff_binary_shannon)
    rownames(mediandiff_binary_simpsom) <- rownames(coeff_binary_simpsom)
    
    # join
    coeff_binary <- cbind(coeff_binary_shannon, mediandiff_binary_shannon,
                          coeff_binary_simpsom, mediandiff_binary_simpsom)
    coeff_binary$"variable" <- factor_columns
    
    ########################################################
    # Apply the LR function to each continuous column
    ####### P-values for continuous variables (after log transformation of shannon and simpsom)
    # cont_columns -> continuous columns of interest 
    
    p_cont_shannon <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$shannon) ~ x, family= gaussian))$coefficients[2,4] )
    p_cont_shannon <- as.data.frame(unlist(p_cont_shannon))
    colnames(p_cont_shannon) <- "p_shannon"
    
    p_cont_simpsom <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$simpsom) ~ x, family= gaussian))$coefficients[2,4] )
    p_cont_simpsom <- as.data.frame(unlist(p_cont_simpsom))
    colnames(p_cont_simpsom) <- "p_simpsom"
    
    # join
    p_cont <- cbind(p_cont_shannon, 
                    p_cont_simpsom)
    p_cont$"variable" <- cont_columns
    
    ####### Coeff (Beta and SE) for continuous variables (after log transformation of shannon and simpsom)
    # cont_columns -> continuous columns of interest
    
    ### beta and SE - shannon
    coeff_cont_shannon <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$shannon) ~ x, family= gaussian))$coefficients[2,1] )
    coeff_cont_shannon <- as.data.frame(unlist(coeff_cont_shannon))
    colnames(coeff_cont_shannon) <- "coeff_shannon"
    
    se_cont_shannon <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$shannon) ~ x, family= gaussian))$coefficients[2,2] )
    se_cont_shannon <- as.data.frame(unlist(se_cont_shannon))
    colnames(se_cont_shannon) <- "diff_shannon"
    
    ### beta and SE - simpsom
    coeff_cont_simpsom <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$simpsom) ~ x, family= gaussian))$coefficients[2,1] )
    coeff_cont_simpsom <- as.data.frame(unlist(coeff_cont_simpsom))
    colnames(coeff_cont_simpsom) <- "coeff_simpsom"
    
    se_cont_simpsom <- apply(df[, ..cont_columns], 2, function(x) summary(glm(log(df$simpsom) ~ x, family= gaussian))$coefficients[2,2] )
    se_cont_simpsom <- as.data.frame(unlist(se_cont_simpsom))
    colnames(se_cont_simpsom) <- "diff_simpsom"
    
    # join
    coeff_cont <- cbind(coeff_cont_shannon, se_cont_shannon,
                        coeff_cont_simpsom, se_cont_simpsom)
    coeff_cont$"variable" <- cont_columns
    
    ########################################################
    # join both p_binary & p_cont
    alpha_p <- rbind(p_binary, p_cont)
    # join both coeff_binary & coeff_cont
    alpha_coeff <- rbind(coeff_binary, coeff_cont)
    # merge by variable
    alpha_summary_table <- merge(alpha_p, alpha_coeff, by="variable")
    # save summary table
    fwrite(alpha_summary_table, "alpha_diversity_associations_summary.csv", row.names=F)
  }
  ### Example of usage of alpha_summary function:
  # !!! You will need to define all the variables you want to compare alpha diversity, where:
  # --> "factor_columns" are group columns 
  # --> "cont_columns" are continuous columns of interest 
  alpha_summary(df = meta_alpha, 
                factor_columns = c(),
                cont_columns = c() 
  )
  
  ####### Scatterplot (alpha diversity) - for continuous variables
  # The function below will return a scatterplot and p-value, based on:
  # --> linear regression for continuous variables (after log-transformation of alpha diversity metrics)
  alpha_scatterplot <- function(df, alpha_metric_name, cont_column, cont_lab){
    
    df <- as.data.table(df)
    
    # log-transform alpha column
    df[, "alpha_log" := log(df[[alpha_metric_name]]) ]
    
    # Create formula from the column names
    formula <- as.formula(paste("alpha_log ~", cont_column))
    
    # Fit regression model
    fit <- glm(formula, family= gaussian, data=df)
    p_reg <- summary(fit)$coefficients[2,4]
    
    # Plot
    plot_diversity <- ggplot(df, aes(x=df[[cont_column]], y=alpha_log)) +
      geom_point(size=2, colour="blue", na.rm=TRUE) + 
      theme_classic() + 
      xlab(cont_lab) +
      ylab(paste0("log(",alpha_metric_name,")") ) +
      theme(legend.position="none") +
      annotate("text", x=Inf, y=-Inf, label=paste0("P=", round(p_reg, 3)," (LR) "), hjust=1, vjust=-1, size=3) +
      geom_smooth(method=lm)
    
    # Save plot
    dir.create("./plots_alpha", showWarnings = FALSE)
    ggsave(plot= plot_diversity, filename= paste0("./plots_alpha/scatterplot_alpha_", alpha_metric_name, "_", cont_column, ".png"), height = 3, width = 3.5)
  }
  ### Example of usage of alpha_scatterplot function:
  ### e.g.,: pH
  alpha_scatterplot(df = meta_alpha,
                    alpha_metric_name = "shannon",
                    cont_column = "fourth_quartile", cont_lab = "fourth_quartile")
  alpha_scatterplot(df = meta_alpha,
                    alpha_metric_name = "simpsom",
                    cont_column = "fourth_quartile", cont_lab = "fourth_quartile")
  
  ###############################################
  ########### 1.3 B) Beta diversity ###########
  ###############################################
  
  #### Load the beta diversity metrics tables saved in the previous step
  # Beta diversity
  weighted_dist_mat <- as.matrix(fread("./metaphlan_weighted_unifrac_beta.tsv"), rownames=1)
  unweighted_dist_mat <- as.matrix(fread("./metaphlan_unweighted_unifrac_beta.tsv"), rownames=1)
  
  #### Statistical analyses
  # The function below will return a summary statistics table with coefficients and p-values for each statistical test, based on:
  # --> PERMANOVA for binary and continuous variables 
  beta_summary <- function(df, beta_metric_name, factor_columns, cont_columns) 
    #Perform PCoA
    unweighted_pcoa <- cmdscale(as.dist(unweighted_dist_mat), k = 2, eig = TRUE)
  # Convert results to dataframe
  unweighted_pcoa_df <- as.data.frame(unweighted_pcoa$points)
  colnames(unweighted_pcoa_df) <- c("PC1", "PC2")  # Rename axes
  unweighted_pcoa_df$microba_ID <- rownames(unweighted_dist_mat)  # Add sample IDs
  # Extract numeric part (assuming row names are like "BBL6092")
  unweighted_pcoa_df <- unweighted_pcoa_df[order(as.numeric(gsub("\\D", "", rownames(unweighted_pcoa_df)))), ]
  unweighted_pcoa_df$microba_ID <- NULL  # Removes the column
  all(rownames(metadata) == rownames(unweighted_pcoa_df))
  # merge with metadata
  pcoa_meta_unweighted <- cbind(metadata, unweighted_pcoa_df[, c("PC1", "PC2")])
  # save the metadata combined with PCs for plot
  fwrite(pcoa_meta_unweighted, paste0("metadata_beta_PCoA_unweighted", ".txt"), sep="\t")
  
  ########################################################
  # PERMANOVA
  set.seed(36) #reproducible results
  pcoa_meta <- as.data.table(pcoa_meta)
  
  # --> Define factor columns in the function
  # factor_columns - group columns 
  # --> Define continuous columns in the function           
  # cont_columns -> continuous columns of interest 
  
  ####### P-values for binary variables
  # Apply PERMANOVA function to each column
  p_binary_permanova <- lapply(factor_columns, function(col) {
    x <- pcoa_meta[ !is.na(pcoa_meta[[col]]), ] # Remove rows with NA in the column
    if (length(unique(x[[col]])) < 2) {
      # If the column has fewer than 2 levels, skip this column
      return(c(col, NA, NA, length(x$microba_ID)))
    }
    non_na <- x$microba_ID
    dist_mat_non_na <- df[non_na, non_na]
    dist_mat_non_na <- as.dist(dist_mat_non_na)
    adonis_result <- adonis2(dist_mat_non_na ~ as.factor(x[[col]]), permutations = 9999)
    p_value <- adonis_result$Pr[1]
    r2 <- adonis_result$R2[1]
    n <- length(x$microba_ID)
    return(c(col, r2, p_value, n))
  })
  p_binary <- as.data.frame(do.call(rbind, p_binary_permanova))
  colnames(p_binary) <- c("variable","R2_permanova","p_permanova","N_nonNA")
  
  ####### P-values for continuous variables
  # Apply PERMANOVA function to each column
  p_cont_permanova <- lapply(cont_columns, function(col) {
    x <- pcoa_meta[ is.na(pcoa_meta[[col]]) == FALSE, ] # Remove rows with NA in the column
    non_na <- x$microba_ID
    dist_mat_non_na <- df[non_na, non_na]
    dist_mat_non_na <- as.dist(dist_mat_non_na)
    adonis_result <- adonis2(dist_mat_non_na ~ as.numeric(x[[col]]), permutations = 9999)
    p_value <- adonis_result$Pr[1]
    r2 <- adonis_result$R2[1]
    n <- length(x$microba_ID)
    return(c(col, r2, p_value, n))
  })
  p_cont <- as.data.frame(do.call(rbind, p_cont_permanova))
  colnames(p_cont) <- c("variable","R2_permanova","p_permanova","N_nonNA")
  
  # join both p_binary & p_cont
  beta_summary_table <- rbind(p_binary, p_cont)
  colnames(beta_summary_table) <- c("variable", "R2_permanova", "p_permanova", "N_nonNA")
  beta_summary_table$"beta_diversity" <- beta_metric_name
  fwrite(beta_summary_table, paste0(beta_metric_name, "_beta_diversity_associations_summary.csv"), row.names=F)
  
}



beta_summary(df = weighted_dist_mat, 
             beta_metric_name = "weighted_unifrac",
             factor_columns = c("Age", "Sex", "BMI"),
             cont_columns = c("first_quartile","second_quartile", "third_quartile", "fourth_quartile") 
)

beta_summary(df = unweighted_dist_mat, 
             beta_metric_name = "unweighted_unifrac",
             factor_columns = c("Age", "Sex", "BMI"),
             cont_columns = c("first_quartile","second_quartile", "third_quartile", "fourth_quartile") 
)



####### PCoA plots for beta diversity - binary and continuous variables
#### Load the alpha diversity metrics tables saved in the previous step
pcoa_meta_weighted <- fread("metadata_beta_PCoA_weighted_unifrac.txt")
pcoa_meta_unweighted <- fread("metadata_beta_PCoA_unweighted_unifrac.txt")


# The function below will return a PCoA plot for binary variables
beta_pcoa_plot_binary <- function(pcoa_meta, beta_metric_name, factor_columns) {
  ########################################################
  ####### PCoA plot for binary variables
  lapply(factor_columns, function(col) {
    
    # Format as factor
    pcoa_meta[[col]] <- as.factor(pcoa_meta[[col]])
    
    # Plot
    plot_binary <- ggplot(pcoa_meta, aes(x=PC1, y=PC2, color=pcoa_meta[[col]])) + 
      geom_point(alpha = 0.6, size = 3) +
      theme_q2r() +
      theme(
        panel.grid.major = element_line(0.2),
        panel.grid.minor = element_line(0.1)
      ) +
      xlab("PC1") +
      ylab("PC2") +
      theme(text = element_text(size = 15),
            #legend.title = element_blank()   # removes legend title
            legend.title = element_text(size=10)   # changes legend title size
      ) +
      stat_ellipse(geom = "polygon",
                   aes(fill = pcoa_meta[[col]]), color = NA,
                   alpha = 0.25) +
      scale_color_manual(values=c("#00BFC4", "#F8766D")) +
      scale_fill_manual(values=c("#00BFC4", "#F8766D")) +
      labs(fill=col, 
           color=col)
    # Save plot
    dir.create("./plots_beta", showWarnings = FALSE)
    ggsave(plot= plot_binary, filename= paste0("./plots_beta/plot_PCoA_beta_", beta_metric_name, "_", col, ".png"), height = 4.5, width = 6) 
  })
}
### Example of usage of beta_pcoa_plot_binary function:
beta_pcoa_plot_binary(pcoa_meta = pcoa_meta_weighted,
                      beta_metric_name = "weighted_unifrac",
                      factor_columns = c("cohort","phenotype","sex","smoking_12months","Ancestry")
)
beta_pcoa_plot_binary(pcoa_meta = pcoa_meta_unweighted,
                      beta_metric_name = "unweighted_unifrac",
                      factor_columns = c("cohort","phenotype","sex","smoking_12months","Ancestry")
)



# The function below will return a PCoA plot for continuous variables
beta_pcoa_plot_cont <- function(pcoa_meta, beta_metric_name, cont_columns) {
  ########################################################
  ####### PCoA plot for continuous variables
  lapply(cont_columns, function(col) {
    
    # Format as numeric
    pcoa_meta[[col]] <- as.numeric(pcoa_meta[[col]])
    
    # Plot
    plot_cont <- ggplot(pcoa_meta, aes(x=PC1, y=PC2, color=pcoa_meta[[col]], fill=pcoa_meta[[col]])) + 
      geom_point(alpha = 1.0, size = 3) +
      theme_q2r() +
      theme(
        panel.grid.major = element_line(0.2),
        panel.grid.minor = element_line(0.1)
      ) +
      xlab("PC1") +
      ylab("PC2") +
      labs(fill=col, 
           color=col) +
      theme(text = element_text(size = 15),
            #legend.title = element_blank()   # removes legend title
            legend.title = element_text(size=10)   # changes legend title size
      ) +
      scale_fill_gradient2(low = "#00BFC4", mid="lightgray", high = "#F8766D", midpoint=  median(pcoa_meta[[col]]) ) +
      scale_color_gradient2(low = "#00BFC4",  mid="lightgray", high = "#F8766D", midpoint= median(pcoa_meta[[col]]) )
    # Save plot
    dir.create("./plots_beta", showWarnings = FALSE)
    ggsave(plot= plot_cont, filename= paste0("./plots_beta/plot_PCoA_beta_", beta_metric_name, "_", col, ".png"), height = 4.5, width = 6)
  })
}
### Example of usage of beta_pcoa_plot_cont function:
beta_pcoa_plot_cont(pcoa_meta = pcoa_meta_weighted,
                    beta_metric_name = "weighted_unifrac",
                    cont_columns = c("first_quartile","second_quartile", "third_quartile", "fourth_quartile")
)
beta_pcoa_plot_cont(pcoa_meta = pcoa_meta_unweighted,
                    beta_metric_name = "unweighted_unifrac",
                    cont_columns = c("first_quartile","second_quartile", "third_quartile", "fourth_quartile")
)
  