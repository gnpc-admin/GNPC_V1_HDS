# Load libraries
library(reshape2)
library(pheatmap)
library(RColorBrewer)
library(data.table)


##FUNCTIONS

# Function to run regression model adjusting for age, sex, and contributor code
organ_age_associations <- function(data, organs, diseases) {
  # Check that 'data' is a data frame and contains the 'Organ' column
  if (!is.data.frame(data)) stop("Input 'data' is not a data frame")
  if (!"Organ" %in% colnames(data)) stop("Organ column is missing from the data")
  
  # Create an empty list to store the results for all organs and diseases
  results_list <- list()
  
  # Loop over the organs and diseases and apply the fit_model function
  for (org in organs) {
    organ_data <- data[data$Organ == org, ]  # Subset data once for the current organ
    
    for (dis in diseases) {
      # Ensure the outcome (disease) is a column in organ_data
      if (!dis %in% colnames(organ_data)) {
        next  # Skip if disease column is missing
      }
      
      # Formula for logistic regression
      formula <- as.formula(paste(dis, "~ AgeGap_zscored_refit + Age + Sex_F + contributor_code"))
      
      # Fit the model and catch errors gracefully
      model <- glm(formula, data = organ_data, family = binomial)
      
      if (!is.null(model)) {
        # Extract coefficients and p-values
        coef_summary <- summary(model)$coefficients
        predictors <- rownames(coef_summary)
        
        # Extract the coefficient and p-value for 'AgeGap_zscored_refit'
        if ("AgeGap_zscored_refit" %in% predictors) {
          result <- data.frame(Organ = org,
                               Disease = dis,
                               Predictor = "AgeGap_zscored_refit",
                               Coefficient = coef_summary["AgeGap_zscored_refit", "Estimate"],
                               Std_Error = coef_summary["AgeGap_zscored_refit", "Std. Error"],
                               P_Value = coef_summary["AgeGap_zscored_refit", "Pr(>|z|)"])
          results_list[[length(results_list) + 1]] <- result
        }
      }
    }
  }
  
  # Combine all results into a single data frame
  if (length(results_list) > 0) {
    final_results <- do.call(rbind, results_list)
    return(final_results)
  } else {
    return(NULL)
  }
}



# Set working directory
setwd('~/files/Imp')
results_dir="~/files/Imp/Results"
viz_dir="~/files/Imp/Results/Visualization"


# Read in files and filter clinical visit for first visit
clin <- fread("/home/workspace/files/GNPC_HDS_general/V1.3MS/ClinicalV1_3ms.csv")
clin_visit1 <- clin[clin$sequential_visit_number==1,]

diseases <- c('ad', 'ftd', 'pd', 'mci_sci')
organs = c('Adipose', 'Artery', 'Brain', 'Heart', 'Immune', 'Intestine', 
           'Kidney', 'Liver', 'Lung', 'Muscle', 'Pancreas', 'Organismal', 
           'Conventional', 'CognitionBrain')


# Read in file fitted with lowess curve
biological_age_per_contributor <- fread("/home/workspace/files/Imp/Results/res_all_cognitivelynormal_loess_per_cohort.csv")
# Rename the column in 'biological_age_per_contributor'
colnames(biological_age_per_contributor)[colnames(biological_age_per_contributor) == "AgeGap_zscored_refit_cohort"] <- "AgeGap_zscored_refit"

# Convert sex_F and contributor_code to factor variables
biological_age_per_contributor$Sex_F <- as.factor(biological_age_per_contributor$Sex_F)
biological_age_per_contributor$contributor_code <- as.factor(biological_age_per_contributor$contributor_code)

# Replace the 'unsure' category with NA 
biological_age_per_contributor[, (diseases) := lapply(.SD, function(x) {
  x <- as.numeric(x)  # Convert to numeric if needed
  ifelse(x > 1 | x < 0, NA, x)
}), .SDcols = diseases]

  
# Run the organ age associations with the second model (biological_age_standard_loess)
results_per_contributor_code_cog_normal_loess <- organ_age_associations(biological_age_per_contributor, organs = organs, diseases = diseases)
# Add a column to indicate the model source
results_per_contributor_code_cog_normal_loess$Model <- "cog_normal_loess_per_Contributor_code"


# Filter results
results_per_contributor_code_cog_normal_loess<- results_per_contributor_code_cog_normal_loess[!duplicated(results_per_contributor_code_cog_normal_loess),]

# Write the combined results to a CSV file
write.csv(results_per_contributor_code_cog_normal_loess, file.path(results_dir, "disease_status_age_gap_cognormal_loess_per_contributor_code.csv"), row.names = FALSE)
