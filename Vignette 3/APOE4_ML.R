library(dplyr) # wrangling
library(ggplot2) # visualisation
library(caret) # ML



# The flow: Downloading and Preprocessing -> ML -> AUC Figure for summary paper



# Downloading the relevant datatsets on GNPC work bench
clinical_df <- read.csv("GNPC_HDS_general/HDS V1.3MS APOE/ClinicalV1_3ms_apoe.csv") # clinical vars
mapping <- read.csv("GNPC_HDS_general/HDS V1.3MS APOE/PersonMappingV1_3ms_apoe.csv") # mapping key
genetic <- read.csv("GNPC_HDS_general/HDS V1.3MS APOE/GeneticsV1_3ms_apoe.csv") # genetic data
meta <- read.csv("GNPC_HDS_general/HDS V1.3MS APOE/SomalogicMetaV1_3ms_apoe.csv") # samples
annotation_uniprot <- read.csv("GNPC_HDS_general/HDS V1.3MS APOE/SomalogicAnalyteInfoV1_3ms_apoe.csv") # annotation

# Necessary for mapping, swaping dots for underscores as in proteomics headers
annotation_uniprot$apt_name <- gsub("\\.", "_", annotation_uniprot$apt_name)


#---------Defining the diagnostic label + APOE4 status------

# Determining the APOE status for the samples.
genetic_key <- genetic %>%
  filter(gene == "APOE") %>%
  filter(variant %in% c("22", "23", "24", "42", "32", "33", "34", "43", "44") ) %>%
  inner_join(mapping, by="sample_id") %>%
  mutate(outcome_apoe = if_else(variant %in% c("34", "43", "44", "42", "24"), 1,0 )  ) %>%
  select(sample_id, outcome_apoe, variant) %>%
  filter(!duplicated(sample_id)) 



# Defining the outcomes and merging them with APOE status.
valid <- function(x, vals = c(-1, 0)) x %in% vals
valid_ctrl <- function(x) x %in% c(-1, 0, 2)

df_outcome <- clinical_df %>%
  filter(sequential_visit_number == 1) %>%
  inner_join(mapping, by = "sample_id") %>%
  mutate(
    recruited_control = ifelse(recruited_control == 2, 0, recruited_control),
    ad  = ifelse(ad  == -1, 0, ad),
    pd  = ifelse(pd  == -1, 0, pd),
    ftd = ifelse(ftd == -1, 0, ftd),
    als = ifelse(als %in% c(-1, 2), 0, als)
  ) %>%
  select(sample_id, contributor_code, sex, race, age_at_visit, ad, recruited_control, 
         pd, ftd, als, cdr, cognitive_test_score, cognitive_test_battery) %>%
  mutate(
    age_cohort = case_when(
      age_at_visit <= 50 ~ 1,
      age_at_visit <= 65 ~ 2,
      age_at_visit <= 80 ~ 3,
      TRUE ~ 4
    ),
    is_AD = (
      ad == 1 & valid(pd) & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control)
    ) | (
      ad == 0 & valid(pd) & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & cdr >= 1
    ) | (
      ad == 0 & valid(pd) & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & 
        cdr < 0 & (
          (cognitive_test_battery == "MMSE" & between(cognitive_test_score, 0, 20)) |
            (cognitive_test_battery == "MOCA" & between(cognitive_test_score, 0, 23))
        )
    ),
    is_HC = (
      recruited_control == 1 & valid(pd) & valid(ftd) & valid_ctrl(als) & ad %in% c(-1, 0, 2)
    ) | (
      ad == 0 & valid(pd) & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & cdr == 0
    ) | (
      ad == 0 & valid(pd) & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & cdr < 0 & (
        (cognitive_test_battery == "MMSE" & cognitive_test_score >= 25) |
          (cognitive_test_battery == "MOCA" & cognitive_test_score >= 26)
      )
    ),
    is_PDD = (
      pd == 1 & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & (
        ad == 1 | (ad == 0 & (
          cdr >= 1 |
            (cdr < 0 & (
              (cognitive_test_battery == "MMSE" & between(cognitive_test_score, 0, 20)) |
                (cognitive_test_battery == "MOCA" & between(cognitive_test_score, 0, 23))
            ))
        ))
      )
    ),
    is_PD = (
      is_PDD == 0 & pd == 1 & ad == 0 & valid(ftd) & valid_ctrl(als) & valid_ctrl(recruited_control) & (
        cdr < 1 |
          (cdr < 0 & (
            (cognitive_test_battery == "MMSE" & cognitive_test_score > 20) |
              (cognitive_test_battery == "MOCA" & cognitive_test_score >= 23)
          ))
      )
    ),
    is_FTD = ftd == 1 & ad == 0 & valid(pd) & valid_ctrl(als) & valid_ctrl(recruited_control),
    is_ALS = als == 1 & ad == 0 & valid(pd) & valid(ftd) & valid_ctrl(recruited_control)
  ) %>%
  rowwise() %>%
  mutate(sm = sum(is_AD, is_HC, is_PD, is_PDD, is_FTD, is_ALS)) %>%
  inner_join(genetic_key, by = "sample_id") %>%
  filter(!is.na(sample_id))


# Ensure that each row has at most one diagnostic label (outcome)
if (all(df_outcome$sm <= 1)) {
  df_outcome <- df_outcome %>%
    mutate(outcome = case_when(
      is_AD  ~ "AD",
      is_HC  ~ "HC",
      is_PD  ~ "PD",
      is_PDD ~ "PDD",
      is_FTD ~ "FTD",
      is_ALS ~ "ALS"
    )) %>%
    filter(!is.na(outcome)) %>%
    select(-ad, -recruited_control, -pd, -ftd, -als,
           -cdr, -cognitive_test_score, -cognitive_test_battery,
           -is_AD, -is_HC, -is_PDD, -is_PD, -is_FTD, -is_ALS, -sm)
}

#---------Preprocessing proteomics: Downloading, Annotation, Imputation, Log------

# Pulling samples id for plasma
meta_plasma <- meta %>%
  filter(visit == 1) %>%
  filter(sample_matrix == "EDTA Plasma" | sample_matrix == "Citrate Plasma") %>%
  inner_join(mapping, by="sample_id") %>%
  pull(sample_id)



process_file <- function(i) {
  file <- sprintf("GNPC_HDS_general/HDS V1.3MS APOE/Somalogic%02dV1_3ms_apoe.csv", i)
  cat("Processing:", basename(file), "\n")
  
  read.csv(file) %>%
    filter(sample_id %in% meta_plasma, visit == 1) %>%
    select(-contributor_code, -visit, -sample_type)
}

merged_proteomics <- Reduce(function(x, y) inner_join(x, y, by = "sample_id"),
                            lapply(1:12, process_file))

# Join and filter. 5k assays and serum are filtered out with associated contributing sites 
merged_proteomics_subset <- merged_proteomics %>%
  inner_join(df_outcome[,colnames(df_outcome) %in% c("sample_id","contributor_code", "sex", 'race', "outcome", "outcome_apoe", "variant")], by="sample_id") %>%
  relocate(sample_id, .before = sex) %>%
  filter(!contributor_code %in% c("H", "W", "V"))



# Define metadata columns to exclude from annotation
ignore_vars <- c("contributor_code","sample_id", "sex", 'race', "outcome_apoe", "variant", "outcome")


# Annotate aptamers with UniProt IDs
apt_names <- make.names(colnames(merged_proteomics_subset)[!colnames(merged_proteomics_subset) %in% ignore_vars])
uni_names <- annotation_uniprot$uni_prot[match(apt_names, make.names(annotation_uniprot$apt_name))]
colnames(merged_proteomics_subset)[!colnames(merged_proteomics_subset) %in% ignore_vars] <- uni_names


# Clean up column names
merged_proteomics_subset <- merged_proteomics_subset[,!is.na(colnames(merged_proteomics_subset)) &
                                                       !duplicated(colnames(merged_proteomics_subset)) &
                                                       colnames(merged_proteomics_subset) != ""]

# Replace -1 with NA and select proteins with <10% missing
threshold <- 0.1
merged_proteomics_subset <- merged_proteomics_subset %>%
  mutate(across(!all_of(ignore_vars), ~ na_if(., -1))) %>%
  {
    # Identify protein columns only
    protein_cols <- setdiff(names(.), ignore_vars)
    
    # Compute NA proportion
    na_prop <- colMeans(is.na(select(., all_of(protein_cols))))
    good_cols <- names(na_prop[na_prop < threshold])
    
    # Subset and impute
    select(., all_of(c(good_cols, ignore_vars))) %>%
      group_by(outcome) %>%
      mutate(across(all_of(good_cols), ~ ifelse(is.na(.), median(., na.rm = TRUE), .)))
  }



merged_proteomics_subset[, !colnames(merged_proteomics_subset) %in% ignore_vars] <- log2(merged_proteomics_subset[, !colnames(merged_proteomics_subset) %in% ignore_vars] + 1)


#---------------------------ML-----------------------------------
run_ml <- function(disease_name, data, features) {
  cat("Modeling", disease_name, "\n")
  colnames(data) <- make.names(colnames(data))
  
  df <- data %>%
    ungroup() %>%
    filter(outcome == disease_name) %>%
    select(-sample_id, -contributor_code, -variant, -sex, -race, -outcome)
  
  set.seed(42)
  ind <- sample(2, nrow(df), prob = c(0.7, 0.3), replace = TRUE)
  
  training <- as.data.frame(scale(df[ind == 1, features]))
  test <- as.data.frame(scale(df[ind == 2, features]))
  
  training$target <- factor(ifelse(df[ind == 1, "outcome_apoe"] == 1, "pos", "neg"), levels = c("pos", "neg"))
  test$target <- factor(ifelse(df[ind == 2, "outcome_apoe"] == 1, "pos", "neg"), levels = c("pos", "neg"))
  
  control <- trainControl(
    method = "repeatedcv", number = 5, repeats = 5,
    summaryFunction = twoClassSummary,
    classProbs = TRUE,
    sampling = "up"
  )
  
  model <- train(target ~ ., data = training, method = "rpart",
                 metric = "ROC", tuneLength = 100, trControl = control)
  
  preds_class <- predict(model, test)
  cm <- confusionMatrix(preds_class, test$target, positive = "pos")
  
  preds_prob <- predict(model, test, type = "prob")[, 1]
  roc_obj <- pROC::roc(test$target, preds_prob)
  auc_test <- roc_obj$auc
  
  return(list(
    Disease = disease_name,
    AUC = mean(model$resample$ROC),
    SD = sd(model$resample$ROC),
    AUC_test = auc_test,
    Sensitivity = rev(roc_obj$specificities),
    Specificity = rev(roc_obj$sensitivities),
    ConfusionMatrix = cm
  ))
}


diseases <- c("PD", "AD", "ALS", "FTD", "PDD")

best <- c("Q9HBM1",
          "O75347",
          "Q6UXK5",
          "P07196",
          "Q99584")

# Run for all diseases and combine results
results <- lapply(diseases, run_ml, data = merged_proteomics_subset, features = best)
names(results) <- diseases


roc_df <- do.call(rbind, lapply(names(results), function(disease) {
  res <- results[[disease]]
  n <- length(res$Sensitivity)
  data.frame(
    disease = rep(disease, n),
    sensitivity = res$Sensitivity,
    specificity = res$Specificity
  )
}))

roc_df_sort <- roc_df[order(roc_df$disease, roc_df$specificity, decreasing = TRUE), ]


# Figure from the summaty paper
ggplot(roc_df_sort, aes(x = 1 - specificity, y = sensitivity, color = disease)) +
  geom_line(linewidth = 0.7) +
  theme_minimal() +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1), 
               linetype = "dashed", color = "black") +
  scale_color_manual(values = c("red", "brown", "darkgrey", "green", "lightblue", "darkblue")) +
  labs(
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)") +
  theme(legend.title = element_blank(), text = element_text(size = 14))


