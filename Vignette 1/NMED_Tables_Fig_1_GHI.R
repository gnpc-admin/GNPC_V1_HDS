# ================================
#  Multivariate Protein Signature 
# ================================
library(tidyverse)
library(data.table)
library(glmnet)
setwd("/home/workspace/files/PG/pg_rproject") 

# File with marginal associations 
marg_assoc <- fread(file = "~/files/PG/results/v1_3ms/marginal_associations.csv", data.table = F)
super_set <- marg_assoc |> filter(cog_test == 'cdr', pvalue_fdr < 0.05) |> pull(protein_name) |> unique()

# File with CDR analysis data
load("~/files/PG/data/v1_3ms/intermediate/cdr_edta_analysis_data.rds")
cdr_dat <- df.gt1 |> 
  select(sample_id, person_id, cdr, age_at_visit, tfb, sex, ad, ftd, pd, als, any_of(super_set)) |>
  na.exclude() |>
  mutate(sex = as.numeric(as.character(sex))) |>
  mutate(age2 = age_at_visit^2,agesex = age_at_visit*sex, age2sex = age2*sex,
         across(-(1:3), scale))

# File with curated controls 
dx <- fread("~/files/Lund_test_dataset/participants_xsec_v13.csv", data.table = F) |> 
  filter(DX_for_analysis == "Controls")

#
# Lasso for a multivariate cross-sectional signature
#
set.seed(1)
pred.train <- cdr_dat |> select(-ad, -ftd, -pd, -als) |> group_by(cdr) |>
  slice_sample(prop = .7)
pred.test <- cdr_dat |> select(-ad, -ftd, -pd, -als) |> filter(!is.element(sample_id, pred.train$sample_id)) 
sample_id.train <- pred.train$sample_id; sample_id.test <- pred.test$sample_id
person_id.train <- pred.train$person_id; person_id.test <- pred.test$person_id
dv.train <- c(pred.train$cdr); dv.test <- c(pred.test$cdr)
pred.train <- pred.train |> ungroup() |> select(-cdr, -sample_id, -person_id) 
pred.test <- pred.test |> ungroup() |> select(-cdr, -sample_id, -person_id)
pred.train <- as.matrix(pred.train); pred.test <- as.matrix(pred.test)

lasso_glmnet <- cv.glmnet(x=pred.train, y=dv.train, type.measure="mse",
                  alpha=1, family="gaussian", nlambda=200)
plot(lasso_glmnet)

zero_coef <- predict(lasso_glmnet, type="coef")
zero_coef[which(rownames(coef) %in% 
                  c('age_at_visit', 'tfb', 'sex', 'age2', 'agesex', 'age2sex'))] <- 0

# Test Signature
# --------------
# Generate predictions with zero non-protein coefficients
protein_signatures <- pred.test %*% zero_coef[-1]  
protein_signatures <- data.frame(person_id = person_id.test,
                                       sample_id = sample_id.test, 
                                       cdr = dv.test, 
                                       age = pred.test[,"age_at_visit"], 
                                       tfb = pred.test[, "tfb"], 
                                       mv_sig_cdr = protein_signatures)

ps_test <- rbind(protein_signatures |> filter(cdr > 0), 
                 protein_signatures |> filter(cdr == 0, is.element(sample_id, dx$sample_id)))

# Splitting by disease
ps_test_disease = left_join(ps_test, cdr_dat, by = c('person_id' = 'person_id','sample_id' = 'sample_id', 'cdr' = 'cdr'))
ps_test_disease$disease_category = apply(ps_test_disease[,c('ad', 'ftd', 'pd', 'als')], 1, function(x){
  potential <- names(x)[x == 1]
  if(length(potential) == 0) 'None'
  else potential[length(potential)]
})
ps_test_disease <- ps_test_disease |> select(-grep("seq_", names(ps_test_disease))) |>
  mutate(disease_category = factor(toupper(disease_category), levels = c('NONE', 'FTD', 'PD','AD')))

# Training Signature
# ------------------
# Generate predictions with zero non-protein coefficients
protein_signatures_train <- pred.train %*% zero_coef[-1]  
protein_signatures_train <- data.frame(person_id = person_id.train,
                                       sample_id = sample_id.train, 
                                       cdr = dv.train, 
                                       age = pred.train[,"age_at_visit"], 
                                       tfb = pred.train[, "tfb"], 
                                       mv_sig_cdr = protein_signatures_train)

ps_train <- rbind(protein_signatures_train |> filter(cdr == 0, is.element(sample_id, dx$sample_id)), 
                  protein_signatures_train[protein_signatures_train$cdr > 0,])

# Splitting by disease
ps_train_disease = left_join(ps_train, cdr_dat, by = c('person_id' = 'person_id','sample_id' = 'sample_id', 'cdr' = 'cdr'))
ps_train_disease$disease_category = apply(ps_train_disease[,c('ad', 'ftd', 'pd', 'als')], 1, function(x){
  potential <- names(x)[x == 1]
  if(length(potential) == 0) 'None'
  else potential[length(potential)]
})
ps_train_disease <- ps_train_disease |> select(-grep("seq_", names(ps_train_disease))) |> 
  mutate(disease_category = factor(toupper(disease_category), levels = c('NONE', 'FTD', 'PD','AD')))

# --- Concatenate Test & Train Data ---
# -------------------------------------
# Tables
# ------
# 1. Sample ID | Split, Disease | CDR | MVPS
# ------------------------------------------
MVPS_values_full <- rbind(ps_train_disease |> mutate(split = "train"), ps_test_disease |> mutate(split = "test")) |>
  select(sample_id, split, disease_category, cdr, mv_sig_cdr)

# 2. Protein | Gene | Lasso Coefficients
# -------------------------------------- 
lasso_nz_prots <- zero_coef[-(1:4),]
lasso_nz_prots <- data.frame(column_name = names(lasso_nz_prots), lasso_coeff = lasso_nz_prots) |> filter(lasso_coeff != 0)
# Somalogic Analyte Info File 
analyte_info_filtered <- fread(file = "~/files/PG/data/v1_3ms/AnalyteInfoV1_3ms_filtered.csv", data.table = F)
lasso_nz_prots <- merge(lasso_nz_prots, analyte_info_filtered[,c('column_name', 'target')])

## End
