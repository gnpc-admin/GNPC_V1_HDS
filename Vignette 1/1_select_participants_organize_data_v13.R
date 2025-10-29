
#### Organize data for analyses with V1.3 data #####

library(readr)
library(dplyr)

## FINAL DATASET for cross-sectional analyses ## 
proteomics_for_analyses <- read_csv("~/files/Lund_test_dataset/proteomics_xsec_v13.csv")
participants_for_analyses <- read_csv("~/files/Lund_test_dataset/participants_xsec_v13.csv")

## The steps below outline the data selection and organization for the subsequent cross-sectional analyses
clinical <- read_csv("~/files/GNPC_HDS_general/V1.3MS/ClinicalV1_3ms.csv")
meta_data <- read_csv("~/files/GNPC_HDS_general/V1.3MS/SomalogicMetaV1_3ms.csv")
analyte_info <- read_csv("~/files/GNPC_HDS_general/V1.3MS/SomalogicAnalyteInfoV1_3ms.csv")
person_mapping <- read_csv("~/files/GNPC_HDS_general/V1.3MS/PersonMappingV1_3ms.csv")
lut <- read_csv("~/files/GNPC_HDS_general/V1.3MS/GNPCLookupV1_3ms.csv")

#proteomics <- read_csv("~/files/GNPC_HDS_general/V1.3MS/SomalogicProteomics_all.csv")
# Read in the x-sectional proteomics data for analyses 
#proteomics <- read_csv("~/files/Lund_test_dataset/proteomics_xsec_v13.csv")

## Select baseline data and plasma samples 

subset_meta_data <- subset(meta_data, visit==1 & (sample_matrix=="EDTA Plasma" | sample_matrix=="Citrate Plasma"))
## 18 645 unique ID

participants_x <- merge(clinical,subset_meta_data,all.y=TRUE,by="sample_id")

## Create unique diagnosis column 


# Create columns to check if conflicting diagnosis 
participants_x <- participants_x %>%
  mutate(check_multiple_DX = rowSums(across(29:34) ==1 )) ## between recruited_control to als 
## most cases of multiple diagnosis are ASL or PD with sci_mci 

# Create control groups (need to remove the few participants recruited as controls with cdr >0)
participants_x$Controls <- ifelse(((participants_x$recruited_control==1 & (participants_x$cdr==0 | participants_x$cdr==-1))| 
                             (participants_x$cdr==0 & !(participants_x$als==1 | participants_x$pd==1 | participants_x$ftd==1))),
                              TRUE,FALSE)

## Remove 271 cases where both AD and sci_mci==1 + the 486 AD participants have a CDR < 1 and 
## those labeled as AD and another disease
participants_final <- subset(participants_x,!((ad==1 & mci_sci==1) |
                                                (ad==1 & (cdr==0 | cdr==0.5)) |
                                                (ad==1 & pd==1) | (ad==1 & ftd==1) |
                                                (ad==1 & als==1)))

## Create final diagnostic categories for analyses 
participants_final$DX_for_analysis <- ifelse(participants_final$Controls==TRUE,"Controls",
                                            ifelse(participants_final$ad==1,"AD",
                                            ifelse(participants_final$pd==1,"PD",
                                            ifelse(participants_final$als==1,"ALS",
                                            ifelse(participants_final$ftd==1,"FTD",NA)))))

## Restrict dataset to those suitable for analyses (with computed diagnosis)
participants_for_analyses <- subset(participants_final, !is.na(DX_for_analysis)) #n=9500

## Remove participants missing age or sex 
participants_for_analyses <- subset(participants_for_analyses,!(age_at_visit==-1 | sex==-1)) #n=48 were removed

## Check to keep only participants with 7K Somalogic data 

## Replace all -1 values with NA
proteomics_for_analyses[proteomics_for_analyses == -1] <- NA

data.check <- apply(proteomics_for_analyses,1, function(x){sum(is.na(x))})

## Check participants to only keep 7K data 
participants_for_analyses <- cbind(participants_for_analyses,data.check)

## Remove sites where data is not 7K : Sites H, V and W (total of 381 participants)
participants_for_analyses <- subset(participants_for_analyses,
                                    !(contributor_code.x=="V"| contributor_code.x=="W"| contributor_code.x=="H"))

## Extract list of final sample IDs to keep for proteomics 
id <- participants_for_analyses$sample_id

proteomics_for_analyses <- proteomics[proteomics$sample_id %in% id,]

#### Save final datasets for analyses ####
write_csv(proteomics_for_analyses,"~/files/Lund_test_dataset/proteomics_xsec_v13.csv")
write_csv(participants_for_analyses,"~/files/Lund_test_dataset/participants_xsec_v13.csv")

## Calculate number of participants missing per aptamer
data.check.aptamers <- apply(proteomics_for_analyses,2, function(x){sum(is.na(x))})
data.check.aptamers <- data.frame(data.check.aptamers)


#### Part to remove outliers - 5sd from the mean ####
protein_7K_mat <- proteomics_for_analyses[-c(1:4)]
mean <- apply(protein_7K_mat, 2, function(x) mean(x, na.rm = TRUE))
sd <- apply(protein_7K_mat, 2, function(x) sd(x, na.rm = TRUE))

for (i in 1:ncol(protein_7K_mat)) {
  print(i)
  lower_bound <- mean[i] - 5*sd[i]
  upper_bound <- mean[i] + 5*sd[i]
  outliers <- which((protein_7K_mat[,i ] < lower_bound) | (protein_7K_mat[,i ] > upper_bound))
  protein_7K_mat[outliers,i] <- NA
}

sum(is.na(protein_7K_mat))

## Merge proteomics with clinical data 
proteomics_x_lund_outlier_removal <- cbind(proteomics_for_analyses$sample_id,protein_7K_mat)


## Need to remove aptamers with empty data 
proteomics <- proteomics_x_lund_outlier_removal

## Calculate number of participants missing per aptamer
data.check.aptamers <- apply(proteomics,2, function(x){sum(is.na(x))})
data.check.aptamers <- data.frame(data.check.aptamers)

aptamers_to_remove <- subset(data.check.aptamers,data.check.aptamers>9000)

names.use <- names(proteomics)[!(names(proteomics) %in% rownames(aptamers_to_remove))]
proteomics <- proteomics[, names.use]

write_csv(proteomics,"~/files/Lund_test_dataset/proteomics_V1_3/prot_x_7K_outlier_removal_5sd.csv")

# Older check : Investigate participants with multiple diagnoses 
#check_mismatch <- subset(participants_x,check_multiple_DX>1)

