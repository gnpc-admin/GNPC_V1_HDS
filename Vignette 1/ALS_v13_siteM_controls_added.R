#### Organize data for analyses with V1.3 data with ALS Controls #####

library(readr)
library(dplyr)


clinical <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/ClinicalV1_3ms_apoe.csv")
meta_data <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/SomalogicMetaV1_3ms_apoe.csv")
analyte_info <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/SomalogicAnalyteInfoV1_3ms_apoe.csv")
person_mapping <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/PersonMappingV1_3ms_apoe.csv")
lut <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/GNPCLookupV1_3ms_apoe.csv")
proteomics <- read_csv("~/files/GNPC_HDS_general/HDS V1.3MS APOE/SomalogicProteomics_all.csv")


## Select baseline data and plasma samples 

subset_meta_data <- subset(meta_data, contributor_code=="M" & visit==1 & sample_matrix=="EDTA Plasma")
## 488 unique ID

participants_x <- merge(subset_meta_data,clinical,all.x=TRUE,by="sample_id")

table(participants_x$als)
table(participants_x$recruited_control)

## Create final diagnostic categories for analyses 
participants_x$DX_for_analysis <- ifelse(participants_x$recruited_control==1,"Controls",
                                      ifelse(participants_x$als==1,"ALS",NA))
participants_x <- subset(participants_x,!is.na(DX_for_analysis))

## Extract list of final sample IDs to keep for proteomics 
id <- participants_x$sample_id

proteomics_for_analyses <- proteomics[proteomics$sample_id %in% id,]

## Need to remove aptamers with empty data 
proteomics_for_analyses[proteomics_for_analyses == -1] <- NA


## Calculate number of participants missing per aptamer
data.check.aptamers <- apply(proteomics_for_analyses,2, function(x){sum(is.na(x))})
data.check.aptamers <- data.frame(data.check.aptamers)

aptamers_to_remove <- subset(data.check.aptamers,data.check.aptamers>300)

names.use <- names(proteomics_for_analyses)[!(names(proteomics_for_analyses) %in% rownames(aptamers_to_remove))]
proteomics_for_analyses <- proteomics_for_analyses[, names.use]
#proteomics_washu_final <- proteomics[, names.use]

list.aptamers <- colnames(proteomics_for_analyses %>% select(starts_with("seq")))


# Merge proteomics and clinical data
df_for_analyses <- merge(participants_x,proteomics_for_analyses,by="sample_id")


tmp.df <- df_for_analyses
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","ALS"))

group.comp<-data.frame(matrix(nrow=7596,ncol=3))
colnames(group.comp)=c('StdBeta_ALS','SE_ALS','p_ALS')
group.comp$proteins<-list.aptamers

## Start analyses
for (i in 1:length(list.aptamers)){
  print(i)
  
  protein <- list.aptamers[i]
  
  tmp <- tmp.df %>% select(contains(protein)) # Option with younger Controls 
  
  names(tmp)<-c("current.prot")
  tmp = log2(tmp) ##transform our data into log2
  
  ## Merge current data with tmp olink data
  tmp.tau<-cbind(tmp.df,tmp)
  
  m1 <- lm.beta(lm(current.prot ~  DX_for_analysis + age_at_visit + sex , data = tmp.tau)) #for ALS try without site adjust
  sum.lm1 <- summary(m1)
  
  group.comp[i,1]<-sum.lm1$coefficients[ 2, 2]  # Extract Std beta for  protein
  group.comp[i,2]<-sum.lm1$coefficients[ 2, 3] # Extract Std error for  protein
  group.comp[i,3]<-sum.lm1$coefficients[ 2, 5]   # Save corresponding p-value
  
}


group.comp.als <- group.comp

write_csv(group.comp.als,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_ALS_vs_Controls.csv")


#### ALS plots for final manuscript ####

df.all <- read_csv(paste0(dir,"results/DAP_ALS_vs_Controls.csv"))
df.all$SeqId <- substring(df.all$proteins,5) # Create a new column to match with somalogic analyes 
df.all$SeqId <- gsub("_", "-", df.all$SeqId, fixed=TRUE)
df.all.soma <- merge(df.all,human_analytes,by="SeqId",all.y = TRUE)

df.all.soma$p_ALS_fdr <- p.adjust(df.all.soma$p_ALS,method="BH")
df.all.soma$p_ALS_Bonf <- p.adjust(df.all.soma$p_ALS,method="bonferroni")


df1 <- df.all.soma
df1$label <- ifelse(df1$p_ALS_fdr < 6.86e-06 , df1$EntrezGeneSymbol, "")  ## For bigger sample better to use 0.001
df1$color <- ifelse((df1$p_ALS_fdr < 0.05 & df1$StdBeta_ALS < 0) , "1 site", 
                    ifelse((df1$p_ALS_fdr < 0.05 & df1$StdBeta_ALS > 0),"1 site","unchanged"))
p.als <- ggplot (data = df1, aes (x = StdBeta_ALS, y = -log10(p_ALS_fdr), col = color, label=label)) + geom_point (alpha=0.5) + 
  scale_color_manual(values = c("red","grey" ))+theme_minimal() + geom_text_repel(max.overlaps = Inf,size=3)
p.als <- p.als + xlab("Standardized beta")+ylab("log10(p fdr)") + ggtitle("ALS vs Controls") +
  geom_hline (yintercept=-log10(0.05), col="grey", size=0.5) + geom_hline (yintercept=-log10(6.86e-06), col="darkgrey", size=0.5)
p.als
