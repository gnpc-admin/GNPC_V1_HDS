
#### Differential abundance analyses with V1.3 data #####

library(readr)
library(dplyr)
library(lm.beta)
library(purrr)
library(ggpubr)

## FINAL DATASET ## 
proteomics <- read_csv("~/files/Lund_test_dataset/proteomics_V1_3/prot_x_7K_outlier_removal_5sd.csv")
# In this dataset I removed empty aptamers

participants_for_analyses <- read_csv("~/files/Lund_test_dataset/participants_xsec_v13.csv")


## Save beta + standard error 

# Merge proteomics and clinical data
names(proteomics)[1] <- "sample_id"
df_for_analyses <- merge(participants_for_analyses,proteomics,by="sample_id")

list.aptamers <- colnames(proteomics %>% select(starts_with("seq")))


#### Differential abundance analyses BY SITE ####

## Compare AD vs Controls ##
tmp.df <- subset(df_for_analyses,(DX_for_analysis=="Controls" | DX_for_analysis=="AD"))
## Need to set Controls as reference group 
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","AD"))

## Compare PD vs Controls ##
tmp.df <- subset(df_for_analyses,(DX_for_analysis=="Controls" | DX_for_analysis=="PD"))
## Need to set Controls as reference group 
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","PD"))

## Compare PD vs Controls ##
tmp.df <- subset(df_for_analyses,(DX_for_analysis=="Controls" | DX_for_analysis=="FTD"))
## Need to set Controls as reference group 
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","FTD"))

## Compare ALS vs Controls ##
tmp.df <- subset(df_for_analyses,(DX_for_analysis=="Controls" | DX_for_analysis=="ALS"))
## Need to set Controls as reference group 
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","ALS"))

## Set up sites to use in the analyses 
sites <- count(tmp.df, contributor_code.x, DX_for_analysis)

sites <- subset(sites,n>4)  ## Remove sites with too few people 

# keep sites that have both disease and controls, i.e. where site appears twice
sites <- sites %>% group_by(contributor_code.x) %>% filter(n() == 2)

unique.sites <- unique(sites$contributor_code.x) #Retain unique sites

# Set up data frame for analyses for the number of sites available
group.comp<-data.frame(matrix(nrow=7596,ncol=3*length(unique.sites)))
colnames(group.comp)=rep(c('StdBeta','SE','p'),times=length(unique.sites))

loop.sites <- rep(unique.sites,each=3) ##create vector with same length of columns
for (i in 1:ncol(group.comp)) {
  colnames(group.comp)[i] <- paste(colnames(group.comp)[i], loop.sites[i], sep = "_")
}

group.comp$proteins<-list.aptamers


## Start analyses
for (s in 1:length(unique.sites)){
  print(s)
  
  site.loop <- unique.sites[s]
  site.df <- subset(tmp.df,contributor_code.x==site.loop)
  
      idx1=(3*s)-2
      idx2=(3*s)-1
      idx3=3*s
      
  print(idx1); print(idx2); print(idx3)
  
  for (i in 1:length(list.aptamers)){
  
  protein <- list.aptamers[i]
  
  tmp <- site.df %>% select(contains(protein))
  
  names(tmp)<-c("current.prot")
  tmp = log2(tmp) ##transform our data into log2
  
  ## Merge current data with tmp olink data
  tmp.tau<-cbind(site.df,tmp)
  
  m0 <- lm.beta(lm(current.prot ~  DX_for_analysis + age_at_visit + sex, data = tmp.tau))
  sum.lm1 <- summary(m0)
  
  group.comp[i,idx1]<-sum.lm1$coefficients[ 2, 2]  # Extract Std beta for  protein
  group.comp[i,idx2]<-sum.lm1$coefficients[ 2, 3] # Extract Std error for  protein
  group.comp[i,idx3]<-sum.lm1$coefficients[ 2, 5]   # Save corresponding p-value
  }
}

group.AD.bysite <- group.comp 
group.PD.bysite <- group.comp
group.FTD.bysite <- group.comp 
group.ALS.bysite <- group.comp 


write_csv(group.AD.bysite,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_by_site_AD.csv")
write_csv(group.PD.bysite,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_by_site_PD.csv")
write_csv(group.FTD.bysite,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_by_site_FTD.csv")
write_csv(group.ALS.bysite,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_by_site_ALS.csv")


### Slightly different code for cohort G, R and T that have AD or PD but no controls ####

tmp.df <- subset(df_for_analyses,(DX_for_analysis=="Controls" | DX_for_analysis=="AD"))
## Need to set Controls as reference group 
tmp.df$DX_for_analysis <- factor(tmp.df$DX_for_analysis, c("Controls","AD"))

sites <- count(tmp.df, contributor_code.x, DX_for_analysis)

sites <- subset(sites,contributor_code.x=="G")

unique.sites <- unique(sites$contributor_code.x) #Retain unique sites

# Set up data frame for analyses for the number of sites available
group.comp<-data.frame(matrix(nrow=7596,ncol=3*length(unique.sites)))
#colnames(group.comp)=c('StdBeta_R','SE_R','p_R')
colnames(group.comp)=c('StdBeta_G','SE_G','p_G')

group.comp$proteins<-list.aptamers


## Start analyses
for (s in 1:length(unique.sites)){
  print(s)
  
  site.loop <- unique.sites[s]
  site.df <- subset(tmp.df,(contributor_code.x==site.loop | DX_for_analysis=="Controls"))
  
  for (i in 1:length(list.aptamers)){
    
    protein <- list.aptamers[i]
    
    tmp <- site.df %>% select(contains(protein))
    
    names(tmp)<-c("current.prot")
    tmp = log2(tmp) ##transform our data into log2
    
    ## Merge current data with tmp olink data
    tmp.tau<-cbind(site.df,tmp)
    
    m0 <- lm.beta(lm(current.prot ~  DX_for_analysis + age_at_visit + sex, data = tmp.tau))
    sum.lm1 <- summary(m0)
    
    group.comp[i,1]<-sum.lm1$coefficients[ 2, 2]  # Extract Std beta for  protein
    group.comp[i,2]<-sum.lm1$coefficients[ 2, 3] # Extract Std error for  protein
    group.comp[i,3]<-sum.lm1$coefficients[ 2, 5]   # Save corresponding p-value
  }
}

AD.siteR <- group.comp 
AD.siteG <- group.comp 
PD.siteR <- group.comp 
PD.siteT <- group.comp 

PD.siteR_T <- cbind(PD.siteR,PD.siteT)

write_csv(AD.siteR,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_siteR_AD.csv")
write_csv(AD.siteG,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_siteR_G.csv") ## typo should be siteG_AD
write_csv(PD.siteR_T,"~/files/Lund_test_dataset/proteomics_V1_3/results/DAP_siteR_T_PD.csv")


#### Box plots to look at different aptamers split by site  ####

df_plot <- subset(df_for_analyses,DX_for_analysis=="Controls" | DX_for_analysis=="AD")

df_plot$log2_rfu <- log2(df_plot$seq_8997_4)
df_plot %>% ggboxplot(x = "DX_for_analysis", y = "log2_rfu",
          add = "jitter", color = "DX_for_analysis")+
          scale_x_discrete(labels=c("Controls" = "CU", "AD" = "AD"))+
          theme(legend.position="none")+
         facet_wrap(~contributor_code.x,ncol=15)+ggtitle("NPTXR, 8997-4")  


df_plot <- subset(df_for_analyses,DX_for_analysis=="Controls" | DX_for_analysis=="PD")

df_plot$log2_rfu <- log2(df_plot$seq_15513_108)
df_plot %>% ggboxplot(x = "DX_for_analysis", y = "log2_rfu",
                      add = "jitter", color = "DX_for_analysis")+
  scale_x_discrete(labels=c("Controls" = "CU", "AD" = "PD"))+
  theme(legend.position="none")+
  facet_wrap(~contributor_code.x,ncol=15)+ggtitle("PRSS8, seq_15513_108")  


