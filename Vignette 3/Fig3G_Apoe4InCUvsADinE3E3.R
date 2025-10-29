#### load libraries ####
library(tidyverse)
library(limma)

#### load data v1.3MS ####
df.clin <- readr::read_delim("GNPC_HDS_general/V1.3MS/ClinicalV1_3ms.csv", delim = ",")
df.gen <- readr::read_delim("GNPC_HDS_general/V1.3MS/GeneticsV1_3ms.csv", delim = ",")
df.prot <-readr::read_delim("GNPC_HDS_general/V1.3MS/SomalogicProteomics_all.csv", delim = ",")
df.personmapping <- readr::read_delim("GNPC_HDS_general/V1.3MS/PersonMappingV1_3ms.csv", delim = ",")
df.gnpclookup <- readr::read_delim("GNPC_HDS_general/V1.3MS/GNPCLookupV1_3ms.csv", delim = ",")
df.prot.meta <- readr::read_delim("GNPC_HDS_general/V1.3MS/SomalogicMetaV1_3ms.csv", delim = ",")
df.somamerinfo <- readr::read_delim("GNPC_HDS_general/V1.3MS/SomalogicAnalyteInfoV1_3ms.csv", delim = ",")

#### generate cohort for APOE analysis ####
#baseline sample
#APOE genotype available - e33, e3e4, e4e4
#age & sex available 
df.apoe <- left_join(df.clin %>% filter(sequential_visit_number == 1, age_at_visit != -1, sex != -1),
                     df.gen %>% filter(gene == "APOE")) %>% 
  filter(!is.na(variant), variant != -1,  variant %in% c("33", "34", "44"))

#proteomics: only 7k, remove non human somamers, plasma samples, sample type == sample, row_check == PASS
df.temp <- left_join(df.prot, df.prot.meta)
df.temp <- df.temp %>% filter(sample_matrix %in% c("EDTA Plasma", "Citrate Plasma"), row_check == "PASS", sample_type == "Sample")
#calculate % of samples a somamer is missing per cohort 
df.missing_somamers_per_cohort <- df.temp %>% select(contributor_code, starts_with("seq_")) %>%
  group_by(contributor_code) %>% summarise_all(.funs = ~ 100 * sum(.x == -1)/length(.x))
#-> remove cohort V & W - different somascan version?
df.temp <- df.temp %>% filter(!contributor_code %in% c("V", "W"))
#calculate % of samples a somamer is missing across cohorts after removal of V & W
df.somamer.missingness <- df.missing_somamers_per_cohort %>% filter(!contributor_code %in% c("V", "W")) %>% column_to_rownames(var = "contributor_code") %>% 
  summarise_all(.funs = ~ sum(.x)/length(.x)) %>% pivot_longer(starts_with("seq_"), names_to = "seqId", values_to = "pct_missingness")
somamer_to_remove <- df.somamer.missingness %>% filter(pct_missingness > 0) %>% pull(seqId)
df.temp <- df.temp %>% select(-somamer_to_remove) 

#human somamers only
non_human_somamers <- df.somamerinfo %>% filter(organism != "Human" | type != "Protein") %>% mutate(apt_name = gsub("\\.", "_", apt_name)) %>% pull(apt_name)
df.temp <- df.temp %>% select(-any_of(non_human_somamers)) 

#merge clinical and proteomics and person_id
df.apoe <- inner_join(df.apoe %>% filter(!contributor_code %in% c("V", "W")), df.temp)
df.apoe <- left_join(df.apoe, df.personmapping)


#### run dea analyses 1) APOE4 signature in CU ####
#Clinical computed_cognitive_impairment = 0 = Not Impaired
df.apoe4.cu <- df.apoe %>% filter(sample_matrix == "EDTA Plasma") %>%
                           filter(ad != 1, mci_sci != 1, pd != 1, ftd != 1, als != 1, computed_cognitive_impairment == 0) %>%
                           filter((recruited_control == 1 & !cdr %in% c(0.5, 1, 2, 3)) | recruited_control != 1 & cdr == 0) %>% 
                           mutate(apoe4_carrier = as.factor(ifelse(variant == "33", 0, 1)))
#View(df.apoe4.cu %>% group_by(computed_cognitive_impairment, contributor_code, apoe4_carrier) %>% count())

#create metadata & expression tables for limma analysis
df.meta <- df.apoe4.cu %>% select(sample_id, age_at_visit, sex, apoe4_carrier, contributor_code)
df.expression <- df.apoe4.cu %>% select(sample_id, starts_with("seq_"))
df.expression <- t(as.matrix(df.expression %>% column_to_rownames(var= "sample_id")))
df.expression <- log2(df.expression)

#limma analysis
#1) define model
samples <- names(as.data.frame(df.expression))
#make sure samples are in right order and convert sex to factor
df.meta <- data.frame(sample_id = samples) %>% left_join(df.meta) %>% mutate(sex = as.factor(sex))
apoe4_carrier <- df.meta$apoe4_carrier
age_at_visit <- df.meta$age_at_visit
sex <- df.meta$sex
contributor_code <- df.meta$contributor_code
design <- model.matrix(~0 + apoe4_carrier + age_at_visit + sex + contributor_code)
ContrastsOfInterest <- c("apoe4_carrier1 - apoe4_carrier0")
fit <- lmFit(df.expression, design)
contrasts <- makeContrasts(contrasts = ContrastsOfInterest, levels = colnames(coef(fit)))
fit2 <- contrasts.fit(fit, contrasts = contrasts)
fit2 <- eBayes(fit2)
df.apoe4signature <- topTable(fit2, coef = "apoe4_carrier1 - apoe4_carrier0", n = Inf, sort = "none")
df.apoe4signature <- left_join(df.dea %>% rownames_to_column("seqId"), df.somamerinfo %>% select(seqId = column_name, geneId = entrez_gene_id, symbol = entrez_gene_symbol))

#### run dea analyses 2) AD signature in e3e3 ####
df.apoe33.ad <- df.apoe %>% filter(sample_matrix == "EDTA Plasma", variant == "33") %>%
                            mutate(ad_status = case_when(
                              ad == 1 & recruited_control != 1 & mci_sci != 1 & pd != 1 & ftd != 1 & als != 1 & computed_cognitive_impairment == 1 &
                                cdr != 0 & cdr != 0.5 ~ 1,
                              ad != 1 & mci_sci != 1 & pd != 1 & ftd != 1 & als != 1 & computed_cognitive_impairment == 0 &
                                recruited_control == 1 & !cdr %in% c(0.5, 1, 2, 3) ~ 0,
                              ad != 1 & mci_sci != 1 & pd != 1 & ftd != 1 & als != 1 & computed_cognitive_impairment == 0 &
                                recruited_control != 1 & cdr == 0 ~ 0,
                              TRUE ~ NA
                            )) %>%
                           filter(!is.na(ad_status)) %>%
                           mutate(ad_status = as.factor(ad_status))

#View(df.apoe33.ad %>% group_by(variant, ad_status, contributor_code) %>% count())
#remove cohort B, G, R, Q - only control samples
df.apoe33.ad <- df.apoe33.ad %>% filter(!contributor_code %in% c("B", "R", "G", "Q"))


#create metadata & expression tables for limma analysis
df.meta <- df.apoe33.ad %>% select(sample_id, age_at_visit, sex, ad_status, contributor_code)
df.expression <- df.apoe33.ad %>% select(sample_id, starts_with("seq_"))
df.expression <- t(as.matrix(df.expression %>% column_to_rownames(var= "sample_id")))
df.expression <- log2(df.expression)

#limma analysis
#1) define model
samples <- names(as.data.frame(df.expression))
#make sure samples are in right order and convert sex to factor
df.meta <- data.frame(sample_id = samples) %>% left_join(df.meta) %>% mutate(sex = as.factor(sex))
ad_status <- df.meta$ad_status
age_at_visit <- df.meta$age_at_visit
sex <- df.meta$sex
contributor_code <- df.meta$contributor_code
design <- model.matrix(~0 + ad_status + age_at_visit + sex + contributor_code)
ContrastsOfInterest <- c("ad_status1 - ad_status0")
fit <- lmFit(df.expression, design)
contrasts <- makeContrasts(contrasts = ContrastsOfInterest, levels = colnames(coef(fit)))
fit2 <- contrasts.fit(fit, contrasts = contrasts)
fit2 <- eBayes(fit2)
df.adsignature <- topTable(fit2, coef = "ad_status1 - ad_status0", n = Inf, sort = "none")
df.adsignature <- left_join(df.dea %>% rownames_to_column("seqId"), df.somamerinfo %>% select(seqId = column_name, geneId = entrez_gene_id, symbol = entrez_gene_symbol))

#### compare AD vs APOE4 signature - figure summary paper ####
#select proteins which are significantly changed & in same direction in APOE4 & AD signature 
df.corr <- left_join(df.apoe4signature %>% select(seqId, symbol, logFC_apoe4 = logFC, adjPVal_apoe =  adj.P.Val, t_apoe4 = t),
                     df.adsignature %>% select(seqId, logFC_ad = logFC, adjPVal_ad =  adj.P.Val, t_ad = t)) %>%
                     filter(adjPVal_ad < 0.05, adjPVal_apoe < 0.05) %>% filter(sign(logFC_apoe4) == sign(logFC_ad)) %>%
                     mutate(t_apoe4 = ifelse(abs(t_apoe4) > 10, sign(t_apoe4) * 10, t_apoe4),
                             t_ad = ifelse(abs(t_ad) > 10, sign(t_ad) * 10,t_ad))

p1 <- ggplot(df.corr, aes(x = t_apoe4, y = t_ad)) + geom_point(colour = "red") + 
  ggrepel::geom_text_repel(aes(label = symbol), colour = "red") + 
  theme_light() +
  xlim(-10, 10) + ylim(-10,10) + 
  xlab("APOE4 carrier signature in \ncognitively unimpaired individuals - t-statistic") + 
  ylab("Alzheimer's disease signature in \nAPOE3 homozygotes - t-statistic") + theme(legend.position="none")

