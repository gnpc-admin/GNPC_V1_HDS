### Clean code to do the meta-analysis for FTD ####

#### Load data ####

df.ftd.by.site <- read_csv(paste0(dir,"results/DAP_by_site_FTD.csv"))

df.ftd.by.site$SeqId <- substring(df.ftd.by.site$proteins,5) # Create a new column to match with somalogic analyes 
df.ftd.by.site$SeqId <- gsub("_", "-", df.ftd.by.site$SeqId, fixed=TRUE)
df.ftd.by.site <- merge(df.ftd.by.site,human_analytes,by="SeqId",all.y = TRUE)


#### Copy dataset to a tmp dataframe ####
df.meta <- df.ftd.by.site

#### Calculate number of sites where each protein is significant after FDR ####
## Need to extract those columns before the meta-analysis calculation 
pval <- df.meta[grep('^p_', names(df.meta))]

#Apply FDR on all columns
p.fdr <- sapply(pval, function(x) p.adjust(x, method="BH"))

df.meta$Sig_pos <- ""  ## Change column number in each dataset
df.meta$Sig_neg <- ""

## Calculate number of sites with significant up- or downregulated proteins
for (i in 1:nrow(df.meta)){
  
  p.to.compare <- as.vector(unlist(p.fdr[i,]))
  b.to.compare <- as.vector(unlist(df.meta[i,grep('^StdBeta_', names(df.meta))]))
  
  # Count significant positive associations
  sig_pos <- sum(p.to.compare < 0.05 & b.to.compare > 0)
  
  # Count significant negative associations
  sig_neg <- sum(p.to.compare < 0.05 & b.to.compare < 0)
  
  df.meta[i,28] <- sig_pos
  df.meta[i,29] <- sig_neg
}

## Take maximum number of sites 
df.meta$max_sites <- pmax(df.meta$Sig_neg,df.meta$Sig_pos)
df.meta$sign_beta <- ifelse(df.meta$Sig_neg>df.meta$Sig_pos,"-",
                            ifelse(df.meta$Sig_neg==df.meta$Sig_pos,"-/+","+"))

#### Calculate weighted avg beta and p-value for meta analysis ####

site_weights <- c(48,12,99,9) ## Number of PD cases per site

df.meta$Meta_p_weighted <- ""  ## Change column number in each dataset
df.meta$Avg_StdBeta_weighted<- ""

for (i in 1:nrow(df.meta)){
  
  p.val <- as.vector(unlist(df.meta[i,grep('^p_', names(df.meta))]))
  meta.p <- wZ(p=p.val, weight = site_weights, is.onetail=FALSE, eff.sign = c(1,1,1,-1)) ## This is the most stringent option
  
  df.meta[i,32] <- meta.p$p
}

## Calculate weighted average of the beta coefficients
for (i in 1:nrow(df.meta)){
  
  betas <- as.vector(unlist(df.meta[i,grep('^StdBeta_', names(df.meta))]))
  w.avg <- weighted.mean(betas, site_weights)
  
  df.meta[i,33] <- w.avg
}

df.meta$Meta_p_weighted <- as.numeric(df.meta$Meta_p_weighted)
df.meta$Avg_StdBeta_weighted <- as.numeric(df.meta$Avg_StdBeta_weighted)
df.meta$max_sites <- as.numeric(df.meta$max_sites)

df.meta$Meta_pval_FDR <- p.adjust(df.meta$Meta_p_weighted,method="BH")
df.meta$Meta_pval_Bonf <- p.adjust(df.meta$Meta_p_weighted,method="bonferroni")

hist(df.meta$number_sites_sign)

#### Volcano plot ####

df.meta <- df.meta %>% 
  mutate(Sites_number = case_match(max_sites, 0 ~ "0" ,1 ~ "1", 2 ~ "2"))

color_list <- c("#D7D7D7","#f5a55c", "#D24700") ## Hex codes - Final scale


df1 <- df.meta
df1$label <- ifelse((df1$Avg_StdBeta_weighted < -0.15 | df1$Avg_StdBeta_weighted > 0.12), df1$EntrezGeneSymbol, "")  ## For bigger sample better to use 0.001
p.ftd.meta <- ggplot (data = df1, aes (x = Avg_StdBeta_weighted, y = -log10(Meta_pval_FDR), col = Sites_number, label=label)) + geom_point(aes(shape=sign_beta),alpha=0.5) + 
  scale_color_manual(values=color_list)+theme_minimal() + geom_text_repel(max.overlaps = Inf,size=3)
p.ftd.meta <- p.ftd.meta + xlab("Avg Standardized beta")+ylab("log10(avg p)") + ggtitle("FTD vs Controls - META") +
  geom_hline (yintercept=-log10(0.05), col="grey", size=0.5) + geom_hline (yintercept=-log10(6.86e-06), col="darkgrey", size=0.5)
p.ftd.meta
