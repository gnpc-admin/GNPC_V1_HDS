getwd()
setwd('/home/workspace/files/NMED-A141443/Vignette 3')

library(table1)
library(lm.beta)
library(ggplot2)
library(ggrepel)
library(readxl)
library(data.table)
library(dplyr)
library(ggpubr)
library(gridExtra)
library(patchwork)
library(grid)
#---------------------------------functions-------------------------------------
get_demongraphic = function(df){
  df$sex = factor(df$sex, levels = c(1, 2), labels = c('Male', 'Female'))
  df$diagnosis = factor(df$diagnosis, levels = c(0, 1), labels = c('CU', 'AD'))
  df$apoe_class_num = factor(df$apoe_class_num, levels = c(0, 1), 
                             labels = c('E4-', 'E4+'))
  df$APOE = factor(df$APOE)
  table1(~ diagnosis+sex+age_at_visit+APOE+contributor_code | apoe_class_num, 
         data=df, overall="Total")
}

qc_protein = function(qc_df, protein_col){
  tmp = qc_df[complete.cases(qc_df[[protein_col]]), ]
  high_bound = mean(tmp[[protein_col]]) + 5 * sd(tmp[[protein_col]])
  low_bound = mean(tmp[[protein_col]])- 5 * sd(tmp[[protein_col]])
  qced = subset(tmp, tmp[[protein_col]] <= high_bound)
  qced = subset(qced, qced[[protein_col]] >= low_bound)
  return(qced)
}

apoeOrAb2protein = function(dat, protein_cols, x_col, covs){
  
  result_list = list()
  for (protein_col in protein_cols) {
    cols = c(covs, x_col, protein_col)
    forqc = dat[cols]
    forqc = na.omit(forqc)
    # Exclude outliers
    qced = qc_protein(forqc, protein_col)
    
    formula = as.formula(paste(protein_col, '~', paste(c(x_col, covs), collapse = ' + ')))
    model = lm(formula, data=qced)
    standardized = lm.beta(model)
    
    model_summary = summary(model)
    print(model_summary)
    
    coef_table = model_summary$coefficients
    X_coef = coef_table[x_col, "Estimate"]
    X_se = coef_table[x_col, "Std. Error"]
    X_t = coef_table[x_col, "t value"]
    X_p = coef_table[x_col, "Pr(>|t|)"]
    
    r_squared = model_summary$r.squared
    r_squared_adj = model_summary$adj.r.squared
    model_resid = model_summary$df[2]
    
    conf_int = confint(model, level = 0.95)
    X_95CI_lower = conf_int[x_col, 1]
    X_95CI_upper = conf_int[x_col, 2]
    result_row = data.frame(
      Protein_id = protein_col,
      coef = X_coef,
      standardized_beta = standardized$coefficients[x_col],
      se = X_se,
      t = X_t,
      p = X_p,
      R_squared = r_squared,
      R_squared_adj = r_squared_adj,
      resid = model_resid,
      CI95_lower = X_95CI_lower,
      CI95_upper = X_95CI_upper
    )
    
    result_list[[protein_col]] = result_row
  }
  
  final_results = do.call(rbind, result_list)
  final_results$p_adjusted = p.adjust(final_results$p, method = 'fdr')
  final_results$Protein_id <- rownames(final_results)
  return(final_results)
}

plot_betavsp = function(df, title_, xlabel, sig_color, legend_flag=FALSE){
  df$neg_log10_p = -log10(df$p_adjusted)
  df$neg_log10_p <- ifelse(df$neg_log10_p > 300, 300, df$neg_log10_p)
  
  df$color = with(df, ifelse(neg_log10_p > -log10(0.05), "Sig", "Not Sig"))
  
  p = ggplot(df, aes(x = coef, y = neg_log10_p, color=color, shape = color)) +
    geom_point(aes(color = color), size=3) +
    geom_text_repel(aes(label = ifelse(neg_log10_p > -log10(0.05), symbol, "")), 
                    size = 6, 
                    box.padding = 0,
                    force = 0.5, 
                    force_pull = 2,
                    direction = "y",
                    point.padding = 0, 
                    max.overlaps=4, 
                    nudge_x = 0, 
                    nudge_y = 0) +
    scale_color_manual(values = c("Sig" = sig_color, "Not Sig" = "grey"),
                       labels = c("Sig" = "P(FDR) < 0.05", "Not Sig" = ''), 
                       drop = TRUE) +
    scale_shape_manual(values = c("Sig" = 16, "Not Sig" = 16),
                       labels = c("Sig" = "P(FDR) < 0.05", "Not Sig" = ''), 
                       drop = TRUE) +
    scale_y_continuous(
      breaks = c(0, 50, 100, 150, 200, 250, 300),
      labels = c("0","50", '100', '150', '200', '250', '>300')
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "darkred")+
    geom_vline(xintercept = 0, linetype = "dashed", color = "black")+
    labs(x = xlabel, y = "-log10(FDR)", title = title_)+
    theme_classic(base_size = 20) +
    theme(plot.title = element_text(size = 20),
          legend.position = ifelse(legend_flag == TRUE, 'right', 'none')
    )
  return(p)
}

map_symbol = function(input){
  if ("UniProt" %in% colnames(input)) {
    input = dplyr::select(input, -UniProt)
  }
  if ("EntrezGeneSymbol" %in% colnames(input)) {
    input = dplyr::select(input, -EntrezGeneSymbol)
  }
  if ("symbol" %in% colnames(input)) {
    input = dplyr::select(input, -symbol)
  }
  if ("ref_name" %in% colnames(input)) {
    input = dplyr::select(input, -ref_name)
  }
  if ("label" %in% colnames(input)) {
    input = dplyr::select(input, -label)
  }
  
  symbol_map = read_excel("ref/symbol_mapping_across_platform.xlsx")
  input$apt_name = gsub("_", ".", input$Protein_id)
  tmp = merge(input, symbol_map, by= "apt_name", all.x = TRUE)
  return(tmp)
}

proteinlevelformain = function(dat, protein_col, group_comparison, title_, label_,legend_flag=FALSE){
  cov_cols = c('age_at_visit', 'sex', 'plasma_ANML_mean', 'contributor_code')
  apoe_col = 'apoe_class'
  ad_col = 'diagnosis'
  
  cols = c(cov_cols, ad_col, apoe_col, protein_col)
  forqc = dat[cols]
  forqc = na.omit(forqc)
  
  setnames(forqc, protein_col, 'protein')
  
  qced = qc_protein(forqc, 'protein')
  qced$diagnosis = ifelse(qced$diagnosis == 0, 'CU', 'AD')
  qced$apoe_class = ifelse(qced$apoe_class == 0, '-/-', ifelse(qced$apoe_class == 1, '+/-', '+/+'))
  qced$diagnosis = ordered(qced$diagnosis, levels = c('CU','AD'))
  
  usedata = qced %>%
    mutate(apoe_class = as.factor(apoe_class),
           diagnosis = as.factor(diagnosis),
           group = interaction(apoe_class, diagnosis, sep = ","))
  
  usedata$group = ordered(usedata$group, levels = c('-/-,CU','-/-,AD', "+/-,CU", '+/-,AD', '+/+,CU', '+/+,AD'))
  
  model = lm(as.formula(paste('protein', "~", paste(cov_cols, collapse = ' + '))), data = usedata)
  usedata$resuidual = model$residuals
  
  custom_colors = c("-/-,CU" = "#2166ACFF", "-/-,AD" = "#2166ACFF", 
                    "+/-,CU" = "#E8B9B7", "+/-,AD" = "#E8B9B7",
                    "+/+,CU" = "#DE2B25", "+/+,AD" = "#DE2B25")
  
  p = ggplot(usedata, aes(x = group, y = resuidual, fill = apoe_class)) +
    geom_boxplot(outlier.shape=NA, alpha =0.4) +
    scale_fill_manual(values = c("-/-" = "#2166ACFF", "+/-" = "#E8B9B7", '+/+' = '#DE2B25')) +
    stat_compare_means(method = "wilcox.test", label = "p.signif", comparisons = group_comparison)  + 
    geom_jitter(aes(color = group), width = 0.2, alpha = 0.5, size = 1.5) +
    scale_color_manual(values = custom_colors, guide = "none") +
    scale_x_discrete(labels = c("-/-,CU" = "NI", "-/-,AD" = "AD", "+/-,CU" = "NI", "+/-,AD" = "AD", "+/+,CU" = "NI", "+/+,AD" = "AD")) +
    coord_cartesian(ylim = c(NA, 1.7*max(usedata$resuidual)))  +
    theme_classic(base_size = 20) +
    theme(plot.title = element_text(size = 20),
          legend.position = ifelse(legend_flag == TRUE, 'right', 'none')
    )+
    labs(title = title_, y = label_, x = '', fill='APOE4')
  
  return(p)
}

#---------------------------------Basic setting---------------------------------

set.seed(123)

initial = read.csv('APOE_CUvsAD3934subjects_7285aptamers.csv') 

cov_cols = c('age_at_visit', 'sex', 'plasma_ANML_mean', 'contributor_code')
apoe_col = 'apoe_class_num'
ad_col = 'diagnosis'

protein_cols = grep('^seq', names(initial), value = TRUE)

initial$APOE = ifelse(initial$APOE == 32, 23, initial$APOE)
get_demongraphic(initial)
#------------------------------------Analysis-----------------------------------
e40vs12 = apoeOrAb2protein(initial, protein_cols, apoe_col, c(cov_cols))
e40vs12 = map_symbol(e40vs12)
e40vs12_adjad = apoeOrAb2protein(initial, protein_cols, apoe_col, c(cov_cols, ad_col))
e40vs12_adjad = map_symbol(e40vs12_adjad)

#------------------------------------Plots--------------------------------------
p0 = plot_betavsp(e40vs12_adjad, 'APOE4-associated proteins', 'Standardized β', '#DC0000A2')

ad_comparis = list(c('-/-,CU', '-/-,AD'),
                   c('+/-,CU', '+/-,AD'),
                   c('+/+,CU', '+/+,AD'))

apoe_comparis = list(c('-/-,CU','+/-,CU'),
                     c('-/-,AD', '+/-,AD'),
                     c('+/-,CU', '+/+,CU'),
                     c('+/-,AD', '+/+,AD'))

p1 = proteinlevelformain(initial, 'seq_22782_80', apoe_comparis, 'Influential beyond AD', 'SPC25')
p2 = proteinlevelformain(initial, 'seq_12501_10', apoe_comparis, '', 'TBCA')
p3 = proteinlevelformain(initial, 'seq_11293_14', apoe_comparis,'', 'LRRN1')

p4 = proteinlevelformain(initial, 'seq_8997_4', ad_comparis, 'Strongly tied to AD', 'NPTXR')
p5 = proteinlevelformain(initial, 'seq_5687_5', ad_comparis, '', 'PRKCSH', TRUE)

g = arrangeGrob(p0, p1,p2,p3,p4,p5, nrow = 1, widths = c(1.5,1,1,1,1,1.3))

svg("APOE_Figure3ABC.svg", width = 30, height = 7)
grid.draw(g)
dev.off()

