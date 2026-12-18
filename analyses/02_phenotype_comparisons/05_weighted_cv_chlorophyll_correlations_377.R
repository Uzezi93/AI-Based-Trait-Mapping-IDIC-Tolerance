suppressPackageStartupMessages(library(tidyverse))
infile <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Weighted CV Score Adjusted Means and LSD/idc_scores_with_weighted_cv_scores.csv"
common <- read_csv("~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Figure_4_Trait_Distributions/Fig_4_common_complete_accession_cohort.csv",show_col_types=FALSE)%>%transmute(ENTRY_NO=as.character(ENTRY_NO))%>%pull()
d <- read.csv(infile,check.names=TRUE)%>%mutate(ENTRY_NO=as.character(ENTRY_NO))%>%filter(ENTRY_NO%in%common)
# Pair the weighted CV score and chlorophyll reading from the same accession,
# day, and environment. Exclude rows with either value missing.
long <- bind_rows(lapply(1:2,function(i) bind_rows(
 d%>%transmute(ENTRY_NO,Day=c('28','45')[i],Environment='Control',Weighted_CV=.data[[paste0('CTRL_WEIGHTED_CV_SCORE_',i+1)]],CC=suppressWarnings(as.numeric(.data[[paste0('CTRL_AVG_SPAD_',i)]]))),
 d%>%transmute(ENTRY_NO,Day=c('28','45')[i],Environment='Fe-deficiency',Weighted_CV=.data[[paste0('TRTD_WEIGHTED_CV_SCORE_',i+1)]],CC=suppressWarnings(as.numeric(.data[[paste0('TRTD_AVG_SPAD_',i)]])))
)))%>%drop_na()
# Estimate Pearson's correlation separately in each day and environment.
res <- long%>%group_by(Day,Environment)%>%summarise(n=n(),r=cor(Weighted_CV,CC),p=cor.test(Weighted_CV,CC)$p.value,.groups='drop')
out = '~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Common_Cohort/Correlations'
write_csv(long,file.path(out,'Weighted_CV_CC_common_377_long.csv'))
write_csv(res,file.path(out,'Weighted_CV_CC_common_377_by_context.csv'))
print(res)
