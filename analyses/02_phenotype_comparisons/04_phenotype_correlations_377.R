suppressPackageStartupMessages(library(tidyverse))
trait_file <- "~/Documents/3K_Minicore_seed_scan/3K-Minicore list.csv"
common_file <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Figure_4_Trait_Distributions/Fig_4_common_complete_accession_cohort.csv"
out_dir <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Common_Cohort/Correlations"
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
ids <- read_csv(common_file,show_col_types=FALSE)%>%transmute(ENTRY_NO=as.character(ENTRY_NO))%>%pull()
d <- read.csv(trait_file,check.names=TRUE)%>%mutate(ENTRY_NO=as.character(ENTRY_NO))%>%filter(ENTRY_NO%in%ids)
stopifnot(nrow(d)==377)
fvr_recode <- function(x) recode(as.numeric(x),`1`=1,`3`=2,`5`=3,`7`=4,`9`=5)
# Pair field ratings with image scores from the same plots.
fc <- bind_rows(lapply(1:3,function(i) bind_rows(
 d%>%transmute(ENTRY_NO,Day=c('15','28','45')[i],Environment='Control',FVR=fvr_recode(.data[[paste0('CTRL_IDIC_',i)]]),CV=as.numeric(.data[[paste0('CTRL_CV_SCORE_',i)]])),
 d%>%transmute(ENTRY_NO,Day=c('15','28','45')[i],Environment='Fe-deficiency',FVR=fvr_recode(.data[[paste0('TRTD_IDIC_',i)]]),CV=as.numeric(.data[[paste0('TRTD_CV_SCORE_',i)]]))
)))
# Average across days and environments first so each accession contributes
# one pair of values to the Spearman correlation.
fc_means <- fc%>%group_by(ENTRY_NO)%>%summarise(Mean_FVR=mean(FVR),Mean_CV=mean(CV),.groups='drop')
ct <- cor.test(fc_means$Mean_CV,fc_means$Mean_FVR,method='spearman',exact=FALSE)
fvr_res <- tibble(Test='Spearman correlation of accession means',n=nrow(fc_means),estimate=unname(ct$estimate),p=ct$p.value)
# Pair image scores with chlorophyll measurements.
cc <- bind_rows(lapply(1:2,function(i) bind_rows(
 d%>%transmute(ENTRY_NO,Day=c('28','45')[i],Environment='Control',CV=as.numeric(.data[[paste0('CTRL_CV_SCORE_',i+1)]]),CC=suppressWarnings(as.numeric(.data[[paste0('CTRL_AVG_SPAD_',i)]]))),
 d%>%transmute(ENTRY_NO,Day=c('28','45')[i],Environment='Fe-deficiency',CV=as.numeric(.data[[paste0('TRTD_CV_SCORE_',i+1)]]),CC=suppressWarnings(as.numeric(.data[[paste0('TRTD_AVG_SPAD_',i)]])))
)))
cc_means <- cc%>%group_by(ENTRY_NO)%>%summarise(Mean_CV=mean(CV),Mean_CC=mean(CC),.groups='drop')
ct2 <- cor.test(cc_means$Mean_CV,cc_means$Mean_CC,method='pearson')
cc_overall <- tibble(Test='Pearson correlation of accession means',n=nrow(cc_means),estimate=unname(ct2$estimate),p=ct2$p.value)
# Calculate Pearson correlations separately by day and environment as well
# as across the accession means. Chlorophyll was available at 28 and 45 DAS.
cc_context <- cc%>%group_by(Day,Environment)%>%summarise(n=n(),r=cor(CV,CC),p=cor.test(CV,CC)$p.value,.groups='drop')
write_csv(fc,file.path(out_dir,'FVR_CV_common_377_long.csv'))
write_csv(fc_means,file.path(out_dir,'FVR_CV_common_377_accession_means.csv'))
write_csv(fvr_res,file.path(out_dir,'FVR_CV_common_377_correlation.csv'))
write_csv(cc,file.path(out_dir,'CV_CC_common_377_long.csv'))
write_csv(cc_means,file.path(out_dir,'CV_CC_common_377_accession_means.csv'))
write_csv(cc_overall,file.path(out_dir,'CV_CC_common_377_correlation.csv'))
write_csv(cc_context,file.path(out_dir,'CV_CC_common_377_by_context.csv'))
print(fvr_res)
print(cc_overall)
print(cc_context)
