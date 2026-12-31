suppressPackageStartupMessages(library(tidyverse))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 0L && length(args) != 3L) {
  stop("Usage: Rscript 06_weighted_unweighted_cv_correlations_377.R <phenotype CSV> <cohort CSV> <output directory>")
}
input_file <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Weighted CV Score Adjusted Means and LSD/idc_scores_with_weighted_cv_scores.csv"
common_file <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Figure_4_Trait_Distributions/Fig_4_common_complete_accession_cohort.csv"
out_dir <- "~/Documents/Paper_Submissions/Plant_genome_figures/Plant_Phenome_Revision/Phenotypic_Analyses_Common_Cohort/Weighted_Unweighted_CV"
if (length(args)) {
  input_file <- args[1]
  common_file <- args[2]
  out_dir <- args[3]
}
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
common_ids <- read_csv(common_file, show_col_types=FALSE) %>% transmute(ENTRY_NO=as.character(ENTRY_NO)) %>% pull()
d <- read.csv(input_file, check.names=FALSE) %>% mutate(ENTRY_NO=as.character(ENTRY_NO)) %>% filter(ENTRY_NO %in% common_ids)
stopifnot(n_distinct(d$ENTRY_NO)==377)
# Pair the two CV scores from the same accession, day, and environment,
# then calculate a separate correlation for each day and environment.
long <- bind_rows(lapply(1:3, function(i) bind_rows(
  d %>% transmute(ENTRY_NO, Day=c('15','28','45')[i], Environment='Control', CV=.data[[paste0('CTRL_CV_SCORE_',i)]], Weighted_CV=.data[[paste0('CTRL_WEIGHTED_CV_SCORE_',i)]]),
  d %>% transmute(ENTRY_NO, Day=c('15','28','45')[i], Environment='Fe-deficiency', CV=.data[[paste0('TRTD_CV_SCORE_',i)]], Weighted_CV=.data[[paste0('TRTD_WEIGHTED_CV_SCORE_',i)]])
))) %>% drop_na(CV, Weighted_CV)
results <- long %>% group_by(Day,Environment) %>% summarise(n=n(), Pearson_r=cor(CV,Weighted_CV), p_value=cor.test(CV,Weighted_CV)$p.value,.groups='drop')
results <- results %>%
  mutate(
    Day = factor(Day, levels = c('15', '28', '45'), labels = c('15 DAS', '28 DAS', '45 DAS')),
    label = paste0(
      Environment, ': r = ', sprintf('%.3f', Pearson_r), ', ',
      if_else(p_value < 0.001, 'P < 0.001', paste0('P = ', formatC(p_value, format='f', digits=3)))
    ),
    label_y = if_else(Environment == 'Control', 0.665, 0.625)
  )
write_csv(long,file.path(out_dir,'weighted_unweighted_common_377_data.csv'))
write_csv(results,file.path(out_dir,'weighted_unweighted_common_377_correlations.csv'))
long <- long %>%
  mutate(Day = factor(Day, levels = c('15', '28', '45'), labels = c('15 DAS', '28 DAS', '45 DAS')))
# The dashed diagonal marks equal scores. The fitted lines show the
# relationship between the two scores within each environment.
p <- ggplot(long,aes(CV,Weighted_CV,color=Environment))+
  geom_abline(slope=1,intercept=0,linetype='dashed',color='grey60')+
  geom_point(alpha=.45,size=1.2)+
  geom_smooth(method='lm',se=FALSE)+
  geom_label(
    data = results,
    aes(x = 0.035, y = label_y, label = label, color = Environment),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.2,
    fontface = 'bold',
    fill = scales::alpha('white', 0.82),
    linewidth = 0,
    show.legend = FALSE
  )+
  facet_wrap(~Day,nrow=1)+
  scale_color_manual(values=c('Control'='#009E73','Fe-deficiency'='#CC3311'))+
  scale_y_continuous(limits = c(-0.03, 0.70), expand = expansion(mult = c(0, 0.01)))+
  labs(x='Chlorotic canopy proportion',y='Weighted chlorosis severity score')+
  theme_classic(base_size=12)+
  theme(strip.text=element_text(face='bold'),legend.position='bottom')
ggsave(file.path(out_dir,'S6_Fig.png'),p,width=11,height=4,dpi=300,bg='white')
ggsave(file.path(out_dir,'S6_Fig.tiff'),p,width=11,height=4,dpi=300,compression='lzw',bg='white')
ggsave(file.path(out_dir, "S6_Fig.pdf"), p, width = 11, height = 4, bg = "white")
stopifnot(nrow(results) == 6L, all(results$n == 377L))
print(results)
