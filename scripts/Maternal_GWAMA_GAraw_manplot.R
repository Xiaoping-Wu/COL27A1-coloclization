## check GWAS summary statistic results, especially COL27A1 region 

library(data.table)
library(dplyr)
library(ggplot2)
library(gridExtra)

gwas <- fread("/mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz", header = TRUE, sep = "\t")


chi2 <- qchisq(gwas$pvalue, df = 1, lower.tail = FALSE)
lambda <- median(chi2, na.rm = TRUE) / qchisq(0.5, 1)
print(lambda)
#1.101058

## Add cumulative position for plotting across chromosomes
chr_len <- gwas %>%
  group_by(CHR) %>%
  summarise(chr_len= max(POS)) %>%
  mutate(tot= cumsum(as.numeric(chr_len))-chr_len) %>%   # Calculate cumulative position of each chromosome
  as.data.frame() %>%
  dplyr::select(-chr_len)



gwas <- gwas %>%
  left_join(chr_len,by="CHR") %>%
  arrange(CHR, POS) %>% # Add a cumulative position of each SNP
  mutate(pos_cum=POS+tot)

## prepare top SNPs
top <- gwas %>%
  filter(pvalue<5e-8) %>%
  arrange(CHR,pvalue)

print("lead SNP around COL27A1 region")
print(top %>% filter(CHR==9) %>% slice_min(pvalue))
# CHR       POS    EFF    REF TOTALSAMPLESIZE    EAF    BETA     SE
# <int>     <int> <char> <char>           <int>  <num>   <num>  <num>
#   1:     9 116935764      G      C          170139 0.3376 -0.3465 0.0495
# pvalue              ID      RSID            Gene  SYMBOL    Consequence
# <num>          <char>    <char>          <char>  <char>         <char>
#   1: 2.596e-12 9:116935764:C:G rs7023208 ENSG00000196739 COL27A1 intron_variant
# IMPACT DISTANCE        BIOTYPE nearestGene        tot    pos_cum
# <char>    <num>         <char>      <char>      <num>      <num>
#   1: MODIFIER        0 protein_coding     COL27A1 1538210981 1655146745

print("Is SNP rs72760655 exsit?")
print(top %>% filter(CHR==9 & RSID=="rs72760655") )
# CHR       POS    EFF    REF TOTALSAMPLESIZE    EAF   BETA     SE    pvalue
# <int>     <int> <char> <char>           <int>  <num>  <num>  <num>     <num>
#   1:     9 116916214      C      A          190714 0.6706 0.3099 0.0477 8.102e-11
# ID       RSID            Gene  SYMBOL           Consequence
# <char>     <char>          <char>  <char>                <char>
#   1: 9:116916214:A:C rs72760655 ENSG00000196739 COL27A1 upstream_gene_variant
# IMPACT DISTANCE        BIOTYPE nearestGene        tot    pos_cum
# <char>    <num>         <char>      <char>      <num>      <num>
#   1: MODIFIER     1626 protein_coding     COL27A1 1538210981 1655127195

## manhattan plot
  axis_set <- gwas %>%
    group_by(CHR) %>%
    summarize(center = mean(pos_cum),
              .groups = "drop")  %>%
    mutate(
      label = if_else(CHR == 23, "X", as.character(CHR))
    )
  
  manplot <- ggplot(gwas, aes(x = pos_cum, y = -log10(pvalue), color = as.factor(CHR))) +
    geom_point(alpha = 0.6, size = 0.07) +
    scale_color_manual(values = rep(c("skyblue", "orange"), 22)) +
    geom_hline(yintercept = -log10(5e-8), color = "red", linetype = "dashed",linewidth= 0.2) +
    scale_x_continuous(labels = axis_set$label, breaks = axis_set$center) +
    labs(x = "chromosome", y = "-log10(P)", title = "") +
    theme_classic()  +
    theme(legend.position= 'none',
          axis.text.x = element_text(size=5),
          panel.border = element_blank(), # remove the box
          panel.grid = element_blank()
    )
  
  
  # QQ plot:
  gwas <- gwas %>% arrange(pvalue)
  gwas$expected <- -log10(ppoints(nrow(gwas)))
  
  qqplot <- ggplot(gwas, aes(x = expected, y = -log10(pvalue))) +
    geom_point(size = 0.07, alpha = 0.6) +
    geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed") +
    annotate("text",
             x = -Inf, y = Inf,
             label = paste0("lambda[GC] == ", round(lambda, 3)),
             parse = TRUE,
             hjust = -0.1, vjust = 1.5,
             size = 2.5) +
    labs(x = "Expected -log10(P)", y = "Observed -log10(P)", title = "") +
    theme_classic()  +
    theme(legend.position= 'none',
          panel.border = element_blank(), # remove the box
          panel.grid = element_blank()
    )
  #ggsave(opt$qqplot,qqplot,width=4,height=4)
  
  plot1 <- grid.arrange(manplot, qqplot, ncol= 2,widths = c(3, 1) )
  ggsave("data/Maternal_GWAMA_GAraw_manplot.png",plot1,width=8,height=4)
  
