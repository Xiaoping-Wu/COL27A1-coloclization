library(locuszoomr)
library(EnsDb.Hsapiens.v75)
library(data.table)
library(dplyr)
library(rtracklayer)
library(ggplot2)

gwas <- fread("/mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz", header = TRUE, sep = "\t")
reference= '/mnt/scratch/xiaoping/gestational_duration/data/locuszoom/hapMapRelease24CombinedRecombMap.bw'

gene="COL27A1"
plot= 'results/plots/locuzoom_'

##
recomb.hg19 <- import.bw(reference)
# g <- gene

# loc <- link_LD(link_recomb(locus(gwas, gene = g, flank = 1e6, LD = "r2",ens_db = "EnsDb.Hsapiens.v75",chrom="CHR", pos="POS", labs="RSID",p="pvalue"), recomb = recomb.hg19), token = "5293f4f7a366")
# png(paste0(plot,g,".png"),width = 1000, height = 700)
# locus_plot(loc, use_layout = TRUE, legend_pos = 'topleft',labels = "index")
# dev.off()


lead_snp <- "rs7023208"
functional_snp <- "rs72760655"

# Obtain lead SNP position
lead_pos <- gwas$POS[match(lead_snp, gwas$RSID)]

# Define the 3-Mb genomic region
region_start <- lead_pos - 1.5e6
region_end <- lead_pos + 1.5e6

# Generate locus object
gwas_region <- gwas[
  CHR == 9 &
    POS >= region_start &
    POS <= region_end
]
loc <- locus(
  gwas_region,
  gene = g,
  seqname = 9,
  xrange = c(region_start, region_end),
  index_snp = lead_snp,
  LD = "r2",
  ens_db = "EnsDb.Hsapiens.v75",
  chrom = "CHR",
  pos = "POS",
  labs = "RSID",
  p = "pvalue"
)

# Add recombination rate
loc <- link_recomb(loc, recomb = recomb.hg19)

# Add linkage disequilibrium
loc <- link_LD(
  loc,
  pop = "EUR",
  token = "5293f4f7a366"
)

#Highlight both SNPs
# locus_plot(
#   loc,
#   use_layout = TRUE,
#   legend_pos = "topleft",
#   labels = c(lead_snp, functional_snp)
# )

#
pdf("results/plots/Regional_plot_Chr9.pdf",
width = 10, height = 7)

locus_plot(
  loc,
  use_layout = TRUE,
  legend_pos = "topleft",
  labels = c("rs7023208", "rs72760655"),
  label_x = c(4, -5),
  label_y = c(4, 4)
)

dev.off()
 
# # High-resolution TIFF
# tiff(
#   "Figure1_Regional_GWAS_Chr9.tiff",
#   width = 10,
#   height = 7,
#   units = "in",
#   res = 600,
#   compression = "lzw"
# )
# 
# locus_plot(
#   loc,
#   use_layout = TRUE,
#   legend_pos = "topleft",
#   labels = c(lead_snp, functional_snp)
# )
#dev.off() 
