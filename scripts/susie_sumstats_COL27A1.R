## GWAS summary statistic: from meta analysis
## LD matrix: sample used by Karin, genotype is MoBaPsychGen
library(optparse)
library(dplyr)
library(data.table)
library(susieR)
library(bigsnpr)

parsed_opts <- list(
  make_option("--bed",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--sumstats",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--phe",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--output",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(
    sumstats="data/COL27A1_region_meta.txt",
    bed="results/finemapping/COL27A1.bed",   
    phe="data/parityall_phenofile.txt",
    output="results/finemapping/COL27A1_susie_sumstats.tsv"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
  
}


# Convert PLINK bed to bigSNP format
bkfn <- paste(opt$bed,".bk",sep="")
if (file.exists(bkfn)){
  file.remove(bkfn)
}
snp_readBed(opt$bed, backingfile = opt$bed)

# Attach bigSNP object
obj <- snp_attach(paste(opt$bed,".rds",sep=""))

G <- obj$genotypes
R <- snp_cor(G)
#G_imp <- snp_fastImputeSimple(G,method = "mean0",ncores = 1)
#G_imp <- G_imp[,] #convert FBM → numeric matrix

map <- obj$map


#make sure map and sumstats have same snp same order
sumstats <- fread(opt$sumstats)
df <- map %>%
  left_join(sumstats,by=c("marker.ID"="RSID"))


phe <- fread(opt$phe)
var_y <- var(phe$gd)

fitted_rss1 <- susie_rss(bhat = df$BETA, shat = df$SE, n = 195555, R = as.matrix(R), var_y = var_y, L = 10, estimate_residual_variance = TRUE)
print(fitted_rss1$sets)
cs <- summary(fitted_rss1)$cs
snp <- df[cs$variable,]
snp$pip <- fitted_rss1$pip[as.numeric(cs$variable)]

write.table(snp,opt$output,col.names=T,row.names = F,quote=F,sep="\t")

