#maternal transmitted (h1), maternal non-transmitted (h2), and paternal transmitted (h3)

library(optparse)
library(dplyr)
library(data.table)

parsed_opts <- list(
  make_option("--vcf_f",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--vcf_m",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--duo",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--phe",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--cov",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--snp",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--out_regression",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--out_qc",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(vcf_m="results/phased_haplotype_analysis/hap_m_rs72760655.tsv",
              vcf_f="results/phased_haplotype_analysis/hap_f_rs72760655.tsv",
              duo="/mnt/scratch/xiaoping/gestational_duration/results/maternal_fetal/haplotype_analysis/unrelated_duo.tsv",
              phe="/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Child_GA/phe.tsv",
              cov="/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Child_GA/cov.tsv",
              snp="rs72760655",
              out_regression = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv",
              out_qc = "results/phased_haplotype_analysis/haplotype_qc_rs72760655.tsv"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
  
}

child_vcf  <- fread(opt$vcf_f)
mother_vcf <- fread(opt$vcf_m)
duo  <- fread(opt$duo)

colnames(child_vcf) <- sub("^\\[[0-9]+\\]", "", colnames(child_vcf))
colnames(child_vcf) <- sub(":GT$", "", colnames(child_vcf))

colnames(mother_vcf) <- sub("^\\[[0-9]+\\]", "", colnames(mother_vcf))
colnames(mother_vcf) <- sub(":GT$", "", colnames(mother_vcf))


## Join phenotype/covariates by CHILD IID. Expected covariates follow 2(1).R.
phe <- fread(opt$phe)
cov <- fread(opt$cov)
covariates <- c("KJONN", "mor_age", "PARITET_5","batch",paste0("PC", 1:5))
pheno <- phe %>%
  filter(IID %in% duo$IID_child) %>%
  inner_join(cov,by=c("FID","IID"))



out_regression <- data.frame(
  SNP = character(),
  n = integer(),
  beta_h1 = numeric(),
  se_h1 = numeric(),
  p_h1 = numeric(),
  CIL_h1 = numeric(),
  CIU_h1 = numeric(),
  beta_h2 = numeric(),
  se_h2 = numeric(),
  p_h2 = numeric(),
  CIL_h2 = numeric(),
  CIU_h2 = numeric(),
  beta_h3 = numeric(),
  se_h3 = numeric(),
  p_h3 = numeric(),
  CIL_h3 = numeric(),
  CIU_h3= numeric()
)


s <- opt$snp

f <- child_vcf %>%
    filter(ID==s) %>%
    select(-`#[1]CHROM`,-POS,-ID,-REF,-ALT)
  f_t <- t(f) %>%
    as.data.frame()
  f_t$IID_child <- rownames(f_t)
  f_t <- f_t %>%
    inner_join(duo, by = "IID_child")
  
  m <- mother_vcf %>%
    filter(ID==s) %>%
    select(-`#[1]CHROM`,-POS,-ID,-REF,-ALT)
  m_t <- t(m) %>%
    as.data.frame()
  m_t$IID_mother <- rownames(m_t)
  
  df <- inner_join(m_t,f_t, by = "IID_mother",suffix=c(".m",".f")) 
  
  # h1: maternal transmitted
  # h2: maternal non-transmitted
  # h3: paternal transmitted
  
  df <- df %>%
    mutate(
      # Child genotype dosage
      child_dosage = case_when(
        V1.f %in% c("0|0", "0/0") ~ 0,
        V1.f %in% c("0|1", "1|0", "0/1", "1/0") ~ 1,
        V1.f %in% c("1|1", "1/1") ~ 2,
        TRUE ~ NA_real_
      ),
      
      # Maternal genotype dosage
      moms_dosage = case_when(
        V1.m %in% c("0|0", "0/0") ~ 0,
        V1.m %in% c("0|1", "1|0", "0/1", "1/0") ~ 1,
        V1.m %in% c("1|1", "1/1") ~ 2,
        TRUE ~ NA_real_
      ),
      
      # Child left allele
      left = case_when(
        V1.f %in% c("0|0", "0|1") ~ 0,
        V1.f %in% c("1|0", "1|1") ~ 1,
        TRUE ~ NA_real_
      ),
      
      # Child right allele
      right = case_when(
        V1.f %in% c("0|0", "1|0") ~ 0,
        V1.f %in% c("0|1", "1|1") ~ 1,
        TRUE ~ NA_real_
      ),
      
      # Directly infer maternal transmission
      h1_direct = case_when(
        moms_dosage == 0 & child_dosage %in% c(0, 1) ~ 0,
        moms_dosage == 2 & child_dosage %in% c(1, 2) ~ 1,
        moms_dosage == 1 & child_dosage == 0 ~ 0,
        moms_dosage == 1 & child_dosage == 2 ~ 1,
        TRUE ~ NA_real_
      ),
      
      # Expected SHAPEIT5 orientation
      h1 = right,
      h3 = left,
      h2 = moms_dosage - h1,
      
      # Genotype incompatibility
      mendel_error = (
        (moms_dosage == 0 & child_dosage == 2) |
          (moms_dosage == 2 & child_dosage == 0)
      ),
      
      # Is the maternal allele on the left?
      maternal_left = case_when(
        !is.na(h1_direct) &
          !is.na(left) &
          left != right &
          left == h1_direct ~ TRUE,
        
        !is.na(h1_direct) &
          !is.na(right) &
          left != right &
          right == h1_direct ~ FALSE,
        
        TRUE ~ NA
      )
    )
  
  
  
  
  
  # Summary if invalid phasing
  out_qc <- df %>%
    summarise(
      SNP=s,
      n = n(),
      n_mendel_error = sum(mendel_error, na.rm = TRUE),
      n_maternal_left = sum(maternal_left, na.rm = TRUE),
      n_maternal_right = sum(!maternal_left, na.rm = TRUE),
      n_invalid_h2 = sum(h2 %in% c(-1, 2), na.rm = TRUE)
    )
  # n_mendel_error: genotype-level Mendelian incompatibilities, independent of phase.
  # n_maternal_left: informative sites where the maternal allele is on the left.
  # n_invalid_h2: observations where the assumed paternal | maternal orientation produces an impossible h2.
  
  
 
  ## linear regression
  df_linear <- df %>%
    select(IID_child,IID_mother,h1,h2,h3) %>%
    inner_join(pheno,by=c("IID_child"="IID"))
  
  fit <- lm(phe ~ h1 + h2 + h3 + KJONN + mor_age + PARITET_5 + batch +PC1+PC2+PC3+PC4+PC5, data=df_linear)
  sm <- as.data.frame(summary(fit)$coefficients)
 
  ci = data.frame(confint(fit))
  names(ci) <- c("CIL","CIU")
  
  out_regression[1,"SNP"] <- s
  out_regression$n <- nrow(df_linear)
  out_regression$beta_h1 <- sm[rownames(sm)=="h1", "Estimate"]
  out_regression$se_h1 <- sm[rownames(sm)=="h1", "Std. Error"]
  out_regression$p_h1 <- sm[rownames(sm)=="h1", "Pr(>|t|)"]
  out_regression$CIL_h1 <- ci[rownames(ci)=="h1","CIL"]
  out_regression$CIU_h1 <- ci[rownames(ci)=="h1","CIU"]
  
  out_regression$beta_h2 <- sm[rownames(sm)=="h2", "Estimate"]
  out_regression$se_h2 <- sm[rownames(sm)=="h2", "Std. Error"]
  out_regression$p_h2 <- sm[rownames(sm)=="h2", "Pr(>|t|)"]
  out_regression$CIL_h2 <- ci[rownames(ci)=="h2","CIL"]
  out_regression$CIU_h2 <- ci[rownames(ci)=="h2","CIU"]
  
  out_regression$beta_h3 <- sm[rownames(sm)=="h3", "Estimate"]
  out_regression$se_h3 <- sm[rownames(sm)=="h3", "Std. Error"]
  out_regression$p_h3 <- sm[rownames(sm)=="h3", "Pr(>|t|)"]
  out_regression$CIL_h3 <- ci[rownames(ci)=="h3","CIL"]
  out_regression$CIU_h3 <- ci[rownames(ci)=="h3","CIU"]
  


fwrite(out_qc, opt$out_qc, sep="\t", quote=F)
fwrite(out_regression, opt$out_regression, sep="\t", quote=F)
