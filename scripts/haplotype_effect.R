library(optparse)
library(data.table)
library(dplyr)
library(tidyr)



parsed_opts <- list(
  make_option("--geno",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--pheno",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--cov",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--effect",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(geno = "results/haplotype_GAnoMISDwMultiAncestry_mor/rs72760655_rs1469598.tsv",
              pheno="data/phe_GAnoMISDwMultiAncestry_mor_mor.tsv",
              cov="data/cov_GAnoMISDwMultiAncestry_mor_mor.tsv",
              effect="results/haplotype_GAnoMISDwMultiAncestry_mor/effect.txt"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
}



pheno <- fread(opt$pheno) %>%
  select(IID,phe)

cov <- fread(opt$cov) %>%
  select(-FID) %>%
  inner_join(pheno,by="IID")


geno <- fread(opt$geno,header=F,col.names = c("IID","rs72760655","rs1469598")) %>%
  slice(-(1:9)) %>%
  inner_join(cov,by="IID") %>%
  mutate(rs72760655_dos=case_when(
    rs72760655=="0|0" ~ 0,
    rs72760655=="0|1" ~ 1,
    rs72760655=="1|0" ~ 1,
    rs72760655=="1|1" ~ 2,
    TRUE ~ NA
  )) %>%
  mutate(rs1469598_dos=case_when(
    rs1469598=="0|0" ~ 0,
    rs1469598=="0|1" ~ 1,
    rs1469598=="1|0" ~ 1,
    rs1469598=="1|1" ~ 2,
    TRUE ~ NA
  ))


sink(opt$effect)
lm_snp <- lm(phe ~ rs72760655_dos , data = geno)
summary(lm_snp)
lm_snp <- lm(phe ~ rs1469598_dos , data = geno)
summary(lm_snp)
lm_snp <- lm(phe ~ rs72760655_dos + rs1469598_dos, data = geno)
summary(lm_snp)
lm_snp <- lm(phe ~ rs72760655_dos + KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = geno)
summary(lm_snp)
lm_snp <- lm(phe ~ rs1469598_dos + KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = geno)
summary(lm_snp)
lm_snp <- lm(phe ~ rs72760655_dos + rs1469598_dos+ KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = geno)
summary(lm_snp)

print("haplotype group")
print(table(geno[,c(2:3)]))

df <- geno %>%
  separate(rs72760655, into = c("rs72760655_f", "rs72760655_m"), sep = "\\|") %>%
  separate(rs1469598, into = c("rs1469598_f", "rs1469598_m"), sep = "\\|") %>%
  mutate(
    hap_1 = paste(rs72760655_f, rs1469598_f, sep = "-"),
    hap_2 = paste(rs72760655_m, rs1469598_m, sep = "-")
  )

df_long <- df %>%
  pivot_longer(
    cols = c(hap_1, hap_2),
    names_to = "chromosome",
    values_to = "haplotype"
  ) 

df_long <- df_long %>%
  mutate(hap_factor = relevel(factor(haplotype), ref = "0-0"))

print(prop.table(table(df_long$haplotype)))
lm_model <- lm(phe ~ hap_factor, data = df_long)
summary(lm_model)

lm_model <- lm(phe ~ hap_factor+ KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = df_long)
summary(lm_model)





df_reg <- df_long %>%
  mutate(hap_factor = factor(haplotype)) %>%
  model.matrix(~ hap_factor - 1, data = .) %>%
  as.data.frame() %>%
  rename(hap_factor0_0=`hap_factor0-0`,hap_factor0_1=`hap_factor0-1`, hap_factor1_0=`hap_factor1-0`, hap_factor1_1=`hap_factor1-1`) %>%
  bind_cols(df_long)

lm_model <- lm(phe ~  hap_factor0_1 + hap_factor1_0 + hap_factor1_1 + hap_factor0_0, data = df_reg)
summary(lm_model)

lm_model_cov <- lm(phe ~ hap_factor0_1 + hap_factor1_0 + hap_factor1_1 + hap_factor0_0  + KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = df_reg)
summary(lm_model_cov)


## differernt refernece haplotype

df_long <- df %>%
  pivot_longer(
    cols = c(hap_1, hap_2),
    names_to = "chromosome",
    values_to = "haplotype"
  ) 

#df_long <- df_long %>%
#  mutate(hap_factor = relevel(factor(haplotype), ref = "0-1"))
df_long$hap_factor <- factor(df_long$haplotype)
df_long$hap_factor <- relevel(df_long$hap_factor, ref = "0-1")

lm_model <- lm(phe ~ hap_factor, data = df_long)
summary(lm_model)

lm_model <- lm(phe ~ hap_factor+ KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = df_long)
summary(lm_model)



df_reg <- df_long %>%
  mutate(hap_factor = factor(haplotype)) %>%
  model.matrix(~ hap_factor - 1, data = .) %>%
  as.data.frame() %>%
  rename(hap_factor0_0=`hap_factor0-0`,hap_factor0_1=`hap_factor0-1`, hap_factor1_0=`hap_factor1-0`, hap_factor1_1=`hap_factor1-1`) %>%
  bind_cols(df_long)

lm_model <- lm(phe ~  hap_factor0_1 + hap_factor1_0 + hap_factor1_1 + hap_factor0_0, data = df_reg)
summary(lm_model)

lm_model_cov <- lm(phe ~ hap_factor0_1 + hap_factor1_0 + hap_factor1_1 + hap_factor0_0  + KJONN + mor_age + mor_age2 + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 +PC5 +PC6, data = df_reg)
summary(lm_model_cov)


sink()
