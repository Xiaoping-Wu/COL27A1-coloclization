library(data.table)
library(dplyr)

pph <- fread("results/colocalization/eQTL_catalogue_pph_20261130.tsv") %>%
  filter(PP.H4>=0.8)

snp <- fread("results/colocalization/eQTL_catalogue_snp_level_20261130.tsv") %>%
  filter(SNP.PP.H4>=0.8)  %>%
  arrange(desc(SNP.PP.H4)) %>%
  inner_join(pph,by="eqtl_data_from") %>%
  mutate(
    SNP.PP.shared = SNP.PP.H4 * PP.H4
  ) 


ld <- fread("results/colocalization/ld_rs72760655.vcor") %>%
  select(ID_A,ID_B,UNPHASED_R2)

df <- inner_join(snp,ld,by=c("snp"="ID_B")) %>%
  arrange(desc(SNP.PP.shared))

fwrite(df,"results/colocalization/snp_level_20261130.tsv",sep="\t")

