library(optparse)
library(data.table)
library(dplyr)
library(coloc)



parsed_opts <- list(
  make_option("--gwas",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--eqtl",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--dataset_id",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--pph",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--snp_level",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(gwas = "results/colocalization/eQTL_catalogue_20261130/col27a1_region.txt",
              eqtl="results/eQTL_catalogue/QTD000001_chr9.tsv",
              dataset_id="QTD000001",
              pph="results/colocalization/eQTL_catalogue_r8/QTD000001_pph.tsv",
              snp_level="results/colocalization/eQTL_catalogue_r8/QTD000001_snp_level.tsv"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
}





# -----------------------------
# Step 1: Load your datasets
# -----------------------------
## gwas summary statistics
gwas <- fread(opt$gwas,header=TRUE) 
cat("Number of GWAS associations:", nrow(gwas), "\n")
print(head(gwas))

# Initialise empty output tables
# This also handles empty eQTL files or failed coloc analyses
gene_summary <- data.frame(
  dataset_id = character(),
  gene_id = character(),
  molecular_trait_id = character(),
  nsnps = integer(),
  PP.H0 = numeric(),
  PP.H1 = numeric(),
  PP.H2 = numeric(),
  PP.H3 = numeric(),
  PP.H4 = numeric()
)

snp_summary <- data.frame(
  snp = character(),
  V.df1 = numeric(),
  z.df1 = numeric(),
  r.df1 = numeric(),
  lABF.df1 = numeric(),
  V.df2 = numeric(),
  z.df2 = numeric(),
  r.df2 = numeric(),
  lABF.df2 = numeric(),
  internal.sum.lABF = numeric(),
  SNP.PP.H4 = numeric(),
  RSID = character(),
  gene_id = character(),
  molecular_trait_id = character(),
  dataset_id = character()
)


# eQTL summary statistics
if (file.exists(opt$eqtl) && file.info(opt$eqtl)$size > 0) {
  
  eqtl <- fread(opt$eqtl)
  cat("Number of eQTL associations:", nrow(eqtl), "\n")
  print(head(eqtl))
  ## beta is effect of alernative allele
  
  
  # Remove exact duplicates and missing identifiers
  eqtl <- eqtl %>%
    filter(
      !is.na(rsid),
      rsid != ".",
      rsid != "",
      !is.na(variant),
      !is.na(molecular_trait_id)
    ) %>%
    distinct()
  
  # -----------------------------
  # Step 3: Match GWAS and eQTL
  # -----------------------------
  
  # GWAS and eQTL have different genome builds.
  # Therefore, match by rsID and alleles rather than position.
  
  eqtl_variants <- eqtl %>%
    select(rsid, variant, ref, alt) %>%
    distinct()
  
  gwas2 <- gwas %>%
    filter(
      !is.na(RSID),
      RSID != ".",
      RSID != ""
    ) %>%
    inner_join(
      eqtl_variants,
      by = c("RSID" = "rsid"),
      relationship = "many-to-many"
    ) %>%
    filter(
      (EFF == alt & REF == ref) |
        (EFF == ref & REF == alt)
    ) %>%
    mutate(
      MAF = pmin(EAF, 1 - EAF),
      N = TOTALSAMPLESIZE
    ) %>%
    select(
      RSID, variant, EFF, REF,
      BETA, SE, MAF, N
    ) %>%
    distinct()
  
  cat("Number of matched GWAS variants:",
      nrow(gwas2), "\n")
  
  
  # -----------------------------
  # Step 4: Handle ambiguous GWAS variants
  # -----------------------------
  
  # Remove variants with multiple conflicting GWAS estimates.
  # Do not select associations based on p-value.
  
  duplicated_gwas <- gwas2 %>%
    count(variant) %>%
    filter(n > 1)
  
  if (nrow(duplicated_gwas) > 0) {
    
    cat("Number of ambiguous GWAS variants:",
        nrow(duplicated_gwas), "\n")
    
    gwas2 <- gwas2 %>%
      anti_join(
        duplicated_gwas,
        by = "variant"
      )
  }
  
  stopifnot(!anyDuplicated(gwas2$variant))
  
  
  # -----------------------------
  # Step 5: Harmonise effect alleles
  # -----------------------------
  
  # eQTL beta corresponds to the alternative allele.
  # Flip beta when the GWAS effect allele is the eQTL
  # reference allele.
  
  eqtl2 <- eqtl %>%
    inner_join(
      gwas2 %>% select(variant, EFF, REF),
      by = "variant",
      relationship = "many-to-one"
    ) %>%
    mutate(
      BETA = case_when(
        alt == EFF & ref == REF ~ beta,
        alt == REF & ref == EFF ~ -beta,
        TRUE ~ NA_real_
      ),
      N = an / 2
    ) %>%
    filter(!is.na(BETA)) %>%
    distinct()
  
  cat("Number of harmonised eQTL associations:",
      nrow(eqtl2), "\n")
  
  
  # -----------------------------
  # Step 6: Remove redundant associations
  # -----------------------------
  
  # Keep distinct association records.
  # Different molecular traits from the same gene
  # are treated as different phenotypes.
  
  eqtl_unique <- eqtl2 %>%
    select(
      rsid,
      variant,
      gene_id,
      molecular_trait_id,
      BETA,
      se,
      maf,
      pvalue,
      N
    ) %>%
    distinct()
  
  # Identify conflicting associations within each trait
  
  duplicated_eqtl <- eqtl_unique %>%
    count(molecular_trait_id, variant) %>%
    filter(n > 1)
  
  if (nrow(duplicated_eqtl) > 0) {
    
    cat("Number of ambiguous eQTL variant-trait pairs:",
        nrow(duplicated_eqtl), "\n")
    
    # Remove ambiguous associations rather than
    # selecting the smallest p-value.
    
    eqtl_unique <- eqtl_unique %>%
      anti_join(
        duplicated_eqtl,
        by = c("molecular_trait_id", "variant")
      )
  }
  
  cat("Number of unique eQTL associations:",
      nrow(eqtl_unique), "\n")
  
  
  # -----------------------------
  # Step 7: Initialise coloc results
  # -----------------------------
  
  traits <- unique(eqtl_unique$molecular_trait_id)
  
  gene_results_list <- list()
  snp_results_list <- list()
  
  cat("Number of molecular traits:",
      length(traits), "\n")
  
  # -----------------------------
  # Step 8: Run coloc per molecular trait
  # -----------------------------
  
  for (trait in traits) {
    
    eqtl_gene <- eqtl_unique %>%
      filter(molecular_trait_id == trait)
    
    g <- unique(eqtl_gene$gene_id)
    
    if (length(g) != 1L) {
      
      warning(
        "Multiple gene IDs for molecular trait: ",
        trait
      )
      
      next
    }
    
    cat(
      "\nGene:", g,
      "\nMolecular trait:", trait,
      "\nNumber of eQTL SNPs:", nrow(eqtl_gene),
      "\n"
    )
    
    # Check uniqueness
    
    stopifnot(!anyDuplicated(eqtl_gene$variant))
    
    # -----------------------------
    # Match GWAS and eQTL for this trait
    # -----------------------------
    
    matched <- inner_join(
      gwas2 %>%
        select(
          variant,
          RSID,
          gwas_beta = BETA,
          gwas_se = SE,
          gwas_maf = MAF,
          gwas_N = N
        ),
      eqtl_gene %>%
        select(
          variant,
          eqtl_beta = BETA,
          eqtl_se = se,
          eqtl_maf = maf,
          eqtl_N = N
        ),
      by = "variant",
      relationship = "one-to-one"
    )
    
    # -----------------------------
    # Quality control
    # -----------------------------
    
    matched <- matched %>%
      filter(
        is.finite(gwas_beta),
        is.finite(eqtl_beta),
        is.finite(gwas_se),
        is.finite(eqtl_se),
        
        gwas_se > 0,
        eqtl_se > 0,
        
        is.finite(gwas_maf),
        is.finite(eqtl_maf),
        
        gwas_maf > 0,
        gwas_maf <= 0.5,
        
        eqtl_maf > 0,
        eqtl_maf <= 0.5,
        
        is.finite(gwas_N),
        is.finite(eqtl_N),
        
        gwas_N > 0,
        eqtl_N > 0
      )
    
    cat(
      "Number of overlapping SNPs after QC:",
      nrow(matched), "\n"
    )
    
    # Optional minimum SNP threshold
    min_snps <- 50
    
    if (nrow(matched) < min_snps) {
      
      warning(
        "Too few overlapping SNPs for trait: ",
        trait
      )
      
      next
    }
    
    # -----------------------------
    # Step 9: Format GWAS dataset
    # -----------------------------
    
    dataset1 <- list(
      beta    = matched$gwas_beta,
      varbeta = matched$gwas_se^2,
      type    = "quant",
      snp     = matched$variant,
      MAF     = matched$gwas_maf,
      N       = median(matched$gwas_N)
    )
    
    # -----------------------------
    # Step 10: Format eQTL dataset
    # -----------------------------
    
    dataset2 <- list(
      beta    = matched$eqtl_beta,
      varbeta = matched$eqtl_se^2,
      type    = "quant",
      snp     = matched$variant,
      MAF     = matched$eqtl_maf,
      N       = median(matched$eqtl_N)
    )
    
    # -----------------------------
    # Step 11: Run colocalisation
    # -----------------------------
    
    res <- tryCatch(
      
      coloc.abf(
        dataset1 = dataset1,
        dataset2 = dataset2,
        p1 = 1e-4,
        p2 = 1e-4,
        p12 = 1e-5
      ),
      
      error = function(e) {
        
        warning(
          "Coloc failed for trait ",
          trait, ": ",
          conditionMessage(e)
        )
        
        return(NULL)
      }
    )
    
    if (is.null(res)) next
    
    print(res$summary)
    
    # -----------------------------
    # Step 12: Store trait-level results
    # -----------------------------
    
    gene_results_list[[trait]] <- data.frame(
      dataset_id = opt$dataset_id,
      gene_id = g,
      molecular_trait_id = trait,
      nsnps = unname(res$summary["nsnps"]),
      PP.H0 = unname(res$summary["PP.H0.abf"]),
      PP.H1 = unname(res$summary["PP.H1.abf"]),
      PP.H2 = unname(res$summary["PP.H2.abf"]),
      PP.H3 = unname(res$summary["PP.H3.abf"]),
      PP.H4 = unname(res$summary["PP.H4.abf"])
    )
    
    # -----------------------------
    # Step 13: Store SNP-level results
    # -----------------------------
    
    snp_level <- res$results %>%
      left_join(
        matched %>% select(variant, RSID),
        by = c("snp" = "variant")
      ) %>%
      mutate(
        gene_id = g,
        molecular_trait_id = trait,
        dataset_id = opt$dataset_id
      )
    
    snp_results_list[[trait]] <- snp_level
  }
  
  # -----------------------------
  # Step 14: Combine coloc results
  # -----------------------------
  
  if (length(gene_results_list) > 0) {
    
    gene_summary <- dplyr::bind_rows(gene_results_list) %>%
      arrange(desc(PP.H4))
  }
  
  if (length(snp_results_list) > 0) {
    
    snp_summary <- dplyr::bind_rows(snp_results_list)
  }
  
  
  
} else {
  
  message("eQTL file is missing or empty: ", opt$eqtl)
}

# -----------------------------
# Step 15: Write results
# -----------------------------

fwrite(
  gene_summary,
  file = opt$pph,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t",
  col.names = TRUE
)


fwrite(
  snp_summary,
  file = opt$snp_level,
  row.names = FALSE,
  quote = FALSE,
  sep = "\t",
  col.names = TRUE,
  compress = "gzip"
)


cat(
  "\nCompleted dataset:", opt$dataset_id,
  "\nNumber of successful coloc analyses:", nrow(gene_summary),
  "\nNumber of SNP-level results:", nrow(snp_summary),
  "\n"
)