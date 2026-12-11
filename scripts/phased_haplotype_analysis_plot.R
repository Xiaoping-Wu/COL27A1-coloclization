library(optparse)
library(data.table)
library(dplyr)
library(ggplot2)
library(tidyr)

parsed_opts <- list(
  make_option("--haplotype_effect",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--out_plot",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(haplotype_effect = "results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv",
              out_plot="results/phased_haplotype_analysis/haplotype_plot_rs72760655.png"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
  
}

haplotype_effect <- fread(opt$haplotype_effect)



 

## Convert wide format to long format
plot_df <- haplotype_effect %>%
  pivot_longer(
    cols = matches("^(beta|se|p|CIL|CIU)_h[123]$"),
    names_to = c(".value", "haplotype"),
    names_pattern = "(beta|se|p|CIL|CIU)_(h[123])"
  ) %>%
  mutate(
    haplotype = factor(
      haplotype,
      levels = c("h1", "h2", "h3"),
      labels = c(
        "Maternal transmitted",
        "Maternal non-transmitted",
        "Paternal transmitted"
      )
    ),
    SNP = factor(SNP, levels = rev(unique(SNP)))
  ) %>%
  mutate(
    SNP_gene = paste0(SNP, " (COL27A1)")
  )

# create a forest plot
p <- ggplot(
  plot_df,
  aes(x = beta, y = SNP_gene, color = haplotype)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_errorbarh(
    aes(xmin = CIL, xmax = CIU),
    position = position_dodge(width = 0.7),
    height = 0.2
  ) +
  geom_point(
    position = position_dodge(width = 0.7),
    size = 2
  ) +
  scale_color_manual(
    values = c(
      "#D55E00",
      "#0072B2",
      "#009E73"
    )
  ) +
  labs(
    x = "Effect estimate (beta, 95% CI)",
    y = "SNP",
    color = "Haplotype"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

#print(p)

ggsave(
  opt$out_plot,
  p,
  width = 10,
  height = max(6, 0.3 * length(unique(plot_df$SNP))),
  limitsize = FALSE
)