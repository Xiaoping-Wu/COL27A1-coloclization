# combine Regional association plot, HaploReg regulatory annotation plot,time-varying genetic effects plot and Haplotype-based effect-origin analysis	plot
library(locuszoomr)
library(EnsDb.Hsapiens.v75)
library(data.table)
library(dplyr)
library(rtracklayer)
library(ggplot2)
library(tidyr)
library(cowplot)
library(magick)

# =========================================================
# SHARED PUBLICATION THEME
# =========================================================
font_family <- "sans"
font_base   <- 10
font_axis   <- 8
font_title  <- 10
font_tag    <- 12
font_legend <- 8

# Shared colours
col_grey        <- "#808080"
col_lightgrey   <- "#B4BDC5"
col_purple      <- "#9475B5"
col_lightpurple <- "#B39ACD"
col_darkpurple  <- "#542788"
col_orange      <- "#E69F00"
col_darkred     <- "#8B0000"

theme_pub <- theme_classic(
  base_size = font_base,
  base_family = font_family
) +
  theme(
    # Axis titles
    axis.title.x = element_text(
      size = font_title,
      colour = "black",
      margin = margin(t = 5)
    ),
    axis.title.y = element_text(
      size = font_title,
      colour = "black",
      margin = margin(r = 5)
    ),
    
    # Axis tick labels
    axis.text.x = element_text(
      size = font_axis,
      colour = "black"
    ),
    axis.text.y = element_text(
      size = font_axis,
      colour = "black"
    ),
    
    # Axis lines and ticks
    axis.line = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.3
    ),
    axis.ticks.length = unit(1.5, "mm"),
    
    # Gridlines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    # Titles
    plot.title = element_text(
      size = font_title,
      face = "plain",
      hjust = 0.5
    ),
    
    # Panel labels
    plot.tag = element_text(
      size = font_tag,
      face = "bold",
      colour = "black"
    ),
    
    # Legend
    legend.position = "none",
    legend.title = element_text(
      size = font_legend
    ),
    legend.text = element_text(
      size = font_legend
    ),
    legend.key = element_blank(),
    legend.key.width = unit(0.6, "cm"),
    legend.key.height = unit(0.4, "cm"),
    
    # Margins
    plot.margin = margin(5, 5, 5, 5),
    
    # Background
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# =========================================================
# Panel A — Regional association plot
# =========================================================
gwas <- fread("/mnt/scratch/xiaoping/resource/GWAS_sumstats/Maternal_GWAMA_GAraw.txt.gz", header = TRUE, sep = "\t")
reference= '/mnt/scratch/xiaoping/gestational_duration/data/locuszoom/hapMapRelease24CombinedRecombMap.bw'
gene="COL27A1"
recomb.hg19 <- import.bw(reference)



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
  gene = gene,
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

col_LD <- c(
  "#E5E5E5",
  col_lightgrey,
  "#D8CBE5",
  col_lightpurple,
  col_purple,
  col_orange,
  col_darkpurple
)




png("results/plots/locus.png",
    width = 7,
    height = 3.5,
    units = "in",
    res = 600,
    pointsize = 10,
    bg = "white"
)

par(
  family = "sans",
  cex = 1,
  lwd = 0.8
)

p_locus <- locus_plot(
  loc,
  use_layout = TRUE,
  legend_pos = "topleft",
  labels = c("rs7023208", "rs72760655"),
  label_x = c(4, -5),
  label_y = c(4, 4),
  LD_scheme = col_LD,
  recomb_col = col_grey
)

dev.off()
# =========================================================
# Panel B — HaploReg regulatory annotation
# =========================================================

haploreg <- data.frame(
  SNP = c(
    "rs72760655",
    "rs737142",
    "rs12552028",
    "rs7023173",
    "rs7023177",
    "rs7023208"
  ),
  POS = c(
    114153934,
    114167047,
    114172580,
    114173408,
    114173416,
    114173484
  ),
  LD = c(0.86, 0.93, 0.97, 1, 1, 1),
  Dprime = c(0.95, 0.97, 0.99, 1, 1, 1),
  EUR_freq = c(0.28, 0.28, 0.29, 0.29, 0.29, 0.29),
  Promoter = c(18, NA, NA, 1, 1, 1),
  Enhancer = c(11, 8, 12, 15, 15, 15),
  DNase = c(35, 1, NA, 23, 22, 10),
  Protein_binding = c(12, NA, NA, NA, NA, NA),
  Altered_motifs = c(10, 1, 6, 5, 1, 2),
  eQTL_hits = c(1, 1, 1, 2, 2, 2)
)



plot_df <- haploreg %>%
  select(
    SNP, LD, Promoter, Enhancer,
    DNase, Protein_binding,
    Altered_motifs, eQTL_hits
  ) %>%
  pivot_longer(
    cols = -SNP,
    names_to = "Feature",
    values_to = "Count"
  ) %>%
  group_by(Feature) %>%
  mutate(
    score = if_else(
      Feature == "LD",
      NA_real_,
      Count / max(Count, na.rm = TRUE)
    )
  ) %>%
  ungroup() %>%
  mutate(
    label = case_when(
      Feature == "LD" ~ sprintf("%.2f", Count),
      is.na(Count) ~ "\u2014",
      Feature == "Promoter" & Count == 1 ~ "Skin",
      Feature == "DNase" & SNP == "rs737142" ~ "MUS",
      TRUE ~ as.character(Count)
    ),
    SNP = factor(
      SNP,
      levels = rev(haploreg$SNP)
    ),
    Feature = factor(
      Feature,
      levels = c(
        "LD", "Promoter", "Enhancer",
        "DNase", "Protein_binding",
        "Altered_motifs", "eQTL_hits"
      ),
      labels = c(
        "LD (r\u00B2)",
        "Promoter marks",
        "Enhancer marks",
        "DNase",
        "Protein binding",
        "Altered motifs",
        "eQTL hits"
      )
    )
  )

p_haploreg <- ggplot(
  plot_df,
  aes(x = Feature, y = SNP)
) +
  geom_tile(
    aes(fill = score),
    colour = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(
      label = label,
      colour = !is.na(score) & score > 0.6
    ),
    size = font_axis / ggplot2::.pt,
    family = font_family
  ) +
  annotate(
    "rect",
    xmin = 0.5,
    xmax = 7.5,
    ymin = 5.5,
    ymax = 6.5,
    fill = NA,
    colour = col_orange,
    linewidth = 0.8
  ) +
  scale_fill_gradient(
    low = "#E2D9EC",
    high = "#76549E",
    na.value = "grey92",
    guide = "none"
  ) +
  scale_colour_manual(
    values = c(
      "FALSE" = "black",
      "TRUE" = "white"
    ),
    guide = "none"
  ) +
  scale_x_discrete(position = "top") +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_pub +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 0
    )
  )
#print(p_haploreg)

# ggsave(
#   "tmp/COL27A1_HaploReg_annotation.png",
#   p_haploreg,
#   width = 180,
#   height = 65,
#   units = "mm"
# )


# =========================================================
# Panel C — Haplotype-based effect-origin analysis
# =========================================================

haplotype_effect <- fread("results/phased_haplotype_analysis/haplotype_regression_rs72760655.tsv")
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
    haplotype = factor(
      haplotype,
      levels = c(
        "Paternal transmitted",
        "Maternal non-transmitted",
        "Maternal transmitted"
      )
    )
  )

col_haplotype <- c(
  "Maternal transmitted" = col_purple,
  "Maternal non-transmitted" = col_orange,
  "Paternal transmitted" = col_grey
)

p_haplotype <- ggplot(
  plot_df,
  aes(
    x = beta,
    y = haplotype,
    colour = haplotype
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.4
  ) +
  geom_errorbar(
    aes(xmin = CIL, xmax = CIU),
    orientation = "y",
    width = 0.15,
    linewidth = 0.6
  ) +
  geom_point(
    size = 2.5,
    shape = 16
  ) +
  scale_colour_manual(
    values = col_haplotype
  ) +
  scale_y_discrete(
    labels = c(
      "Maternal transmitted" = "MT",
      "Maternal non-transmitted" = "MnT",
      "Paternal transmitted" = "PT"
    )
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.1, 0.1))
  ) +
  labs(
    x = "Effect on gestational duration (days)",
    y = NULL
  ) +
  theme_pub +
  theme(
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "grey90",
      linewidth = 0.3
    )
  )

# =========================================================
# Panel D — Time-varying genetic effects
# =========================================================
df <- fread('results/Time_varying/rs72760655_pamm_plot_effect.tsv',sep="\t", skip = 1, header = FALSE)
colnames(df) <- c("tmid","SNP","locus","GT","fit","ci_lower","ci_upper")
pvalue <- "P=3.96e-4"

df <- df %>%
  mutate(
    GT = factor(GT, levels = c(0, 1, 2)),
    gestational_week = (tmid + 170) / 7
  )

col_GT <- c(
  "0" = col_grey,
  "1" = col_purple,
  "2" = col_orange
)

p_pamm <- ggplot(
  df,
  aes(
    x = gestational_week,
    y = fit,
    colour = GT,
    fill = GT
  )
) +
  geom_vline(
    xintercept = 37,
    colour = "grey70",
    linewidth = 0.4
  ) +
  geom_hline(
    yintercept = 0,
    colour = "grey50",
    linetype = "dashed",
    linewidth = 0.3
  ) +
  geom_ribbon(
    aes(
      ymin = ci_lower,
      ymax = ci_upper
    ),
    alpha = 0.12,
    colour = NA
  ) +
  geom_line(
    linewidth = 0.6
  ) +
  scale_colour_manual(
    values = col_GT,
    name = "Minor allele count"
  ) +
  scale_fill_manual(
    values = col_GT,
    name = "Minor allele count",
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = seq(23, 43, by = 4)
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  annotate(
    "text",
    label = "italic(P) == 3.96 %*% 10^{-4}",
    parse = TRUE,
    x = Inf,
    y = Inf,
    hjust = 1.1,
    vjust = 1.5,
    size = font_axis / ggplot2::.pt,
    family = font_family
  ) +
  labs(
    x = "Gestational age (weeks)",
    y = "Log hazard ratio"
  ) +
  theme_pub +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.3
    )
  )


# =========================================================
# Combine the four panels
# =========================================================
p_locus <- ggdraw() +
  draw_image("results/plots/locus.png")

bottom <- plot_grid(
  p_haplotype,
  NULL,
  p_pamm,
  labels = c("C","", "D"),
  nrow = 1,
  rel_widths = c(1, 0.12, 1.3),
  label_size = 12,
  label_fontface = "bold",
  align = "none"
)

fig1 <- plot_grid(
  p_locus,
  p_haploreg,
  NULL,
  bottom,
  labels = c("A", "B", "",""),
  ncol = 1,
  rel_heights = c(1.4, 0.85, 0.08, 1),
  label_size = 12,
  label_fontface = "bold",
  align = "none"
) +
  theme(
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

ggsave(
  "results/plots/Figure1_genetic_characterization.png",
  fig1,
  width = 180,
  height = 220,
  units = "mm",
  bg = "white"
)