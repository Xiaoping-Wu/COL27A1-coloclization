library(data.table)
library(dplyr)
library(ggplot2)
library(patchwork)

#################expression based on HPA

hpa <- fread("/mnt/scratch/xiaoping/resource/HPA/HPA_rna_tissue_consensus.tsv.zip")
gene <- "COL27A1"


# Extract COL27A1 expression
d_hpa <- hpa %>%
  filter(`Gene name` == gene) %>%
  mutate(
    Tissue = tolower(Tissue),
    tissue_group = case_when(
      Tissue == "endometrium" ~ "Endometrium",
      Tissue %in% c(
        "cervix",
        "ovary",
        "fallopian tube",
        "vagina",
        "placenta"
      ) ~ "Reproductive",
      TRUE ~ "Other"
    )
  )

# Retain original tissue order
d_hpa <- d_hpa %>%
  arrange(desc(nTPM)) %>%
  mutate(tissue_order = row_number())

# Positions for annotations
endo <- d_hpa %>% filter(Tissue == "endometrium")
cervix <- d_hpa %>% filter(Tissue == "cervix")

# Generate plot
p_hpa <- ggplot(
  d_hpa,
  aes(
    x = tissue_order,
    y = nTPM,
    fill = tissue_group
  )
) +
  geom_col(width = 0.75) +
  
  scale_fill_manual(
    values = c(
      "Endometrium" = "#E69F00",
      "Reproductive" = "#9475B5",
      "Other" = "#B4BDC5"
    )
  ) +
  scale_y_continuous(
    breaks = seq(0, 120, by = 40),
    expand = expansion(mult = c(0, 0.12))
  ) +
  
  labs(
    x = "",
    y = "RNA expression (nTPM)"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1,
      size = 7,
      colour = "black"
    ),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(colour = "black"),
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.4
    ),
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(linewidth = 0.5)
  ) +
  scale_x_continuous(
    breaks = d_hpa$tissue_order,
    labels = d_hpa$Tissue
  )

ggsave(
  "results/plots/COL27A1_HPA_expression.png",
  p_hpa,
  width = 14,
  height = 10
)
#################expression based on single-cell data
df <- fread(
  paste0("results/snPlacenta/RNAexpression/", gene, "_expression_pseudobulk.tsv")
)

# Select maternal cells
d <- df %>%
  filter(
    origin == "Maternal",
    gene == "COL27A1",
    n_cells >= 20,
    is.finite(log1p_CP10K)
  ) %>%
  group_by(celltype_fullname) %>%
  mutate(
    n_samples = n_distinct(sample_id)
  ) %>%
  ungroup() %>%
  filter(n_samples >= 3)

#Rank cell types by median expression
celltype_summary <- d %>%
  group_by(celltype_fullname) %>%
  summarise(
    n_samples = n_distinct(sample_id),
    median_expr = median(log1p_CP10K),
    mean_expr = mean(log1p_CP10K),
    .groups = "drop"
  ) %>%
  arrange(median_expr)


d$celltype_fullname <- factor(
  d$celltype_fullname,
  levels = celltype_summary$celltype_fullname
)

# Include sample size in cell-type labels
celltype_labels <- setNames(
  paste0(
    celltype_summary$celltype_fullname,
    " (n = ", celltype_summary$n_samples, ")"
  ),
  celltype_summary$celltype_fullname
)

# #Generate the boxplot
# p <- ggplot(
#   d,
#   aes(
#     x = log1p_CP10K,
#     y = celltype_fullname
#   )
# ) +
#   geom_boxplot(
#     aes(fill = grepl("^eS ", celltype_fullname)),
#     width = 0.55,
#     colour = "black",
#     linewidth = 0.4,
#     outlier.shape = NA,
#     orientation = "y"
#   )+
#   scale_fill_manual(
#     values = c(
#       "FALSE" = "#A6CEE3",
#       "TRUE" = "#E69F00"
#     ),
#     guide = "none"
#   ) +
#   geom_jitter(
#     width = 0,
#     height = 0.12,
#     size = 1.2,
#     alpha = 0.5,
#     colour = "grey30"
#   ) +
#   stat_summary(
#     fun = mean,
#     geom = "point",
#     shape = 23,
#     size = 2.5,
#     fill = "#D73027",
#     colour = "black",
#     stroke = 0.4
#   ) +
#   scale_y_discrete(
#     labels = celltype_labels
#   ) +
#   scale_x_continuous(
#     expand = expansion(mult = c(0.02, 0.05))
#   ) +
#   labs(
#     x = "Pseudobulk expression [log(1 + CP10K)]",
#     y = NULL
#   ) +
#   theme_classic(base_size = 12) +
#   theme(
#     plot.title = element_text(
#       hjust = 0.5,
#       size = 14
#     ),
#     axis.text.x = element_text(
#       hjust = 1,
#       vjust = 1,
#       size = 7,
#       colour = "black"
#     ),
#     axis.text.y = element_text(
#       hjust = 1,
#       vjust = 1,
#       size = 7,
#       colour = "black"
#     ),
#     axis.ticks.y = element_blank(),
#     panel.grid.major.x = element_line(
#       colour = "grey92",
#       linewidth = 0.3
#     ),
#     plot.caption = element_text(
#       size = 9,
#       hjust = 0
#     ),
#     legend.position = "none"
#   )

#print(p)


##=====================combine two plot
# Shared colours
col_highlight <- "#E69F00"
col_reproductive <- "#B39ACD"
#col_reproductive <- "#A6CEE3"
col_other <- "#808080"
#col_box <- "#A6CEE3"
col_box <- "#B39ACD"
col_mean <- "#8B0000"

# Shared publication theme
theme_pub <- theme_classic(
  base_size = 10,
  base_family = "sans"
) +
  theme(
    axis.title = element_text(
      size = 8,
      colour = "black"
    ),
    axis.text = element_text(
      size = 8,
      colour = "black"
    ),
    axis.line = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.3
    ),
    axis.ticks.length = unit(1.5, "mm"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      size = 11,
      face = "italic",
      hjust = 0.5
    ),
    plot.tag = element_text(
      size = 12,
      face = "bold"
    ),
    plot.margin = margin(5, 5, 5, 5),
    legend.position = "none"
  )

p_hpa <- ggplot(
  d_hpa,
  aes(
    x = tissue_order,
    y = nTPM,
    fill = tissue_group
  )
) +
  geom_col(width = 0.75) +
  
  scale_fill_manual(
    values = c(
      "Endometrium" = col_highlight,
      "Reproductive" = col_reproductive,
      "Other" = col_other
    )
  ) +
  
  scale_y_continuous(
    breaks = seq(0, 120, by = 40),
    expand = expansion(mult = c(0, 0.05))
  ) +
  
  scale_x_continuous(
    breaks = d_hpa$tissue_order,
    labels = d_hpa$Tissue,
    expand = expansion(add = 0.6)
  ) +
  
  labs(
    x = NULL,
    y = "RNA expression (nTPM)"
  ) +
  
  theme_pub +
  
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    ),
    axis.ticks.x = element_blank(),
    panel.grid.major.y = element_line(
      colour = "grey90",
      linewidth = 0.3
    )
  )

#print(p_hpa)
p <- ggplot(
  d,
  aes(
    x = log1p_CP10K,
    y = celltype_fullname
  )
) +
  geom_boxplot(
    aes(fill = grepl("^eS ", celltype_fullname)),
    width = 0.55,
    colour = "black",
    linewidth = 0.4,
    outlier.shape = NA,
    orientation = "y"
  ) +
  
  scale_fill_manual(
    values = c(
      "FALSE" = col_box,
      "TRUE" = col_highlight
    ),
    guide = "none"
  ) +
  
  geom_point(
    position = position_jitter(
      width = 0,
      height = 0.12,
      seed = 42
    ),
    shape = 16,
    size = 1.2,
    alpha = 0.5,
    colour = "grey30"
  ) +
  
  stat_summary(
    fun = mean,
    geom = "point",
    orientation = "y",
    shape = 23,
    size = 1.5,
    fill = col_mean,
    colour = "black",
    stroke = 0.4
  ) +
  
  scale_y_discrete(
    labels = celltype_labels
  ) +
  
  scale_x_continuous(
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  
  labs(
    x = "Pseudobulk expression [log(1 + CP10K)]",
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

#print(p)

fig <- (patchwork::free(p_hpa) / p) +
  plot_layout(
    heights = c(1, 1.8)
  ) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        size = 12,
        face = "bold"
      )
    )
  )

ggsave(
  "results/plots/COL27A1_tissue_celltype_expression.png",
  fig,
  width = 180,
  height = 210,
  units = "mm"
)
