library(data.table)
library(dplyr)
library(ggplot2)

gene <- "COL27A1"
path <- "results/snPlacenta/RNAexpression/"

df <- fread(
  paste0(path, gene, "_expression_pseudobulk.tsv")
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

print(celltype_summary)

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

#Generate the boxplot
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
  )+
  scale_fill_manual(
    values = c(
      "FALSE" = "#A6CEE3",
      "TRUE" = "#E69F00"
    ),
    guide = "none"
  ) +
  geom_jitter(
    width = 0,
    height = 0.12,
    size = 1.2,
    alpha = 0.5,
    colour = "grey30"
  ) +
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 2.5,
    fill = "#D73027",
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
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),
    axis.text = element_text(
      colour = "black",
      size = 10
    ),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(
      colour = "grey92",
      linewidth = 0.3
    ),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    ),
    legend.position = "none"
)

#print(p)


ggsave(
  filename = paste0(
    path, gene, "_maternal_expression.png"
  ),
  plot = p,
  width = 14,
  height = 10
)


