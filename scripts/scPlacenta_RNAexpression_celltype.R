library(optparse)
library(data.table)
library(dplyr)
library(ggplot2)

# parsed_opts <- list(
#   make_option("--expr_summary",
#               action = "store",
#               default = NA,
#               type = 'character'),
#   make_option("--expr_plot",
#               action = "store",
#               default = NA,
#               type = 'character')
# )
# 
# if (interactive()) {
  opt <- list(expr_summary="results/snPlacenta/RNAexpression/COL27A1_expression_by_celltype.tsv",
              expr_plot="results/snPlacenta/RNAexpression/COL27A1_expression_by_celltype.pdf"
  )
# } else {
#   opt <- parse_args(OptionParser(option_list = parsed_opts))
#   
# }
# input
expr_summary <- fread(opt$expr_summary)


# ---------------------------------------------------------
# QC / filtering
# ---------------------------------------------------------

plot_df <- expr_summary %>%
  filter(
    origin %in% c("Maternal", "Fetal"),
    n_cells >= 50
  )


# ---------------------------------------------------------
# Dot plot
# ---------------------------------------------------------

p <- ggplot(
  plot_df,
  aes(
    x = gene,
    y = celltype_shortname
  )
) +
  geom_point(
    aes(
      size = pct_expressing,
      color = mean_expression
    )
  ) +
  facet_grid(
    origin ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_size_continuous(
    name = "% expressing",
    range = c(1, 8)
  ) +
  scale_color_viridis_c(
    name = "Mean expression"
  ) +
  labs(
    x = NULL,
    y = "Cell type",
    title = "Candidate gene expression across maternal and fetal cell types",
    subtitle = "Dot size = % expressing; color = mean log-normalized expression"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid.major = element_line(
      linewidth = 0.25
    ),
    panel.grid.minor = element_blank()
  )

ggsave(opt$expr_plot,
       p,
       width = 7,
       height = 10
)