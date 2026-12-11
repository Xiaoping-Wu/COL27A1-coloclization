library(data.table)
library(dplyr)
library(ggplot2)


gene <- "COL27A1"

df <- fread(
  paste0("results/snPlacenta/RNAexpression/",
         gene,
         "_sample_celltype.tsv"
  )
)

df <- df %>%
  filter(
#    n_cells >= 20,
    origin %in% c("Fetal", "Maternal")
  )


##Add P-value for differences among cell types
df_fetal <- df %>%
  filter(origin == "Fetal")

fit_fetal <- lm(
  mean_expression ~ celltype_shortname,
  data = df_fetal
)

p_fetal <- anova(fit_fetal)$`Pr(>F)`[1]

p_fetal

df_maternal <- df %>%
  filter(origin == "Maternal")

fit_maternal <- lm(
  mean_expression ~ celltype_shortname,
  data = df_maternal
)

p_maternal <- anova(fit_maternal)$`Pr(>F)`[1]

p_maternal
##THen add them to the facet labels:

origin_labels <- c(
  Fetal = paste0(
    "Fetal, P = ",
    format.pval(
      p_fetal,
      digits = 2,
      eps = 1e-16
    )
  ),
  Maternal = paste0(
    "Maternal, P = ",
    format.pval(
      p_maternal,
      digits = 2,
      eps = 1e-16
    )
  )
)

## plot
p <- ggplot(
  df,
  aes(
    x = celltype_shortname,
    y = mean_expression,
    fill = celltype_shortname
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.5
  ) +
  facet_wrap(
    ~ origin,
    scales = "free_x",
    labeller = labeller(
      origin = origin_labels
    )
  ) +
  labs(
    x = NULL,
    y = "Mean log1p expression",
    title = gene
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.7
    ),
    
    # Add border around facet label
    strip.background = element_rect(
      colour = "black",
      fill = "white",
      linewidth = 0.7
    ),
    
    strip.text = element_text(
      face = "bold"
    )
  )



ggsave(paste0("results/snPlacenta/RNAexpression/",
              gene,
              "_sample_celltype.pdf"
),
       p,
       width = 14,
       height = 10
)