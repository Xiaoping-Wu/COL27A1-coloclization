#!/usr/bin/env Rscript

library(optparse)
library(data.table)
library(dplyr)
library(ggplot2)


# =========================================================
# ARGUMENTS
# =========================================================

# parsed_opts <- list(
#   
#   make_option(
#     "--expr_summary",
#     action = "store",
#     default = NA,
#     type = "character"
#   ),
#   
#   make_option(
#     "--gene_name",
#     action = "store",
#     default = NA,
#     type = "character"
#   ),
#   
#   make_option(
#     "--expr_plot",
#     action = "store",
#     default = NA,
#     type = "character"
#   )
# )
# 
# 
# if (interactive()) {
  
  opt <- list(
    expr_summary =
      "results/snPlacenta/RNAexpression/COL27A1_expression_normalization.tsv",
    
    gene_name = "COL27A1",
    
    expr_plot =
      "results/snPlacenta/RNAexpression/"
  )
#   
# } else {
#   
#   opt <- parse_args(
#     OptionParser(
#       option_list = parsed_opts
#     )
#   )
# }


# =========================================================
# INPUT
# =========================================================

expr <- fread(
  opt$expr_summary
)


# =========================================================
# CHECK REQUIRED COLUMNS
# =========================================================

required_columns <- c(
  "sample_id",
  "origin",
  "celltype_shortname",
  "gene",
  "n_cells",
  "log1p_CP10K"
)


missing_columns <- setdiff(
  required_columns,
  colnames(expr)
)


if (length(missing_columns) > 0) {
  
  stop(
    paste(
      "Missing required columns:",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  )
}


# =========================================================
# FILTER SELECTED GENE
# =========================================================

d <- expr %>%
  
  filter(
    
    gene == opt$gene_name,
    
    origin %in% c(
      "Maternal",
      "Fetal"
    ),
    
    n_cells >= 20,
    
    is.finite(
      log1p_CP10K
    )
  )


# =========================================================
# NO DATA
# =========================================================

if (nrow(d) == 0) {
  
  message(
    "No data for ",
    opt$gene_name
  )
  
  
  p_origin <- ggplot() +
    
    annotate(
      "text",
      x = 0,
      y = 0,
      label = paste0(
        "No data available for ",
        opt$gene_name
      ),
      size = 5
    ) +
    
    xlim(
      -1,
      1
    ) +
    
    ylim(
      -1,
      1
    ) +
    
    theme_void()
  
  
} else {
  
  
  # =======================================================
  # NUMBER OF INDEPENDENT SAMPLES
  # =======================================================
  
  sample_counts <- d %>%
    
    group_by(
      origin,
      celltype_shortname
    ) %>%
    
    summarise(
      
      n_samples = n_distinct(
        sample_id
      ),
      
      .groups = "drop"
    )
  
  
  # =======================================================
  # REQUIRE >= 2 INDEPENDENT SAMPLES
  # =======================================================
  
  d <- d %>%
    
    inner_join(
      
      sample_counts %>%
        filter(
          n_samples >= 2
        ),
      
      by = c(
        "origin",
        "celltype_shortname"
      )
    )
  
  
  # =======================================================
  # CHECK AGAIN AFTER SAMPLE FILTERING
  # =======================================================
  
  if (nrow(d) == 0) {
    
    message(
      "No cell types with >= 2 samples for ",
      opt$gene_name
    )
    
    
    p_origin <- ggplot() +
      
      annotate(
        "text",
        x = 0,
        y = 0,
        label = paste0(
          "No cell types with >= 2 samples\nfor ",
          opt$gene_name
        ),
        size = 5
      ) +
      
      xlim(
        -1,
        1
      ) +
      
      ylim(
        -1,
        1
      ) +
      
      theme_void()
    
    
    
  } else {
    
    
    # =====================================================
    # CELL-TYPE ORDER
    # =====================================================
    
    celltype_order <- sort(
      unique(
        d$celltype_shortname
      )
    )
    
    
    d$celltype_shortname <- factor(
      d$celltype_shortname,
      levels = celltype_order
    )
    
    
    # =====================================================
    # ORIGIN ORDER
    # =====================================================
    
    d$origin <- factor(
      d$origin,
      levels = c(
        "Maternal",
        "Fetal"
      )
    )
    
    
    # =====================================================
    # BOXPLOT
    # =====================================================
    
    p_origin <- ggplot(
      
      d,
      
      aes(
        x = celltype_shortname,
        y = log1p_CP10K,
        fill = celltype_shortname
      )
      
    ) +
      
      geom_boxplot(
        outlier.shape = NA,
        width = 0.6,
        linewidth = 0.4
      ) +
      
      geom_jitter(
        width = 0.12,
        height = 0,
        size = 1.5,
        alpha = 0.7
      ) +
      
      facet_wrap(
        ~ origin,
        scales = "free_x"
      ) +
      
      labs(
        
        x = "Cell type",
        
        y = "log(1 + pseudobulk CP10K)",
        
        title = opt$gene_name,
        
        subtitle =
          "Each point represents one sample x cell-type pseudobulk"
      ) +
      
      theme_bw(
        base_size = 11
      ) +
      
      theme(
        
        strip.background =
          element_rect(
            fill = "grey95"
          ),
        
        strip.text =
          element_text(
            face = "bold"
          ),
        
        axis.text.x =
          element_text(
            angle = 45,
            hjust = 1,
            vjust = 1
          ),
        
        panel.grid.major =
          element_line(
            linewidth = 0.25
          ),
        
        panel.grid.minor =
          element_blank()
      )
    
    
    
  }
}

# =====================================================
# SAVE
# =====================================================

ggsave(
  
  filename = paste0(
    opt$expr_plot,
    opt$gene_name,
    "_expression_by_origin.pdf"
  ),
  
  plot = p_origin,
  
  width = 14,
  
  height = 8
)


message(
  "Saved plot for ",
  opt$gene_name
)

# =====================================================
# BOXPLOT 2: IGNORE ORIGIN
# =====================================================
#
# Maternal and fetal samples are now combined.
#
# Before plotting, require >= 2 independent samples
# for each cell type across all origins.
#

d_all <- expr %>%
  filter(
    gene == opt$gene_name,
    n_cells >= 20,
    is.finite(log1p_CP10K)
  ) %>%
  group_by(
    celltype_shortname
  ) %>%
  mutate(
    n_samples_all = n_distinct(
      sample_id
    )
  ) %>%
  ungroup() %>%
  filter(
    n_samples_all >= 2
  )


if (nrow(d_all) == 0) {
  
  message(
    "No cell types with >= 2 samples across all origins for ",
    opt$gene_name
  )
  
  p_all <- ggplot() +
    
    annotate(
      "text",
      x = 0,
      y = 0,
      label = paste0(
        "No cell types with >= 2 samples\nfor ",
        opt$gene_name
      ),
      size = 5
    ) +
    
    xlim(
      -1,
      1
    ) +
    
    ylim(
      -1,
      1
    ) +
    
    theme_void()
  
  
} else {
  
  # Re-create factor levels based on retained cell types
  celltype_order_all <- sort(
    unique(
      as.character(
        d_all$celltype_shortname
      )
    )
  )
  
  d_all$celltype_shortname <- factor(
    d_all$celltype_shortname,
    levels = celltype_order_all
  )
  
  
  p_all <- ggplot(
    d_all,
    aes(
      x = celltype_shortname,
      y = log1p_CP10K,
      fill = celltype_shortname
    )
  ) +
    
    geom_boxplot(
      outlier.shape = NA,
      width = 0.6,
      linewidth = 0.4
    ) +
    
    geom_jitter(
      width = 0.12,
      height = 0,
      size = 1.5,
      alpha = 0.7
    ) +
    
    labs(
      x = "Cell type",
      y = "log(1 + pseudobulk CP10K)",
      title = opt$gene_name,
      subtitle =
        "Maternal and fetal samples combined; each point = one sample x cell-type pseudobulk"
    ) +
    
    theme_bw(
      base_size = 11
    ) +
    
    theme(
      
      axis.text.x =
        element_text(
          angle = 45,
          hjust = 1,
          vjust = 1
        ),
      
      panel.grid.major =
        element_line(
          linewidth = 0.25
        ),
      
      panel.grid.minor =
        element_blank(),
      
      legend.position = "none"
    )
}


ggsave(
  
  filename = paste0(
    opt$expr_plot,
    opt$gene_name,
    "_expression.pdf"
  ),
  
  plot = p_all,
  
  width = 10,
  
  height = 8
)


message(
  "Saved plots for ",
  opt$gene_name
)