library(data.table)
library(dplyr)
library(ggplot2)

#Purpose: why eS appeared to have the highest COL27A1 expression in your original dot plot but ranked lower in the pseudobulk boxplot.
# -> unequal cell contributions across samples,

path <- "results/snPlacenta/RNAexpression/"
gene <- "COL27A1"

# Original expression
old <- fread(
  paste0(path, gene, "_sample_celltype.tsv")
)

# New normalized expression
new <- fread(
  paste0(path, gene, "_expression_pseudobulk.tsv")
)

compare <- old %>%
  filter(origin == "Maternal") %>%
  select(
    sample_id,
    origin,
    celltype_shortname,
    old_n_cells = n_cells,
    old_expression = mean_expression
  ) %>%
  inner_join(
    new %>%
      filter(origin == "Maternal") %>%
      select(
        sample_id,
        origin,
        celltype_shortname,
        celltype_fullname,
        n_cells,
        gene_counts,
        total_counts,
        CP10K,
        log1p_CP10K,
        mean_cell_expression,
        pct_expressing
      ),
    by = c(
      "sample_id",
      "origin",
      "celltype_shortname"
    )
  ) %>%
  mutate(
    library_size_per_cell = total_counts / n_cells,
    gene_counts_per_cell = gene_counts / n_cells
  )


comparison_summary <- compare %>%
  group_by(celltype_shortname) %>%
  summarise(
    n_samples = n_distinct(sample_id),
    total_cells = sum(n_cells),
    
    # Original expression
    old_pooled_mean = weighted.mean(
      old_expression, old_n_cells
    ),
    old_sample_mean = mean(old_expression),
    old_sample_median = median(old_expression),
    
    # Library-size-normalized single-cell expression
    normalized_pooled_mean = weighted.mean(
      mean_cell_expression, n_cells
    ),
    normalized_sample_mean = mean(
      mean_cell_expression
    ),
    
    # Pseudobulk expression
    pseudobulk_mean = mean(log1p_CP10K),
    pseudobulk_median = median(log1p_CP10K),
    
    # Library size
    median_library_size = median(
      library_size_per_cell
    ),
    
    pct_expressing = weighted.mean(
      pct_expressing, n_cells
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    rank_old = min_rank(desc(old_pooled_mean)),
    rank_normalized = min_rank(
      desc(normalized_pooled_mean)
    ),
    rank_sample = min_rank(
      desc(normalized_sample_mean)
    ),
    rank_pseudobulk = min_rank(
      desc(pseudobulk_median)
    )
  ) %>%
  arrange(rank_old)

print(comparison_summary, n = Inf, width = Inf)
comparison_summary %>%
  filter(celltype_shortname == "eS") %>%
  print(width = Inf)


#why eS appeared to have the highest COL27A1 expression in your original dot plot but ranked lower in the pseudobulk boxplot.
# -> unequal cell contributions across samples,

es <- compare %>%
  filter(celltype_shortname == "eS") %>%
  mutate(
    cell_fraction = n_cells / sum(n_cells),
    expression_contribution =
      n_cells * mean_cell_expression /
      sum(n_cells * mean_cell_expression)
  ) %>%
  arrange(desc(n_cells))

es %>%
  select(
    sample_id,
    n_cells,
    mean_cell_expression,
    log1p_CP10K,
    pct_expressing,
    cell_fraction,
    expression_contribution
  ) 
#The high pooled expression of COL27A1 in eS cells is predominantly driven by a single sample, ZY001.
# sample_id n_cells mean_cell_expression log1p_CP10K pct_expressing cell_fraction expression_contribution
# <char>   <int>                <num>       <num>          <num>         <num>                   <num>
#   1:     ZY001    2836           1.93123506  2.28960059      86.001410   0.715078164            0.9426080971
# 2:     ZY002     338           0.17905138  0.32334620      14.792899   0.085224407            0.0104155971
# 3:     ZY005     263           0.30599164  0.46410298      28.136882   0.066313666            0.0138501701
# 4:     ZY009     226           0.22258153  0.47296559      13.716814   0.056984367            0.0086573975
# 5:     ZY016      72           1.49337058  1.82837425      86.111111   0.018154312            0.0185050341
# 6:     ZY012      57           0.11101149  0.19666695      10.526316   0.014372163            0.0010890118
# 7:     ZY004      49           0.20115467  0.46699339      12.244898   0.012355018            0.0016963521
# 8:     ZY003      38           0.23854279  0.51056502      15.789474   0.009581442            0.0015600542
# 9:     ZY013      31           0.03744532  0.07922362       3.225806   0.007816440            0.0001997786
# 10:     ZY021      31           0.22504526  0.38599909      16.129032   0.007816440            0.0012006637
# 11:     ZY011      25           0.05063083  0.11276875       4.000000   0.006303580            0.0002178436