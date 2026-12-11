library(ggplot2)
library(data.table)
library(dplyr)

df <- fread('results/Time_varying/rs72760655_pamm_plot_effect.tsv',sep="\t", skip = 1, header = FALSE)
colnames(df) <- c("tmid","SNP","locus","GT","fit","ci_lower","ci_upper")
out_plot <- "results/plots/rs72760655_pamm_plot.png"


pvalue <- "P=3.96e-4"

old_plot <- df %>%
  ggplot(aes(x=(tmid+170)/7, y=fit, col=factor(GT), fill=factor(GT))) +
  geom_vline(xintercept = 37, col="grey80") +
  geom_line(lwd=0.6) +
  scale_color_manual(values=c("#808080", "#9475B5", "#E69F00"), name="minor allele count") +
  scale_fill_manual(values=c("#808080", "#9475B5", "#E69F00"), name="minor allele count") +
  scale_x_continuous(breaks=seq(23, 43, by=2)) +
  theme_classic() + xlab("gestational age, weeks") + ylab("log hazard ratio") +
  scale_y_continuous(expand = expansion(mult=0.3)) +
  theme(panel.grid = element_blank(),
        legend.position="bottom", legend.direction="horizontal",
        legend.title = element_text(
          size = 8,
          margin = margin(r = 10)
        ),
        legend.text = element_text(size = 8),
        legend.key.width = unit(0.6, "cm"),
        legend.key.height = unit(0.4, "cm"),
        strip.background = element_rect(fill="#E7E8D3"),
        axis.title = element_text(size = 8))

# hax for setting tiny bit tighter y axes
new_plot <- old_plot +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),alpha=0.05,lwd=0.2,lty="dashed") +
  annotate(
    "text",
    label = pvalue,
    x = Inf, y = Inf,
    hjust = 1.1, vjust = 1.5,
    size = 2
  )
old_plot_data = ggplot_build(old_plot)
new_plot_data = ggplot_build(new_plot)
new_plot_data$layout$panel_params = old_plot_data$layout$panel_params

plot(ggplot_gtable(new_plot_data))
ggsave(out_plot, plot=ggplot_gtable(new_plot_data), width=4, height=4, units="in")