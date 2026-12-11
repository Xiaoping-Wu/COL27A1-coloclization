library(optparse)
library(dplyr)
library(ggplot2)
library(data.table)
library(survival)
library(mgcv)
library(pammtools)
library(bigsnpr)
library(broom)



parsed_opts <- list(
  make_option("--phe",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--cov",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--bed",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--pamm_effect",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--pamm_plot",
              action = "store",
              default = NA,
              type = 'character'),
  make_option("--pamm_plot_effect",
              action = "store",
              default = NA,
              type = 'character')
)

if (interactive()) {
  opt <- list(
    bed='results/Time_varying/rs72760655.bed',   
    phe='/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Mother_GAsurvival/phe.tsv',
    cov='/mnt/scratch/xiaoping/gestational_duration/results/release20250925_regenie_EUR_Mother_GAsurvival/cov.tsv',
    pamm_effect="results/Time_varying/rs72760655_pamm_effect.tsv",
    pamm_plot="results/Time_varying/rs72760655_pamm_plot.png",
    pamm_plot_effect="results/Time_varying/rs72760655_pamm_plot_effect.tsv"
  )
} else {
  opt <- parse_args(OptionParser(option_list = parsed_opts))
  
}

# Convert PLINK bed to bigSNP format
bkfn <- paste(opt$bed,".bk",sep="")
if (!file.exists(bkfn)){
  snp_readBed(opt$bed, backingfile = paste(opt$bed))
}

obj <- snp_attach(paste(opt$bed,".rds",sep=""))

G <- obj$genotypes
G_imp <- snp_fastImputeSimple(G,method = "mean0",ncores = 1)
G_imp <- as.data.frame(G_imp[,])

fam <- obj$fam %>%
  mutate(IID=sample.ID) %>%
  select(IID)

cov <- fread(opt$cov)
phe <-fread(opt$phe) %>%
  inner_join(cov,by=c("FID","IID"))


## flip 0 / 1 / 2 = number of ALT alleles (plink default) to 0 / 1 / 2 = number of minor alleles
alt_freq <- data.frame(
  ALT_FREQ = colMeans(G[, , drop = FALSE], na.rm = TRUE) / 2
)
minor_is_alt <- alt_freq <= 0.5
G_minor <- G_imp
G_minor[, !minor_is_alt] <- 2 - G_minor[, !minor_is_alt]


# map <- obj$map %>%
#   left_join(top_loci,by=c("marker.ID"="ID")) %>%
#   mutate(ID=marker.ID) %>%
#   select(ID,GENE,CHROM,GENPOS,allele1,allele2)

snp <- obj$map$marker.ID
colnames(G_minor) <- snp
df <- cbind(obj$fam,G_minor) %>%
  inner_join(phe,by=c("sample.ID"="IID"))

out = as.data.frame(matrix(NA,length(snp),5))
names(out) <- c("lin.beta", "lin.se", "lin.p", "pc.sm.edf", "pc.sm.p")
out <- cbind(obj$map,out)
#out$locus <- map$GENE
out_plots = vector("list", 1)

  
GTcat <- df[,c("sample.ID",snp)]
colnames(GTcat) <- c("IID","GT")
GTcat$GTcat <- factor(round(GTcat$GT))

dat <- df %>%
  inner_join(GTcat,by=c("sample.ID"="IID")) %>%
  filter(Time>170) %>%
  mutate(GAc = Time-170)

#create ped form for PAMs
ped = as_ped(dat, Surv(GAc, Event)~GT + GTcat+ KJONN + mor_age + mor_age2 + PARITET_5+batch+ PC1 + PC2 + PC3 + PC4 + PC5, id = "sample.ID", cut=c(0,seq(20, 137, by=7)))
nrow(ped)  
print("linear models...")
mod.lin = lm(Time ~ GT + KJONN + mor_age + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 + PC5,
             data=dat[dat$Event==1,])
mod.lin = tidy(mod.lin)
out[1,c("lin.beta", "lin.se", "lin.p")] = mod.lin[mod.lin$term=="GT", c("estimate", "std.error", "p.value")]

# run the PAM w/ linear interaction on GT dosage
print("PAM models...")
#a nonlinear baseline time effect: ti(tend, bs = "cr", k = 11) -> How does the event rate change over time for GT = 0?
#a Time-independent (average) genetic effect: GT -> Interpreted as a log rate ratio, averaged over time
#a nonlinear genotype × time interaction: ti(tend, by = GT, bs = "cr") -> The effect of genotype on the event rate changes nonlinearly over time. 
ped$batch <- factor(ped$batch)

mod.tv.pc.sm = bam(ped_status ~ ti(tend,bs='cr',k=11) + GT + ti(tend, by=GT,bs='cr') +
                     KJONN + mor_age + PARITET_5 + batch + PC1 + PC2 + PC3 + PC4 + PC5,
                   data=ped, offset=offset, family=poisson())
out.tmp = tidy(mod.tv.pc.sm)
out[1,c("pc.sm.edf", "pc.sm.p")] = out.tmp[out.tmp$term=="ti(tend):GT",c("edf", "p.value")]

# create & store the predictions and CIs
print("predicting...")
plottitle = sprintf("%s\tp=%0.2g", out[1,"marker.ID"], out[1,"pc.sm.p"])
pred_df = make_newdata(ped, tend=unique(tend), GT=0:2) %>%
  add_term(mod.tv.pc.sm, term="GT", se_mult=1.96) %>%
  mutate(tmid = 0.5*tstart+0.5*tend, locus=plottitle)
#out_plots[[1]] = pred_df[,c("tmid", "locus", "GT", "fit", "ci_lower", "ci_upper")]
out_plots = pred_df[,c("tmid", "locus", "GT", "fit", "ci_lower", "ci_upper")]

write.table(out, opt$pamm_effect, sep="\t", quote=F, row.names = F)

#out_plots = bind_rows(out_plots)
write.table(out_plots, opt$pamm_plot_effect, sep="\t", quote=F, row.names = F,col.names=T)

plottitle = sprintf("%s\np=%0.2g", out[1,"marker.ID"], out[1,"pc.sm.p"])

old_plot = out_plots %>%
  ggplot(aes(x=(tmid+170)/7, y=fit, col=factor(GT), fill=factor(GT))) +
  geom_vline(xintercept = 37, col="grey80") +
  geom_line(lwd=0.6) +
  scale_color_manual(values=c("#A6D96A", "#FD8D3C", "#D7191C"), name="minor allele count") +
  scale_fill_manual(values=c("#A6D96A", "#FD8D3C", "#D7191C"), name="minor allele count") +
  scale_x_continuous(breaks=seq(23, 43, by=2)) +
  theme_bw() + xlab("gestational age, weeks") + ylab("log hazard ratio") +
  scale_y_continuous(expand = expansion(mult=0.3)) +
  theme(legend.position="bottom", legend.direction="horizontal",
        legend.title = element_text(
          size = 9,
          margin = margin(r = 10)
        ),
        legend.text = element_text(size = 9),
        legend.key.width = unit(0.6, "cm"),
        legend.key.height = unit(0.4, "cm"),
        strip.background = element_rect(fill="#E7E8D3"),
        axis.title = element_text(size = 5))

# hax for setting tiny bit tighter y axes
new_plot = old_plot +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper),alpha=0.05,lwd=0.2,lty="dashed") +
  annotate(
    "text",
    label = plottitle,
    x = Inf, y = Inf,
    hjust = 1.1, vjust = 1.5,
    size = 2
  )
old_plot_data = ggplot_build(old_plot)
new_plot_data = ggplot_build(new_plot)
new_plot_data$layout$panel_params = old_plot_data$layout$panel_params

plot(ggplot_gtable(new_plot_data))
ggsave(opt$pamm_plot, plot=ggplot_gtable(new_plot_data), width=4, height=4, units="in")