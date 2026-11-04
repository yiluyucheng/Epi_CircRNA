setwd('D:/Research/CircRNA/Alice/Riboseq/outdir')
# source('differential_analysis.R')
require(data.table)
library(edgeR)
require(ggplot2)
library(ggrepel)
require(stringr)
library(ggpubr)
library(dplyr)
library(tidyr)


round_1 <- TRUE
outdir <- 'D:/Research/CircRNA/Alice/Riboseq/outdir/efficiency'
#outdir <- 'D:/Research/METTL3_hg38/RNAseq/outdir_hg38/'

read_counts <- function(infile){
    dat <- fread(infile, drop=c('Chr', 'Start', 'End', 'Strand', 'Length'), data.table=F)
    colnames(dat) <- gsub('.sorted.rd.bam', '', basename(colnames(dat)))
    colnames(dat) <- gsub('-', '_', colnames(dat))
    dat <- dat[rowSums(dat[, -1]) >0, ]
    dat
}

rdat <- read_counts('D:/Research/CircRNA/Alice/Riboseq/outdir/RiboSeq_gene_count.txt')
if(round_1){
    tdat <- read_counts('D:/Research/CircRNA/Alice/GeneExpression/indir/gene_expression_stranded.txt')
    colnames(tdat) <- gsub('_rep', '_B', gsub('HCT116TGFP_', '', colnames(tdat)))
    colnames(tdat)[-1] <- paste0('WT_', sub('FK228_', 'FK_', colnames(tdat)[-1]))
}else{
    tdat <- read_counts('D:/Research/CircRNA/Alice/round2/outdir/gene_expression.txt')
}
tdat <- tdat[, !grepl('RNaseR', colnames(tdat))]
dat <- data.frame(merge(rdat, tdat, by='Geneid', all = TRUE))
#colnames(dat) <- gsub('FK_DAC', 'FK-DAC', colnames(dat))
dat[is.na(dat)] <- 0

y <- DGEList(counts=dat[, -1], genes=dat[, 1])
#y <- DGEList(counts=dat[, grep('HCT116.*PBS', colnames(dat))], genes=dat[, 1])
#### ISG analysis
d_cpm <- cpm(y)
rownames(d_cpm) <- y$genes$genes

######



KS_curve <- function(d_cpm, control_g, treat_g, c_color="gray", t_color="#fb6f92"){
    # control_g <- 'WT_DMSO'
    # treat_g <- 'WT_FK_DAC'
    ndat <- data.frame(d_cpm)
    ndat[, grep(paste0('(', control_g, '|', treat_g, ')(_RPF)?_B'), colnames(ndat))]
    ndat <- ndat[rowSums(ndat)> 3,]
    mdat <- list()
    mdat$Control <- log2((rowSums(ndat[, grep(paste0(control_g, '_RPF_B'), colnames(ndat))]) + 1) / (rowSums(ndat[, grep(paste0(control_g, '_B'), colnames(ndat))]) + 1))
    mdat$Treated <- log2((rowSums(ndat[, grep(paste0(treat_g, '_RPF_B'), colnames(ndat))]) + 1) / (rowSums(ndat[, grep(paste0(treat_g, '_B'), colnames(ndat))]) + 1))
    # mdat$Control <- log2((ndat[[paste0(control_g, '_RPF_B1')]] +1) / (ndat[[paste0(control_g, '_B1')]] +1))
    # mdat$Control <- c(mdat$Control, log2((ndat[[paste0(control_g, '_RPF_B2')]] +1) / (ndat[[paste0(control_g, '_B2')]] +1)))

    # mdat$Treated <- log2((ndat[[paste0(treat_g, '_RPF_B1')]] +1) / (ndat[[paste0(treat_g, '_B1')]] +1))
    # mdat$Treated <- c(mdat$Treated, log2((ndat[[paste0(treat_g, '_RPF_B2')]] +1) / (ndat[[paste0(treat_g, '_B2')]] +1)))
    ndat <- data.frame(mdat)
    ndat$gene <- rownames(ndat)
    

    plot_df <- ndat %>%
      select(gene, Control, Treated) %>%
      pivot_longer(
        cols = c(Control, Treated),
        names_to = "condition",
        values_to = "log2TE"
      ) 
    
    ks_res <- ks.test(ndat$Control, ndat$Treated, alternative = 'less')
    ks_label <- paste0(
      "KS test (one-sided, less):\nD = ", round(ks_res$statistic, 3), "\n",
      if (ks_res$p.value < 2.2e-16) "p < 2.2e-16"
      else if (ks_res$p.value >= 0.001) paste0("p = ", round(ks_res$p.value, 3))
      else paste0("p = ", formatC(ks_res$p.value, format = "e", digits = 2))
    )
    ggplot(plot_df, aes(x = log2TE, color = condition)) +
  stat_ecdf(linewidth = 1) +
  scale_color_manual(
    values = c("Control" = c_color, "Treated" = t_color),
    labels = c("Control" = control_g, "Treated" = treat_g)
  ) +
  annotate("text", x = -5, y = 1, label = ks_label,
           hjust = 0, vjust=1, size = 3, color = "black", fontface = "bold") +
  labs(x = expression(log[2]~TE),
       y = "Cumulative fraction",
       color = NULL) +
  xlim(c(-5, 2)) +
  theme_classic() +
  theme(legend.position = c(1, 0.02),legend.justification = c(1, 0), axis.title = element_text(face = "bold"),
      legend.text = element_text(size = 8),
      legend.key.size = unit(0.4, "cm"),
      legend.background = element_rect(fill = "transparent"),
      axis.text = element_text(face = "bold"))
   ggsave(paste0(treat_g, '_vs_', control_g, '_TE_curve.pdf'), h=3, w=3)

}

KS_curve(d_cpm, 'WT_DMSO', 'WT_FK', t_color='#fb6f92')

KS_curve(d_cpm, 'WT_DMSO', 'WT_FK_DAC', t_color='#ff0054')
KS_curve(d_cpm, 'WT_DMSO', 'WT_DAC', t_color='#ff5400')

