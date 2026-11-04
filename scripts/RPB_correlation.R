require(data.table)
library(readxl)
require(ggplot2)
library(ggrepel)
require(stringr)
library(ggrastr)
library(aplot)


######## load circRNAs

outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure4'

setwd(outdir)


dat <- fread('D:/Research/CircRNA/Alice/round2/outdir/cpm_hg38_total.txt', data.table=F)
rownames(dat) <- dat[, 'genes']
dat <- dat[, -1]
dat <- dat[, !grepl('METTL3', colnames(dat))]
colnames(dat) <- sub('WT_', '', colnames(dat))
colnames(dat) <- sub('FK_', 'HDACi_', colnames(dat))
colnames(dat) <- sub('DMSO', 'Control', colnames(dat))

rbp <- read_excel('D:/Research/CircRNA/Alice/GeneExpression/indir/Census_of_human_RNA-binding_proteins.xls', sheet = 'RBP table')
t_genes <- rbp$'gene name'
dat <- dat[rownames(dat) %in% t_genes, ]

library(pheatmap)

ann_col <- data.frame(Group=sub('_B[1-9]$', '', colnames(dat)), row.names=colnames(dat))

dat <- dat[, c('Control_B1', 'Control_B2', 'DAC_B1', 'DAC_B2', 'HDACi_B1', 'HDACi_B2', 'HDACi_DAC_B1', 'HDACi_DAC_B2')]
pheatmap(dat, cluster_cols=F, show_rownames =F, scale='row', color=colorRampPalette(c("blue", "white", "red"))(100), border_color = FALSE, annotation_col=ann_col, fontsize_row=8, fontsize_col=8)


infile <- ''

compare <- 'WT_FKvsWT_DMSO'
infile <- paste0("D:/Research/CircRNA/Alice/round2/outdir/DE_genes/", compare, "_volcano.xls")
fk <- fread("D:/Research/CircRNA/Alice/round2/outdir/DE_genes/WT_FKvsWT_DMSO_volcano.xls")
dac <- fread("D:/Research/CircRNA/Alice/round2/outdir/DE_genes/WT_DACvsWT_DMSO_volcano.xls")
fk2 <- fread("D:/Research/CircRNA/Alice/round2/outdir/DE_genes/WT_FK_DACvsWT_FK_volcano.xls")
dac2 <- fread("D:/Research/CircRNA/Alice/round2/outdir/DE_genes/WT_FK_DACvsWT_DAC_volcano.xls")

n_gene <- intersect(t_genes, setdiff(intersect(fk[FDR < 0.05 & logFC >1, genes], fk2[FDR < 0.05 & logFC >1, genes]), dac[FDR < 0.05 & logFC >1, genes]))
pheatmap(dat[n_gene, ], cluster_cols=F, scale='row', color=colorRampPalette(c("blue", "white", "red"))(100), border_color = FALSE, annotation_col=ann_col, fontsize_row=8, fontsize_col=8)
