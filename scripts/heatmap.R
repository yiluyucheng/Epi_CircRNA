
require(data.table)
require(ggplot2)
library(tidyr)
library(dplyr)
library(ggpubr)
library(GSVA) ## need R >= 4.3.2

#### KOBAYASHI_RESPONSE_TO_ROMIDEPSIN.v2025.1.Hs.tsv
#indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure2/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure2/'
indir <- outdir

setwd(outdir)

fk228 <- c('DENND3', 'MERTK', 'KLHL7', 'DNAJC27', 'SYT11', 'LPIN1', 'GTF2B', 'MICA', 'CXCL8', 
    'FABP6', 'ARL4D', 'NGFR', 'EFNB2', 'FOS', 'PMEL', 'TNFAIP6', 'RB1CC1', 'RAB3IP', 'ELOVL4')

########################### METTL3 project #############
cpm <- fread(paste0(indir, 'cpm_hg19.txt'), data.table=F)
cpm <- data.frame(cpm[, -1], row.names=cpm[, 1])

library(pheatmap)
##### heatmaps for ISG38 genes
idat <- cpm[rownames(cpm) %in% fk228, !grepl('RNaseR', colnames(cpm))]
ann_col <- data.frame(Group=sub('_rep[1-9]$', '', colnames(idat)), row.names=colnames(idat))

pdf('heatmap_ROMIDEPSIN_responsive.pdf', height=3, width=3.5)
pheatmap(idat, cluster_cols=F, scale='row', color=colorRampPalette(c("blue", "white", "red"))(100), border_color = FALSE, annotation_col=ann_col, fontsize_row=8, fontsize_col=8)
dev.off()

