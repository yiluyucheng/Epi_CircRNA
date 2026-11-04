require(data.table)
require(freeVenn)

outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/gene_level/'
#outdir <- 'D:/Research/CircRNA/Alice/round2/outdir/CIRIquant/gene_level/'
indir <- outdir

setwd(outdir)

ddac <- fread('WT_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls')
dboth <- fread('WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls')
#dfk <- fread('WT_FK_RNaseRvsWT_DMSO_RNaseR_volcano.xls')
dfk <- fread(paste0(sub('Figure3', 'Figure2', indir), 'FK228_RNaseRvsDMSO_RNaseR_volcano.xls'))

dlist <- list(
    HDACi=dfk[FDR < 0.05 & logFC > 1, gene_name],
    DAC=ddac[FDR < 0.05 & logFC > 1, gene_name],
    HDACi_DAC=dboth[FDR < 0.05 & logFC > 1, gene_name]
)

freeVenn(dlist)

freeVenn(dlist, weighted=T, linewidth=1.2, alpha=0.2, fontface='bold') +
    #xlim(c(-1.5, 2.5))+
    scale_color_manual(values=c('#9b5de5', '#00f5d4', '#f15bb5'))+
    scale_fill_manual(values=c('#9b5de5', '#00f5d4', '#f15bb5'))
    
ggsave('gene_level_bsj_intersection.pdf', h=4, w=4)    