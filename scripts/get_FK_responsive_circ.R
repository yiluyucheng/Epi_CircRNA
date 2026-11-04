require(data.table)
require(ggplot2)
library(ggrepel)
require(freeVenn)

setwd('D:/Research/CircRNA/Alice/Riboseq/outdir/circRNA')

rdat <- fread('RPF_BSJ.xls', sep='\t')

libs <- setNames(c(442880564, 428168254), c('FK', 'nonFK'))


read_bsj <- function(infile, targets=NULL){
    dat <- fread(infile, data.table=F)
    dat <- dat[order(dat$'#junction_reads', decreasing=T), -c(2,3,4, 6, ncol(dat))]
    dat <- dat[dat$'#junction_reads' >= 3, ]
    dat$junction <- dat$'#junction_reads'
    
    if(!is.null(targets)){
        dat <- dat[dat$circRNA_ID %in% targets, ]
    }
    dat
}
dtreat <- read_bsj('FK_merged.ciri', rdat$circRNA_ID)
dtreat$CPM <- dtreat$junction * 1e6 /libs['FK']
dctrl <- read_bsj('noFK_merged.ciri', rdat$circRNA_ID)
dctrl$CPM <- dctrl$junction * 1e6 /libs['nonFK']




up <- fread('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure2/FK228_RNaseRvsDMSO_RNaseR_volcano.xls')
fk_up <- up[logFC >1 & FDR < 0.05,gene_id]
freeVenn(list(HDACi_RPF=dtreat$circRNA_ID, CTRL_RPF=dctrl$circRNA_ID, HDACi_UP=fk_up), radii=0.8, linewidth=1.2, alpha=0, fontface='bold') +
    scale_color_manual(values=c('gray','#fb6f92', '#c44900'))
ggsave('venn_BSJ_translated.pdf', h=3, w=3)
    

c_ctrl <- dctrl[grep('CIZ1', dctrl$gene_id), c('junction', 'CPM')]
c_treat <- dctrl[grep('CIZ1', dtreat$gene_id), c('junction', 'CPM')]

pdat <- data.frame(rbind(c_ctrl, c_treat))  
pdat$Group <- c('CTRL', 'HDACi')  


ggplot(df, aes(x = Group, y = CPM, fill = Group)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = junction), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("CTRL" = "gray", "HDCi" = "#fb6f92")) +
  labs(x = "", y = "CPM", title = "circCIZ1") +
  theme_classic() +
  scale_y_continuous(limits = c(0, max(df$CPM) * 1.15), expand = c(0, 0))+
  theme(legend.position = "none", 
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"))

ggsave('Bar_CIZ1_RPF.pdf', h=2.5, w=2)
  
