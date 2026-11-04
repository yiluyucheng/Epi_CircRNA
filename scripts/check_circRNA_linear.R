require(data.table)
library(readxl)
require(ggplot2)
library(ggrepel)
require(stringr)
library(ggrastr)
library(aplot)


######## load circRNAs

outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/'
indir <- outdir

setwd(outdir)

linear_circ <- function(group_a, group_b, t_genes=NULL){
    circ <- fread(paste0(indir, 'gene_level/',  group_a, '_RNaseRvs', group_b, '_RNaseR_volcano.xls'))
    #circ <- data.frame(circ[FDR < 0.05 & logFC>1, c('gene_name', 'FDR', 'logFC')])
    circ <- data.frame(circ[, c('gene_name', 'FDR', 'logFC')])
    colnames(circ) <- c('genes', 'c_FDR', 'c_logFC')

    ######## load linear #############
    dat <- fread(paste0(indir, 'linear_gene/', group_a, 'vs', group_b, '_volcano.xls'))
    #dat <- dat[genes %in% circ$gene_name, c('genes', 'FDR', 'logFC')]
    #dat[genes %in% circ$gene_id]


    ndat <- data.frame(merge(dat[, c('genes', 'FDR', 'logFC')], circ, by='genes'))
    ndat$color <- 'Non-Sig BSJ'
    ndat[ndat$c_FDR < 0.05 & ndat$c_logFC > 1, 'color'] <- 'Up BSJ'
    ndat[ndat$c_FDR < 0.05 & ndat$c_logFC < -1, 'color'] <- 'Down BSJ'
    ndat$shape <- 'Non-Sig Gene'
    ndat[ndat$FDR < 0.05 & ndat$logFC > 1, 'shape'] <- 'Up Gene'
    ndat[ndat$FDR < 0.05 & ndat$logFC < -1, 'shape'] <- 'Down Gene'
    ndat$size <- 0.8
    ndat[ndat$color %in% 'gray' & ndat$shape==3, 'size'] <- 0.5
    ndat$alpha <- 0.7
    ndat$alpha[ndat$size == 0.5]  <- 0.2
    ndat$color <- factor(ndat$color, levels=c('Non-Sig BSJ', 'Down BSJ', 'Up BSJ'))
    ndat <- ndat[order(ndat$color), ]
    
    print(table(ndat[ndat$color %in% 'Up BSJ', 'shape']))

    ndat$label <- ''
    if(!is.null(t_genes)){
        ndat$label[ndat$genes %in% t_genes] <- ndat$genes[ndat$genes %in% t_genes]
    }

    p1 <- ggplot(ndat, aes(logFC, c_logFC, shape=shape, color=color, label=label)) + 
        rasterise(geom_point(size=ndat$size, alpha=ndat$alpha), dpi=300) +
        geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=2, color='black')+
        geom_vline(xintercept=c(-1, 1), linetype="dashed") +
        geom_hline(yintercept=c(-1, 1), linetype="dashed") +
        scale_color_manual(values=c('gray', '#7161ef', '#e01e37'))+
        scale_shape_manual(values=c(0, 3, 1))+
        labs(x='LogFC of gene expression', y='LogFC of circRNA expression')+
        theme_classic()+
        xlim(c(-10, 16))+
        ylim(c(-10, 13))+
        theme(axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    p2 <- ggplot(ndat[ndat$color %in% 'Up BSJ', ], aes(logFC)) + 
        geom_density(fill='#e01e37', alpha=.6) + 
        ylim(c(0, 0.5))+
        ggtree::theme_dendrogram()    
     
    ap <- p1 %>% 
        insert_top(p2, height=.3) 
    print(ap)
    ggsave(paste0('linear_circ', group_a, 'vs', group_b, '.png'), h=4, w=5)    
    ggsave(paste0('linear_circ_', group_a, 'vs', group_b, '.pdf'), h=4, w=5)    

}
linear_circ('WT_FK_DAC', 'WT_DMSO', c('FMN1', 'MEG8', 'NME7'))

linear_circ('WT_DAC', 'WT_DMSO', c('MEG8', 'CNBD1', 'SACS-AS1'))

