require(data.table)
library(readxl)
require(ggplot2)
library(ggrepel)
require(stringr)
library(ggrastr)


######## load circRNAs

outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 2/'
indir <- outdir

setwd(outdir)
circ <- fread(paste0(indir, 'gene_level/', 'FK228_RNaseRvsDMSO_RNaseR_volcano.xls'))
#circ <- data.frame(circ[FDR < 0.05 & logFC>1, c('gene_name', 'FDR', 'logFC')])
circ <- data.frame(circ[, c('gene_name', 'FDR', 'logFC', 'logCPM')])
colnames(circ) <- c('genes', 'c_FDR', 'c_logFC', 'c_logCPM')

######## load linear #############
dat <- fread(paste0(indir, 'linear_gene/', 'FK228vsDMSO_volcano.xls'))
#dat <- dat[genes %in% circ$gene_name, c('genes', 'FDR', 'logFC')]
#dat[genes %in% circ$gene_id]

volcano_plot <- function(res, title_, t_genes=NULL){
    res$label <- ''
    #label_it <- 1:10
    #res$label[label_it] <- res$Geneid[label_it]
    #res$label[label_it] <- res$genes[label_it]
    if(!is.null(t_genes)){
        res$label <- ''
        res$label[res$genes %in% t_genes] <- res$genes[res$genes %in% t_genes]
    }else{
        res$label <- res$genes
    }
    res$color <- 'gray'
    res$color[res$FDR < 0.05 & res$logFC > 1] <- '#fe7f2d'
    res$color[res$FDR < 0.05 & res$logFC < -1] <- '#3a6ea5'
    mtitle <- sub('_(up|down)regulated', '', "FK228vsDMSO_downregulated")

    ggplot(res, aes(logFC, -log10(res$FDR), label=label)) + 
        geom_point(pch=20,size=1, color = res$color) +
        #geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=2, segment.size=0.2)+
        #theme(legend.position = "none") +
        ylab(paste0("-log10(FDR)")) +
        xlim(c(-8, 14))+
        labs(title = gsub('vs', ' vs. ', mtitle),
            subtitle=paste0('Down: ', sum(res$color %in% '#3a6ea5'), '; Up: ', sum(res$color %in% '#fe7f2d'), '; Non-Sig: ', sum(res$color %in% 'gray'))) +        
        geom_vline(xintercept=c(-1,1), linetype="dashed") +
        geom_hline(yintercept=c(-log10(0.05)), linetype="dashed") +
        theme_classic() +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    #ggsave(paste0(title_, '_volcano.png'), h=3.5, w=3.5)
    #ggsave(paste0(title_, '_volcano.pdf'), h=3.5, w=3.5)
}

#volcano_plot(dat[genes %in% circ[logCPM > median, genes], ], "FK228vsDMSO_upregulated")
volcano_plot(dat[genes %in% circ[logCPM > quantile(circ$logCPM)[4], gene_name], ], "FK228vsDMSO_upregulated")


volcano_plot(dat, "FK228vsDMSO_upregulated")

sdat <- dat[genes %in% circ[circ$c_logCPM > quantile(circ$c_logCPM)[2], 'genes'], ]

ndat <- merge(dat, circ, by='genes')

ggplot(ndat[ndat$c_logCPM < -5, ], aes(logFC, c_logCPM)) + 
    geom_point(pch=20,size=1) +
    theme_classic()
    
    


volcano_CPM_plot <- function(infile, ylims=c(-10, 14)){
    res <- fread(infile)
    title_ <- sub('_volcano.xls', '', basename(infile))
    res$label <- ''
    label_it <- 1:5
    #res$label[label_it] <- res$Geneid[label_it]
    res$label[label_it] <- sub('_.*', '', res$gene_name[label_it])
    res$color <- 'gray'
    res$color[res$FDR < 0.05 & res$logFC > 1] <- '#e01e37'
    res$color[res$FDR < 0.05 & res$logFC < -1] <- '#7161ef'

    ggplot(res, aes(logCPM, logFC, label=label)) + 
        rasterise(geom_point(pch=20,size=0.2, color = res$color), dpi=300) +
        geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=3)+
        #theme(legend.position = "none") +
        #ylab(paste0("logCPM")) +
        ylim(ylims)+
        labs(title = str_wrap(gsub('vs', ' vs. ', title_), 2),
        #labs(title = gsub('vs', ' vs. ', title_),
            subtitle=paste0('Down: ', sum(res$color %in% '#7161ef'), '; Up: ', sum(res$color %in% '#e01e37'))) +        
        geom_hline(yintercept=c(-1,1), linetype="dashed") +
        #geom_hline(yintercept=c(-log10(0.05)), linetype="dashed") +
        theme_classic() +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    ggsave(gsub('.xls', '.png', infile), h=3.8, w=3.5)
    ggsave(gsub('.xls', '.pdf', infile), h=3.8, w=3.5)
}

volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/gene_level/WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls')  
#volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls')    
  
volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/gene_level/WT_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls')    
volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure2/gene_level/FK228_RNaseRvsDMSO_RNaseR_volcano.xls', ylims=c(-10, 10))    
volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 2/BSJ_level/FK228_RNaseRvsDMSO_RNaseR_volcano.xls', ylims=c(-10, 10))    
volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 2/BSJ_level/FK228vsDMSO_volcano.xls', ylims=c(-10, 10)) 

volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 3/BSJ_level/WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls', ylims=c(-10, 10))    
   


volcano_CPM_plot('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 2/gene_level/FK228vsDMSO_volcano.xls', ylims=c(-10, 10))    
