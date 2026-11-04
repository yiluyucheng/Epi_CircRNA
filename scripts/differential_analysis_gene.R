
# source('differential_analysis.R')
require(data.table)
library(edgeR)
require(ggplot2)
library(ggrepel)
require(dplyr)
require(stringr)
library(ggpubr)
library(ggrastr)

#library(tidyverse)

indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure3/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 3/linear_gene/'


dat <- fread(paste0(indir, 'gene_expression.txt'), drop=c('Chr', 'Start', 'End', 'Strand', 'Length'), data.table=F)
colnames(dat) <- gsub('.sorted.rd.bam', '', basename(colnames(dat)))
colnames(dat) <- gsub('-', '_', colnames(dat))
rownames(dat) <- dat[, 1]
dat <- dat[, !grepl('RNaseR', colnames(dat))]
dat <- dat[, grep('(DAC)|(WT_DMSO)', colnames(dat))]
dat <- dat[rowSums(dat[, -1]) >0, ]


y <- DGEList(counts=dat, genes=rownames(dat))

group <- factor(gsub('_B.$', '', colnames(y$counts)))
design <- model.matrix(~0+group)
colnames(design) <- levels(group)
# Filter genes by Minimum count required for at least some samples
keep <- filterByExpr(y, group=group, min.count=10, min.total=20)
y <- y[keep, , keep.lib.sizes=FALSE]

d_cpm <- cpm(y)
rownames(d_cpm) <- y$genes$genes


###################### MDS analysis ################
setwd(outdir)
mds <- plotMDS(y,top=5000)
coord <- data.frame(Sample=rownames(y$samples), PC1=mds$x, PC2=mds$y)
coord$group <- gsub('_rep.$|_RNaseR', '', coord$Sample)
#coord$group <- factor(coord$group, levels=s_group)
coord$RNase <- 'Total'
coord$RNase[grepl('RNaseR', coord$Sample)] <- 'RNaseR'

ggplot(coord, aes(x=PC1, y=PC2, color=group, shape=RNase)) + 
        geom_point(size=3, stroke=1)+
        scale_shape_manual(values=c(1, 2))+
        theme_bw()
ggsave('MDS_sample_similarity.pdf', h=3, w=6)


#y <- calcNormFactors(y)
print(paste0(nrow(y), ' genes are left for analysis'))
fwrite(data.frame(genes=y$genes, cpm(y)), file='cpm_hg19.txt', sep='\t')

y <- calcNormFactors(y) ## the majority (more than half) of the genes are believed not differentially expressed between any pair of the samples

my.contrasts <- makeContrasts(    
    WT_DACvsWT_DMSO = WT_DAC - WT_DMSO,
    WT_FK_DACvsWT_DMSO = WT_FK_DAC - WT_DMSO,
    WT_FK_DACvsWT_DAC = WT_FK_DAC - WT_DAC,
    levels=design)
    
 

volcano_plot <- function(res, title_){
    res$label <- ''
    label_it <- 1:10
    #res$label[label_it] <- res$Geneid[label_it]
    res$label[label_it] <- sub('_.*', '', res$genes[label_it])
    res$color <- 'gray'
    res$color[res$FDR < 0.05 & res$logFC > 1] <- '#fe7f2d'
    res$color[res$FDR < 0.05 & res$logFC < -1] <- '#3a6ea5'
    #res$color[grepl('7SLRNA', res$genes)] <- '#00FF00'
    res <- res[order(res$color, decreasing=TRUE), ]
    
    ggplot(res, aes(logFC, -log10(FDR), label=label)) + 
        rasterise(geom_point(pch=20,size=0.5, color = res$color), dpi=300) +
        ylab(paste0("-log10(FDR)")) +
        #labs(title = str_wrap(gsub('vs', ' vs. ', title_), 2), 
        labs(title = gsub('vs', ' vs. ', title_),
            subtitle=paste0('Downregulated: ', sum(res$color %in% '#3a6ea5'), '; Upregulated: ', sum(res$color %in% '#fe7f2d'))) +        
        geom_vline(xintercept=c(-1,1), linetype="dashed") + 
        geom_hline(yintercept=-log10(0.05), linetype="dashed") + 
        theme_classic() +
        xlim(c(-10, 15)) +
        ylim(c(0, 15)) +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    ggsave(paste0(title_, '_volcano.pdf'), h=3.5, w=3.5)
    ggsave(paste0(title_, '_volcano.png'), h=3.5, w=3.5)
}

setwd(outdir)
DE_analysis <- TRUE

if (DE_analysis){
    #y <- estimateDisp(y, design, robust=TRUE) ###Dispersion estimation
    y <- estimateDisp(y, design) ###Dispersion estimation

    fit <- glmQLFit(y, design)
    for(compare in colnames(my.contrasts)){ 
        print(compare)
        qlf <- glmQLFTest(fit, contrast=my.contrasts[,compare]) 
        print(summary(decideTests(qlf)))     
        res <- topTags(qlf, n=nrow(qlf))$table
        fwrite(res, file=paste0(compare,'_volcano.xls'), sep='\t')
        volcano_plot(res, compare)    
    }
}    

