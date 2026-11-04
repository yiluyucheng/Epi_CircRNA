require(data.table)
require(ggplot2)
library(ggpubr)
library(dplyr)
library(tidyverse)
library(edgeR)
library(ggrepel)
library(ggrastr)


indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure3/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 3/BSJ_level/'

merged <- FALSE
setwd(outdir)

dat <- fread(paste0(indir, 'nround2_CIRIquant_bsj.csv'), data.table=F)
rownames(dat) <- dat[, 1]
dat <- dat[, grep('(DAC)|(WT_DMSO)', colnames(dat))]
colnames(dat) <- gsub('-', '_', colnames(dat))
circ <- fread(paste0(indir, 'nround2_CIRIquant_circ.csv'), data.table=F)
circ$circ_type[circ$circ_type %in% 'antisense'] <- 'intergenic'
circ$gene_id[circ$circ_type %in% 'intergenic'] <- circ$circ_id[circ$circ_type %in% 'intergenic']
gene_id <- setNames(sub(',.*', '', circ$gene_id), circ$circ_id)


##### Load gene expression data to get normalise scales
libs <- fread(paste0(indir, 'library_info.csv'), data.table=F)
libs <- setNames(libs$Mapped*0.5, gsub('-', '_', libs$Sample))
group <- factor(gsub('_B.$', '', colnames(dat)))

y <- DGEList(counts=dat, lib.size=libs[colnames(dat)])             
ndat <- cpm(y)  

#### common BSJs
idat <- dat[apply(dat, 1, function(row) all(row > 1)), ]
cdat <- data.frame(ndat[rownames(idat), ])
effs <- list()
for(g in colnames(dat)[grep('RNaseR', colnames(dat))]){
    effs[[g]] <- median(cdat[[g]]) /  median(cdat[[sub('_RNaseR', '', g)]])
    effs[[sub('_RNaseR', '', g)]] <- 1
}
effs <- unlist(effs)   
libs <- libs * effs[names(libs)]


y <- DGEList(counts=dat, lib.size=libs[colnames(dat)])          
keep <- filterByExpr(y, group=group, min.total.count =8, min.count=3)
y <- y[keep, , keep.lib.sizes=TRUE]   

design <- model.matrix(~0+group)
colnames(design) <- levels(group)  

my.contrasts <- makeContrasts(
    #WT_DMSO_RNaseRvsWT_DMSO = WT_DMSO_RNaseR - WT_DMSO,
    #WT_DAC_RNaseRvsWT_DAC = WT_DAC_RNaseR - WT_DAC,
    #WT_FK_DAC_RNaseRvsWT_FK_DAC = WT_FK_DAC_RNaseR - WT_FK_DAC,
    
    WT_DACvsWT_DMSO = WT_DAC - WT_DMSO,
    WT_FK_DACvsWT_DMSO = WT_FK_DAC - WT_DMSO,
    
    WT_DAC_RNaseRvsWT_DMSO_RNaseR = WT_DAC_RNaseR - WT_DMSO_RNaseR,
    WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR = WT_FK_DAC_RNaseR - WT_DMSO_RNaseR,
    levels=design)


volcano_plot <- function(res, title_, merged=FALSE){
    res$label <- ''
    label_it <- 1:5
    #res$label[label_it] <- res$Geneid[label_it]
    if(merged){
        res$label[label_it] <- sub('_.*', '', res$genes[label_it])
    }else{
        res$label[label_it] <- sub('_.*', '', res$gene_name[label_it])
    }
    res$color <- 'gray'
    res$color[res$FDR < 0.05 & res$logFC > 1] <- '#ef476f'
    res$color[res$FDR < 0.05 & res$logFC < -1] <- '#4cc9f0'

    ggplot(res, aes(logFC, -log10(FDR), label=label)) + 
        rasterise(geom_point(pch=20,size=1, color = res$color), dpi=300) +
        geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=3)+
        #theme(legend.position = "none") +
        ylab(paste0("-log10(FDR)")) +
        #labs(title = str_wrap(gsub('vs', ' vs. ', title_), 2),
        labs(title = gsub('vs', ' vs. ', title_),
            subtitle=paste0('Down: ', sum(res$color %in% '#4cc9f0'), '; Up: ', sum(res$color %in% '#ef476f'))) +        
        geom_vline(xintercept=c(-1,1), linetype="dashed") +
        geom_hline(yintercept=c(-log10(0.05)), linetype="dashed") +
        theme_classic() +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    ggsave(paste0(title_, '_volcano.png'), h=3.5, w=3.5)
    ggsave(paste0(title_, '_volcano.pdf'), h=3.5, w=3.5)
}
#volcano_plot(res, compare)

                
setwd(outdir)
DE_analysis <- TRUE

if (DE_analysis){
    #y <- estimateDisp(y, design, robust=TRUE) ###Dispersion estimation
    y <- estimateDisp(y, design) ###Dispersion estimation
    fit <- glmQLFit(y, design)
    dlist <- list()
    for(compare in colnames(my.contrasts)){ 
        print(compare)
        qlf <- glmQLFTest(fit, contrast=my.contrasts[,compare]) 
        print(summary(decideTests(qlf)))     
        res <- topTags(qlf, n=nrow(qlf))$table
        res$gene_id <- rownames(res)
        res$gene_name <- gene_id[rownames(res)]
        fwrite(res, file=paste0(compare,'_volcano.xls'), sep='\t')
        volcano_plot(res, compare)    
        dlist[[compare]] <- res
    }
}    
