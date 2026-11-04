#library(ggVennDiagram)
require(data.table)
require(ggplot2)
library(ggpubr)
library(dplyr)
library(tidyverse)
library(edgeR)
library(ggrastr)

library(ggrepel)


indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure4/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 4/ratio_change'


anno <- fread(paste0(indir, 'bsj_flank_exon.gtf'), data.table=F)
gene_id <- gsub('(";.*)|(gene_id ")', '', anno$V9)
circ_id <- gsub('(";)|(.*circ_id ")', '', anno$V9)
circ_id <- setNames(paste0(gene_id, '|', circ_id), circ_id)

group_a <- 'WT_FK'
group_b <- 'WT_DMSO'
setwd(outdir)


volcano_plot <- function(res, title_, save_file){
    res$label <- ''
    label_it <- 1:5
    #res$label[label_it] <- res$Genes[label_it]
    res$label[label_it] <- gsub('\\|.*', '', res$Genes[label_it])
    res$color <- 'gray'
    cut_off <- log2(2)
    res$color[res$FDR < 0.05 & res$logFC > cut_off] <- '#f76c5e'
    res$color[res$FDR < 0.05 & res$logFC < -cut_off] <- '#06d6a0'
    print(table(res$color))

    t_title <- str_wrap(sub('_vs_', ' vs. ', title_), 2)
    ggplot(res, aes(logFC, -log10(FDR), label=label)) +
        geom_point(pch=20,size=0.8, color = res$color) +
        geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=2, segment.size=0.2)+
        #theme(legend.position = "none") +
        ylab(paste0("-log10(FDR)")) +
        labs(title = t_title,
            subtitle=paste0('Down: ', sum(res$color %in% '#06d6a0'), '; Up: ', sum(res$color %in% '#f76c5e'))) +
        geom_vline(xintercept=c(-cut_off, cut_off), linetype="dashed") +
        geom_hline(yintercept= -log10(0.05), linetype="dashed") +
        theme_classic() +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    ggsave(save_file, h=3.5, w=3.5)
}

volcano_CPM_plot <- function(res, title_, save_file){
    res$label <- ''
    label_it <- 1:5
    #res$label[label_it] <- res$Genes[label_it]
    res$label[label_it] <- gsub('\\|.*', '', res$Genes[label_it])
    res$color <- 'gray'
    cut_off <- log2(2)
    res$color[res$FDR < 0.05 & res$logFC > cut_off] <- '#f76c5e'
    res$color[res$FDR < 0.05 & res$logFC < -cut_off] <- '#06d6a0'
    print(table(res$color))

    t_title <- str_wrap(sub('_vs_', ' vs. ', sub('_swapped', '', title_)), 2)
    ggplot(res, aes(logCPM, logFC, label=label)) + 
        rasterise(geom_point(pch=20,size=0.2, color = res$color), dpi=300) +
        #geom_text_repel(min.segment.length=0, max.overlaps = Inf, size=3)+
        #theme(legend.position = "none") +
        #ylab(paste0("logCPM")) +
        #ylim(ylims)+
        labs(title = t_title,
        #labs(title = gsub('vs', ' vs. ', title_),
            subtitle=paste0('Down: ', sum(res$color %in% '#06d6a0'), '; Up: ', sum(res$color %in% '#f76c5e'))) +        
        geom_hline(yintercept=c(-1,1), linetype="dashed") +
        #geom_hline(yintercept=c(-log10(0.05)), linetype="dashed") +
        theme_classic() +
        theme(plot.title = element_text(size = 14, color = "black"), axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    ggsave(save_file, h=3.8, w=3.5)
}



for(group_a in c('WT_DAC', 'WT_FK_DAC')){
    m_pattern <- paste0('((', group_a, ')|(', group_b, '))(_RNaseR)?_B')
    

    dat <- fread(paste0(indir, 'r2_bsj_exon_counts.txt'), data.table=F)
    colnames(dat) <- gsub('(HCT116)|(.sorted.rd.bam)', '', basename(colnames(dat)))
    colnames(dat) <- gsub('-', '_', colnames(dat))
    rownames(dat) <- dat$Geneid
    dat <- dat[, grep(m_pattern, colnames(dat))]
    y <- DGEList(counts=dat)             

    condition <- factor(gsub('(_RNaseR)|(_B.$)', '', colnames(dat)), levels=c(group_b, group_a))
    RNaseR <- factor(rep('NT', length(condition)), levels=c('NT', 'RNaseR'))
    RNaseR[grep('RNaseR', colnames(dat))] <- 'RNaseR'
    design <- model.matrix(~RNaseR + condition + condition*RNaseR)

    correction <- TRUE
    if (correction){
        bsj <- fread('D:/Research/CircRNA/Alice/round2/outdir/CIRIquant/nround2_CIRIquant_bsj.csv', data.table=F)
        colnames(bsj) <- gsub('-', '_', colnames(bsj))
        rownames(bsj) <- bsj[, 1]
        bsj <- bsj[, grep(m_pattern, colnames(bsj))]
        libs <- fread('D:/Research/CircRNA/Alice/round2/outdir/CIRIquant/library_info.csv', data.table=F)
        libs <- setNames(libs$Mapped*0.5, gsub('-', '_', libs$Sample))
        libs <- libs[colnames(bsj)]
        group <- factor(gsub('_B.$', '', colnames(bsj)))
        y <- DGEList(counts=bsj, lib.size=libs[colnames(bsj)])             
        ndat <- cpm(y)  

        #### common BSJs
        idat <- bsj[apply(bsj, 1, function(row) all(row > 1)), ]
        cdat <- data.frame(ndat[rownames(idat), ])
        effs <- list()
        for(g in colnames(bsj)[grep('RNaseR', colnames(bsj))]){
            effs[[g]] <- median(cdat[[g]]) /  median(cdat[[sub('_RNaseR', '', g)]])
            effs[[sub('_RNaseR', '', g)]] <- 1
        }
        effs <- unlist(effs)   
        print(effs)
        libs <- libs * effs[names(libs)]
    }else{
        libs <- colSums(dat)
    }

    dgelist <- DGEList(counts=dat, group=condition, lib.size=libs[colnames(dat)])

    dgelist <- estimateDisp(dgelist, design=design)
    fit <- glmFit(dgelist, design)
    #lrt <- glmLRT(fit, coef=4)
    lrt <- glmLRT(fit)
    results <- lrt$table
    results <- data.frame(Genes=rownames(results), results)
    results$FDR <- p.adjust(results$PValue, method = "fdr")
    results <- results[order(results$FDR), ]
    results$Genes <- circ_id[results$Genes]
    
    compare_ <- paste0(group_a, '_vs_', group_b)
    volcano_plot(results, compare_, paste0(compare_, '_diff_circ_volcano.png'))
    volcano_plot(results, compare_, paste0(compare_, '_diff_circ_volcano.pdf'))
    
    volcano_CPM_plot(results, compare_, paste0(compare_, '_diff_circ_volcano.png'))
    volcano_CPM_plot(results, compare_, paste0(compare_, '_diff_circ_volcano.pdf'))
    
    fwrite(results, file=paste0(compare_, '_diff_circ_volcano.xls'), sep='\t')
}

