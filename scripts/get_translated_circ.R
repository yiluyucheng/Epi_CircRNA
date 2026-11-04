require(data.table)
require(ggplot2)
library(ggrepel)
require(ggbreak)

setwd('D:/Research/CircRNA/Alice/Riboseq/outdir/circRNA')

tdat <- fread('WT_merged.ciri', data.table=F)
tdat <- tdat[order(tdat$'#junction_reads', decreasing=T), -c(2,3,4, 6, ncol(tdat))]
tdat$Ribo <- tdat$'#junction_reads'
tdat <- tdat[tdat$Ribo >=3, ]
tdat$gene_id <- sub(',.*', '', tdat$gene_id)

rdat <- fread('D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure1/nHCT116TGFP_bsj.csv', data.table=F)
rownames(rdat) <- rdat$circ_id
rdat <- rdat[, grep('RNaseR', colnames(rdat))]
rdat <- rdat[rowSums(rdat) >4,]

#sum(tdat$circRNA_ID %in% rownames(rdat))
tdat <- tdat[tdat$circRNA_ID %in% rownames(rdat), ]
tdat$RNA <- rowSums(rdat)[tdat$circRNA_ID]
tdat$ratio <- tdat$Ribo / tdat$RNA

tdat <- tdat[tdat$ratio > 0.01, ]
tdat$group <- 1

ggplot(tdat, aes(x=RNA, y=Ribo))+
    geom_point(pch=1)+
    xlim(c(0, 2500)) + ylim(c(0, 500))+
    theme_classic()

ggplot(tdat, aes(x=group, y=log2(ratio)))+
    geom_point(pch=1, alpha =0.9, position=position_jitterdodge(jitter.width=0.4))+
    geom_boxplot(outlier.shape = NA, alpha = 0.0, show.legend =F, color='black') +
    #ylim(c(0, 1))+
    theme_classic()


###################################lift over########
lift_over <- FALSE
if(lift_over){
    edat <- fread('D:/Research/CircRNA/Alice/Riboseq/indir/literature-reported_trans-circRNAs.txt', data.table=F)
    edat <- edat[edat$Genome_assembly %in%'hg38', c('circRNA_name', 'Genome_position')]
    ndat <- data.frame(do.call('rbind', strsplit(edat$Genome_position, ':|-')))
    ndat$gene <- edat$circRNA_name
    fwrite(ndat, file='reported_translated_circ_hg38.bed', sep='\t', col.names=F)
    
    
    edat <- fread('D:/Research/CircRNA/Alice/Riboseq/indir/basic_info_Annotation-guided.txt', data.table=F)
    edat <- edat[edat$Genome_assembly %in%'hg38', c('Uniform_ID', 'Genome_position')]
    ndat <- data.frame(do.call('rbind', strsplit(edat$Genome_position, ':|-')))
    ndat$gene <- gsub('\\(.*', '', edat$Uniform_ID)
    fwrite(ndat, file='D:/Research/CircRNA/Alice/Riboseq/indir/predicted_translated_circ_hg38.bed', sep='\t', col.names=F)
    
}


edat <- fread('D:/Research/CircRNA/Alice/Riboseq/indir/reported_translated_circ_hg19.bed', data.table=F)
#edat <- fread('D:/Research/CircRNA/Alice/Riboseq/indir/predicted_translated_circ_hg19.bed', data.table=F)
edat$circ <- paste0(edat$V1, ':', edat$V2 +1, '|', edat$V3) 

pdat <- fread('D:/Research/CircRNA/Alice/Riboseq/indir/predicted_translated_circ_hg19.bed', data.table=F)
pdat$circ <- paste0(pdat$V1, ':', pdat$V2 +1, '|', pdat$V3) 
tdat$label <- ''
tdat$label[tdat$circRNA_ID %in% edat$circ] <- tdat$gene_id[tdat$circRNA_ID %in% edat$circ]
#tdat$label[tdat$gene_id %in% 'CIZ1'] <- 'CIZ1'

tdat$group <- 'Other'
tdat$group[tdat$circRNA_ID %in% pdat$circ] <- 'riboCIRC predicted'
tdat$group[tdat$circRNA_ID %in% edat$circ] <- 'Literature reported'
tdat$group <- factor(tdat$group, levels = c("riboCIRC predicted", "Literature reported", "Other"))
tdat <- tdat[order(factor(tdat$group, levels = c("Other", "riboCIRC predicted", "Literature reported"))), ]



ggplot(tdat, aes(x = RNA, y = Ribo, color = group)) +
    geom_point(pch = 1, stroke = 0.4) +
    geom_point(data = subset(tdat, label != ""), size = 2) +
    geom_label(data = subset(tdat, label != ""), aes(label = label),
               linewidth = 0, nudge_x = 200, nudge_y = 50,
               fill = NA, show.legend = FALSE) +
    scale_color_manual(values = c("riboCIRC predicted" = "#3a86ff",
                                  "Literature reported" = "red", "Other" = "black")) +
    scale_x_break(c(4200, 12000)) +
    scale_x_continuous(breaks = seq(0, 15000, by = 1000)) +
    scale_y_break(c(650, 1800)) +
    scale_y_continuous(breaks = seq(0, 2000, by = 200)) +
    labs(x = 'Read counts in RNaseR RNA', y = 'Read counts in RPF RNA', color = '') +
    theme_classic() +
    theme(axis.text = element_text(face = "bold"),
          axis.title = element_text(face = "bold"),
          legend.position = "top")    

fwrite(tdat, file='RPF_BSJ.xls', sep='\t')
ggsave('scatter_translated_circRNA.pdf', h=4, w=6)    


dlist <- list(Valided=edat$circ, Public_predicted=pdat$circ, our_predicted=tdat$circRNA_ID)
require(freeVenn)
freeVenn(dlist)
ggsave('Venn_translated_circRNA.pdf', h=3, w=6)    
