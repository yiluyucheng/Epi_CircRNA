require(ggplot2) 
require(data.table)
library(ggpubr)
library(clusterProfiler)
library(org.Hs.eg.db)    
library(enrichplot)


#indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure2/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure3/gene_level/'
indir <- outdir

setwd(outdir)
gdat <- fread(paste0(indir, 'WT_FK_DAC_RNaseRvsWT_DMSO_RNaseR_volcano.xls'), data.table=F)
gdat$genes <- gdat$gene_name

# example genes
genes <- head(gdat[gdat$FDR <0.05 & gdat$logFC >1, 'genes'], 500)
#genes <- head(gdat[gdat$FDR <0.05 & gdat$logFC < -1, 'genes'], 1000)

# convert
map <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
entrez_genes <- map$ENTREZID
entrez_univ  <- unique(bitr(keys(org.Hs.eg.db, "SYMBOL"), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID)

# GO BP
ego_bp <- enrichGO(entrez_genes, OrgDb=org.Hs.eg.db, ont="ALL", universe=entrez_univ, readable=TRUE)
dotplot(ego_bp, showCategory=10)

# write
write.table(as.data.frame(ego_bp), "up1000_ego_bp.tsv", sep="\t", quote=FALSE, row.names=FALSE)


dat <- data.frame(ego_bp)[, c(1,3,4,5,7)]
q_ratio <- do.call('rbind', strsplit(dat$GeneRatio, '/'))
t_ratio <- do.call('rbind', strsplit(dat$BgRatio, '/'))


dat$count <- as.numeric(q_ratio[, 1])
dat$n_query <- as.numeric(q_ratio[, 2])
dat$tgene <- as.numeric(t_ratio[, 1])
dat$n_ref <- as.numeric(t_ratio[, 2])
dat$strength <- log10(dat$count / (dat$n_query * dat$tgene / dat$n_ref))
dat <- dat[order(dat$p.adjust), ]


get_term <- function(dat, term='BP'){
    sdat <- dat[dat$ONTOLOGY %in% term, ]
    sdat <- head(sdat, 10)
    sdat$Description <- factor(sdat$Description, levels=sdat$Description[order(sdat$p.adjust, decreasing=T)])
    sdat
}
d_bp <- get_term(dat, term='BP')
d_cc <- get_term(dat, term='CC')
d_mf <- get_term(dat, term='MF')
dat <- rbind(d_bp, d_cc)
dat <- rbind(dat, d_mf)

ggplot(dat, aes(x=Description, y=-log10(p.adjust), size=count, color=strength))+    
    annotate("rect",ymin = -Inf, ymax = Inf,xmin = 0, xmax = length(grep('BP', dat$ONTOLOGY))+0.5,fill = "lightblue",alpha = 0.5)+
    annotate("rect",ymin = -Inf, ymax = Inf,xmin = length(grep('BP', dat$ONTOLOGY)) +0.5, xmax = length(grep('BP', dat$ONTOLOGY)) + length(grep('CC', dat$ONTOLOGY)) +0.5,fill = "lightgreen",alpha = 0.5)+
    annotate("rect",ymin = -Inf, ymax = Inf,xmin = length(grep('BP', dat$ONTOLOGY)) + length(grep('CC', dat$ONTOLOGY)) +0.5, xmax = nrow(dat)+0.5,fill = "#ffd166",alpha = 0.5)+
    geom_point()+
    scale_colour_gradient(low = "blue", high = "red", limits =c(0.2, min(2, max(dat$strength))), oob = scales::squish) +
    xlab('') +
    ylab('-log10(FDR)') +
    #labs(title = str_wrap(gsub('vs', ' vs. ', title_), 2)) +
    coord_flip()+    
    #ylim(NA, max(-log10(dat$p.adjust))*1.1)+
    theme_classic() +
    theme(axis.text.y = element_text(colour = dat$color), plot.title = element_text(size = 10, color = "#ff8a5b"), 
        plot.title.position = "plot", axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    
ggsave('GO_up_bsj_gene.pdf', h=5, w=5)
#ggsave('GO_top_down_1000.pdf', h=5, w=7.5)

