require(ggplot2) 
library(ggpubr)

indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure1/'
outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 1/'


setwd(outdir)
dsum <- read.csv(paste0(indir, 'library_info.csv'))
## from (paired) reads level to fragment level
dsum[, c(-1, -5)] <- dsum[, c(-1, -5)] /2
#dsum$circ_percentage <- round(dsum$Circular / dsum$Mapped, 4) * 100
dsum$CPM <- round(dsum$Circular / dsum$Mapped * 1000000)
#dsum <- dsum[grep('DMSO', dsum$Sample), ]
rownames(dsum) <- dsum[,1]

#ratio <- read.csv(paste0(indir, 'nHCT116TGFP_ratio.csv'), row.names=1)
circ <-  read.csv(paste0(indir, 'nHCT116TGFP_circ.csv'), row.names=1)
circ$circ_type[circ$circ_type %in% 'antisense'] <- 'intergenic'
circ$gene_name[circ$circ_type %in% 'intergenic'] <- NA
#genomics <- do.call('rbind', lapply(bsj, function(x) table(circ$circ_type[x >3])))


bsj <-  read.csv(paste0(indir, 'nHCT116TGFP_bsj.csv'), row.names=1)
groups <- sub('_rep.$', '', colnames(bsj))
bsj <- data.frame(t(rowsum(t(bsj), group = groups)))
bsj[bsj < 3] <- 0
bsj <- bsj[rowSums(bsj) > 0, ]
ubsj <- apply(bsj, 2, function(x) sum(x >=3))
names(ubsj) <- paste0(names(ubsj),'_rep1')
dumy <- setNames(rep(NA,length(rownames(dsum))), rownames(dsum))
dumy[names(ubsj)] <- ubsj
dsum$Unique_BSJ <- dumy
write.table(dsum, file='Sequencing_summary.xls', sep='\t', quote=F, row.names=F)

bed <- data.frame(do.call('rbind', strsplit(rownames(bsj), ':|\\|')))
bed$ID <- rownames(bsj)
write.table(bed, file='hg19_bsj.bed', quote=F, row.names=F, col.names=F)

circ <- circ[rownames(bsj), ]

df <- data.frame(table(circ[bsj$DMSO_RNaseR > 0, 'circ_type']))

df$percentage <- df$Freq / sum(df$Freq)


##### genomic region representation
ggplot(df, aes(x = "", y = Freq, fill = Var1)) +
  geom_bar(stat = "identity", width = 1, color = "black") +
  coord_polar(theta = "y") +
  geom_text(aes(label = scales::percent(percentage, accuracy = 0.1)), position = position_stack(vjust = 0.5), size = 4, color = "white") +
  theme_void() +
  labs(fill = "Genomic region")
ggsave('BSJ_genomic_representation.pdf', h=3.5, w=4)
  

#### compare reads count  from different regions
my_comparisons <- list(c('exon', 'intergenic'), c('exon', 'intron'))
ggplot(nbsj, aes(x=genomic, y=log10(DMSO_RNaseR), color=genomic)) + 
    geom_boxplot() +
    theme_classic() +
    labs(x='', y='reads count (log10)')+
    stat_compare_means(comparisons = my_comparisons, size=3,step.increase=0.1, label = "p.signif", method = "wilcox.test")+
    theme(legend.position = "none",, axis.title = element_text(face = "bold", color = "black"), axis.text = element_text(face = "bold", color = "black"))
    
ggsave('counts_BSJ_genomic_representation.pdf', h=3, w=2.5)
    

gene_bsj <- data.frame(t(do.call('rbind', lapply(bsj, function(x) tapply(x, circ[rownames(bsj), 'gene_name'], sum)))))
gene_bsj <- gene_bsj[order(gene_bsj$DMSO_RNaseR, decreasing=T), ]
gene_bsj$gene <- rownames(gene_bsj)
write.table(gene_bsj, file='gene_level_bsj_num.xls', sep='\t', row.names=FALSE)


library(clusterProfiler)
library(org.Hs.eg.db)    
library(enrichplot)
#library(ReactomePA)
library(DOSE)    


# example genes
genes <- head(rownames(gene_bsj), 200)

# convert
map <- bitr(genes, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
entrez_genes <- map$ENTREZID
entrez_univ  <- unique(bitr(keys(org.Hs.eg.db, "SYMBOL"), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID)

# GO BP
ego_bp <- enrichGO(entrez_genes, OrgDb=org.Hs.eg.db, ont="ALL", universe=entrez_univ, readable=TRUE)
dotplot(ego_bp, showCategory=10)

# write
write.table(as.data.frame(ego_bp), "ego_bp.tsv", sep="\t", quote=FALSE, row.names=FALSE)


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
    
ggsave('GO_enrichment_high_bsj_gene.pdf', h=5, w=7.5)

