require(data.table)
require(freeVenn)

indir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure1/'
#outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure1/'
outdir <- 'D:/Research/CircRNA/Alice/round2/outdir/CIRIquant/gene_level/'

setwd(outdir)

dlist <- list()


atlas <- fread('D:/Research/CircRNA/Resource/circatlas_human_bed_v3.0.zip', data.table=F)
dlist$circAtlas <- paste0(atlas[,1], ':', atlas[, 2], '-', atlas[,3])

onco <- fread('D:/Research/CircRNA/Resource/MiOncoCirc_v0.1.release.zip', data.table=F)
onco <- paste0(onco[,1], ':', onco[, 2]+1, '-', onco[,3])
dlist$MiOncoCirc <- unique(onco)


bsj <-  read.csv(paste0(indir, 'nHCT116TGFP_bsj.csv'), row.names=1)
groups <- sub('_rep.$', '', colnames(bsj))
bsj <- data.frame(t(rowsum(t(bsj), group = groups)))
bsj[bsj < 3] <- 0
bsj <- bsj[rowSums(bsj) > 0, ]
bsj <- rownames(bsj)[bsj$DMSO_RNaseR > 0]
bsj <- setNames(bsj, bsj)


dat <- read.table('hg38_bsj.bed')
dat$hg38 <- paste0(dat$V1, ':', dat$V2, '-', dat$V3)
dat <- setNames(dat$hg38, dat$V4)
c_names <- intersect(names(bsj), names(dat))
bsj[c_names] <- dat[c_names]
names(bsj) <- NULL
dlist$RNaseR <- bsj


freeVenn(dlist, linewidth=1.2, alpha=0.2, fontface='bold') +
    xlim(c(-1.5, 2.5))+
    scale_color_manual(values=c('#70d6ff', '#ffd670', '#ff70a6'))+
    scale_fill_manual(values=c('#70d6ff', '#ffd670', '#ff70a6'))
    
    
ggsave('BSJ_public_database.pdf', h=3, w=3)
ggsave('BSJ_public_database.png', h=3, w=3)
