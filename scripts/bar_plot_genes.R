require(data.table)
require(ggplot2)
library(patchwork)

outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure4'

## EIF4A3


setwd(outdir)

dat <- fread('D:/Research/CircRNA/Alice/GeneExpression/outdir/cpm_hg38.txt', data.table=F)
rownames(dat) <- dat[, 'genes']
dat <- dat[, -1]

dat <- dat[, !grepl('RNaseR', colnames(dat))]
colnames(dat) <- sub('FK228', 'HDACi', colnames(dat))
colnames(dat) <- sub('DMSO', 'Control', colnames(dat))



bar_plot <- function(dat, gene='CIZ1'){
    sdat <- data.frame(t(dat[gene,]))
    colnames(sdat) <- 'gene'
    sdat$treatment <- sub('_rep[0-9]$', '', rownames(sdat))
    sdat$treatment <- factor(sdat$treatment, levels=c('Control', 'HDACi'))
    cols <- c('gray', '#fb6f92')
    #sig_symbol <- list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 0.1, Inf), symbols = c("****", "***", "**", "*", ".", " "))
    #my_comparisons <- list(c('DMSO', 'FK228'), c('DMSO_RNaseR', 'FK228_RNaseR'))
    
    ggplot(sdat, aes(x=treatment, y=gene, fill=treatment)) + 
      geom_bar(stat="summary", color='black', width=0.7, alpha=0.6)+ 
      geom_errorbar(stat='summary', color='black', width=.3) +
      geom_jitter(position=position_jitter(0.2), cex=1.5, pch=16) +                
      scale_fill_manual(values=cols)+          
      #stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", size=4, step.increase=0.15) +
      ylab('CPM') +
      scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
      xlab('') +
      labs(title=gene)+
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),legend.position='None',axis.text = element_text(face = "bold", color = "black"),
        axis.title = element_text(face = "bold", color = "black"), plot.subtitle = element_text(size = 8))
    #ggsave(outfile, h=3.5, w=2)  
}
bar_plot(dat, g)

p_list <- list()
for(g in c('DHX9', 'ADAR', 'EIF4A3')){
    p_list[[g]] <- bar_plot(dat, g)
}

wrap_plots(p_list, nrow=1)
ggsave('DHX9_r1.pdf', h=2.5, w=5.5)



##### round2 ####
dat <- fread('D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 3/linear_gene/cpm_hg19.txt', data.table=F)
#dat <- fread('D:/Research/CircRNA/Alice/round2/outdir/cpm_hg38_total.txt', data.table=F)
rownames(dat) <- dat[, 'genes']
dat <- dat[, -1]

dat <- dat[, !grepl('RNaseR', colnames(dat))]
colnames(dat) <- sub('WT_', '', colnames(dat))
colnames(dat) <- sub('FK_DAC', 'Combo', colnames(dat))
colnames(dat) <- sub('DAC', 'DNMTi', colnames(dat))
colnames(dat) <- sub('DMSO', 'Control', colnames(dat))



bar_plot2 <- function(dat, gene='CIZ1'){
    sdat <- data.frame(t(dat[gene,]))
    colnames(sdat) <- 'gene'
    sdat$treatment <- sub('_B[0-9]$', '', rownames(sdat))
    sdat$treatment <- factor(sdat$treatment, levels=c('Control', 'DNMTi', 'Combo'))
    cols <- c('gray', '#ff5400', '#ff0054')
    #sig_symbol <- list(cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 0.1, Inf), symbols = c("****", "***", "**", "*", ".", " "))
    #my_comparisons <- list(c('DMSO', 'FK228'), c('DMSO_RNaseR', 'FK228_RNaseR'))
    
    ggplot(sdat, aes(x=treatment, y=gene, fill=treatment)) + 
      geom_bar(stat="summary", color='black', width=0.7, alpha=0.6)+ 
      geom_errorbar(stat='summary', color='black', width=.3) +
      geom_jitter(position=position_jitter(0.2), cex=1.5, pch=16) + 
      scale_fill_manual(values=cols)+          
      #stat_compare_means(comparisons = my_comparisons, method = "t.test", label = "p.signif", size=4, step.increase=0.15) +
      ylab('CPM') +
      scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
      xlab('') +
      labs(title=gene)+
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),legend.position='None',axis.text = element_text(face = "bold", color = "black"),
        axis.title = element_text(face = "bold", color = "black"), plot.subtitle = element_text(size = 8))
    #ggsave(outfile, h=3.5, w=2)  
}

p_list <- list()
for(g in c('DHX9', 'ADAR', 'EIF4A3')){
    p_list[[g]] <- bar_plot2(dat, g)
}

wrap_plots(p_list, nrow=1)
ggsave('DHX9_r2.pdf', h=2.5, w=6.5)

