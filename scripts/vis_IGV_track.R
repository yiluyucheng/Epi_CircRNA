library("rtracklayer")
library("ggcoverage")
library("ggpattern")
library(patchwork)
require(ggplot2)
require(data.table)
require("ggrepel")
require(grid)
library(ggarchery)
source('D:/Research/Plot_Transcripts/transcript_structure.R')


empty_them_except_y <-     
    theme(axis.line = element_blank(),          # Remove axis lines
        axis.text.x = element_blank(),        # Remove x-axis text
        axis.text.y = element_blank(),        # Remove y-axis text
        axis.ticks = element_blank(),         # Remove ticks
        axis.title.x = element_blank(),       # Remove x-axis title
        legend.position = "none",             # Remove legend
        panel.background = element_blank(),   # Remove background
        panel.border = element_blank(),       # Remove panel border
        panel.grid.major = element_blank(),   # Remove major grid lines
        panel.grid.minor = element_blank(),   # Remove minor grid lines
        plot.background = element_blank()     # Remove plot background
    ) +
    theme(axis.title.y=element_text(angle=0, size=14, vjust=0.5, hjust=1))
        
        
               
rect_plot <- function(dt, color_=c('#df2935', '#4361ee'), xlim_=c(NA, NA), ylim_=c(NA, NA), ylab_=''){
    ylim_[is.na(ylim_)] <- round(range(dt$score))[is.na(ylim_)]
    #ylim_  <- round(range(c(dt$score, ylim_)))
    line_c <- color_[1]
    if(abs(ylim_[1]) > abs(ylim_[2])){
        line_c <- color_[2]
    }
    ggplot(dt) +
        geom_rect(aes(xmin = start, xmax = end +1, ymin = 0, ymax = score, fill=strand)) +        
        geom_hline(yintercept=0, color = line_c) +
        #theme_classic()+
        #theme_void()+
        labs(y=ylab_) +
        #theme_void(axis.title.y=element_text(angle=0, size=14))+
        empty_them_except_y +
        scale_fill_manual(values=color_) +
        #geom_text(x=min(dt$start), y=ylim_[1], label=paste0('[', ylim_[0], ', ', ylim_[1], ']')) +  
        annotate("text", x = -Inf, y = Inf, label = paste0('[', ylim_[1], ', ', ylim_[2], ']'), hjust = -0.1, vjust = 1.1, size = 4, color = "black")  +      
        #scale_y_continuous(limits =ylim_, breaks = ylim_, oob = scales::squish) +
        coord_cartesian(xlim =xlim_, ylim=ylim_, expand=0) +
        theme(axis.title = element_text(face = "bold"), axis.text = element_text(face = "bold"))
} 



#rect_plot(rna.track[grep('HT29', rna.track$Type), ], '#ffc8dd', x_lims, ylimits, ylab_='RNAseq HT29') 
#rect_plot(mda.track[grep('Total', mda.track$Type), ], ylab_='aaaaaaaaaa')


bed_rect <- function(bed, ylab_='', xlims=c(NA, NA), text_size=3, strand_color=c('#3b28cc', '#f15bb5')){
    if(text_size > 0){
        ylims <- c(0, 5)
    }else{
        ylims <- c(NA, 5)
    }
    
    bed$Strand <- factor(bed$Strand, levels=c('+', '-'))
    ggplot(bed) +
        geom_rect(aes(xmin = Start, xmax = End, ymin = 2, ymax = 5, fill=Strand), colour='white', linewidth=0.3) +
        #geom_text_repel(aes(x=0.5*(Start+End), y=0, label = Name), direction='x', min.segment.length=100, size =2, max.overlaps=10)+
        {if(text_size > 0){geom_text(aes(x=0.5*(Start+End), y=0, label = Name), vjust=0, size=text_size)}}+
        #scale_fill_manual(values = strand_color) +
        scale_fill_manual(values = c('+'=strand_color[1], '-'=strand_color[2]))+
        #theme_void()+
        labs(y=ylab_) +
        #theme_void(axis.title.y=element_text(angle=0, size=14))+
        empty_them_except_y +
        #annotate("text", x = -Inf, y = Inf, label = ylab_, hjust = 0.1, vjust = 1.1, size = 4, color = "black")  +
        coord_cartesian(xlim =xlims, ylim=ylims, expand=0)+
        theme(axis.title = element_text(face = "bold"))
        #theme(legend.position = "right", legend.key.height = unit(0.10, 'inches'), legend.text = element_text(size=12), legend.title = element_text(size=9)) 
        #       
}


collapse_regions <- function(df) {
    df$reg <- paste(df$seqnames, df$score, df$strand, df$Group, sep='___')
    rle_vals <- rle(df$reg)
    r_vals <- data.frame(do.call('rbind', strsplit(rle_vals$values, '___')))
    colnames(r_vals) <- c('seqnames', 'score', 'strand', 'Group')
    
    ends <- cumsum(rle_vals$lengths)
    starts <- c(1, head(ends, -1) + 1)  
    r_vals$start <- df$pos[starts]
    r_vals$end <- df$pos[ends]
    r_vals
}


average_track_score <- function(tracks, group_name='Group'){
    #### average score by Group
    data.split <- split(x = tracks, f = tracks[, 'Group'])
    data.list <- lapply(data.split, function(ds) {
        ds.list <- apply(ds, 1, function(x) {
          x.pos <- seq(x["start"], x["end"])
          x.len <- length(x.pos)
          x.df <- data.frame(seqnames = rep(x["seqnames"], x.len), pos = x.pos, score = rep(x["score"], x.len))
          x.df[, 'strand'] <- x['Strand']
          x.df[, 'Group'] <- x['Group']
          x.df
        })
        ds.mid <- do.call(rbind, ds.list)
        ds.mid$score <- as.numeric(ds.mid$score)
        ds.mid %>%
            dplyr::group_by(seqnames, pos, strand, Group) %>%
            dplyr::summarise(score = mean(score), .groups = 'drop') %>%
            data.frame -> ds.final
        collapse_regions(ds.final)
    })            
    data.final <- do.call(rbind, data.list)
    rownames(data.final) <- NULL
    # as numeric
    data.final$score <- as.numeric(data.final$score)
    data.final$start <- as.numeric(data.final$start)
    data.final$end <- as.numeric(data.final$end)
    data.final[, c('seqnames', 'start', 'end', 'strand', 'score', 'Group')]
}     


track_rect_rna <- function(rna.track, color_c=c('#778da9', '#4cc9f0'), color_t=c('#fb6f92', '#4361ee')){
    ymax_total <- ceiling(max(rna.track$score[!grepl('RNaseR', rna.track$Group)]))
    ymax_circ <- ceiling(max(rna.track$score[grepl('RNaseR', rna.track$Group)]))
    total.c <- rect_plot(rna.track[grep('TGFP_DMSO$', rna.track$Group), ], ylim_=c(0, ymax_total), ylab_='Total: CTRL', color_=color_c)
    total.t <- rect_plot(rna.track[grep('TGFP_FK228$', rna.track$Group), ], ylim_=c(0, ymax_total), ylab_='Total: FK228', color_=color_t)
    circ.c <- rect_plot(rna.track[grep('TGFP_DMSO_RNaseR', rna.track$Group), ], ylim_=c(0, ymax_circ), ylab_='RNaseR: CTRL', color_=color_c)
    circ.t <- rect_plot(rna.track[grep('TGFP_FK228_RNaseR', rna.track$Group), ], ylim_=c(0, ymax_circ), ylab_='RNaseR: FK228', color_=color_t)                
    total.c / total.t / circ.c / circ.t     
}

track_rect_rna_reverse <- function(rna.track, color_c=c('#022b3a', '#4cc9f0'), color_t=c('#ff7d00', '#4361ee')){
    ymax_total <- floor(min(rna.track$score[!grepl('RNaseR', rna.track$Group)]))
    ymax_circ <- floor(min(rna.track$score[grepl('RNaseR', rna.track$Group)]))
    total.c <- rect_plot(rna.track[grep('TGFP_DMSO$', rna.track$Group), ], ylim_=c(ymax_total, 0), ylab_='Total: CTRL', color_=color_c)
    total.t <- rect_plot(rna.track[grep('TGFP_FK228$', rna.track$Group), ], ylim_=c(ymax_total, 0), ylab_='Total: FK228', color_=color_c)
    circ.c <- rect_plot(rna.track[grep('TGFP_DMSO_RNaseR', rna.track$Group), ], ylim_=c(ymax_circ, 0), ylab_='RNaseR: CTRL', color_=color_t)
    circ.t <- rect_plot(rna.track[grep('TGFP_FK228_RNaseR', rna.track$Group), ], ylim_=c(ymax_circ, 0), ylab_='RNaseR: FK228', color_=color_t)                
    total.c / total.t / circ.c / circ.t     
}
    

plot_track_RNA_MDA5 <- function(region, out_prefix, expand=0, i_circ=NA){
    #region <- 'chr9:130,928,153-130,943,783'
    genes <- list(Pos=region)
    genes$Chr <- sub(':.*', '', genes$Pos)
    genes$pos_ <- gsub('.*:|,', '', genes$Pos)
    genes$Start <- as.numeric(gsub('-.*', '', genes$pos_))
    genes$End <- as.numeric(gsub('.*-', '', genes$pos_))
    if(expand > 0){
        c_length <- genes$End - genes$Start
        add <- max(c(min(c(expand, round(0.5*c_length))), 3000))
        genes$Start <- max(c(0, genes$Start - add))
        genes$End <- genes$End + add
    }    
    gene_i <- genes
    gene_i$Pos <- paste0(genes$Chr, ':', genes$Start, '-', genes$End)
    x_lims <- c(gene_i$Start, gene_i$End)
    
    rna.track <- LoadTrackFile(track.folder = rna.folder, format = "bw", region = gene_i$Pos, extend = 0, meta.info = rna.meta)
    rna.track$strand <- rna.track$Strand
    #rna.track <- rna.track[grep('HT29', rna.track$Group), ]
    rna.track$score[rna.track$strand %in% c('-')] <- -1*rna.track$score[rna.track$strand %in% c('-')]
    #r_score_total <- round(range(c(rna.track[grep('_PBS', rna.track$Group), 'score'], -50, 50)))
    rna_p1 <- track_rect_rna_reverse(average_track_score(rna.track))

    ##### Alu element #######
    alu_ <- data.frame(alu[(Chr %in% gene_i$Chr) & (Start < gene_i$End) & (End > gene_i$Start), ])
    if(nrow(alu_) > 0){
        alu_$Name <- '' ### remove annotation
    }
    alu_p <- bed_rect(alu_, 'Alu repeats', xlims=x_lims)
    
    #target_circs_i <- target_circs[target_circs$Chr %in% gene_i$Chr, ]
    if(is.na(i_circ)){ i_circ <- region}
    target_circs_i <- target_circs[target_circs$Name %in% sub('-', '\\|',i_circ), ] ## be careful
    circ_p <- bed_rect(target_circs_i, 'Circular RNA', xlims=x_lims,text_size=0, strand_color=c('#2a9d8f', '#2a9d8f'))

    ##### transcripts ##########
    gene_ref <- 'D:/Research/METTL3_hg38/ref_data/ncbiRefSeq_hg19.txt'
    gene_id <- gene_structure(gene_i$Pos, gene_ref, return_genes=TRUE)$V13    
    p_gene <- gene_structure(gene_i$Pos, gene_ref) + {if(length(gene_id)>0) {ylab(unique(gene_id)[1])}} + theme(axis.title = element_text(face = "bold"))

    rna_p1 - (p_gene + circ_p + alu_p  + plot_layout(ncol = 1, heights = c(1.7, 1.5, 1.3))) + 
    #rna_p1 - (p_gene + circ_p + plot_layout(ncol = 1, heights = c(1.7, 1.3))) + 
        plot_layout(ncol = 1, heights = c(4, 1.4)) +  plot_annotation(title =gene_i$Pos, theme = theme(plot.title = element_text(size = 14, hjust=0.6, face = "bold")))
    ggsave(paste0(gsub(':|\\-', '_', out_prefix), '.pdf'), h=4, w=7)
    ggsave(paste0(gsub(':|\\-', '_', out_prefix), '.png'), h=4, w=7)
}




outdir <- 'D:/Research/CircRNA/Epi_CircRNA_manuscript/outdir/Figure 2/'

setwd(outdir)

#### RNAseq ##########
rna.folder <- 'D:/Research/CircRNA/Alice/outdir/bigwigs/stranded/'
#rna.meta <- data.frame(SampleName=sub('.bw', '', list.files(path=rna.folder, pattern='*.bw')))
rna.meta <- data.frame(SampleName=sub('.bw', '', list.files(path=rna.folder, pattern='*reverse.*bw')))
rna.meta$Group <- gsub('_rep.*', '', gsub('HCT116', '', rna.meta$SampleName))
#rna.meta$Group <- gsub('.sorted.coverage', '', gsub('HCT116', '', rna.meta$SampleName))

rna.meta$Type <- 'Total'
rna.meta$Type[grepl('RNaseR', rna.meta$Group)] <- 'RNaseR'
rna.meta$Strand <- '-'


alu <- fread('D:/Research/METTL3/RNAseq/repeat_element/ref_data/hg19_rmsk_Alu.sorted.bed')
colnames(alu) <- c('Chr', 'Start', 'End', 'Name','Score', 'Strand')

circs <- fread('D:/Research/CircRNA/Epi_CircRNA_manuscript/raw_data/Figure1/bsj_38.gtf',data.table=F)
target_circs <- circs[,c('V1', 'V4', 'V5')]
colnames(target_circs) <- c('Chr', 'Start', 'End')
target_circs$Name <- paste0(target_circs$Chr, ':', target_circs$Start, '|', target_circs$End)
target_circs$Strand <- '-'


# plot_track_RNA_MDA5('chr9:130931331-130943078', 'CIZ1_chr9:130931331-130943078', expand=5000, i_circ='chr9:130931331-130943078')

# plot_track_RNA_MDA5('chr20:52,769,441-52,791,202', 'CYP24A1_chr20:52773708-52788209', expand=0, i_circ='chr20:52773708-52788209')

# plot_track_RNA_MDA5('chr10:32,149,037-32,200,797', 'ARHGAP12_chr10:32197100-32199491', expand=0, i_circ='chr10:32197100-32199491')

# plot_track_RNA_MDA5('chr19:1,240,990-1,243,167', 'NA_chr19:1240990-1243167', expand=0, i_circ='chr19:1241660-1242685')
plot_track_RNA_MDA5('chr19:1241660-1242685', 'NA_chr19:1241660-1242685', expand=100, i_circ='chr19:1241660-1242685')
plot_track_RNA_MDA5('chr9:130931331-130943078', 'NA_chr9:130931331-130943078', expand=5000, i_circ='chr9:130931331-130943078')


plot_track_RNA_MDA5('chr19:1241660-1242685', 'NA_chr19:1241660-1242685', expand=100, i_circ='chr19:1241660-1242685')