library(Gviz)
setwd('D:/Research/CircRNA/Alice/Riboseq/transcripts/outdir/bams2/')

chr   <- "chrCIZ1"
start <- 1
end   <- 229

# Genome axis
gTrack <- GenomeAxisTrack()

# Alignment track
alTrack <- AlignmentsTrack(
  "bsj_target.bam",
  isPaired   = FALSE,
  name       = "Reads",
  type       = "pileup",
  chromosome = chr
)

# BSJ exon annotation
exonTrack <- AnnotationTrack(
  start     = c(1, 151),
  end       = c(150, 229),
  chromosome = chr,
  strand     = c("+", "+"),
  id         = c("Downstream Exon", "Upstream Exon"),
  feature    = c("downstream", "upstream"),
  name       = "BSJ Exons",
  fill       = c("downstream" = "steelblue", "upstream" = "orange"),
  col        = "black",
  showFeatureId     = TRUE,
  fontcolor.feature = "black",
  fontsize   = 12,
  shape      = "box"
)

# Junction highlight over the reads
junctionHL <- HighlightTrack(
  trackList = list(alTrack),
  start = 148, end = 153,
  chromosome = chr,
  col  = "red",
  fill = "#FF000020"
)

pdf("circCIZ1_alignment.pdf", width = 6, height = 3.5)
# Plot
plotTracks(
  list(gTrack, exonTrack, junctionHL),
  from = start,
  to   = end,
  chromosome = chr,
  main = "circCIZ1"
)
dev.off()
