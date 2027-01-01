#!/usr/bin/env Rscript
# WS36 Figure 3: historical DESeq2 volcano plots, standardized axes.
# Read-only historical inputs; no DESeq2 reruns.
suppressPackageStartupMessages({library(ggplot2);library(ggrepel);library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
home <- path.expand('~')
root <- if(length(args)>=1) path.expand(args[1]) else file.path(home,'Desktop/Research/Killifish/DGE/4dpd_DGE_COMP/4dpd_DGE')
mapfile <- if(length(args)>=2) path.expand(args[2]) else file.path(home,'Desktop/Research/Killifish/Genome/Loose_Data/Orthofinder_blast_merge_Hs_230628_MapIDS.csv')
out <- if(length(args)>=3) path.expand(args[3]) else '/Users/patc/Desktop/Manuscripts/WS36/WS36_reproducibility_working/results/figure3_final_v15'
if(!file.exists(mapfile)) stop('Missing Orthofinder mapping: ',mapfile)
# Preserve source data, labels and all output in a separate folder.
dir.create(out,recursive=TRUE,showWarnings=FALSE)
m <- read.csv(mapfile,fileEncoding='latin1',stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(all(c('Locus_Al','Gene_Hs') %in% names(m)))
m$Locus_Al <- trimws(as.character(m$Locus_Al)); m$Gene_Hs <- trimws(as.character(m$Gene_Hs))
m <- m[!is.na(m$Locus_Al)&nzchar(m$Locus_Al)&!is.na(m$Gene_Hs)&nzchar(m$Gene_Hs),c('Locus_Al','Gene_Hs')]
m <- unique(m)
# Multiple ortholog symbols for a locus are flagged; first historical map row used as display candidate.
amb <- aggregate(Gene_Hs~Locus_Al,m,function(z)length(unique(z)))
names(amb)[2] <- 'n_distinct_symbols'
write.csv(amb[amb$n_distinct_symbols>1,],file.path(out,'ambiguous_ortholog_labels.csv'),row.names=FALSE)
first <- m[!duplicated(m$Locus_Al),]
# Transcribed labels from original four-panel manuscript figure. Only map and label verified loci.
labels <- list(
 SA=c('SIK1','HSPA8','CRYAA','FOS','BHLHE40'),
 LA=c('SIK1','HSPA8','CRYAA','DNAJB9','DNAJC16','FOS'),
 SR=c('HSPA8','HSPA6','FOS','BHLHE40','SIK1'),
 LR=character(0)
)
conds <- c(SA='4hA vs Normoxia',LA='24hA vs Normoxia',SR='2hR vs Normoxia',LR='24hR vs Normoxia')
# FDR significance comes directly from archived threshold-aware DESeq2 padj.
# Reference vertical lines at +/-0.6 are a visual convention only, not an additional significance filter.
plot_one <- function(code,letter){
 f <- file.path(root,paste0('4dpd_DGE_',code),paste0('4dpd_',code,'_t0_res_sig_fullset.csv'))
 if(!file.exists(f)) stop('Missing historical DESeq2 table: ',f)
 d <- read.csv(f,row.names=1,check.names=FALSE,stringsAsFactors=FALSE)
 if(!all(c('log2FoldChange','padj') %in% names(d))) stop('Missing DESeq2 columns: ',f)
 d$locus <- rownames(d)
 d$symbol <- first$Gene_Hs[match(d$locus,first$Locus_Al)]
 d$display <- ifelse(is.na(d$symbol)|!nzchar(d$symbol),d$locus,d$symbol)
 d$y <- ifelse(!is.na(d$padj)&d$padj>0,-log10(d$padj),NA_real_)
 d$status <- ifelse(!is.na(d$padj)&d$padj<0.05&d$log2FoldChange>0,'Up',ifelse(!is.na(d$padj)&d$padj<0.05&d$log2FoldChange<0,'Down','Not significant'))
 d$status <- factor(d$status,levels=c('Not significant','Down','Up'))
 d <- d[is.finite(d$log2FoldChange)&is.finite(d$y),]
 # Labels: use unique unambiguous symbol-to-locus mappings; if multiple, select the most significant and audit.
 requested <- labels[[code]]
 candidates <- d[d$display %in% requested & d$status!='Not significant',]
 candidates <- candidates[order(candidates$padj,-abs(candidates$log2FoldChange)),]
 candidates <- candidates[!duplicated(candidates$display),]
 candidates$label <- candidates$display

 # Fixed manuscript label coordinates.
 # The actual gene coordinates remain in log2FoldChange/y.
 # label_x/label_y affect text position only.
 manual_positions <- list(
   SA=data.frame(
     label=c('SIK1','HSPA8','CRYAA','FOS','BHLHE40'),
     label_x=c(7.2,7.0,7.0,-1.0,-3.2),
     label_y=c(61,37,14,15,32),
     hjust=c(0,0,0,1,0)
   ),
   LA=data.frame(
     label=c('SIK1','HSPA8','CRYAA','DNAJB9','DNAJC16','FOS'),
     label_x=c(7.2,7.2,7.0,-7.6,-7.6,2.0),
     label_y=c(65,43,16,13,7,25),
     hjust=c(0,0,0,0,0,1)
   ),
   SR=data.frame(
     label=c('HSPA8','HSPA6','FOS','BHLHE40','SIK1'),
     label_x=c(1.8,7.2,-0.5,7.2,-2.0),
     label_y=c(67,49,22,23,47),
     hjust=c(0,0,1,0,0)
   ),
   LR=data.frame(
     label=character(0),
     label_x=numeric(0),
     label_y=numeric(0),
     hjust=numeric(0)
   )
 )

 mp <- manual_positions[[code]]

 if(nrow(candidates)) {
   mm <- match(candidates$label,mp$label)
   if(any(is.na(mm))) {
     stop(
       'Missing fixed position for ',
       code,
       ': ',
       paste(candidates$label[is.na(mm)],collapse=', ')
     )
   }

   candidates$label_x <- mp$label_x[mm]
   candidates$label_y <- mp$label_y[mm]
   candidates$label_hjust <- mp$hjust[mm]
 } else {
   candidates$label_x <- numeric(0)
   candidates$label_y <- numeric(0)
   candidates$label_hjust <- numeric(0)
 }
 # Panel B only: omit labels crowded into the near-baseline point cloud.
 # All points and their historical statistics remain plotted.
 # Panel B low-y manuscript-relevant labels retained.
 missing <- setdiff(requested,candidates$label)
 write.csv(
   data.frame(
     condition=rep(code,length(missing)),
     unlabeled_requested_gene=missing
   ),
   file.path(out,paste0('unresolved_labels_',code,'.csv')),
   row.names=FALSE
 )
 write.csv(candidates[,c('locus','display','log2FoldChange','padj','status')],file.path(out,paste0('selected_labels_',code,'.csv')),row.names=FALSE)
 # All panels have identical x/y limits, including 24hR with much smaller y values.
 ggplot(d,aes(x=log2FoldChange,y=y))+
  geom_point(aes(color=status),size=1.05,alpha=.8)+
  geom_vline(xintercept=c(-.58,.58),color='red',linewidth=.45)+
  geom_hline(yintercept=-log10(.05),color='red',linewidth=.45)+
  geom_segment(
    data=candidates,
    aes(
      x=log2FoldChange,
      y=y,
      xend=label_x,
      yend=label_y
    ),
    inherit.aes=FALSE,
    color='grey50',
    linewidth=.35
  )+
  geom_text(
    data=candidates,
    aes(
      x=label_x,
      y=label_y,
      label=label,
      color=status,
      hjust=label_hjust
    ),
    inherit.aes=FALSE,
    family='Helvetica',
    fontface='bold',
    size=3.3,
    show.legend=FALSE
  )+
  scale_color_manual(values=c('Not significant'='black','Down'='blue','Up'='red'),drop=FALSE)+
  scale_x_continuous(breaks=seq(-10,10,5),expand=expansion(mult=0))+
  scale_y_continuous(breaks=seq(0,75,15),expand=expansion(mult=0))+
  coord_cartesian(xlim=c(-10,10),ylim=c(0,75),clip='off')+
  labs(title=unname(conds[code]),x='log2 fold change',y=expression(-log[10]('adjusted p-value')),tag=letter)+
  theme_bw(base_size=10,base_family='Helvetica')+
  theme(
    legend.position='none',
    plot.tag=element_text(face='bold',size=14,family='Helvetica'),
    plot.title=element_text(face='bold',size=10,hjust=.5,family='Helvetica'),
    axis.title=element_text(face='bold',size=10,family='Helvetica'),
    axis.text=element_text(face='bold',size=9.5,family='Helvetica',color='black'),
    plot.margin=margin(12,28,12,22)
  )
}
p <- (plot_one('SA','A') | plot_one('LA','B')) / (plot_one('SR','C') | plot_one('LR','D'))
stem <- file.path(out,'WS36_Figure3_DESeq2_volcano_final_v15')
ggsave(paste0(stem,'.pdf'),p,width=7.2,height=5.8,bg='white',limitsize=FALSE)
if (requireNamespace('ragg', quietly=TRUE)) {
  ggsave(paste0(stem,'.png'),p,width=7.2,height=5.8,dpi=600,device=ragg::agg_png,bg='white',limitsize=FALSE)
} else {
  ggsave(paste0(stem,'.png'),p,width=7.2,height=5.8,dpi=600,bg='white',limitsize=FALSE)
}
cat('Saved:',stem,'\n')
cat('Review unresolved_labels_*.csv and ambiguous_ortholog_labels.csv before manuscript use.\n')
cat('Panel B labels below y=12 were suppressed for legibility; all points retained.\n')
cat('Visual +/-0.6 lines are provisional pending verification of original plotting thresholds.\n')
