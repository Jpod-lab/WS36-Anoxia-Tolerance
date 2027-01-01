#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(DESeq2);library(readxl)})
h <- Sys.getenv('HOME'); input <- file.path(h,'Desktop/WS36_se4dpd_validation.rds')
se <- readRDS(input); se <- se[rowSums(assay(se))>=5,]
se$treatment <- factor(as.character(se$treatment),levels=c('t0','SA','LA','SR','LR'))
dds <- DESeqDataSet(se,design=~treatment); f <- DESeq2::fpkm(dds,robust=TRUE)
t0idx <- which(as.character(se$treatment)=='t0')
t0mean <- rowMeans(f[,t0idx,drop=FALSE]); allmean <- rowMeans(f)
paths <- c(current=file.path(h,'Desktop/Research/Killifish/DGE/4dpd_DGE_COMP/4dpd_DGE/T0/4dpd_T0_ranked_SD.xlsx'), archive2025=file.path(h,'Desktop/Research/Killifish/DGE/4dpd_2025/T0/4dpd_T0_ranked_SD.xlsx'))
hist <- lapply(paths,function(p){x<-readxl::read_excel(p);unique(as.character(x$Locus_Al))})
make_rules <- function(v,prefix){
 finite <- is.finite(v)
 pos <- finite & v>0
 detected4 <- rowSums(f[,t0idx,drop=FALSE]>0)==4
 detected1 <- rowSums(f[,t0idx,drop=FALSE]>0)>=1
 list(
  setNames(list(finite),paste0(prefix,'_all_finite')),
  setNames(list(pos),paste0(prefix,'_positive')),
  setNames(list(detected1),paste0(prefix,'_detected_any_t0')),
  setNames(list(detected4),paste0(prefix,'_detected_all4_t0'))
 )
}
scopes <- c(make_rules(t0mean,'t0mean'),make_rules(allmean,'all20mean'))
rows<-list();k<-1
for(scope in scopes){ nm<-names(scope); idx<-scope[[1]]; v<-if(grepl('^t0mean',nm)) t0mean else allmean
 for(mult in c(.5,2/3,.67,1)){
  cutoff<-mean(v[idx])+mult*sd(v[idx]); ids<-rownames(dds)[idx & v>=cutoff]
  for(hn in names(hist)){
   rows[[k]]<-data.frame(rule=nm,sd_multiplier=mult,mean=mean(v[idx]),sd=sd(v[idx]),cutoff=cutoff,selected=length(ids),historical=hn,historical_n=length(hist[[hn]]),overlap=length(intersect(ids,hist[[hn]])),candidate_only=length(setdiff(ids,hist[[hn]])),historical_only=length(setdiff(hist[[hn]],ids)));k<-k+1
  }
 }
}
res<-do.call(rbind,rows);res$distance<-res$candidate_only+res$historical_only
res<-res[order(res$distance,-res$overlap),]
print(head(res,20),row.names=FALSE,digits=8)
out<-file.path(h,'Desktop/WS36_T0_FPKM_validation/WS36_t0_threshold_rule_comparison.csv');write.csv(res,out,row.names=FALSE)
cat('\nBest rule per historical workbook:\n')
for(nm in names(hist)) print(head(res[res$historical==nm,],5),row.names=FALSE,digits=8)
cat('\nSaved:',out,'\n')
