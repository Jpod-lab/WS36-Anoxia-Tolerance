#!/usr/bin/env Rscript
# WS36 historical Venn audit: read-only inputs, reproducible region counts.
base <- file.path(Sys.getenv('HOME'), 'Desktop/Research/Killifish/DGE/4dpd_DGE_COMP/4dpd_DGE')
conds <- c('SA','LA','SR','LR')
out <- file.path(Sys.getenv('HOME'), 'Desktop/WS36_Venn_validation')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_set <- function(cond, direction) {
 f <- file.path(base,paste0('4dpd_DGE_',cond),paste0('4dpd_',cond,'_t0_res_sig_',direction,'.csv'))
 if (!file.exists(f)) stop('Missing: ',f)
 x <- read.csv(f,check.names=FALSE,stringsAsFactors=FALSE)
 if (ncol(x)<1) stop('Empty columns: ',f)
 ids <- trimws(as.character(x[[1]]))
 ids <- unique(ids[!is.na(ids) & nzchar(ids)])
 cat(sprintf('%s %s: %d unique IDs (%d rows)\n',cond,direction,length(ids),nrow(x)))
 ids
}
regions <- function(sets) {
 univ <- sort(unique(unlist(sets,use.names=FALSE)))
 if (!length(univ)) return(data.frame(region=character(),count=integer()))
 membership <- vapply(sets,function(s) univ %in% s,logical(length(univ)))
 keys <- apply(membership,1,function(v) paste(conds[which(v)],collapse='+'))
 tab <- table(factor(keys,levels=vapply(1:15,function(mask) paste(conds[as.logical(intToBits(mask)[1:4])],collapse='+'),character(1))))
 data.frame(region=names(tab),count=as.integer(tab))
}
for (direction in c('upregulated','downregulated')) {
 cat('\n==== ',direction,' ====\n',sep='')
 sets <- setNames(lapply(conds,read_set,direction=direction),conds)
 reg <- regions(sets)
 print(reg,row.names=FALSE)
 cat('Union:',length(unique(unlist(sets,use.names=FALSE))),' | Sum regions:',sum(reg$count),'\n')
 stopifnot(sum(reg$count)==length(unique(unlist(sets,use.names=FALSE))))
 write.csv(reg,file.path(out,paste0('venn_regions_',direction,'.csv')),row.names=FALSE)
 write.csv(data.frame(condition=conds,count=lengths(sets)),file.path(out,paste0('set_sizes_',direction,'.csv')),row.names=FALSE)
 if (requireNamespace('VennDiagram',quietly=TRUE)) {
  grDevices::pdf(file.path(out,paste0('WS36_venn_',direction,'.pdf')),width=18,height=18)
  grid::grid.draw(VennDiagram::venn.diagram(unname(sets),filename=NULL,fill=c('red','green','blue','pink'),alpha=rep(.5,4),cex=2,cat.fontface=4,category.names=c('4h Anoxia','24h Anoxia','2h Recovery','24h Recovery'),main=paste('WS36',direction,'genes')))
  grDevices::dev.off()
 } else cat('VennDiagram not installed: counts exported; PDF skipped.\n')
}
cat('\nOutputs:',out,'\n')
