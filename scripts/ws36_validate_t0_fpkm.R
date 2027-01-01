#!/usr/bin/env Rscript
# WS36 t0 FPKM selection validation, using only A31-A34 normoxic samples.
# Read-only source RDS. Writes reports to Desktop/WS36_T0_FPKM_validation.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
repo <- Sys.getenv("WS36_REPO_ROOT", ".")
input <- if(length(args)) path.expand(args[1]) else file.path(repo, "data/figure1/WS36_se4dpd_validation.rds")
if(!file.exists(input)) stop('RDS not found: ',input)
se <- readRDS(input)
if(!inherits(se,'SummarizedExperiment')) stop('Input must be SummarizedExperiment')
if(!all(c('Sample','treatment') %in% colnames(colData(se)))) stop('Missing Sample/treatment metadata')
idx <- which(as.character(se$treatment) %in% c('t0','Normoxia'))
if(length(idx)!=4L || !setequal(as.character(se$Sample[idx]),paste0('A',31:34))) stop('Unexpected normoxic samples: ',paste(se$Sample[idx],collapse=','))
cat('Normoxic samples:',paste(as.character(se$Sample[idx]),collapse=', '),'\n')
# Recreate historical count filtering and model, but do not modify source.
se <- se[rowSums(assay(se))>=5,]
se$treatment <- factor(as.character(se$treatment),levels=c('t0','SA','LA','SR','LR'))
dds <- DESeqDataSet(se,design=~treatment)
# DESeq2 fpkm requires gene lengths. The original RangedSummarizedExperiment
# supplies ranges, but historical effective lengths may need verification.
if(is.null(rowRanges(dds))) stop('No rowRanges available for FPKM')
f <- DESeq2::fpkm(dds,robust=TRUE)
if(any(!is.finite(f))) warning('Nonfinite FPKM entries; inspect annotation/lengths')
t0 <- rowMeans(f[,idx,drop=FALSE])
valid <- is.finite(t0)
if(!all(valid)) warning(sum(!valid),' genes with nonfinite mean FPKM excluded from threshold calculations')
mu <- mean(t0[valid]); sigma <- sd(t0[valid]); cutoff <- mu+0.5*sigma
selected <- valid & t0>=cutoff
out <- file.path(repo, "results/figure1/fpkm_validation")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
report <- data.frame(metric=c('genes_after_total_count_filter','normoxic_samples','mean_of_gene_mean_FPKM','SD_of_gene_mean_FPKM','threshold_mean_plus_half_SD','selected_genes'),value=c(nrow(dds),length(idx),mu,sigma,cutoff,sum(selected)))
print(report,row.names=FALSE,digits=10)
write.csv(report,file.path(out,'WS36_t0_FPKM_threshold_summary.csv'),row.names=FALSE)
genes <- data.frame(gene=rownames(dds),mean_t0_FPKM=t0,selected=selected,stringsAsFactors=FALSE)
for(i in seq_along(idx)) genes[[paste0('FPKM_',se$Sample[idx[i]])]] <- f[,idx[i]]
write.csv(genes,file.path(out,'WS36_t0_FPKM_all_genes.csv'),row.names=FALSE)
write.csv(genes[selected,],file.path(out,'WS36_t0_FPKM_highly_expressed_genes.csv'),row.names=FALSE)
cat('Saved:',out,'\n')
cat('Note: This tests mean + 0.5 SD across gene-level mean FPKM, not a confirmed historical threshold until compared with archived ranked gene list.\n')
