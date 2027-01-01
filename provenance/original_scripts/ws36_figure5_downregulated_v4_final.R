#!/usr/bin/env Rscript
# WS36 combined GO+KEGG figures built only from the four historical 20251017 exports.
# Main upregulated plot: statistical top terms plus manuscript-required terms.
# Main downregulated plot: all historical records.
# Full historical records are preserved in audit outputs; no enrichment is rerun.

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(stringr); library(tidyr)
  library(ggplot2); library(ggtext); library(openxlsx); library(scales); library(patchwork); library(cowplot)
})

root <- file.path(Sys.getenv("HOME"),"Desktop/Research/Killifish/DGE/4dpd_DGE_COMP/4dpd_DGE")
out <- '/Users/patc/Desktop/Manuscripts/WS36/WS36_reproducibility_working/results/figure5_final_v4'
dir.create(out,recursive=TRUE,showWarnings=FALSE)

paths <- c(
  GO_UP=file.path(root,"up_regulated/cluster_compare/4dpd_up_regulated_cluster_GO_terms_Hs_20251017.xlsx"),
  KEGG_UP=file.path(root,"up_regulated/cluster_compare/4dpd_up_regulated_cluster_KEGG_terms_Hs_20251017.xlsx"),
  GO_DOWN=file.path(root,"down_regulated/cluster_compare/4dpd_down_regulated_cluster_GO_terms_Hs_20251017.xlsx"),
  KEGG_DOWN=file.path(root,"down_regulated/cluster_compare/4dpd_down_regulated_cluster_KEGG_terms_Hs_20251017.xlsx")
)
if(any(!file.exists(paths))) stop("Missing historical file(s):\n",paste(paths[!file.exists(paths)],collapse="\n"))

cluster_order <- c("4hA","24hA","2hR","24hR")
category_colors <- c(BP="#A6CEE3",MF="#FDBF6F",CC="#B2DF8A",KEGG="#FB9A99")

read_hist <- function(path,direction,database){
  x <- readxl::read_xlsx(path)
  names(x)[names(x)==""] <- "row_id"
  needed <- c("Cluster","ID","Description","p.adjust","Count")
  if(length(setdiff(needed,names(x)))) stop("Missing columns in ",path,": ",paste(setdiff(needed,names(x)),collapse=", "))
  x %>% mutate(direction=direction,database=database,
               Category=ifelse(database=="KEGG","KEGG",as.character(ONTOLOGY)),
               Cluster=factor(as.character(Cluster),levels=cluster_order),
               row_key=paste(direction,database,Cluster,ID,sep="|"))
}

go_up <- read_hist(paths[["GO_UP"]],"Upregulated","GO")
kegg_up <- read_hist(paths[["KEGG_UP"]],"Upregulated","KEGG")
go_dn <- read_hist(paths[["GO_DOWN"]],"Downregulated","GO")
kegg_dn <- read_hist(paths[["KEGG_DOWN"]],"Downregulated","KEGG")
all_hist <- bind_rows(go_up,kegg_up,go_dn,kegg_dn)

# Calculate fold enrichment from GeneRatio/BgRatio for the reviewer-requested metric.
ratio_num <- function(z){
  z <- as.character(z); a <- suppressWarnings(as.numeric(sub("/.*","",z))); b <- suppressWarnings(as.numeric(sub(".*/","",z))); a/b
}
all_hist <- all_hist %>% mutate(FoldEnrichment=if(all(c("GeneRatio","BgRatio") %in% names(.))) ratio_num(GeneRatio)/ratio_num(BgRatio) else NA_real_)

# Manuscript-supported concepts. Patterns are deliberately broad enough to capture exact exported wording.
required_concepts <- tibble::tribble(
~concept,~database,~pattern,
"Unfolded protein response / ER stress","ANY","unfolded protein|endoplasmic reticulum stress|protein folding|protein refolding|chaperone",
"Protein processing in endoplasmic reticulum","KEGG","protein processing in endoplasmic reticulum",
"Integrated stress response / translation control","GO","integrated stress|eif2|translation initiation|translational",
"Phosphatase activity","GO","phosphatase activity|dephosphorylation",
"Insulin secretion","GO","insulin secretion",
"Cellular response to hypoxia","GO","cellular response to hypoxia|response to hypoxia",
"FoxO signaling","KEGG","foxo signaling",
"TNF signaling","KEGG","tnf signaling",
"HIF-1 signaling","KEGG","hif-1 signaling|hif1 signaling",
"Glycogen binding","GO","glycogen binding",
"Apoptosis / anti-apoptotic signaling","ANY","apoptosis|apoptotic",
"Hormone-mediated signaling","GO","hormone-mediated signaling|hormone mediated signaling",
"Circadian rhythm","ANY","circadian rhythm|circadian",
"Histone kinase-related pathways","GO","histone.*kinase|kinase.*histone",
"IL-17 signaling","KEGG","il-17 signaling",
"JNK pathway regulation","GO","jnk.*pathway|regulation.*jnk",
"PML body","GO","pml body",
"Metabolism and cellular remodeling after 24h recovery","ANY","metabolic|metabolism|remodel|cytoskeleton|membrane organization",
"Oxidative phosphorylation","KEGG","oxidative phosphorylation",
"Double-strand break","GO","double-strand break|double strand break",
"Integrator complex","GO","integrator complex",
"MAPK signaling","KEGG","mapk signaling",
"AMPK signaling","KEGG","ampk signaling",
"Insulin signaling / resistance","KEGG","insulin signaling|insulin resistance",
"Glucose homeostasis","GO","glucose homeostasis",
"Signal transduction","GO","signal transduction"
)

match_required <- function(df){
  bind_rows(lapply(seq_len(nrow(required_concepts)),function(i){
    q <- required_concepts[i,]
    z <- df %>% filter((q$database=="ANY" | database==q$database),grepl(q$pattern,Description,ignore.case=TRUE,perl=TRUE))
    if(!nrow(z)) return(tibble(concept=q$concept,matched=FALSE,row_key=NA_character_,Description=NA_character_,Cluster=NA_character_,database=NA_character_,Category=NA_character_,p.adjust=NA_real_))
    z %>% mutate(concept=q$concept,matched=TRUE) %>% select(concept,matched,row_key,Description,Cluster,database,Category,p.adjust)
  }))
}
required_matches <- match_required(all_hist)
write.csv(required_matches,file.path(out,"WS36_manuscript_required_term_matches.csv"),row.names=FALSE)

# Condensed main figure: 1 representative per manuscript concept, rather than
# every matching row (the previous broad patterns produced 199 descriptions).
# Preserve all other matches and records in the complete audit.
up_pool <- bind_rows(go_up,kegg_up)
required_up <- required_matches %>%
  filter(matched, !is.na(row_key), grepl("^Upregulated",row_key)) %>%
  group_by(concept) %>% slice_min(p.adjust,n=1,with_ties=FALSE) %>% ungroup()
required_up_keys <- unique(required_up$row_key)
# Limited statistical representatives per condition/category.
top_up <- up_pool %>% group_by(Cluster,Category) %>%
  group_modify(~ slice_min(.x,order_by=p.adjust,n=if (.y$Category[[1]] == "KEGG") 3L else if (.y$Category[[1]] == "CC") 2L else 3L,with_ties=FALSE)) %>% ungroup()
up_main <- up_pool %>% filter(row_key %in% union(top_up$row_key,required_up_keys)) %>% distinct(row_key,.keep_all=TRUE)
# Additional occurrences of displayed terms across conditions are retained,
# to preserve the multi-condition dotplot meaning without adding y-axis rows.
selected_terms <- unique(paste(up_main$Category,up_main$Description,sep="||"))
up_main <- up_pool %>% filter(paste(Category,Description,sep="||") %in% selected_terms) %>% distinct(row_key,.keep_all=TRUE)

# V3: conservative display-only pruning of redundant labels. Historical records
# remain in all_hist and the selection audit. Do not remove manuscript-only concepts.
redundant_display_terms <- c(
  "response to topologically incorrect protein",
  "nuclear receptor-mediated signaling pathway",
  "aromatic amino acid family catabolic process",
  "erythrose 4-phosphate/phosphoenolpyruvate family amino acid catabolic process",
  "phosphatase complex",
  "endopeptidase regulator activity",
  "peptidase inhibitor activity"
)
up_main <- up_main %>% filter(!(Description %in% redundant_display_terms))

# Downregulated set is small enough to retain in full.
down_full <- bind_rows(go_dn,kegg_dn) %>% distinct(row_key,.keep_all=TRUE)
# Remove disease-named KEGG pathways from the MAIN figure only.
# These are retained with full statistics in the complete historical inventory.
# Keep oxidative phosphorylation and thermogenesis as pathway-level summaries.
disease_kegg_pattern <- paste(c("alzheimer", "parkinson", "huntington", "amyotrophic lateral sclerosis", "prion disease", "diabetic cardiomyopathy", "chemical carcinogenesis"), collapse="|")
down_excluded <- down_full %>% filter(database=="KEGG", grepl(disease_kegg_pattern, Description,ignore.case=TRUE))
down_main <- down_full %>% filter(!(row_key %in% down_excluded$row_key))
write.csv(down_excluded,file.path(out,"WS36_DOWN_KEGG_disease_terms_supplement_only.csv"),row.names=FALSE)
# Explicit audit of all manuscript concepts against MAIN display, not merely historical tables.
concept_coverage <- required_matches %>% group_by(concept) %>% summarise(
  historical_matches=sum(matched,na.rm=TRUE),
  displayed_matches=sum(matched & row_key %in% c(up_main$row_key,down_main$row_key),na.rm=TRUE),
  .groups="drop") %>% mutate(status=ifelse(displayed_matches>0,"displayed","historical only / review"))
write.csv(concept_coverage,file.path(out,"WS36_manuscript_concept_main_figure_coverage.csv"),row.names=FALSE)


# Term-level plotting requires one category per description. If an exact description appears in multiple categories,
# preserve each by making a category-specific display label while retaining the original Description in audit tables.
prep_plot <- function(df){
  df %>% mutate(DisplayID=paste(Category,Description,sep="||"))
}

bold_wrap <- function(x,width=16) {
  wrapped <- stringr::str_wrap(x,width=width)
  paste0("<b>",gsub("\\n","<br>",wrapped),"</b>")
}
plot_combined <- function(df,title=NULL,all_records=FALSE){
  z <- prep_plot(df)
  terms <- z %>% group_by(DisplayID,Category,Description) %>% summarise(best_p=min(p.adjust),.groups="drop") %>%
    mutate(Category=factor(Category,levels=c("BP","MF","CC","KEGG"))) %>% arrange(Category,best_p,Description)
  lev <- rev(terms$DisplayID)
  labels <- setNames(bold_wrap(terms$Description[match(lev,terms$DisplayID)]),lev)
  z$DisplayID <- factor(z$DisplayID,levels=lev)
  bands <- terms %>% mutate(y=match(DisplayID,lev)) %>% group_by(Category) %>% summarise(ymin=min(y)-.5,ymax=max(y)+.5,.groups="drop")
  ggplot() +
    geom_rect(data=bands,aes(xmin=-Inf,xmax=Inf,ymin=ymin,ymax=ymax,fill=Category),alpha=.25,inherit.aes=FALSE)+
    geom_point(data=z,aes(x=Cluster,y=DisplayID,size=Count,color=p.adjust))+
    scale_fill_manual(
      values=category_colors,
      drop=FALSE,
      name="Category",
      guide=guide_legend(
        order=1,
        nrow=1,
        byrow=TRUE,
        override.aes=list(alpha=.4)
      )
    )+
    scale_color_gradient(
      low="red",
      high="blue",
      name="p.adjust",
      guide=guide_colorbar(
        order=2,
        direction="horizontal",
        barwidth=grid::unit(2.4,"cm"),
        barheight=grid::unit(0.28,"cm"),
        title.position="left",
        title.hjust=.5
      )
    )+
    scale_size_continuous(
      range=c(2,8),
      breaks=c(5,10,15),
      labels=c("5","10","15"),
      name="Gene count",
      guide=guide_legend(
        order=3,
        nrow=1,
        byrow=TRUE
      )
    )+
    scale_y_discrete(labels=labels)+ scale_x_discrete(drop=FALSE,expand=expansion(add=.6))+
    labs(title=NULL,x=NULL,y=NULL)+theme_bw(base_size=11)+
    theme(panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),
          axis.text.y=ggtext::element_markdown(size=9.5, face="bold", lineheight=0.96),
          plot.margin=ggplot2::margin(t=12,r=16,b=12,l=8,unit="pt"),axis.text.x=element_text(size=9.5,face="bold"),
          legend.title=element_text(size=9.5,face="bold"),legend.text=element_text(size=9,face="bold"),plot.title=element_text(face="bold"))
}

# Allocate a fixed label column, preserving a generous dotplot panel width.
# ggplot normally lets the longest y label determine its width, which is
# why simply enlarging the PDF failed to widen the plot.
fixed_layout <- function(p,label_inches=3.65,panel_inches=5.2){
  gt <- ggplot2::ggplotGrob(p)
  axis_cols <- unique(gt$layout$l[grepl("^axis-l",gt$layout$name)])
  panel_cols <- unique(gt$layout$l[grepl("^panel",gt$layout$name)])
  if(length(axis_cols)==1L && length(panel_cols)==1L){
    gt$widths[axis_cols] <- grid::unit(label_inches,"in")
    gt$widths[panel_cols] <- grid::unit(panel_inches,"in")
  } else warning("Unexpected ggplot layout; using native column widths")
  gt
}

save_plot <- function(p,stem,width,height,fix_columns=FALSE){
  if(fix_columns){
    p <- fixed_layout(p)
  }
  ggsave(file.path(out,paste0(stem,".pdf")),p,width=width,height=height,limitsize=FALSE,bg="white")
  if(requireNamespace("ragg",quietly=TRUE)) ggsave(file.path(out,paste0(stem,"_FOR_WORD.png")),p,width=width,height=height,dpi=600,device=ragg::agg_png,limitsize=FALSE,bg="white")
  else ggsave(file.path(out,paste0(stem,"_FOR_WORD.png")),p,width=width,height=height,dpi=600,limitsize=FALSE,bg="white")
}

# Figure 4 v10: preserve the exact V9 selected records, but divide the
# unique displayed terms into two balanced side-by-side manuscript panels.

term_order <- down_main %>%
  group_by(Category, Description) %>%
  summarise(best_p=min(p.adjust), .groups="drop") %>%
  mutate(
    Category=factor(Category, levels=c("BP","MF","CC","KEGG"))
  ) %>%
  arrange(Category, best_p, Description) %>%
  mutate(
    term_index=row_number(),
    figure_column=if_else(
      term_index <= ceiling(n()/2),
      "Left",
      "Right"
    )
  )

down_split <- down_main %>%
  left_join(
    term_order %>%
      select(Category, Description, figure_column),
    by=c("Category","Description")
  )

down_left <- down_split %>%
  filter(figure_column=="Left") %>%
  select(-figure_column)

down_right <- down_split %>%
  filter(figure_column=="Right") %>%
  select(-figure_column)

if (
  nrow(down_left) + nrow(down_right) != nrow(down_main) ||
  anyDuplicated(down_split$row_key)
) {
  stop("Figure 4 two-column record reconciliation failed")
}

# Main panels: no local legends.
p_up_left <- plot_combined(down_left) +
  theme(
    legend.position="none",
    plot.margin=margin(7,5,7,5,unit="pt")
  )

p_up_right <- plot_combined(down_right) +
  theme(
    legend.position="none",
    plot.margin=margin(7,5,7,5,unit="pt")
  )

p_up_panels <-
  p_up_left | p_up_right

# One dedicated full-width legend source.
legend_df <- data.frame(
  Category=factor(
    c("BP","MF","CC","KEGG"),
    levels=c("BP","MF","CC","KEGG")
  ),
  p.adjust=seq(
    min(down_main$p.adjust,na.rm=TRUE),
    max(down_main$p.adjust,na.rm=TRUE),
    length.out=4
  ),
  Count=seq(
    min(down_main$Count,na.rm=TRUE),
    max(down_main$Count,na.rm=TRUE),
    length.out=4
  ),
  x=seq_len(4),
  y=1
)

# ----- Figure-wide wrapped legend -----

# Row 1: category legend only.
category_legend_source <-
  ggplot(
    legend_df,
    aes(
      x=x,
      y=y,
      fill=Category
    )
  ) +
  geom_point(
    shape=22,
    size=5,
    alpha=.4
  ) +
  scale_fill_manual(
    values=category_colors,
    drop=FALSE,
    name="Category",
    guide=guide_legend(
      nrow=1,
      byrow=TRUE,
      title.position="left"
    )
  ) +
  theme_void() +
  theme(
    legend.position="bottom",
    legend.justification="center",
    legend.box.just="center",
    legend.title=element_text(
      size=9.5,
      face="bold"
    ),
    legend.text=element_text(
      size=8.5,
      face="bold"
    ),
    legend.margin=margin(0,0,0,0,unit="pt")
  )

category_legend_grob <-
  cowplot::get_legend(
    category_legend_source
  )

# Row 2: p.adjust and gene-count legends.
quant_legend_source <-
  ggplot(
    legend_df,
    aes(
      x=x,
      y=y,
      color=p.adjust,
      size=Count
    )
  ) +
  geom_point() +
  scale_color_gradient(
    low="red",
    high="blue",
    name="p.adjust",
    guide=guide_colorbar(
      order=1,
      direction="horizontal",
      title.position="left",
      barwidth=grid::unit(3.0,"cm"),
      barheight=grid::unit(.25,"cm")
    )
  ) +
  scale_size_continuous(
    range=c(2,8),
    breaks=c(3,8,13),
    labels=c("3","8","13"),
    name="Gene count",
    guide=guide_legend(
      order=2,
      nrow=1,
      title.position="left"
    )
  ) +
  theme_void() +
  theme(
    legend.position="bottom",
    legend.box="horizontal",
    legend.box.just="center",
    legend.justification="center",
    legend.title=element_text(
      size=9.5,
      face="bold"
    ),
    legend.text=element_text(
      size=8.5,
      face="bold"
    ),
    legend.spacing.x=grid::unit(.22,"cm"),
    legend.margin=margin(0,0,0,0,unit="pt")
  )

quant_legend_grob <-
  cowplot::get_legend(
    quant_legend_source
  )

legend_plot <-
  patchwork::wrap_elements(
    full=category_legend_grob
  ) /
  patchwork::wrap_elements(
    full=quant_legend_grob
  ) +
  plot_layout(
    heights=c(1,1)
  )

p_up_two_column <-
  p_up_panels /
  legend_plot +
  plot_layout(
    heights=c(24,2.2)
  )

figure4_pdf <- file.path(
  out,
  "WS36_Figure5_DOWN_GO_KEGG_final_v4.pdf"
)

figure4_png <- file.path(
  out,
  "WS36_Figure5_DOWN_GO_KEGG_final_v4_FOR_WORD.png"
)

ggsave(
  figure4_pdf,
  p_up_two_column,
  width=7.2,
  height=10.0,
  units="in",
  limitsize=FALSE,
  bg="white"
)

if(requireNamespace("ragg",quietly=TRUE)) {
  ggsave(
    figure4_png,
    p_up_two_column,
    width=7.2,
    height=10.0,
    units="in",
    dpi=600,
    device=ragg::agg_png,
    limitsize=FALSE,
    bg="white"
  )
} else {
  ggsave(
    figure4_png,
    p_up_two_column,
    width=7.2,
    height=10.0,
    units="in",
    dpi=600,
    limitsize=FALSE,
    bg="white"
  )
}

write.csv(
  term_order,
  file.path(out,"WS36_Figure5_v4_term_assignment.csv"),
  row.names=FALSE
)

# Preserve the V9 downregulated output for later Figure 5 work.
p_dn <- plot_combined(down_main,"Downregulated GO and KEGG enrichment")

cat(
  "Figure 5 left unique terms:",
  n_distinct(down_left$Description),
  "\n"
)

cat(
  "Figure 5 right unique terms:",
  n_distinct(down_right$Description),
  "\n"
)

cat(
  "Figure 5 total selected records:",
  nrow(up_main),
  "\n"
)

cat("Figure 4 PDF:",figure4_pdf,"\n")
cat("Figure 4 PNG:",figure4_png,"\n")

# Selection audit, preserving every historical record.
selection <- all_hist %>% mutate(in_main=case_when(direction=="Upregulated"~row_key %in% up_main$row_key,
                                                 direction=="Downregulated"~row_key %in% down_main$row_key,
                                                 TRUE~FALSE),
                                 manuscript_required=row_key %in% required_matches$row_key[required_matches$matched],
                                 manuscript_representative=row_key %in% required_up_keys)
write.csv(selection,file.path(out,"WS36_complete_term_selection_audit.csv"),row.names=FALSE)
write.csv(up_main,file.path(out,"WS36_UP_main_figure_records_V6.csv"),row.names=FALSE)
write.csv(down_main,file.path(out,"WS36_DOWN_main_figure_records_V8.csv"),row.names=FALSE)

wb <- createWorkbook(); addWorksheet(wb,"selection_summary")
summary <- selection %>% count(direction,database,Category,in_main,manuscript_required,name="records")
writeData(wb,"selection_summary",summary)
addWorksheet(wb,"required_matches"); writeData(wb,"required_matches",required_matches)
addWorksheet(wb,"up_main"); writeData(wb,"up_main",up_main)
addWorksheet(wb,"down_main"); writeData(wb,"down_main",down_main)
addWorksheet(wb,"down_full"); writeData(wb,"down_full",down_full)
addWorksheet(wb,"down_supp_only"); writeData(wb,"down_supp_only",down_excluded)
addWorksheet(wb,"concept_coverage"); writeData(wb,"concept_coverage",concept_coverage)
addWorksheet(wb,"complete_inventory"); writeData(wb,"complete_inventory",selection)
saveWorkbook(wb,file.path(out,"WS36_combined_figure_term_audit.xlsx"),overwrite=TRUE)

cat("Historical records:",nrow(all_hist),"\n")
cat("Upregulated main records:",nrow(up_main),"; unique displayed descriptions:",n_distinct(up_main$Description),"\n")
cat("Downregulated displayed records:",nrow(down_main),"; unique displayed descriptions:",n_distinct(down_main$Description),"\n")
cat("Required concepts unmatched anywhere in historical exports:\n")
print(required_matches %>% group_by(concept) %>% summarise(any_match=any(matched),.groups="drop") %>% filter(!any_match),n=Inf)
cat("\nOutputs saved to:",out,"\n")

cat("Manuscript concepts with upregulated representatives:",length(unique(required_up$concept)),"\n")

cat("V4: wrapped labels at 27 characters; figure width 12.5 inches; redundant terms removed from main display only.\n")

cat("V5: fixed 3.65-inch label column and 5.2-inch plot panel; HTML line breaks; no plot title.\n")

cat("V6: term labels explicitly bold via element_markdown(face=bold).\n")

cat("V7: Downregulated uses identical 12pt bold wrapped labels, 3.65-inch label column, 5.2-inch plot panel, and 13.5-inch canvas as upregulated V6.\n")

cat("V8: downregulated disease-named KEGG pathways moved to supplemental-only inventory:",nrow(down_excluded),"\n")
cat("Manuscript concepts needing manual main-figure review:\n")
print(concept_coverage %>% filter(status != "displayed"),n=Inf)
