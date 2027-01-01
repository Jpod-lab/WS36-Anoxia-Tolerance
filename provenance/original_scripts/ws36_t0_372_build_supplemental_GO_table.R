#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(openxlsx)
})

root <- file.path(
  Sys.getenv("HOME"),
  "Desktop/Manuscripts/WS36/WS36_reproducibility_working"
)

out <- file.path(root, "results/t0_372_enrichment")

go <- read.csv(
  file.path(out, "13_GO_ALL_BH_significant.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

displayed <- read.csv(
  file.path(out, "29_Figure1_v4_GO_GeneRatio_order.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (nrow(go) != 342L) {
  stop("Expected 342 significant GO records; found ", nrow(go))
}

if (nrow(displayed) != 8L) {
  stop("Expected 8 Figure 1 terms; found ", nrow(displayed))
}

go$Displayed_in_Figure_1 <- go$ID %in% displayed$ID

if (sum(go$Displayed_in_Figure_1) != 8L) {
  stop("Figure 1 membership reconciliation failed")
}

# Keep useful human-readable columns first.
preferred <- c(
  "ID",
  "ONTOLOGY",
  "Description",
  "GeneRatio",
  "BgRatio",
  "Count",
  "pvalue",
  "p.adjust",
  "qvalue",
  "geneID",
  "Displayed_in_Figure_1"
)

preferred <- preferred[preferred %in% names(go)]

remaining <- setdiff(names(go), preferred)

go <- go[, c(preferred, remaining), drop = FALSE]

# Order displayed terms first in the same order as Figure 1,
# followed by all remaining terms ordered by ontology and padj.
display_rank <- match(go$ID, displayed$ID)

go$.display_rank <- display_rank
go$.display_rank[is.na(go$.display_rank)] <- 9999L

ontology_value <- if ("ONTOLOGY" %in% names(go)) {
  as.character(go$ONTOLOGY)
} else {
  rep("", nrow(go))
}

go <- go[
  order(
    !go$Displayed_in_Figure_1,
    go$.display_rank,
    ontology_value,
    go$p.adjust,
    go$Description
  ),
  ,
  drop = FALSE
]

go$.display_rank <- NULL

csv_file <- file.path(
  out,
  "30_Supplemental_Table_WS36_T0_complete_significant_GO.csv"
)

xlsx_file <- file.path(
  out,
  "30_Supplemental_Table_WS36_T0_complete_significant_GO.xlsx"
)

write.csv(
  go,
  csv_file,
  row.names = FALSE
)

wb <- createWorkbook()

addWorksheet(
  wb,
  "Significant_GO"
)

freezePane(
  wb,
  "Significant_GO",
  firstRow = TRUE
)

writeData(
  wb,
  "Significant_GO",
  go,
  withFilter = TRUE
)

header_style <- createStyle(
  textDecoration = "bold",
  halign = "center",
  valign = "center",
  fgFill = "#D9EAF7",
  border = "Bottom"
)

fig_style <- createStyle(
  textDecoration = "bold",
  fgFill = "#FFF2CC"
)

addStyle(
  wb,
  "Significant_GO",
  header_style,
  rows = 1,
  cols = seq_len(ncol(go)),
  gridExpand = TRUE
)

fig_rows <- which(go$Displayed_in_Figure_1) + 1L

if (length(fig_rows)) {
  addStyle(
    wb,
    "Significant_GO",
    fig_style,
    rows = fig_rows,
    cols = seq_len(ncol(go)),
    gridExpand = TRUE,
    stack = TRUE
  )
}

setColWidths(
  wb,
  "Significant_GO",
  cols = seq_len(ncol(go)),
  widths = "auto"
)

# Prevent geneID from making the workbook absurdly wide.
if ("geneID" %in% names(go)) {
  setColWidths(
    wb,
    "Significant_GO",
    cols = which(names(go) == "geneID"),
    widths = 45
  )
}

addWorksheet(wb, "README")

readme <- data.frame(
  Field = c(
    "Analysis",
    "Foreground",
    "Selection",
    "Mapped foreground",
    "Significance",
    "Figure 1",
    "Displayed_in_Figure_1"
  ),
  Description = c(
    "Gene Ontology over-representation analysis of highly expressed genes in normoxic WS36 embryos.",
    "372 killifish genes selected from the four normoxic biological samples A31-A34.",
    "Mean gene-level normoxic FPKM + 0.5 SD; cutoff 191.474750678562 FPKM.",
    "Human ortholog mapping produced 298 unique human Ensembl foreground IDs.",
    "Rows in this table have Benjamini-Hochberg adjusted P < 0.05.",
    "The main manuscript figure displays eight representative significant GO terms for readability.",
    "TRUE identifies terms shown in main Figure 1; FALSE identifies significant terms retained only in the complete supplemental result."
  ),
  stringsAsFactors = FALSE
)

writeData(
  wb,
  "README",
  readme
)

setColWidths(
  wb,
  "README",
  cols = 1,
  widths = 24
)

setColWidths(
  wb,
  "README",
  cols = 2,
  widths = 90
)

saveWorkbook(
  wb,
  xlsx_file,
  overwrite = FALSE
)

cat("===== SUPPLEMENTAL GO TABLE =====\n")
cat("Significant GO records:", nrow(go), "\n")
cat(
  "Displayed in Figure 1:",
  sum(go$Displayed_in_Figure_1),
  "\n"
)
cat(
  "Supplement-only:",
  sum(!go$Displayed_in_Figure_1),
  "\n"
)
cat("CSV:", csv_file, "\n")
cat("XLSX:", xlsx_file, "\n")
