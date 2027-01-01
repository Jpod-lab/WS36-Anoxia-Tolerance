#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(readxl)
})

home <- Sys.getenv("HOME")

root <- file.path(
  home,
  "Desktop/Manuscripts/WS36/WS36_reproducibility_working"
)

foreground_file <- file.path(
  root,
  "data_derived/t0_372/WS36_t0_FPKM_highly_expressed_genes.csv"
)

map_file <- file.path(
  home,
  "Desktop/Research/Killifish/Genome/Loose_Data",
  "Orthofinder_blast_merge_Hs_230628_MapIDS.csv"
)

archive_root <- file.path(
  home,
  "Desktop/Research/Killifish/DGE/4dpd_2025/T0"
)

current_root <- file.path(
  home,
  "Desktop/Research/Killifish/DGE/4dpd_DGE_COMP/4dpd_DGE/T0"
)

outdir <- file.path(root, "results/t0_372_enrichment")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

expected_map_sha256 <-
  "eb5522c1a7a1aee33cc8dfd6f6b9255d3cab6feee02ad50faf09706b588dffb2"

sha256 <- function(path) {
  unname(tools::sha256sum(path))
}

fail <- function(...) {
  stop(paste0(...), call. = FALSE)
}

message("===== INPUT VALIDATION =====")

if (!file.exists(foreground_file)) {
  fail("Missing foreground file: ", foreground_file)
}

if (!file.exists(map_file)) {
  fail("Missing ortholog map: ", map_file)
}

actual_map_sha256 <- sha256(map_file)

if (!identical(actual_map_sha256, expected_map_sha256)) {
  fail(
    "Ortholog-map hash mismatch. Expected ",
    expected_map_sha256,
    " but found ",
    actual_map_sha256
  )
}

foreground <- read.csv(
  foreground_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_foreground <- c("gene", "mean_t0_FPKM", "selected")

if (!all(required_foreground %in% names(foreground))) {
  fail(
    "Foreground is missing columns: ",
    paste(setdiff(required_foreground, names(foreground)), collapse = ", ")
  )
}

foreground <- foreground[
  foreground$selected %in% c(TRUE, "TRUE", 1, "1"),
  ,
  drop = FALSE
]

foreground$gene <- trimws(as.character(foreground$gene))
foreground <- foreground[
  !is.na(foreground$gene) & nzchar(foreground$gene),
  ,
  drop = FALSE
]

foreground <- foreground[!duplicated(foreground$gene), , drop = FALSE]

if (nrow(foreground) != 372L) {
  fail("Expected exactly 372 foreground genes; found ", nrow(foreground))
}

orthomap <- read.csv(
  map_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_map <- c("Locus_Al", "EnsemblID_Hs", "EntrezID_Hs")

if (!all(required_map %in% names(orthomap))) {
  fail(
    "Ortholog map is missing columns: ",
    paste(setdiff(required_map, names(orthomap)), collapse = ", ")
  )
}

orthomap$Locus_Al <- trimws(as.character(orthomap$Locus_Al))
orthomap$EnsemblID_Hs <- trimws(as.character(orthomap$EnsemblID_Hs))
orthomap$EntrezID_Hs <- trimws(as.character(orthomap$EntrezID_Hs))

orthomap$EnsemblID_Hs <- sub(
  "\\.[0-9]+$",
  "",
  orthomap$EnsemblID_Hs
)

orthomap$EnsemblID_Hs[
  !grepl("^ENSG[0-9]+$", orthomap$EnsemblID_Hs)
] <- NA_character_

orthomap$EntrezID_Hs[
  !grepl("^[0-9]+$", orthomap$EntrezID_Hs)
] <- NA_character_

mapped <- merge(
  foreground,
  orthomap,
  by.x = "gene",
  by.y = "Locus_Al",
  all.x = TRUE,
  sort = FALSE
)

mapping_pairs <- unique(
  mapped[
    !is.na(mapped$EnsemblID_Hs),
    c(
      "gene",
      "mean_t0_FPKM",
      "EnsemblID_Hs",
      "EntrezID_Hs",
      "Gene_Hs",
      "Description_Hs",
      "GeneID_Al",
      "description_Al"
    ),
    drop = FALSE
  ]
)

foreground_ensembl <- sort(unique(mapping_pairs$EnsemblID_Hs))
foreground_ensembl <- foreground_ensembl[
  !is.na(foreground_ensembl) & nzchar(foreground_ensembl)
]

unmapped_loci <- setdiff(
  foreground$gene,
  unique(mapping_pairs$gene)
)

ensembl_counts_by_locus <- aggregate(
  EnsemblID_Hs ~ gene,
  mapping_pairs,
  function(x) length(unique(x))
)

ambiguous_loci <- ensembl_counts_by_locus[
  ensembl_counts_by_locus$EnsemblID_Hs > 1,
  ,
  drop = FALSE
]

write.csv(
  foreground,
  file.path(outdir, "01_foreground_372_killifish_genes.csv"),
  row.names = FALSE
)

write.csv(
  mapping_pairs,
  file.path(outdir, "02_foreground_human_mapping_pairs.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(gene = unmapped_loci),
  file.path(outdir, "03_unmapped_killifish_loci.csv"),
  row.names = FALSE
)

write.csv(
  ambiguous_loci,
  file.path(outdir, "04_loci_with_multiple_human_orthologs.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(EnsemblID_Hs = foreground_ensembl),
  file.path(outdir, "05_unique_human_ensembl_foreground.csv"),
  row.names = FALSE
)

message("Killifish foreground loci: ", nrow(foreground))
message("Mapped killifish loci: ", length(unique(mapping_pairs$gene)))
message("Unmapped killifish loci: ", length(unmapped_loci))
message("Unique human Ensembl IDs: ", length(foreground_ensembl))
message("Loci with >1 human Ensembl mapping: ", nrow(ambiguous_loci))

if (length(foreground_ensembl) < 2L) {
  fail("Too few mapped human Ensembl IDs for ORA")
}

run_go <- function(ontology) {
  result <- enrichGO(
    gene = foreground_ensembl,
    OrgDb = org.Hs.eg.db,
    keyType = "ENSEMBL",
    ont = ontology,
    minGSSize = 3,
    maxGSSize = 800,
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    readable = TRUE
  )

  as.data.frame(result)
}

message("===== RUNNING GO ORA =====")

go_bp <- run_go("BP")
go_mf <- run_go("MF")
go_cc <- run_go("CC")
go_all <- run_go("ALL")

write.csv(
  go_bp,
  file.path(outdir, "06_GO_BP_all_results.csv"),
  row.names = FALSE
)

write.csv(
  go_mf,
  file.path(outdir, "07_GO_MF_all_results.csv"),
  row.names = FALSE
)

write.csv(
  go_cc,
  file.path(outdir, "08_GO_CC_all_results.csv"),
  row.names = FALSE
)

write.csv(
  go_all,
  file.path(outdir, "09_GO_ALL_all_results.csv"),
  row.names = FALSE
)

sig <- function(x) {
  if (!"p.adjust" %in% names(x)) {
    return(x[FALSE, , drop = FALSE])
  }

  x[
    !is.na(x$p.adjust) & x$p.adjust < 0.05,
    ,
    drop = FALSE
  ]
}

go_bp_sig <- sig(go_bp)
go_mf_sig <- sig(go_mf)
go_cc_sig <- sig(go_cc)
go_all_sig <- sig(go_all)

write.csv(
  go_bp_sig,
  file.path(outdir, "10_GO_BP_BH_significant.csv"),
  row.names = FALSE
)

write.csv(
  go_mf_sig,
  file.path(outdir, "11_GO_MF_BH_significant.csv"),
  row.names = FALSE
)

write.csv(
  go_cc_sig,
  file.path(outdir, "12_GO_CC_BH_significant.csv"),
  row.names = FALSE
)

write.csv(
  go_all_sig,
  file.path(outdir, "13_GO_ALL_BH_significant.csv"),
  row.names = FALSE
)

message("===== RUNNING KEGG ORA =====")

bitr_result <- suppressMessages(
  bitr(
    foreground_ensembl,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db,
    drop = FALSE
  )
)

bitr_result <- unique(bitr_result)
kegg_entrez <- sort(unique(na.omit(bitr_result$ENTREZID)))

write.csv(
  bitr_result,
  file.path(outdir, "14_Ensembl_to_Entrez_mapping.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(ENTREZID = kegg_entrez),
  file.path(outdir, "15_unique_Entrez_KEGG_foreground.csv"),
  row.names = FALSE
)

if (length(kegg_entrez) < 2L) {
  fail("Too few Entrez IDs for KEGG ORA")
}

kegg <- enrichKEGG(
  gene = kegg_entrez,
  organism = "hsa",
  keyType = "ncbi-geneid",
  minGSSize = 1,
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1
)

kegg <- setReadable(
  kegg,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)

kegg_df <- as.data.frame(kegg)
kegg_sig <- sig(kegg_df)

write.csv(
  kegg_df,
  file.path(outdir, "16_KEGG_all_results.csv"),
  row.names = FALSE
)

write.csv(
  kegg_sig,
  file.path(outdir, "17_KEGG_BH_significant.csv"),
  row.names = FALSE
)

read_archived_ids <- function(root, filename) {
  path <- file.path(root, filename)

  if (!file.exists(path)) {
    return(character())
  }

  x <- as.data.frame(
    read_excel(path, .name_repair = "unique")
  )

  if (!"ID" %in% names(x)) {
    return(character())
  }

  unique(as.character(x$ID))
}

comparison_rows <- list(
  data.frame(
    table = "GO_ALL",
    corrected_372 = nrow(go_all_sig),
    archive_299 = length(
      read_archived_ids(archive_root, "4dpd_ALL_T0_GO_terms.xlsx")
    ),
    old_current = length(
      read_archived_ids(current_root, "4dpd_ALL_T0_GO_terms.xlsx")
    )
  ),
  data.frame(
    table = "GO_BP",
    corrected_372 = nrow(go_bp_sig),
    archive_299 = length(
      read_archived_ids(archive_root, "4dpd_T0_BP_GO_terms.xlsx")
    ),
    old_current = length(
      read_archived_ids(current_root, "4dpd_T0_BP_GO_terms.xlsx")
    )
  ),
  data.frame(
    table = "GO_MF",
    corrected_372 = nrow(go_mf_sig),
    archive_299 = length(
      read_archived_ids(archive_root, "T0_MF_4dpd_GO_terms.xlsx")
    ),
    old_current = length(
      read_archived_ids(current_root, "T0_MF_4dpd_GO_terms.xlsx")
    )
  ),
  data.frame(
    table = "KEGG",
    corrected_372 = nrow(kegg_sig),
    archive_299 = length(
      read_archived_ids(archive_root, "T0_KEGG_4dpd_terms.xlsx")
    ),
    old_current = length(
      read_archived_ids(current_root, "T0_KEGG_4dpd_terms.xlsx")
    )
  )
)

comparison_summary <- do.call(rbind, comparison_rows)

write.csv(
  comparison_summary,
  file.path(outdir, "18_result_count_comparison.csv"),
  row.names = FALSE
)

summary <- data.frame(
  metric = c(
    "killifish_foreground_loci",
    "mapped_killifish_loci",
    "unmapped_killifish_loci",
    "unique_human_ensembl_foreground",
    "loci_with_multiple_human_orthologs",
    "unique_entrez_KEGG_foreground",
    "GO_BP_BH_significant",
    "GO_MF_BH_significant",
    "GO_CC_BH_significant",
    "GO_ALL_BH_significant",
    "KEGG_BH_significant",
    "custom_universe_used"
  ),
  value = c(
    nrow(foreground),
    length(unique(mapping_pairs$gene)),
    length(unmapped_loci),
    length(foreground_ensembl),
    nrow(ambiguous_loci),
    length(kegg_entrez),
    nrow(go_bp_sig),
    nrow(go_mf_sig),
    nrow(go_cc_sig),
    nrow(go_all_sig),
    nrow(kegg_sig),
    "FALSE"
  )
)

write.csv(
  summary,
  file.path(outdir, "19_run_summary.csv"),
  row.names = FALSE
)

writeLines(
  c(
    paste0("Run time: ", format(Sys.time(), tz = "UTC"), " UTC"),
    paste0("Foreground file SHA-256: ", sha256(foreground_file)),
    paste0("Ortholog map SHA-256: ", actual_map_sha256),
    "Ortholog map: Orthofinder_blast_merge_Hs_230628_MapIDS.csv",
    "GO key type: ENSEMBL",
    "GO minGSSize: 3",
    "GO maxGSSize: 800",
    "KEGG organism: hsa",
    "KEGG key type: ncbi-geneid",
    "KEGG minGSSize: 1",
    "Multiple-testing adjustment: BH",
    "Custom universe supplied: FALSE",
    "All unique valid human Ensembl mappings were retained.",
    "This run uses the installed org.Hs.eg.db annotation snapshot."
  ),
  file.path(outdir, "20_METHODS_AND_PROVENANCE.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(outdir, "21_sessionInfo.txt")
)

message("===== RESULT SUMMARY =====")
print(summary, row.names = FALSE)

message("===== HISTORICAL COUNT COMPARISON =====")
print(comparison_summary, row.names = FALSE)

message("Saved authoritative 372-gene ORA results to: ", outdir)
