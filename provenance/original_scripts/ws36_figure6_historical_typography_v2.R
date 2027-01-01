#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly=TRUE)

input <- args[1]
out <- args[2]

if (!file.exists(input)) {
  stop("Missing historical Figure 6 data: ", input)
}

dir.create(
  out,
  recursive=TRUE,
  showWarnings=FALSE
)

x <- read.csv(
  input,
  check.names=FALSE,
  stringsAsFactors=FALSE
)

required <- c(
  "treatment",
  "source",
  "historical_position",
  "historical_sign",
  "reconstructed_score",
  "reconstructed_sign"
)

missing_columns <- setdiff(required,names(x))

if (length(missing_columns)) {
  stop(
    "Missing columns: ",
    paste(missing_columns,collapse=", ")
  )
}

conditions <- c(
  "4hA",
  "24hA",
  "2hR",
  "24hR"
)

panel_titles <- c(
  "4hA"="4 h anoxia",
  "24hA"="24 h anoxia",
  "2hR"="2 h recovery",
  "24hR"="24 h recovery"
)

letters <- c(
  "4hA"="A",
  "24hA"="B",
  "2hR"="C",
  "24hR"="D"
)

# Validate the frozen historical inventory.
if (nrow(x) != 80L) {
  stop(
    "Expected exactly 80 historical TF records; found ",
    nrow(x)
  )
}

counts <- table(x$treatment)

if (
  !setequal(names(counts),conditions) ||
  any(counts[conditions] != 20L)
) {
  stop(
    "Expected exactly 20 historical TFs in each condition. Counts: ",
    paste(
      names(counts),
      counts,
      sep="=",
      collapse=", "
    )
  )
}

if (anyDuplicated(x[,c("treatment","source")])) {
  stop("Duplicate treatment/source records detected")
}

if (any(!is.finite(x$reconstructed_score))) {
  stop("Non-finite reconstructed activity score detected")
}

if (any(x$historical_position < 1L | x$historical_position > 20L)) {
  stop("Historical positions must be between 1 and 20")
}

if (
  any(
    sign(x$reconstructed_score) !=
      ifelse(x$historical_sign=="positive",1,-1)
  )
) {
  stop("Historical sign and reconstructed score disagree")
}

x$treatment <- factor(
  x$treatment,
  levels=conditions
)

x$state <- ifelse(
  x$reconstructed_score >= 0,
  "Positive inferred activity",
  "Negative inferred activity"
)

x$state <- factor(
  x$state,
  levels=c(
    "Negative inferred activity",
    "Positive inferred activity"
  )
)

cols <- c(
  "Positive inferred activity"="#D92F2F",
  "Negative inferred activity"="#3F83BF"
)

# Preserve an explicit audit copy of exactly what is plotted.
plot_data <- x %>%
  arrange(
    treatment,
    historical_position
  )

write.csv(
  plot_data,
  file.path(
    out,
    "WS36_Figure6_historical_80_TF_plot_data_v2.csv"
  ),
  row.names=FALSE
)

make_panel <- function(dat,code) {

  dat <- dat %>%
    arrange(
      desc(historical_position)
    ) %>%
    mutate(
      source=factor(
        source,
        levels=source
      )
    )

  ggplot(
    dat,
    aes(
      x=reconstructed_score,
      y=source,
      fill=state
    )
  ) +
    geom_col(
      width=.86,
      color="grey40",
      linewidth=.28
    ) +
    geom_vline(
      xintercept=0,
      color="grey30",
      linewidth=.45
    ) +
    scale_fill_manual(
      values=cols,
      drop=FALSE
    ) +
    labs(
      title=unname(panel_titles[code]),
      x="Mean inferred TF activity",
      y="Transcription factor",
      tag=unname(letters[code])
    ) +
    theme_classic(
      base_size=10,
      base_family="Helvetica"
    ) +
    theme(
      axis.text.x=element_text(
        size=9.5,
        face="bold",
        color="black"
      ),
      axis.text.y=element_text(
        size=9.5,
        face="bold",
        color="black"
      ),
      axis.title.x=element_text(
        size=10,
        face="bold",
        color="black",
        margin=margin(t=5)
      ),
      axis.title.y=element_text(
        size=10,
        face="bold",
        color="black",
        margin=margin(r=5)
      ),
      plot.tag=element_text(
        size=14,
        face="bold",
        family="Helvetica"
      ),
      plot.tag.position=c(0.01,1.02),
      plot.title=element_text(
        size=11,
        face="bold",
        hjust=.5,
        family="Helvetica",
        margin=margin(b=5)
      ),
      plot.margin=margin(
        t=8,
        r=9,
        b=8,
        l=9,
        unit="pt"
      ),
      legend.position="none"
    )
}

pA <- make_panel(
  filter(x,treatment=="4hA"),
  "4hA"
)

pB <- make_panel(
  filter(x,treatment=="24hA"),
  "24hA"
)

pC <- make_panel(
  filter(x,treatment=="2hR"),
  "2hR"
)

pD <- make_panel(
  filter(x,treatment=="24hR"),
  "24hR"
)

combined <-
  (pA | pB) /
  (pC | pD) +
  plot_layout(
    widths=c(1,1),
    heights=c(1,1)
  )

pdf_file <- file.path(
  out,
  "WS36_Figure6_CollecTRI_historical_manuscript_v2.pdf"
)

png_file <- file.path(
  out,
  "WS36_Figure6_CollecTRI_historical_manuscript_v2_FOR_WORD.png"
)

ggsave(
  pdf_file,
  combined,
  width=7.2,
  height=7.4,
  units="in",
  bg="white",
  limitsize=FALSE
)

if (requireNamespace("ragg",quietly=TRUE)) {
  ggsave(
    png_file,
    combined,
    width=7.2,
    height=7.4,
    units="in",
    dpi=600,
    device=ragg::agg_png,
    bg="white",
    limitsize=FALSE
  )
} else {
  ggsave(
    png_file,
    combined,
    width=7.2,
    height=7.4,
    units="in",
    dpi=600,
    bg="white",
    limitsize=FALSE
  )
}

cat("===== FIGURE 6 HISTORICAL TYPOGRAPHY V2 =====\n")
cat("Input records:",nrow(x),"\n")
cat(
  "Records per treatment:",
  paste(
    conditions,
    as.integer(counts[conditions]),
    sep="=",
    collapse=", "
  ),
  "\n"
)
cat("TF selection: frozen historical positions\n")
cat("TF activity: reconstructed_score from historical audit\n")
cat("PDF:",pdf_file,"\n")
cat("PNG:",png_file,"\n")
