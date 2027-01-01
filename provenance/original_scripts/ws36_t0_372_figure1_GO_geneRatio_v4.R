#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))

root <- file.path(
  Sys.getenv("HOME"),
  "Desktop/Manuscripts/WS36/WS36_reproducibility_working"
)

out <- file.path(root, "results/t0_372_enrichment")

fig <- read.csv(
  file.path(out, "28_Figure1_v3_GO_displayed_terms.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(nrow(fig) == 8L)
stopifnot(all(fig$p.adjust < 0.05))
stopifnot(all(is.finite(fig$GeneRatio_numeric)))

# Highest GeneRatio at the top.
fig <- fig[
  order(fig$GeneRatio_numeric, decreasing = TRUE),
  ,
  drop = FALSE
]

fig$Description <- factor(
  fig$Description,
  levels = rev(fig$Description)
)

write.csv(
  fig,
  file.path(out, "29_Figure1_v4_GO_GeneRatio_order.csv"),
  row.names = FALSE
)

p <- ggplot(
  fig,
  aes(
    x = GeneRatio_numeric,
    y = Description,
    size = Count,
    color = p.adjust
  )
) +
  geom_point() +
  scale_size_continuous(
    range = c(4, 10),
    name = "Count"
  ) +
  scale_color_gradient(
    low = "red",
    high = "blue",
    name = "p.adjust"
  ) +
  scale_x_continuous(
    labels = function(x) sprintf("%.2f", x),
    expand = expansion(mult = c(0.03, 0.08))
  ) +
  labs(
    x = "GeneRatio",
    y = NULL
  ) +
  theme_bw(
    base_family = "Arial",
    base_size = 10
  ) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),

    axis.text.x = element_text(
      size = 10,
      face = "bold",
      color = "black"
    ),
    axis.text.y = element_text(
      size = 10,
      face = "bold",
      color = "black"
    ),
    axis.title.x = element_text(
      size = 10,
      face = "bold",
      color = "black"
    ),
    legend.title = element_text(
      size = 10,
      face = "bold",
      color = "black"
    ),
    legend.text = element_text(
      size = 10,
      face = "bold",
      color = "black"
    ),
    legend.position = "right",
    plot.margin = margin(8, 8, 8, 8)
  )

pdf_file <- file.path(
  out,
  "WS36_Figure1_T0_372_GO_GeneRatio_v4.pdf"
)

png_file <- file.path(
  out,
  "WS36_Figure1_T0_372_GO_GeneRatio_v4.png"
)

ggsave(
  pdf_file,
  p,
  width = 7.2,
  height = 4.8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(
    png_file,
    width = 7.2,
    height = 4.8,
    units = "in",
    res = 600,
    background = "white"
  )
  print(p)
  dev.off()
} else {
  ggsave(
    png_file,
    p,
    width = 7.2,
    height = 4.8,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}

cat("===== FIGURE 1 V4 =====\n")
cat("GO only\n")
cat("Order: highest GeneRatio at top\n")
cat("Text: bold 10 pt Arial\n\n")

print(
  fig[
    ,
    c(
      "Description",
      "GeneRatio",
      "GeneRatio_numeric",
      "Count",
      "p.adjust"
    )
  ],
  row.names = FALSE
)

cat("\nPNG: ", png_file, "\n", sep = "")
cat("PDF: ", pdf_file, "\n", sep = "")
