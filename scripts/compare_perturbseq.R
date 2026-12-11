# Compare CellGemma K562 CRISPR KO predictions with Replogle et al. 2022 genome-wide
# Perturb-seq (K562 CRISPRi, pseudobulk z-scores vs non-targeting controls).
#
# For each <pred-dir>/k562_crispr_<GENE>.csv, the predicted UP and DOWN genes are used as
# gene sets and tested against the full observed Perturb-seq ranking for <GENE> with fgsea.
#
# Usage:
#   /usr/bin/Rscript scripts/compare_perturbseq.R <K562_gwps_normalized_bulk_01.h5ad> \
#     [--pred-dir=data/hif] [--outdir=results/perturbseq_comparison/<pred-dir name>] \
#     [--highlight-file=data/kegg_hsa04066_genes.txt | --highlight-regex=<regex>] \
#     [--highlight-name=hsa04066]
#
# Highlighted genes are labelled in the predicted vs observed scatter plots.

script_dir <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)
)))
source(file.path(script_dir, "perturbseq_utils.R"))
suppressPackageStartupMessages({
  library(cowplot)
  library(ggrepel)
  library(fgsea)
})

opt <- parse_args(list(
  `pred-dir` = "data/hif",
  outdir = "",
  `highlight-file` = "",
  `highlight-regex` = "",
  `highlight-name` = ""
))
pred_dir <- opt$`pred-dir`
outdir <- if (opt$outdir != "") {
  opt$outdir
} else {
  file.path("results/perturbseq_comparison", basename(pred_dir))
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Default highlight: KEGG hsa04066 (HIF-1 signalling)
if (opt$`highlight-file` == "" && opt$`highlight-regex` == "") {
  opt$`highlight-file` <- "data/kegg_hsa04066_genes.txt"
  if (opt$`highlight-name` == "") opt$`highlight-name` <- "hsa04066"
}
is_highlight <- function(genes) {
  if (opt$`highlight-regex` != "") {
    str_detect(genes, opt$`highlight-regex`)
  } else {
    genes %in% str_subset(read_lines(opt$`highlight-file`), "^#", negate = TRUE)
  }
}
highlight_name <- if (opt$`highlight-name` != "") opt$`highlight-name` else
  "highlight"

ps <- load_perturbseq(opt$h5ad)

# ---- Predictions -----------------------------------------------------------------
pred_files <- list.files(pred_dir, "^k562_crispr_.*\\.csv$", full.names = TRUE)
if (length(pred_files) == 0) stop("No k562_crispr_*.csv files in ", pred_dir)

results <- list()
scatter_data <- list()

for (f in pred_files) {
  ko <- ko_from_file(f)
  # Several guides can target one gene: take the one with the strongest knockdown
  pert <- match_perturbation(ps, ko)
  if (nrow(pert) == 0) {
    message("Skipping ", ko, ": not perturbed in the Perturb-seq data")
    next
  }
  message("Comparing ", ko, " (", pert$gene_transcript, ")")

  z <- observed_profile(ps, pert$col)
  # Exclude the KO'd gene itself: its own knockdown is trivially "predicted"
  pred <- read_csv(f, show_col_types = FALSE) |>
    filter(!toupper(gene) %in% c(ko, names(ko_aliases)[ko_aliases == ko]))
  sets <- list(
    UP = intersect(pred$gene[pred$direction == "UP"], names(z)),
    DOWN = intersect(pred$gene[pred$direction == "DOWN"], names(z))
  )

  set.seed(42)
  gsea <- suppressWarnings(fgseaMultilevel(sets, z, minSize = 5, eps = 0))

  results[[ko]] <- as_tibble(gsea) |>
    select(direction = pathway, size, ES, NES, pval) |>
    mutate(
      ko = ko,
      n_predicted = lengths(sets[direction]) + 0L,
      perturbation = pert$gene_transcript,
      n_cells = pert$n_cells,
      remaining_expr = pert$remaining_expr,
      energy_p = pert$energy_p,
      n_de_genes = pert$n_de_genes,
      .before = 1
    )

  sc <- pred |>
    select(gene, direction, delta_log_expr) |>
    inner_join(tibble(gene = names(z), observed_z = z), by = "gene") |>
    mutate(ko = ko, highlighted = is_highlight(gene))
  scatter_data[[ko]] <- sc

  # ---- Per-KO figure: enrichment curves + predicted vs observed scatter ----------
  enr <- map(c("UP", "DOWN"), function(d) {
    res <- gsea[gsea$pathway == d, ]
    plotEnrichment(sets[[d]], z) +
      labs(
        title = sprintf("Predicted %s genes (n = %d)", d, length(sets[[d]])),
        subtitle = sprintf("NES = %.2f, p = %.2g", res$NES, res$pval),
        x = "Rank in observed Perturb-seq profile",
        y = "Enrichment score"
      ) +
      theme_cowplot(11)
  })

  rho <- cor.test(
    sc$delta_log_expr,
    sc$observed_z,
    method = "spearman",
    exact = FALSE
  )
  p_scatter <- ggplot(sc, aes(delta_log_expr, observed_z, colour = direction)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(aes(shape = highlighted), size = 2) +
    geom_text_repel(
      data = filter(sc, highlighted),
      aes(label = gene),
      size = 3,
      show.legend = FALSE
    ) +
    scale_colour_manual(values = c(UP = "#B2182B", DOWN = "#2166AC")) +
    scale_shape_manual(
      values = c(`FALSE` = 16, `TRUE` = 17),
      name = highlight_name,
      drop = FALSE
    ) +
    labs(
      title = "Predicted vs observed",
      subtitle = sprintf(
        "Spearman rho = %.2f, p = %.2g",
        rho$estimate,
        rho$p.value
      ),
      x = "CellGemma predicted change (log expr)",
      y = "Perturb-seq z-score"
    ) +
    theme_cowplot(11)

  title <- ggdraw() +
    draw_label(
      sprintf(
        "%s KO (CellGemma) vs %s CRISPRi (Perturb-seq): %d cells, %.0f%% mRNA left, energy-test p = %.2g",
        ko,
        ko,
        pert$n_cells,
        100 * pert$remaining_expr,
        pert$energy_p
      ),
      fontface = "bold",
      size = 12,
      x = 0,
      hjust = 0
    )
  fig <- plot_grid(
    title,
    plot_grid(
      enr[[1]],
      enr[[2]],
      p_scatter,
      nrow = 1,
      rel_widths = c(1, 1, 1.2)
    ),
    ncol = 1,
    rel_heights = c(0.08, 1)
  )
  ggsave(
    file.path(outdir, sprintf("%s_comparison.pdf", ko)),
    fig,
    width = 15,
    height = 5
  )
}

# ---- Summary across KOs ----------------------------------------------------------
res <- bind_rows(results) |>
  mutate(padj = p.adjust(pval, method = "BH"))
write_tsv(res, file.path(outdir, "fgsea_summary.tsv"))
write_tsv(
  bind_rows(scatter_data),
  file.path(outdir, "predicted_vs_observed.tsv")
)

ko_order <- res |>
  distinct(ko, energy_p) |>
  arrange(energy_p) |>
  pull(ko)

p_nes <- res |>
  mutate(
    ko = factor(ko, levels = rev(ko_order)),
    direction = factor(direction, levels = c("UP", "DOWN"))
  ) |>
  ggplot(aes(NES, ko)) +
  geom_vline(xintercept = 0, colour = "grey70") +
  # Dumbbell: grey segment joins the UP and DOWN set of each KO
  geom_line(aes(group = ko), colour = "grey60", linewidth = 0.8) +
  geom_point(
    aes(fill = direction, size = -log10(pval)),
    shape = 21,
    colour = "white",
    stroke = 0.6,
    alpha = 0.85
  ) +
  scale_fill_manual(
    values = c(UP = "#B2182B", DOWN = "#2166AC"),
    name = "Predicted set"
  ) +
  scale_size_continuous(
    name = "-log10 p",
    range = c(2, 6),
    limits = c(0, NA),
    breaks = c(1.3, 5, 10),
    labels = c("1.3 (p = 0.05)", "5", "10")
  ) +
  guides(
    fill = guide_legend(override.aes = list(size = 4), order = 1),
    size = guide_legend(override.aes = list(fill = "grey40"), order = 2)
  ) +
  scale_x_continuous(limits = c(-1, 1) * max(2.5, abs(res$NES))) +
  labs(
    x = "NES in observed Perturb-seq profile\n(expected: UP > 0, DOWN < 0)",
    y = NULL
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom", legend.box = "vertical")

p_strength <- res |>
  distinct(ko, energy_p, n_de_genes, remaining_expr) |>
  mutate(ko = factor(ko, levels = rev(ko_order))) |>
  ggplot(aes(-log10(energy_p), ko)) +
  geom_col(fill = "grey60", width = 0.6) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "Perturb-seq effect\n-log10 energy-test p", y = NULL) +
  theme_cowplot(11) +
  theme(axis.text.y = element_blank())

summary_fig <- plot_grid(
  p_nes,
  p_strength,
  nrow = 1,
  rel_widths = c(1.6, 1),
  align = "h",
  axis = "tb"
)
ggsave(
  file.path(outdir, "summary_nes.pdf"),
  summary_fig,
  width = 9,
  height = 2.5 + 0.5 * length(ko_order)
)

print(res, width = Inf)
message("Results written to ", outdir)
