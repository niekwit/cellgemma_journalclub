# Are ZNF genes upregulated after HUSH-complex KO?
#
# 1. Observed: for each KO in <pred-dir> (and the negative-control KOs in <control-dir>),
#    test the ZNF gene set against the matching Perturb-seq profile with fgsea, and rank
#    the mean ZNF z-score against all ~11,000 perturbations in the screen.
# 2. Predicted: count ZNF genes among CellGemma's predicted UP and DOWN genes.
#
# ZNF genes: symbols matching znf_regex in perturbseq_utils.R (ZNF/ZFP/ZSCAN/ZKSCAN/ZIK/ZIM).
#
# Usage:
#   /usr/bin/Rscript scripts/znf_perturbseq.R <K562_gwps_normalized_bulk_01.h5ad> \
#     [--pred-dir=data/hush] [--control-dir=data/hif] [--outdir=results/znf_hush]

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
  `pred-dir` = "data/hush",
  `control-dir` = "data/hif",
  outdir = "results/znf_hush"
))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

ps <- load_perturbseq(opt$h5ad)
znf_rows <- which(str_detect(ps$readout_genes, znf_regex))
znf_genes <- ps$readout_genes[znf_rows]
message(length(znf_genes), " ZNF genes measured in Perturb-seq")

# Chromosome of each ZNF gene (KZFP genes cluster on chr19)
# (from the cytoband, e.g. "19q13.43"; the CHR column is deprecated)
znf_chr <- suppressMessages(AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = znf_genes,
  keytype = "SYMBOL",
  column = "MAP",
  multiVals = "first"
)) |>
  str_extract("^[0-9XY]+") |>
  setNames(znf_genes)

# ---- KOs to test -----------------------------------------------------------------
ko_files <- bind_rows(
  tibble(
    file = list.files(
      opt$`pred-dir`,
      "^k562_crispr_.*\\.csv$",
      full.names = TRUE
    ),
    group = "HUSH"
  ),
  tibble(
    file = list.files(
      opt$`control-dir`,
      "^k562_crispr_.*\\.csv$",
      full.names = TRUE
    ),
    group = "Control (HIF pathway)"
  )
) |>
  mutate(ko = map_chr(file, ko_from_file))
dup_kos <- unique(ko_files$ko[duplicated(ko_files$ko)])
if (length(dup_kos) > 0) {
  stop(
    "KOs found more than once in --pred-dir and --control-dir: ",
    paste(dup_kos, collapse = ", ")
  )
}

kos <- ko_files |>
  mutate(pert = map(ko, \(k) match_perturbation(ps, k))) |>
  filter(map_int(pert, nrow) == 1) |>
  unnest(pert)
skipped <- setdiff(ko_files$ko, kos$ko)
if (length(skipped) > 0) {
  message(
    "Not perturbed in the Perturb-seq data: ",
    paste(skipped, collapse = ", ")
  )
}

# ---- 1a. Mean ZNF z-score in every perturbation (background distribution) ---------
znf_z <- h5read(ps$h5ad, "X", index = list(znf_rows, NULL))
# A few gene/perturbation pairs have infinite or missing z-scores: leave them out
message(sum(!is.finite(znf_z)), " non-finite ZNF z-scores set to NA")
znf_z[!is.finite(znf_z)] <- NA
background <- ps$perts |>
  mutate(mean_znf_z = colMeans(znf_z, na.rm = TRUE)) |>
  mutate(percentile = 100 * percent_rank(mean_znf_z))

# ---- 1b. fgsea of the ZNF set in each tested KO ----------------------------------
gsea <- map(seq_len(nrow(kos)), function(i) {
  z <- observed_profile(ps, kos$col[i])
  set.seed(42)
  r <- suppressWarnings(fgseaMultilevel(
    list(ZNF = intersect(znf_genes, names(z))),
    z,
    minSize = 5,
    eps = 0
  ))
  tibble(ko = kos$ko[i], size = r$size, NES = r$NES, pval = r$pval, z = list(z))
}) |>
  bind_rows() |>
  mutate(padj = p.adjust(pval, method = "BH"))

# ---- 2. ZNF genes among CellGemma predictions ------------------------------------
pred <- ko_files |>
  mutate(data = map(file, \(f) read_csv(f, show_col_types = FALSE))) |>
  select(ko, data) |>
  unnest(data) |>
  filter(str_detect(gene, znf_regex))
# Factor so that both directions get a column, even with no ZNF predictions in one
pred_counts <- pred |>
  mutate(direction = factor(direction, levels = c("UP", "DOWN"))) |>
  count(ko, direction) |>
  pivot_wider(
    names_from = direction,
    values_from = n,
    names_prefix = "predicted_znf_",
    names_expand = TRUE,
    values_fill = 0L
  )

summary <- kos |>
  select(
    ko,
    group,
    perturbation = gene_transcript,
    n_cells,
    remaining_expr,
    energy_p,
    n_de_genes
  ) |>
  left_join(select(gsea, ko, n_znf = size, NES, pval, padj), by = "ko") |>
  left_join(
    background |>
      filter(gene_transcript %in% kos$gene_transcript) |>
      select(perturbation = gene_transcript, mean_znf_z, percentile),
    by = "perturbation"
  ) |>
  left_join(pred_counts, by = "ko") |>
  mutate(across(starts_with("predicted_znf_"), \(x) replace_na(x, 0L))) |>
  arrange(group, desc(NES))
write_tsv(summary, file.path(opt$outdir, "znf_summary.tsv"))
write_tsv(
  select(
    background,
    gene_transcript,
    target,
    n_cells,
    energy_p,
    mean_znf_z,
    percentile
  ),
  file.path(opt$outdir, "mean_znf_z_all_perturbations.tsv")
)
write_tsv(pred, file.path(opt$outdir, "znf_genes_in_predictions.tsv"))

# ---- Figures ---------------------------------------------------------------------
group_cols <- c(HUSH = "#B2182B", `Control (HIF pathway)` = "grey40")

# A. Where do the KOs fall among all perturbations?
# Stagger the HUSH labels vertically so close lines stay readable
ymax <- max(
  hist(background$mean_znf_z, breaks = 150, plot = FALSE)$counts,
  na.rm = TRUE
)
hush_labels <- summary |>
  filter(group == "HUSH") |>
  arrange(mean_znf_z) |>
  mutate(y = ymax * (1.05 - 0.08 * (row_number() - 1)))
p_bg <- ggplot(background, aes(mean_znf_z)) +
  geom_histogram(bins = 150, fill = "grey80") +
  geom_vline(
    data = summary,
    aes(xintercept = mean_znf_z, colour = group),
    linewidth = 0.5
  ) +
  geom_label(
    data = hush_labels,
    aes(x = mean_znf_z, y = y, label = ko, colour = group),
    hjust = 0,
    size = 3,
    linewidth = 0,
    label.padding = unit(0.1, "lines"),
    fill = alpha("white", 0.8),
    show.legend = FALSE
  ) +
  scale_colour_manual(values = group_cols, name = NULL) +
  # Zoom on the bulk of the distribution; the long right tail is in the TSV
  coord_cartesian(
    xlim = quantile(background$mean_znf_z, c(0.001, 0.995), na.rm = TRUE)
  ) +
  labs(
    title = "Mean ZNF z-score in all Perturb-seq perturbations",
    subtitle = sprintf(
      "%d perturbations, %d ZNF genes measured",
      nrow(background),
      length(znf_genes)
    ),
    x = "Mean z-score of ZNF genes (vs non-targeting controls)",
    y = "Perturbations"
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom")

# B. fgsea NES of the ZNF set per KO
p_nes <- summary |>
  mutate(ko = fct_reorder(ko, NES)) |>
  ggplot(aes(NES, ko, fill = group, size = -log10(pval))) +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(shape = 21, colour = "white", stroke = 0.6) +
  scale_fill_manual(values = group_cols, name = NULL) +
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
  labs(
    title = "ZNF gene set in observed Perturb-seq profile",
    subtitle = "NES > 0: ZNF genes upregulated",
    x = "NES",
    y = NULL
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom", legend.box = "vertical")

ggsave(
  file.path(opt$outdir, "znf_summary.pdf"),
  plot_grid(p_bg, p_nes, nrow = 1, rel_widths = c(1.4, 1), labels = "AUTO"),
  width = 13,
  height = 5.5
)

# C. Enrichment curves for the HUSH KOs
hush <- gsea |> filter(ko %in% kos$ko[kos$group == "HUSH"])
p_enr <- map(seq_len(nrow(hush)), function(i) {
  pert <- kos[kos$ko == hush$ko[i], ]
  plotEnrichment(intersect(znf_genes, names(hush$z[[i]])), hush$z[[i]]) +
    labs(
      title = sprintf(
        "%s (%.0f%% mRNA left, %d cells)",
        hush$ko[i],
        100 * pert$remaining_expr,
        pert$n_cells
      ),
      subtitle = sprintf("NES = %.2f, p = %.2g", hush$NES[i], hush$pval[i]),
      x = "Rank in observed profile (up -> down)",
      y = "Enrichment score"
    ) +
    theme_cowplot(10)
})
ggsave(
  file.path(opt$outdir, "znf_enrichment_hush.pdf"),
  plot_grid(plotlist = p_enr, ncol = 3),
  width = 13,
  height = 4 * ceiling(length(p_enr) / 3)
)

# D. Heatmap of observed z-scores of ZNF genes in the HUSH KOs, with CellGemma calls
hm <- hush |>
  select(ko, z) |>
  mutate(z = map(z, \(v) tibble(gene = names(v), observed_z = unname(v)))) |>
  unnest(z) |>
  filter(gene %in% znf_genes) |>
  left_join(select(pred, ko, gene, direction), by = c("ko", "gene")) |>
  mutate(chr19 = if_else(znf_chr[gene] %in% "19", "chr19", "other chr"))
gene_order <- hm |>
  group_by(gene, chr19) |>
  summarise(m = mean(observed_z), .groups = "drop") |>
  arrange(chr19, m)
hm <- hm |>
  mutate(
    gene = factor(gene, levels = gene_order$gene),
    ko = factor(ko, levels = summary$ko[summary$group == "HUSH"])
  )
lim <- quantile(abs(hm$observed_z), 0.99)
p_hm <- ggplot(hm, aes(ko, gene, fill = pmax(pmin(observed_z, lim), -lim))) +
  geom_tile() +
  geom_point(
    data = filter(hm, !is.na(direction)),
    aes(shape = direction),
    fill = NA,
    size = 1.5
  ) +
  facet_grid(chr19 ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    limits = c(-lim, lim),
    name = "Perturb-seq\nz-score"
  ) +
  scale_shape_manual(
    values = c(UP = 2, DOWN = 6),
    name = "CellGemma\nprediction"
  ) +
  labs(x = NULL, y = sprintf("ZNF genes (n = %d)", length(unique(hm$gene)))) +
  theme_cowplot(10) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave(
  file.path(opt$outdir, "znf_heatmap_hush.pdf"),
  p_hm,
  width = 5,
  height = 8
)

print(as.data.frame(select(summary, -perturbation)), digits = 3)
message("Results written to ", opt$outdir)
