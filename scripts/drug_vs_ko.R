# Do CellGemma's PHD-inhibitor simulations agree with its EGLN KO simulations,
# and with the Perturb-seq screen?
#
# Roxadustat, daprodustat and DMOG all inhibit the EGLN/PHD prolyl hydroxylases,
# so their predicted response should resemble EGLN loss of function. Three tests:
#
# 1. HIF activation. Are HALLMARK_HYPOXIA genes (Liberzon et al. 2015,
#    doi:10.1016/j.cels.2015.12.004) enriched among the predicted UP genes? This
#    is the direct biological expectation for a PHD inhibitor and needs no
#    Perturb-seq.
# 2. Agreement between predictions. Pairwise similarity of the signed gene sets
#    of every prediction, drug and KO.
# 3. Connectivity Map query. Score each drug signature against all ~11,000 K562
#    perturbations and ask where the HIF degradation machinery (EGLN1/2/3, VHL,
#    CUL2, ELOB) ranks.
#
# IMPORTANT: the drug simulations are A549 and the Perturb-seq screen is K562, so
# test 3 crosses cell lines. The EGLN knockdowns also have almost no effect in
# K562 (energy p 0.08 to 0.83), so there is little there for a drug signature to
# match. Test 1 is the one that does not depend on either caveat.
#
# Usage:
#   /usr/bin/Rscript scripts/drug_vs_ko.R <K562_gwps_normalized_bulk_01.h5ad> \
#     [--pred-dirs=data/hif,data/hush] [--outdir=results/drug_vs_ko]

script_dir <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)
)))
source(file.path(script_dir, "perturbseq_utils.R"))
suppressPackageStartupMessages({
  library(cowplot)
  library(matrixStats)
  library(msigdbr)
})

opt <- parse_args(list(
  `pred-dirs` = "data/hif,data/hush",
  outdir = "results/drug_vs_ko",
  # CellGemma's tokenizer covers ~20K human protein-coding genes; that, not the
  # K562 readout, is the space its predictions are drawn from
  `universe-size` = "20000"
))
universe_size <- as.integer(opt$`universe-size`)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

ps <- load_perturbseq(opt$h5ad)
universe <- names(gene_row_index(ps))

# ---- Predictions: K562 CRISPR KOs and A549 drug treatments -----------------------
pred_files <- str_split_1(opt$`pred-dirs`, ",") |>
  map(\(d) tibble(file = list.files(d, "\\.csv$", full.names = TRUE))) |>
  bind_rows() |>
  mutate(
    base = basename(file),
    type = case_when(
      str_detect(base, "^k562_crispr_") ~ "KO (K562)",
      str_detect(base, "^a549_") ~ "Drug (A549)",
      .default = NA_character_
    ),
    label = if_else(
      type == "KO (K562)",
      map_chr(file, \(f) ko_from_file(f)),
      str_to_title(str_remove(str_remove(base, "^a549_"), "_[^_]*\\.csv$"))
    )
  ) |>
  filter(!is.na(type))

# Signatures are looked up by label (scan_signatures row names, Jaccard matrix
# dimnames, plot factor levels), so duplicates would silently resolve to the
# first prediction
dup <- unique(pred_files$label[duplicated(pred_files$label)])
if (length(dup) > 0) {
  stop(
    "The same prediction name appears more than once across --pred-dirs: ",
    paste(dup, collapse = ", ")
  )
}

preds <- pred_files |>
  mutate(
    sets = map2(file, label, function(f, lab) {
      p <- read_csv(f, show_col_types = FALSE) |>
        filter(
          !toupper(gene) %in%
            c(toupper(lab), names(ko_aliases)[ko_aliases == toupper(lab)])
        )
      list(
        up = intersect(p$gene[p$direction == "UP"], universe),
        down = intersect(p$gene[p$direction == "DOWN"], universe),
        up_all = p$gene[p$direction == "UP"],
        down_all = p$gene[p$direction == "DOWN"]
      )
    })
  )
message(
  nrow(preds),
  " predictions: ",
  sum(preds$type == "Drug (A549)"),
  " drug, ",
  sum(preds$type == "KO (K562)"),
  " KO"
)

# ---- Test 1: HIF activation in the predictions -----------------------------------
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
hypoxia <- unique(hallmark$gene_symbol[hallmark$gs_name == "HALLMARK_HYPOXIA"])
kegg_hif <- str_subset(
  read_lines("data/kegg_hsa04066_genes.txt"),
  "^#",
  negate = TRUE
)
message(
  length(hypoxia),
  " HALLMARK_HYPOXIA and ",
  length(kegg_hif),
  " KEGG hsa04066 genes; universe ",
  universe_size
)

# Fisher test on the full predicted lists. The A549 drug predictions are not
# restricted to the K562 readout here: this test does not use the screen.
enrich <- function(genes, set) {
  a <- length(intersect(genes, set))
  tab <- matrix(
    c(
      a,
      length(genes) - a,
      length(set) - a,
      universe_size - length(genes) - length(set) + a
    ),
    nrow = 2
  )
  ft <- fisher.test(tab, alternative = "greater")
  tibble(
    n_tested = length(genes),
    n_hit = a,
    expected = length(genes) * length(set) / universe_size,
    odds_ratio = unname(ft$estimate),
    pval = ft$p.value,
    hits = paste(sort(intersect(genes, set)), collapse = " ")
  )
}

hif_enrichment <- preds |>
  mutate(
    res = map(sets, function(s) {
      bind_rows(
        mutate(
          enrich(s$up_all, hypoxia),
          direction = "UP",
          gene_set = "HALLMARK_HYPOXIA"
        ),
        mutate(
          enrich(s$down_all, hypoxia),
          direction = "DOWN",
          gene_set = "HALLMARK_HYPOXIA"
        ),
        mutate(
          enrich(s$up_all, kegg_hif),
          direction = "UP",
          gene_set = "KEGG hsa04066"
        ),
        mutate(
          enrich(s$down_all, kegg_hif),
          direction = "DOWN",
          gene_set = "KEGG hsa04066"
        )
      )
    })
  ) |>
  select(label, type, res) |>
  unnest(res) |>
  group_by(gene_set) |>
  mutate(padj = p.adjust(pval, method = "BH")) |>
  ungroup() |>
  arrange(gene_set, direction, pval)
write_tsv(hif_enrichment, file.path(opt$outdir, "hif_enrichment.tsv"))

# ---- Test 2: agreement between predictions ---------------------------------------
signed_set <- function(s) c(paste0("+", s$up_all), paste0("-", s$down_all))
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

sig_sets <- set_names(map(preds$sets, signed_set), preds$label)
jac <- outer(
  names(sig_sets),
  names(sig_sets),
  Vectorize(\(a, b) jaccard(sig_sets[[a]], sig_sets[[b]]))
)
dimnames(jac) <- list(names(sig_sets), names(sig_sets))
write_tsv(
  as_tibble(jac, rownames = "prediction"),
  file.path(opt$outdir, "prediction_jaccard.tsv")
)

pred_type <- set_names(preds$type, preds$label)
egln <- c("EGLN1", "EGLN2", "EGLN3")
drugs <- preds$label[preds$type == "Drug (A549)"]
pair_groups <- combn(names(sig_sets), 2, simplify = FALSE) |>
  map(\(p) {
    tibble(
      a = p[1],
      b = p[2],
      jaccard = jac[p[1], p[2]],
      comparison = case_when(
        all(p %in% drugs) ~ "drug vs drug",
        any(p %in% drugs) & any(p %in% egln) ~ "drug vs EGLN KO",
        any(p %in% drugs) ~ "drug vs other KO",
        all(p %in% egln) ~ "EGLN vs EGLN KO",
        .default = "KO vs KO"
      )
    )
  }) |>
  bind_rows()
write_tsv(pair_groups, file.path(opt$outdir, "prediction_pairs.tsv"))

# ---- Test 3: Connectivity Map query of the drug signatures -----------------------
message("Scoring every perturbation against each prediction")
scores <- scan_signatures(ps, set_names(preds$sets, preds$label))

machinery <- c(
  "EGLN1",
  "EGLN2",
  "EGLN3",
  "VHL",
  "CUL2",
  "ELOB",
  "ELOC",
  "HIF1A",
  "EPAS1",
  "ARNT"
)
strong_cols <- which(ps$perts$energy_p < 0.05)

cmap <- map(preds$label, function(lab) {
  map(machinery, function(g) {
    pert <- match_perturbation(ps, g)
    if (nrow(pert) == 0) {
      return(NULL)
    }
    s <- scores[lab, pert$col]
    ref <- union(strong_cols, pert$col)
    tibble(
      prediction = lab,
      type = pred_type[[lab]],
      target = g,
      perturbation = pert$gene_transcript,
      energy_p = pert$energy_p,
      n_de_genes = pert$n_de_genes,
      score = s,
      percentile = 100 * mean(scores[lab, ref] <= s),
      rank = sum(scores[lab, ref] > s) + 1L,
      n_ref = length(ref)
    )
  }) |>
    bind_rows()
}) |>
  bind_rows()
write_tsv(cmap, file.path(opt$outdir, "cmap_query.tsv"))

# ---- Figures ---------------------------------------------------------------------
type_cols <- c(`Drug (A549)` = "#E08214", `KO (K562)` = "#2166AC")

# 1. Hypoxia enrichment
p_hyp <- hif_enrichment |>
  filter(gene_set == "HALLMARK_HYPOXIA") |>
  mutate(
    label = fct_reorder(
      label,
      if_else(direction == "UP", -log10(pval), 0),
      max
    ),
    direction = factor(direction, levels = c("UP", "DOWN"))
  ) |>
  ggplot(aes(n_hit, label, fill = type)) +
  geom_col(width = 0.7) +
  geom_vline(
    aes(xintercept = expected),
    data = ~ summarise(.x, expected = mean(expected), .by = direction),
    linetype = "dashed",
    colour = "grey40"
  ) +
  # Name the genes: which hypoxia genes are hit matters as much as how many
  geom_text(
    aes(
      label = if_else(
        n_hit > 0,
        sprintf(
          "%s%s",
          hits,
          if_else(padj < 0.05, sprintf("  (q=%.3f)", padj), "")
        ),
        ""
      )
    ),
    hjust = -0.04,
    size = 2.5
  ) +
  facet_wrap(~direction) +
  scale_fill_manual(values = type_cols, name = NULL) +
  expand_limits(x = 26) +
  labs(
    title = "HALLMARK_HYPOXIA genes among the predicted genes",
    subtitle = "Dashed line: expected by chance. q: BH-adjusted Fisher p",
    x = "Hypoxia genes predicted",
    y = NULL
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom")
ggsave(
  file.path(opt$outdir, "hypoxia_enrichment.pdf"),
  p_hyp,
  width = 9,
  height = 6
)

# 2. Similarity between predictions
ord <- hclust(as.dist(1 - jac))$order
jac_df <- as_tibble(jac, rownames = "a") |>
  pivot_longer(-a, names_to = "b", values_to = "jaccard") |>
  mutate(
    a = factor(a, levels = rownames(jac)[ord]),
    b = factor(b, levels = rownames(jac)[ord])
  )
p_jac <- ggplot(jac_df, aes(a, b, fill = jaccard)) +
  geom_tile() +
  scale_fill_viridis_c(name = "Jaccard", limits = c(0, 1)) +
  labs(
    title = "Similarity between CellGemma predictions",
    subtitle = "Signed gene sets; drug simulations are A549, KOs are K562",
    x = NULL,
    y = NULL
  ) +
  theme_cowplot(10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_grp <- pair_groups |>
  mutate(comparison = fct_reorder(comparison, jaccard)) |>
  ggplot(aes(comparison, jaccard)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.5) +
  geom_jitter(width = 0.12, size = 1.3, alpha = 0.7) +
  coord_flip() +
  labs(
    title = "Which predictions resemble each other?",
    x = NULL,
    y = "Jaccard of signed gene sets"
  ) +
  theme_cowplot(10)

ggsave(
  file.path(opt$outdir, "prediction_similarity.pdf"),
  plot_grid(p_jac, p_grp, nrow = 1, rel_widths = c(1.3, 1), labels = "AUTO"),
  width = 14,
  height = 6
)

# 3. Connectivity Map query
p_cmap <- cmap |>
  mutate(
    target = fct_reorder(target, percentile, mean),
    prediction = fct_reorder(prediction, percentile, mean)
  ) |>
  ggplot(aes(percentile, target, fill = type)) +
  geom_vline(xintercept = c(5, 95), linetype = "dashed", colour = "grey60") +
  geom_point(shape = 21, size = 3, colour = "white") +
  facet_wrap(~prediction) +
  scale_fill_manual(values = type_cols, name = NULL) +
  coord_cartesian(xlim = c(0, 100)) +
  labs(
    title = "Each prediction queried against the K562 Perturb-seq screen",
    subtitle = paste(
      "Percentile of the HIF machinery knockdowns among",
      length(strong_cols),
      "perturbations with a real effect"
    ),
    x = "Percentile",
    y = NULL
  ) +
  theme_cowplot(9) +
  theme(legend.position = "bottom")
ggsave(
  file.path(opt$outdir, "cmap_query.pdf"),
  p_cmap,
  width = 13,
  height = 9
)

cat("\n-- HALLMARK_HYPOXIA in predicted UP genes --\n")
print(
  as.data.frame(
    hif_enrichment |>
      filter(gene_set == "HALLMARK_HYPOXIA", direction == "UP") |>
      select(label, type, n_tested, n_hit, expected, odds_ratio, pval, padj)
  ),
  digits = 3
)
cat("\n-- Prediction similarity by comparison --\n")
print(
  as.data.frame(
    pair_groups |>
      group_by(comparison) |>
      summarise(n = n(), median_jaccard = median(jaccard), max = max(jaccard))
  ),
  digits = 3
)
message("Results written to ", opt$outdir)
