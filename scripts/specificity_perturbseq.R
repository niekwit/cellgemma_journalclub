# How specific (as opposed to generic) are CellGemma's K562 KO predictions?
#
# Three tests against the Replogle et al. 2022 K562 Perturb-seq screen:
#
# 1. Specificity scan. Score every perturbation in the screen against each
#    CellGemma prediction and ask where the matched KO ranks. This is a
#    Connectivity Map style query (Lamb et al. 2006, doi:10.1126/science.1132939;
#    Subramanian et al. 2017, doi:10.1016/j.cell.2017.10.049): a prediction that
#    only matches its own KO is specific, one that matches thousands of unrelated
#    perturbations is a generic "perturbed K562" signature.
# 2. Mean-response baseline. CellGemma is given the mean global response as part
#    of its prompt, so the floor is not random: it is that mean. The top/bottom
#    genes of the observed mean response are scored as a stand-in prediction and
#    compared with CellGemma's.
# 3. Redundancy. Pairwise similarity of the predictions, against pairwise
#    similarity of the corresponding observed profiles, using the same signed
#    top-45-up/45-down set construction for both.
#
# Score: mean percentile rank of the predicted UP genes minus that of the
# predicted DOWN genes, within one perturbation's profile. Rank-based, so a
# perturbation with a globally large effect is not favoured.
#
# Usage:
#   /usr/bin/Rscript scripts/specificity_perturbseq.R <K562_gwps_normalized_bulk_01.h5ad> \
#     [--pred-dirs=data/hif,data/hush] [--outdir=results/specificity] [--strong-p=0.05]

script_dir <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)
)))
source(file.path(script_dir, "perturbseq_utils.R"))
suppressPackageStartupMessages({
  library(cowplot)
  library(matrixStats)
})

opt <- parse_args(list(
  `pred-dirs` = "data/hif,data/hush",
  outdir = "results/specificity",
  `strong-p` = "0.05"
))
strong_p <- as.numeric(opt$`strong-p`)
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

ps <- load_perturbseq(opt$h5ad)
n_genes <- length(ps$readout_genes)
n_perts <- nrow(ps$perts)

# Row index of each gene (first occurrence wins, as in observed_profile)
gene_rows <- setNames(seq_along(ps$readout_genes), ps$readout_genes)
gene_rows <- gene_rows[!duplicated(names(gene_rows))]

# ---- Predictions -----------------------------------------------------------------
pred_files <- str_split_1(opt$`pred-dirs`, ",") |>
  map(\(d) {
    tibble(
      file = list.files(d, "^k562_crispr_.*\\.csv$", full.names = TRUE),
      group = basename(d)
    )
  }) |>
  bind_rows() |>
  mutate(ko = map_chr(file, ko_from_file))

# Scores are looked up by KO name, so duplicates across directories would
# silently resolve to the first prediction and break the plot factor levels
dup <- unique(pred_files$ko[duplicated(pred_files$ko)])
if (length(dup) > 0) {
  stop(
    "The same KO appears in more than one --pred-dirs directory: ",
    paste(dup, collapse = ", ")
  )
}

preds <- pred_files |>
  mutate(
    sets = map2(file, ko, function(f, k) {
      # Exclude the KO'd gene itself: its own knockdown is trivially "predicted"
      p <- read_csv(f, show_col_types = FALSE) |>
        filter(!toupper(gene) %in% c(k, names(ko_aliases)[ko_aliases == k]))
      list(
        up = intersect(p$gene[p$direction == "UP"], names(gene_rows)),
        down = intersect(p$gene[p$direction == "DOWN"], names(gene_rows))
      )
    }),
    pert = map(ko, \(k) match_perturbation(ps, k))
  )
skipped <- preds$ko[map_int(preds$pert, nrow) == 0]
if (length(skipped) > 0) {
  message(
    "No matching perturbation (prediction kept, observed tests skipped): ",
    paste(skipped, collapse = ", ")
  )
}

matched <- preds |>
  filter(map_int(pert, nrow) == 1) |>
  unnest(pert)

strong_cols <- which(ps$perts$energy_p < strong_p)
message(
  n_perts,
  " perturbations, ",
  length(strong_cols),
  " with a real effect (energy p < ",
  strong_p,
  ")"
)

chunks <- split(seq_len(n_perts), ceiling(seq_len(n_perts) / 1000))

# ---- Pass 1: mean observed response over the perturbations with a real effect ----
message("Pass 1/2: mean response profile")
gene_sum <- numeric(n_genes)
for (cols in chunks) {
  keep <- intersect(cols, strong_cols)
  if (length(keep) == 0) next
  m <- h5read(ps$h5ad, "X", index = list(NULL, keep))
  m[!is.finite(m)] <- 0
  gene_sum <- gene_sum + rowSums(m)
}
mean_response <- gene_sum / length(strong_cols)
names(mean_response) <- ps$readout_genes
mean_response <- mean_response[names(gene_rows)]

# Stand-in prediction: the top and bottom genes of the mean response
n_each <- max(lengths(map(preds$sets, "up")))
ranked <- sort(mean_response, decreasing = TRUE)
baseline_sets <- list(
  up = names(head(ranked, n_each)),
  down = names(tail(ranked, n_each))
)

# ---- Pass 2: score every perturbation against every prediction -------------------
message(
  "Pass 2/2: scoring ",
  nrow(preds) + 1,
  " signatures x ",
  n_perts,
  " perturbations"
)
all_sets <- c(
  set_names(preds$sets, preds$ko),
  list(`Mean response` = baseline_sets)
)
scores <- matrix(
  NA_real_,
  nrow = length(all_sets),
  ncol = n_perts,
  dimnames = list(names(all_sets), ps$perts$gene_transcript)
)
for (cols in chunks) {
  m <- h5read(ps$h5ad, "X", index = list(NULL, cols))
  m[!is.finite(m)] <- 0
  # Percentile rank within each perturbation: 1 = most upregulated gene
  r <- colRanks(m, ties.method = "average", preserveShape = TRUE) / nrow(m)
  for (i in seq_along(all_sets)) {
    up <- gene_rows[all_sets[[i]]$up]
    down <- gene_rows[all_sets[[i]]$down]
    scores[i, cols] <- colMeans(r[up, , drop = FALSE]) -
      colMeans(r[down, , drop = FALSE])
  }
}

# ---- Test 1: where does the matched KO rank? -------------------------------------
rank_of <- function(ko, col, reference) {
  s <- scores[ko, reference]
  list(
    score = scores[ko, col],
    rank = sum(s > scores[ko, col]) + 1L,
    n = length(reference),
    percentile = 100 * mean(s <= scores[ko, col]),
    # `reference` includes the matched column, so this is already the inclusive
    # empirical tail probability: a unique best match gives 1/N, not 0
    p_emp = mean(s >= scores[ko, col])
  )
}

specificity <- matched |>
  mutate(
    # The matched perturbation is forced into the "strong" reference set so that
    # a KO with little effect can still be ranked against it
    all = map2(ko, col, \(k, j) rank_of(k, j, seq_len(n_perts))),
    strong = map2(ko, col, \(k, j) rank_of(k, j, union(strong_cols, j))),
    baseline_score = map_dbl(col, \(j) scores["Mean response", j])
  ) |>
  transmute(
    ko,
    group,
    perturbation = gene_transcript,
    n_cells,
    energy_p,
    n_de_genes,
    score = map_dbl(all, "score"),
    rank_all = map_int(all, "rank"),
    n_all = map_int(all, "n"),
    percentile_all = map_dbl(all, "percentile"),
    rank_strong = map_int(strong, "rank"),
    n_strong = map_int(strong, "n"),
    percentile_strong = map_dbl(strong, "percentile"),
    p_emp_strong = map_dbl(strong, "p_emp"),
    baseline_score,
    beats_baseline = score > baseline_score
  ) |>
  arrange(desc(percentile_strong))
write_tsv(specificity, file.path(opt$outdir, "specificity_summary.tsv"))

# The perturbations each prediction matches best
best_matches <- map(matched$ko, function(k) {
  o <- order(scores[k, ], decreasing = TRUE)[1:20]
  tibble(
    ko = k,
    place = seq_along(o),
    matched_perturbation = ps$perts$target[o] == k,
    perturbation = ps$perts$gene_transcript[o],
    energy_p = ps$perts$energy_p[o],
    score = scores[k, o]
  )
}) |>
  bind_rows()
write_tsv(best_matches, file.path(opt$outdir, "best_matches.tsv"))

cross <- scores[c(matched$ko, "Mean response"), matched$col]
colnames(cross) <- matched$ko
write_tsv(
  as_tibble(cross, rownames = "prediction"),
  file.path(opt$outdir, "cross_scores.tsv")
)

# ---- Test 3: redundancy ----------------------------------------------------------
signed_set <- function(up, down) c(paste0("+", up), paste0("-", down))
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

predicted_sets <- map(preds$sets, \(s) signed_set(s$up, s$down)) |>
  set_names(preds$ko)
observed_sets <- map(seq_len(nrow(matched)), function(i) {
  z <- sort(observed_profile(ps, matched$col[i]), decreasing = TRUE)
  signed_set(names(head(z, n_each)), names(tail(z, n_each)))
}) |>
  set_names(matched$ko)

pred_jaccard <- outer(
  names(predicted_sets),
  names(predicted_sets),
  Vectorize(\(a, b) jaccard(predicted_sets[[a]], predicted_sets[[b]]))
)
dimnames(pred_jaccard) <- list(names(predicted_sets), names(predicted_sets))

pairs <- combn(names(observed_sets), 2, simplify = FALSE) |>
  map(\(p) {
    tibble(
      a = p[1],
      b = p[2],
      predicted = jaccard(predicted_sets[[p[1]]], predicted_sets[[p[2]]]),
      observed = jaccard(observed_sets[[p[1]]], observed_sets[[p[2]]])
    )
  }) |>
  bind_rows()
write_tsv(pairs, file.path(opt$outdir, "redundancy_pairs.tsv"))

# The 66 pairs are not independent: each KO appears in 11 of them. Resample
# KOs, not pairs, and recompute the pairwise statistics within each resample.
obs_jaccard <- outer(
  names(observed_sets),
  names(observed_sets),
  Vectorize(\(a, b) jaccard(observed_sets[[a]], observed_sets[[b]]))
)
dimnames(obs_jaccard) <- list(names(observed_sets), names(observed_sets))

set.seed(42)
boot_diff <- replicate(2000, {
  ko_sample <- sample(names(observed_sets), replace = TRUE)
  ij <- combn(length(ko_sample), 2)
  # Drop self-pairs created by resampling the same KO twice
  keep <- ko_sample[ij[1, ]] != ko_sample[ij[2, ]]
  idx <- cbind(ko_sample[ij[1, keep]], ko_sample[ij[2, keep]])
  median(pred_jaccard[idx]) - median(obs_jaccard[idx])
})
boot_ci <- quantile(boot_diff, c(0.025, 0.975), na.rm = TRUE)
message(
  "Median Jaccard: predicted ",
  signif(median(pairs$predicted), 3),
  ", observed ",
  signif(median(pairs$observed), 3),
  "; difference ",
  signif(median(pairs$predicted) - median(pairs$observed), 3),
  " (95% CI ",
  signif(boot_ci[1], 3),
  " to ",
  signif(boot_ci[2], 3),
  ", KO-level bootstrap)"
)

# ---- Figures ---------------------------------------------------------------------
group_cols <- c(hif = "#2166AC", hush = "#B2182B")

# 1. Percentile of the matched KO
p_pct <- specificity |>
  pivot_longer(
    c(percentile_all, percentile_strong),
    names_to = "reference",
    values_to = "percentile"
  ) |>
  mutate(
    reference = recode(
      reference,
      percentile_all = "all perturbations",
      percentile_strong = "with a real effect"
    ),
    ko = fct_reorder(ko, percentile, max)
  ) |>
  ggplot(aes(percentile, ko)) +
  geom_vline(xintercept = 95, linetype = "dashed", colour = "grey60") +
  geom_line(aes(group = ko), colour = "grey70", linewidth = 0.8) +
  geom_point(aes(fill = group, shape = reference), size = 3, colour = "white") +
  scale_fill_manual(values = group_cols, name = "KO set") +
  scale_shape_manual(
    values = c(`all perturbations` = 21, `with a real effect` = 24),
    name = "Ranked against"
  ) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 4))) +
  coord_cartesian(xlim = c(0, 100)) +
  labs(
    title = "Where the matched KO ranks",
    subtitle = "100 = the prediction matches its own KO better than any other perturbation",
    x = "Percentile of the matched perturbation",
    y = NULL
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom", legend.box = "vertical")

# 2. Cross-scores: every prediction against every matched KO
cross_df <- as_tibble(cross, rownames = "prediction") |>
  pivot_longer(-prediction, names_to = "observed", values_to = "score") |>
  mutate(
    prediction = factor(
      prediction,
      levels = rev(c(matched$ko, "Mean response"))
    ),
    observed = factor(observed, levels = matched$ko),
    is_match = as.character(prediction) == as.character(observed)
  )
p_cross <- ggplot(cross_df, aes(observed, prediction, fill = score)) +
  geom_tile() +
  geom_point(data = filter(cross_df, is_match), shape = 0, size = 5) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    name = "Score"
  ) +
  labs(
    title = "Every prediction against every observed KO",
    subtitle = "Squares mark the matched pair; it should be the best in its row",
    x = "Observed Perturb-seq profile",
    y = "CellGemma prediction"
  ) +
  theme_cowplot(11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  file.path(opt$outdir, "specificity.pdf"),
  plot_grid(p_pct, p_cross, nrow = 1, rel_widths = c(1, 1.1), labels = "AUTO"),
  width = 13,
  height = 6
)

# 3. Score distributions, with the matched perturbation marked
dist_df <- map(matched$ko, \(k) {
  tibble(ko = k, score = scores[k, strong_cols])
}) |>
  bind_rows()
p_dist <- ggplot(dist_df, aes(score)) +
  geom_histogram(bins = 80, fill = "grey80") +
  geom_vline(
    data = specificity,
    aes(xintercept = score, colour = group),
    linewidth = 0.7
  ) +
  geom_vline(
    data = specificity,
    aes(xintercept = baseline_score),
    linetype = "dashed",
    colour = "grey30"
  ) +
  facet_wrap(~ko, scales = "free_y") +
  scale_colour_manual(values = group_cols, name = "KO set") +
  labs(
    title = "Score of each prediction across all perturbations with a real effect",
    subtitle = "Coloured line: the matched KO. Dashed: the mean-response baseline at that KO",
    x = "Signature score",
    y = "Perturbations"
  ) +
  theme_cowplot(10) +
  theme(legend.position = "bottom")
ggsave(
  file.path(opt$outdir, "specificity_distributions.pdf"),
  p_dist,
  width = 12,
  height = 8
)

# 4. CellGemma vs the mean-response baseline
p_base <- specificity |>
  select(ko, group, CellGemma = score, `Mean response` = baseline_score) |>
  pivot_longer(c(CellGemma, `Mean response`), names_to = "signature") |>
  mutate(ko = fct_reorder(ko, value, max)) |>
  ggplot(aes(value, ko, shape = signature, fill = group)) +
  geom_vline(xintercept = 0, colour = "grey70") +
  geom_line(aes(group = ko), colour = "grey70", linewidth = 0.8) +
  geom_point(size = 3, colour = "white") +
  scale_fill_manual(values = group_cols, name = "KO set") +
  scale_shape_manual(
    values = c(CellGemma = 21, `Mean response` = 23),
    name = NULL
  ) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 4), order = 1),
    shape = guide_legend(
      override.aes = list(fill = "grey40", size = 3),
      order = 2
    )
  ) +
  labs(
    title = "CellGemma vs the mean-response baseline",
    subtitle = "Scored against the KO's own observed profile",
    x = "Signature score",
    y = NULL
  ) +
  theme_cowplot(11) +
  theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(opt$outdir, "baseline.pdf"), p_base, width = 6, height = 5)

# 5. Redundancy
jac_df <- as_tibble(pred_jaccard, rownames = "a") |>
  pivot_longer(-a, names_to = "b", values_to = "jaccard")
ord <- hclust(as.dist(1 - pred_jaccard))$order
jac_df <- jac_df |>
  mutate(
    a = factor(a, levels = rownames(pred_jaccard)[ord]),
    b = factor(b, levels = rownames(pred_jaccard)[ord])
  )
p_jac <- ggplot(jac_df, aes(a, b, fill = jaccard)) +
  geom_tile() +
  scale_fill_viridis_c(name = "Jaccard", limits = c(0, 1)) +
  labs(
    title = "Similarity between CellGemma predictions",
    subtitle = "Signed gene sets; 1 = identical prediction",
    x = NULL,
    y = NULL
  ) +
  theme_cowplot(10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p_cmp <- pairs |>
  pivot_longer(c(predicted, observed)) |>
  mutate(
    name = recode(
      name,
      predicted = "CellGemma\npredictions",
      observed = "Observed\nPerturb-seq"
    )
  ) |>
  ggplot(aes(name, value)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, fill = "grey90") +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.6) +
  labs(
    title = "Pairwise similarity between KOs",
    subtitle = sprintf(
      "%d pairs from %d KOs; median difference %.3f (95%% CI %.3f to %.3f)",
      nrow(pairs),
      length(observed_sets),
      median(pairs$predicted) - median(pairs$observed),
      boot_ci[1],
      boot_ci[2]
    ),
    x = NULL,
    y = "Jaccard of signed gene sets"
  ) +
  theme_cowplot(10)

lim <- c(0, max(pairs$predicted, pairs$observed))
p_sc <- ggplot(pairs, aes(observed, predicted)) +
  geom_abline(slope = 1, linetype = "dashed", colour = "grey60") +
  geom_point(size = 1.8, alpha = 0.7) +
  # Same limits on both axes, so distance from the dashed line is readable
  coord_equal(xlim = lim, ylim = lim) +
  labs(
    title = "Does predicted similarity track real similarity?",
    subtitle = sprintf(
      "Spearman rho = %.2f",
      cor(pairs$observed, pairs$predicted, method = "spearman")
    ),
    x = "Observed similarity",
    y = "Predicted similarity"
  ) +
  theme_cowplot(10)

ggsave(
  file.path(opt$outdir, "redundancy.pdf"),
  plot_grid(
    p_jac,
    p_cmp,
    p_sc,
    nrow = 1,
    rel_widths = c(1.3, 0.8, 1),
    labels = "AUTO"
  ),
  width = 15,
  height = 5
)

print(as.data.frame(specificity), digits = 3)
message("Results written to ", opt$outdir)
