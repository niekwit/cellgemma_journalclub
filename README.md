# cellgemma_journalclub

## Comparing K562 KO predictions with Perturb-seq

The scripts compare CellGemma predictions for K562 CRISPR KOs (`data/<set>/k562_crispr_<GENE>.csv`)
with the matching knockdown in the Replogle et al. 2022 K562 genome-wide CRISPRi Perturb-seq data.
Shared code for reading the Perturb-seq data is in `scripts/perturbseq_utils.R`. It maps gene
symbols via Ensembl IDs, since Perturb-seq uses 2022 symbols. For a KO with several guides, it
uses the one with the strongest knockdown. KO names that are not HGNC symbols are mapped in
`ko_aliases` (e.g. MPP8 -> MPHOSPH8).

Download the Perturb-seq pseudobulk and keep it outside Dropbox:
`K562_gwps_normalized_bulk_01.h5ad` (375 MB), https://ndownloader.figshare.com/files/35773217

### Predicted vs observed: `scripts/compare_perturbseq.R`

Uses each KO's predicted UP and DOWN genes as gene sets and tests them against the full observed
profile with fgsea. The KO'd gene itself is excluded.

```bash
H=/path/to/K562_gwps_normalized_bulk_01.h5ad
# HIF pathway KOs, KEGG hsa04066 genes labelled (default)
/usr/bin/Rscript scripts/compare_perturbseq.R $H
# HUSH KOs, ZNF genes labelled
/usr/bin/Rscript scripts/compare_perturbseq.R $H --pred-dir=data/hush \
  '--highlight-regex=^(ZNF|ZFP|ZSCAN|ZKSCAN|ZIK|ZIM)[0-9]+[A-Z]?$' --highlight-name=ZNF
```

Outputs in `results/perturbseq_comparison/<set>/`:

- `<GENE>_comparison.pdf`: enrichment curves for the predicted UP and DOWN sets, and predicted vs
  observed change (highlighted genes labelled)
- `summary_nes.pdf`: NES per KO next to the strength of the Perturb-seq effect (energy test)
- `fgsea_summary.tsv`, `predicted_vs_observed.tsv`: underlying numbers (BH-adjusted across KOs)

### ZNF genes after HUSH KO: `scripts/znf_perturbseq.R`

Tests whether ZNF genes go up in the observed Perturb-seq profile of each HUSH KO, with the HIF
pathway KOs as controls. It also ranks the mean ZNF z-score against all ~11,000 perturbations, and
counts ZNF genes among CellGemma's predictions.

```bash
/usr/bin/Rscript scripts/znf_perturbseq.R $H   # --pred-dir=data/hush --control-dir=data/hif
```

Outputs in `results/znf_hush/`: `znf_summary.pdf`, `znf_enrichment_hush.pdf`, `znf_heatmap_hush.pdf`
and TSV tables.

### How specific are the predictions? `scripts/specificity_perturbseq.R`

Tests whether a prediction matches its own KO better than it matches the other ~11,000
perturbations in the screen (a Connectivity Map style query), whether it beats the observed
mean-response baseline, and how similar the predictions are to each other.

Score: mean percentile rank of the predicted UP genes minus that of the predicted DOWN genes,
within one perturbation's profile. Rank-based, so perturbations with globally large effects are
not favoured.

```bash
/usr/bin/Rscript scripts/specificity_perturbseq.R $H   # --pred-dirs=data/hif,data/hush
```

Outputs in `results/specificity/`:

- `specificity.pdf`: percentile of the matched KO per prediction, and every prediction scored
  against every observed KO
- `specificity_distributions.pdf`: score of each prediction across all perturbations with a real
  effect, with the matched KO and the baseline marked
- `baseline.pdf`: CellGemma vs the mean-response baseline at each KO's own profile
- `redundancy.pdf`: pairwise similarity of the predictions vs of the observed profiles
- `specificity_summary.tsv`, `best_matches.tsv`, `cross_scores.tsv`, `redundancy_pairs.tsv`

### PHD inhibitors vs EGLN KO: `scripts/drug_vs_ko.R`

Roxadustat, daprodustat and DMOG all inhibit the EGLN/PHD prolyl hydroxylases, so their simulated
response should resemble EGLN loss of function. Three tests:

1. **HIF activation** — Fisher test for HALLMARK_HYPOXIA (Liberzon et al. 2015,
   [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004), via `msigdbr`) and
   KEGG hsa04066 genes among the predicted UP and DOWN genes. Uses the full 45-gene lists against a
   ~20,000 protein-coding universe, so it does not depend on the Perturb-seq screen at all.
2. **Agreement between predictions** — pairwise similarity of signed gene sets, drug vs drug, drug
   vs EGLN KO, and KO vs KO.
3. **Connectivity Map query** — each signature scored against all ~11,000 K562 perturbations,
   reporting where EGLN1/2/3, VHL, CUL2 and ELOB rank.

The drug simulations are A549 and the screen is K562, so test 3 crosses cell lines; the EGLN
knockdowns also have almost no effect in K562. Test 1 avoids both problems.

```bash
/usr/bin/Rscript scripts/drug_vs_ko.R $H   # --pred-dirs=... --universe-size=20000
```

Outputs in `results/drug_vs_ko/`: `hypoxia_enrichment.pdf` (hit genes labelled on each bar),
`prediction_similarity.pdf`, `cmap_query.pdf`, and the matching TSV tables.
