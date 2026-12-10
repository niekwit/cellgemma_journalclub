# cellgemma_journalclub

## Comparing K562 KO predictions with Perturb-seq

`scripts/compare_perturbseq.R` compares every `data/hif/k562_crispr_<GENE>.csv` prediction with the
matching knockdown in the Replogle et al. 2022 K562 genome-wide CRISPRi Perturb-seq data. It
uses the predicted UP and DOWN genes as gene sets and tests them against the full observed
profile with fgsea. When a gene has several guides, it uses the one with the strongest knockdown.

```bash
# K562_gwps_normalized_bulk_01.h5ad (375 MB): https://ndownloader.figshare.com/files/35773217
/usr/bin/Rscript scripts/compare_perturbseq.R /path/to/K562_gwps_normalized_bulk_01.h5ad
```

Outputs in `results/perturbseq_comparison/`:

- `<GENE>_comparison.pdf`: enrichment curves for the predicted UP and DOWN sets, and predicted vs
  observed change (KEGG hsa04066 genes labelled)
- `summary_nes.pdf`: NES per KO next to the strength of the Perturb-seq effect (energy test)
- `fgsea_summary.tsv`, `predicted_vs_observed.tsv`: underlying numbers (BH-adjusted across all KOs)
