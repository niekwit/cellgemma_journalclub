# Shared helpers for reading the Replogle et al. 2022 K562 genome-wide Perturb-seq
# pseudobulk (K562_gwps_normalized_bulk_01.h5ad) and matching CellGemma KO files to it.
#
# The h5ad (375 MB) is on figshare: https://ndownloader.figshare.com/files/35773217
# (article 10.6084/m9.figshare.20029387). Keep it outside Dropbox.

suppressPackageStartupMessages({
  library(tidyverse)
  library(rhdf5)
})

# KO names used in CellGemma file names that are not current HGNC symbols or aliases
ko_aliases <- c(MPP8 = "MPHOSPH8")

# Parse "<h5ad> --key=value ..." command-line arguments
parse_args <- function(defaults) {
  args <- commandArgs(trailingOnly = TRUE)
  opts <- defaults
  positional <- args[!str_detect(args, "^--")]
  if (length(positional) > 1) {
    stop(
      "Unexpected argument(s): ",
      paste(positional[-1], collapse = " "),
      "; only the h5ad path is positional, give the rest as ",
      paste0("--", names(defaults), "=...", collapse = ", ")
    )
  }
  for (a in args[str_detect(args, "^--")]) {
    kv <- str_match(a, "^--([^=]+)=(.*)$")
    if (is.na(kv[1]) || !kv[2] %in% names(defaults)) {
      stop(
        "Unknown option ",
        a,
        "; options: ",
        paste0("--", names(defaults), collapse = ", ")
      )
    }
    opts[[kv[2]]] <- kv[3]
  }
  h5ad <- if (length(positional) >= 1) positional[1] else
    Sys.getenv("GWPS_H5AD")
  if (h5ad == "" || !file.exists(h5ad)) {
    stop(
      "Give the path to K562_gwps_normalized_bulk_01.h5ad as the first argument ",
      "(download: https://ndownloader.figshare.com/files/35773217)"
    )
  }
  c(list(h5ad = h5ad), opts)
}

decode <- function(x, cats) {
  if (is.null(cats)) as.character(x) else cats[as.integer(x) + 1]
}

ensembl_to_symbol <- function(ids) {
  suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = ids,
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  ))
}

# Returns list(h5ad, readout_genes, perts)
load_perturbseq <- function(h5ad) {
  var <- h5read(h5ad, "var")
  obs <- h5read(h5ad, "obs")

  # Perturb-seq uses 2022 symbols (e.g. WARS, not WARS1); CellGemma uses current HGNC
  # symbols. Map the Ensembl IDs to current symbols, keeping the old one if unmapped.
  readout_genes <- decode(var$gene_name, var$`__categories`$gene_name)
  current <- ensembl_to_symbol(decode(var$gene_id, var$`__categories`$gene_id))
  message(
    "Updated ",
    sum(!is.na(current) & current != readout_genes),
    " Perturb-seq gene symbols to current HGNC symbols"
  )
  readout_genes[!is.na(current)] <- current[!is.na(current)]

  perts <- tibble(
    col = seq_along(obs$gene_transcript),
    gene_transcript = decode(
      obs$gene_transcript,
      obs$`__categories`$gene_transcript
    ),
    n_cells = as.vector(obs$num_cells_filtered),
    remaining_expr = as.vector(obs$fold_expr),
    energy_p = as.vector(obs$energy_test_p_value),
    n_de_genes = as.vector(obs$anderson_darling_counts)
  ) |>
    mutate(
      target = str_split_i(gene_transcript, "_", 2),
      target_id = str_split_i(gene_transcript, "_", 4)
    )
  # Match KO targets on current symbols too (via the Ensembl ID in gene_transcript)
  target_current <- ensembl_to_symbol(unique(perts$target_id))
  perts <- perts |>
    mutate(target = coalesce(unname(target_current[target_id]), target))

  list(h5ad = h5ad, readout_genes = readout_genes, perts = perts)
}

# Observed z-score profile (named by current symbol) of one perturbation column
observed_profile <- function(ps, col) {
  z <- h5read(ps$h5ad, "X", index = list(NULL, col))[, 1]
  z <- setNames(z, ps$readout_genes)
  z <- z[!duplicated(names(z))]
  if (any(!is.finite(z))) {
    message(
      "  dropping ",
      sum(!is.finite(z)),
      " readout genes without a finite z-score"
    )
  }
  z[is.finite(z)]
}

# KO name from a CellGemma file name (k562_crispr_<gene>.csv), as a current symbol
ko_from_file <- function(f) {
  ko <- toupper(str_match(basename(f), "^k562_crispr_(.+)\\.csv$")[, 2])
  if (ko %in% names(ko_aliases)) ko_aliases[[ko]] else ko
}

# The perturbation for a KO; with several guides, the one with the strongest knockdown
match_perturbation <- function(ps, ko) {
  ps$perts |>
    filter(target == ko) |>
    slice_min(remaining_expr, n = 1, with_ties = FALSE)
}

# ZNF genes: C2H2 zinc-finger genes with ZNF/ZFP/ZSCAN/ZKSCAN/ZIK/ZIM symbols
znf_regex <- "^(ZNF|ZFP|ZSCAN|ZKSCAN|ZIK|ZIM)[0-9]+[A-Z]?$"

# Row index of each gene in the readout (first occurrence wins, as in
# observed_profile)
gene_row_index <- function(ps) {
  rows <- setNames(seq_along(ps$readout_genes), ps$readout_genes)
  rows[!duplicated(names(rows))]
}

# Score every perturbation in the screen against each signature: the mean
# percentile rank of its up genes minus that of its down genes, within that
# perturbation's profile. Rank-based, so perturbations with globally large
# effects are not favoured. `sets` is a named list of list(up =, down =).
# Returns a signatures x perturbations matrix.
scan_signatures <- function(ps, sets, chunk_size = 1000) {
  gene_rows <- gene_row_index(ps)
  n_perts <- nrow(ps$perts)
  scores <- matrix(
    NA_real_,
    nrow = length(sets),
    ncol = n_perts,
    dimnames = list(names(sets), ps$perts$gene_transcript)
  )
  chunks <- split(seq_len(n_perts), ceiling(seq_len(n_perts) / chunk_size))
  for (cols in chunks) {
    m <- h5read(ps$h5ad, "X", index = list(NULL, cols))
    # Non-finite z-scores are rare; 0 is the neutral value
    m[!is.finite(m)] <- 0
    r <- matrixStats::colRanks(
      m,
      ties.method = "average",
      preserveShape = TRUE
    ) /
      nrow(m)
    for (i in seq_along(sets)) {
      up <- gene_rows[intersect(sets[[i]]$up, names(gene_rows))]
      down <- gene_rows[intersect(sets[[i]]$down, names(gene_rows))]
      scores[i, cols] <- colMeans(r[up, , drop = FALSE]) -
        colMeans(r[down, , drop = FALSE])
    }
  }
  scores
}
