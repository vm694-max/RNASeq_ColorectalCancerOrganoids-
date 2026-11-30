# PyDeseq.py

# DESeq2 differential expression (pyDESeq2), one run per contrast in config_file.py.
# run() writes results/de/ and returns a dict:
#   {"de": {"<treat>_vs_<ctrl>": results DataFrame, ...},
#    "normed": normalized counts, genes x samples}
# In this project, heatmap.py and GSEA.py use "de"; VolcanoPlot.py reads the saved CSVs instead; no script uses "normed".
# Setup (once):   pip install pydeseq2 pandas numpy

# ---- Imports ----
# DESeq2 tests each gene: is it more or less active in treated samples than in controls,

from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet    # builds the dataset and fits the DESeq2 model
from pydeseq2.ds import DeseqStats       # runs the statistical test for one contrast

import config_file as config

# ---- Helper: group names for the contrast ----
def safe(name):
    return name.replace("_", "-")        # swap underscores for hyphens in group names, used for the contrast call

# ---- Step 1: load and filter the read counts ----
# Count = estimated number of sequencing reads assigned to a gene in a sample.
# Genes with too few reads give unreliable results, so they are removed before testing.
def load_counts():
    # Return raw counts as samples x genes, with gene symbols as column names.
    raw = pd.read_csv(config.COUNTS_FILE, sep="\t")                  # counts table from COUNTS_FILE
    missing = [s for s in config.SAMPLES if s not in raw.columns]    # sample IDs not found in the file
    if missing:
        raise SystemExit(f"Samples in config_file.py are missing from the counts file: {missing}")
    if config.GENE_COLUMN not in raw.columns:
        raise SystemExit(
            f"Gene column '{config.GENE_COLUMN}' not in the counts file. Set GENE_COLUMN in config_file.py.")
    counts = raw.set_index(config.GENE_COLUMN)[list(config.SAMPLES)]   # genes as rows, only the sample columns
    counts = counts[~counts.index.duplicated(keep="first")]           # keep the first row for duplicate genes
    if counts.isna().any().any() or (counts < 0).any().any():          # stop if any count is blank or negative
        raise SystemExit("The counts file has missing or negative values.")
    counts = counts.round().astype(int).T    # DESeq2 needs whole numbers; flip so samples are rows

    # Remove lowly expressed genes: keep a gene only if CPM >= MIN_CPM in at least MIN_SAMPLES_CPM samples
    cpm = counts.div(counts.sum(axis=1), axis=0) * 1e6     # counts per million, using each sample's total
    keep = (cpm >= config.MIN_CPM).sum(axis=0) >= config.MIN_SAMPLES_CPM   # count how many samples pass, per gene
    return counts.loc[:, keep]               # only the genes that passed


# ---- Step 2: run DESeq2 for one comparison ----
# Corrects for sequencing depth (size factors), estimates how noisy each gene is between replicates,
# then tests every gene.
# Results per gene: log2FoldChange (1 = 2x higher in treated, -1 = half), pvalue,
# padj (p-value corrected for testing thousands of genes) and stat (used later by GSEA).
def run_contrast(counts, meta, treat, ctrl):
    # Fit DESeq2 on the two groups in one contrast. Returns (results table, normalized counts).
    samples = meta.index[meta["group"].isin([treat, ctrl])]   # only the two groups in this contrast
    dds = DeseqDataSet(counts=counts.loc[samples], metadata=meta.loc[samples], design_factors="group",   # compare samples by group
                       refit_cooks=True, quiet=True)           # refit genes with outlier counts (Cook's distance); also limited by pyDESeq2's min_replicates setting
    dds.deseq2()                             # fits DESeq2: size factors, dispersions (replicate noise), per-gene model, outlier check
    normed = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names)   # counts / size factor, fair to compare

    stat = DeseqStats(dds, contrast=["group", safe(treat), safe(ctrl)], quiet=True)   # treated vs control: + fold change = higher in treated
    stat.summary()                           # runs the Wald test; results go into stat.results_df
    res = stat.results_df.copy()             # one row per gene

    # Label each gene Up, Down or NS (not significant)
    significant = res["padj"] <= config.PADJ_CUTOFF           # adjusted p-value cutoff; padj = NaN never passes
    if config.LFC_CUTOFF is not None:        # fold-change cutoff only applies when one is set
        significant &= res["log2FoldChange"].abs() >= config.LFC_CUTOFF
    res["direction"] = np.select(            # label each gene Up, Down or NS (not significant)
        [significant & (res["log2FoldChange"] > 0), significant & (res["log2FoldChange"] < 0)],
        ["Up", "Down"], default="NS")
    return res.sort_values("pvalue"), normed   # sorted by p-value, smallest first


# ---- Step 3: run every comparison and save the results ----
# One CSV per comparison in results/de/, plus one normalized counts table.
def run():
    out = Path(config.OUTPUT_DIR) / "de"
    out.mkdir(parents=True, exist_ok=True)
    counts = load_counts()
    meta = pd.DataFrame({"group": [config.SAMPLES[s] for s in counts.index]}, index=counts.index)   # group label for each sample
    print(f"Genes kept after filtering: {counts.shape[1]}")

    de = {}                                  # results tables, one per comparison
    normed_out = None
    for treat, ctrl in config.CONTRASTS:     # each comparison listed in config_file.py
        res, normed = run_contrast(counts, meta, treat, ctrl)
        name = f"{treat}_vs_{ctrl}"          # e.g. "CAF_CM_vs_control"
        res.to_csv(out / f"{name}.csv")
        de[name] = res
        if normed_out is None:
            # Save the normalized counts from the first contrast only (genes x samples).
            # So it only has the samples of that contrast's two groups (with the current config: control and CAF_coculture).
            # Each contrast normalizes with just its own samples, so the others would give slightly different values.
            normed_out = normed.T
            normed_out.to_csv(out / "normalized_counts.csv")
        print(name, res["direction"].value_counts().to_dict())   # number of Up / Down / NS genes
    return {"de": de, "normed": normed_out}