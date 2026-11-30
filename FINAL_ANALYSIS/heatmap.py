# heatmap.py

# Heatmaps of differentially expressed genes: z-scored log2 DESeq2-normalised counts, one column per sample.
# Makes two figures in results/figures/:
# DE_heatmap.png      top N_HEATMAP DE genes, gene names shown
# DE_heatmap_all.png  all DE genes, no gene names

# Genes come from every treated-vs-control contrast (results["de"] from PyDeseq.run()).
# Expression is normalised here for ALL samples in config.SAMPLES (control, CAF co-culture and CAF-CM),
# using the median-of-ratios method that DESeq2 uses (written out by hand below), so every sample is shown.
# Columns follow HEATMAP_GROUP_ORDER in config_file.py (default: GROUPS order).

# ---- Imports ----
# Heatmap = grid of genes (rows) x samples (columns). Colour = how far the gene is from its own
# average across samples (z-score), not how much it is expressed overall.

from pathlib import Path

import matplotlib
matplotlib.use("Agg")                       # save figures without opening a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import config_file as config


# ---- Step 1: load read counts for every sample in config.SAMPLES ----
# Same loading and low-count filter as load_counts() in PyDeseq.py, so the same genes are kept,
# but genes stay as rows here. Unlike PyDeseq.py, it does not check for missing or negative counts.
def load_counts_all_samples():
    # Raw counts, genes x samples, for every sample in config.SAMPLES, with the same gene filter as PyDeseq.py.
    raw = pd.read_csv(config.COUNTS_FILE, sep="\t")                 # counts table from COUNTS_FILE
    missing = [s for s in config.SAMPLES if s not in raw.columns]   # sample IDs not found in the file
    if missing:
        raise SystemExit(f"Samples in config_file.py are missing from the counts file: {missing}")
    if config.GENE_COLUMN not in raw.columns:
        raise SystemExit(f"Gene column '{config.GENE_COLUMN}' not in the counts file. Set GENE_COLUMN in config_file.py.")
    counts = raw.set_index(config.GENE_COLUMN)[list(config.SAMPLES)]   # rows = genes, columns = samples
    counts = counts[~counts.index.duplicated(keep="first")].round().astype(int)   # keep the first row of repeated gene names; round to whole numbers

    # Same low-expression filter as PyDeseq.py: CPM >= MIN_CPM in >= MIN_SAMPLES_CPM samples
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6              # counts per million: each count / its sample's total count
    keep = (cpm >= config.MIN_CPM).sum(axis=1) >= config.MIN_SAMPLES_CPM   # True for genes that pass in enough samples
    return counts.loc[keep]


# ---- Step 2: normalise counts (median-of-ratios) ----
# Gives each sample a size factor that corrects for sequencing depth, then divides its counts by it.
def deseq2_normalise(counts):
    # DESeq2 median-of-ratios normalisation across all samples (genes x samples in, genes x samples out).
    positive = counts[(counts > 0).all(axis=1)]                    # genes with no zero count
    log_geo_mean = np.log(positive).mean(axis=1)                    # log geometric mean per gene
    size_factors = np.exp((np.log(positive).sub(log_geo_mean, axis=0)).median(axis=0))   # per sample: median of (count / gene's geometric mean)
    print("  Size factors: " + ", ".join(f"{s}={f:.3f}" for s, f in size_factors.items()))
    return counts.div(size_factors, axis=1)                         # each sample's counts / its size factor


# ---- Step 3: collect the DE genes ----
# Up and Down genes (as labelled by PyDeseq.py) from each comparison against CONTROL; one row per gene.
def de_genes(results):
    # One row per DE gene (its most significant contrast), with padj and log2FoldChange.
    frames = []
    for treat, ctrl in config.CONTRASTS:
        if ctrl != config.CONTROL:          # skip comparisons not against CONTROL (currently CAF_coculture vs CAF_CM)
            continue
        res = results["de"][f"{treat}_vs_{ctrl}"]                   # DESeq2 table from PyDeseq.py
        frames.append(res.loc[res["direction"] != "NS", ["padj", "log2FoldChange"]])   # Up and Down genes only
    if not frames:
        raise SystemExit("No contrast against the control; nothing to plot in the heatmap.")
    all_de = pd.concat(frames)                                      # stack the vs-control comparisons
    return all_de.sort_values("padj").groupby(level=0).head(1)      # gene in more than one list: keep the row with its smallest padj


# ---- Step 4: column order and labels ----
# Groups samples side by side and names them like "CAF rep 1" (rep numbers follow the order in SAMPLES).
def sample_order(normed):
    # Sample IDs grouped in HEATMAP_GROUP_ORDER (else GROUPS order), short labels such as 'CAF rep 1', and group sizes.
    order, labels, sizes = [], [], []
    group_order = getattr(config, "HEATMAP_GROUP_ORDER", None) or list(config.GROUPS)   # GROUPS order if the setting is missing or empty
    for g in group_order:
        members = [s for s in config.SAMPLES if config.SAMPLES[s] == g and s in normed.columns]   # samples in this group
        for n, s in enumerate(members, start=1):
            order.append(s)
            labels.append(f"{config.GROUPS[g]['short']} rep {n}")   # e.g. "CM rep 2"
        if members:
            sizes.append((config.GROUPS[g]["short"], len(members)))   # used to draw group dividers
    return order, labels, sizes


# ---- Step 5: draw one heatmap ----
# Colour = z-score: how many standard deviations a gene is above (red) or below (blue) its own average.
def heatmap(normed, genes, title, filename, show_names=True):
    order, labels, sizes = sample_order(normed)
    expr = np.log2(normed.loc[genes, order] + 1)                    # log2 scale; +1 avoids log(0)
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0, 1), axis=0).fillna(0)   # (value - gene mean) / gene SD; a gene with the same value everywhere gets 0

    height = 0.25 * len(genes) + 2.4 if show_names else 8          # with names: height grows with gene count; without: fixed at 8
    fig, ax = plt.subplots(figsize=(7, height))
    im = ax.imshow(z.values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto", interpolation="nearest")   # red = high, blue = low; values beyond +/-2 get the end colour
    ax.set_xticks(range(len(order)), labels, rotation=90, fontsize=8)   # sample labels under columns
    if show_names:
        ax.set_yticks(range(len(genes)), list(genes), fontsize=8)  # gene names beside rows
    else:
        ax.set_yticks([])                   # no gene names in this version
        ax.set_ylabel(f"{len(genes)} genes")

    # White lines between groups and group names above the columns
    start = 0
    for name, n in sizes:
        if start > 0:
            ax.axvline(start - 0.5, color="white", lw=2.5)          # line on the edge between groups
        label = "Ctrl" if name.lower() == "control" else name
        ax.text(start + n / 2 - 0.5, -0.8 if show_names else -len(genes) * 0.012, label, ha="center", va="bottom",
                fontsize=9, fontweight="bold")                     # centred above the group
        start += n                                                  # move to the next group's first column

    ax.set_title(title, pad=30)             # extra space for the group names
    fig.colorbar(im, ax=ax, label="z-score")
    fig.tight_layout()
    fig.savefig(filename, dpi=config.DPI)
    plt.close(fig)


# ---- Step 6: run everything ----
# Makes two figures: top genes by padj (named) and all DE genes by fold change (unnamed).
def run(results):
    out = Path(config.OUTPUT_DIR) / "figures"
    out.mkdir(parents=True, exist_ok=True)

    normed = deseq2_normalise(load_counts_all_samples())          # all 9 samples (with the current config)
    print(f"  Heatmap expression: {normed.shape[0]} genes x {normed.shape[1]} samples")

    sig = de_genes(results)
    sig = sig.loc[sig.index.intersection(normed.index)]          # keep DE genes present in the normalised table
    sig.to_csv(out / "DE_genes_heatmap.csv")
    print(f"DE genes: {len(sig)}")

    # Top genes by adjusted P value, with names
    _, _, sizes = sample_order(normed)
    names = ["Ctrl" if n.lower() == "control" else n for n, _ in sizes]
    groups_txt = ", ".join(names[:-1]) + " and " + names[-1] if len(names) > 1 else names[0]   # "Ctrl, CM and CAF" with the current config, used in titles

    top = sig.sort_values("padj").index[:config.N_HEATMAP]          # the N_HEATMAP genes with the smallest padj
    heatmap(normed, top, f"Top {len(top)} DE genes: {groups_txt} samples", out / "DE_heatmap.png")

    # All DE genes sorted by fold change, no names
    # (the fold change is from the comparison where the gene had its smallest padj)
    all_genes = sig.sort_values("log2FoldChange", ascending=False).index   # most up at top, most down at bottom
    heatmap(normed, all_genes, f"All {len(all_genes)} DE genes: {groups_txt} samples",
            out / "DE_heatmap_all.png", show_names=False)