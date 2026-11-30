# PCA.py
# """PCA and K-means on the TPM matrix (config.DATA_FILE).
# Writes results/pca/: pca_scores.csv, pca_variance.csv, kmeans_vs_groups.csv, sample_key.csv, pca_kmeans_figure.png

from pathlib import Path

import matplotlib
matplotlib.use("Agg")                       # no display window needed, so figures save on any machine
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.transforms import Bbox
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

import config_file as config

MARKERS = ["o", "s", "^", "D", "P", "X", "*", "v", "<", ">", "h", "p"]   # one marker shape per K-means cluster


def load_tpm():
    path = Path(config.DATA_FILE)
    if not path.exists():                   # stop early with a clear message instead of a pandas error
        raise SystemExit(f"TPM file not found: {path}. Set DATA_FILE in config_file.py.")
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","   # guess the separator from the file extension
    df = pd.read_csv(path, sep=sep)
    if config.GENE_COLUMN not in df.columns:
        raise SystemExit(f"Gene column '{config.GENE_COLUMN}' not in the TPM file. Set GENE_COLUMN in config_file.py.")
    id_col = config.GENE_COLUMN
    missing = [s for s in config.SAMPLES if s not in df.columns]
    if missing:
        raise SystemExit(f"Samples in config_file.py are missing from the TPM file: {missing}")
    m = df.set_index(id_col)[list(config.SAMPLES)].apply(pd.to_numeric, errors="coerce")   # keep only the sample columns, as numbers
    m = m[~m.index.duplicated(keep="first")]   # if a gene appears twice, keep the first row
    if m.isna().any().any():                # NaN here usually means a text value that failed to convert
        raise SystemExit("The TPM file has missing or non-numeric values.")
    if (m < 0).any().any():                 # TPM can't be negative, so this points to a bad file
        raise SystemExit("The TPM file has negative values.")
    return m


def place_sample_labels(fig, ax, xy, texts, centres):
    """Put each sample label where it does not overlap another label, a sample point,
    a K-means centroid or the plot border. Tries spots at increasing distance in 8 directions
    and keeps the first free one; if none is free, keeps the one with the least overlap.
    A thin line joins a label to its point when the label had to move further away."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    ax_box = ax.get_window_extent(renderer)
    px = fig.dpi / 72.0          # points -> pixels, so spacing is the same at any dpi
    edge = 5 * px                # space kept free inside the plot border
    gap = 2 * px                 # minimum space between a label and anything else

    def square(x, y, r):         # small square box around a point, in pixel coordinates
        px, py = ax.transData.transform((x, y))
        return Bbox([[px - r, py - r], [px + r, py + r]])

    marker_r = (np.sqrt(140) / 2 + 1) * px                      # sample markers (s=140)
    centroid_r = (np.sqrt(190) / 2 + 1.5) * px                  # centroid crosses (s=190)
    blocked = [square(x, y, marker_r) for x, y in xy]           # areas no label may cover
    blocked += [square(x, y, centroid_r) for x, y in centres]

    def overlap(box):            # total overlap with blocked areas, plus a heavy penalty for leaving the plot
        area = 0.0
        for b in blocked:
            w = min(box.x1 + gap, b.x1) - max(box.x0 - gap, b.x0)
            h = min(box.y1 + gap, b.y1) - max(box.y0 - gap, b.y0)
            if w > 0 and h > 0:
                area += w * h
        outside = (max(0, ax_box.x0 + edge - box.x0) + max(0, box.x1 - (ax_box.x1 - edge))
                   + max(0, ax_box.y0 + edge - box.y0) + max(0, box.y1 - (ax_box.y1 - edge)))
        return area + outside * 1000

    # Pixel positions of every marker and centroid, to keep each label closest to its own sample
    all_px = np.vstack([ax.transData.transform(xy), ax.transData.transform(centres)])

    def ambiguous(box, own):     # True if the label sits nearer to a different point than its own
        cx, cy = (box.x0 + box.x1) / 2, (box.y0 + box.y1) / 2
        d = np.hypot(all_px[:, 0] - cx, all_px[:, 1] - cy)
        return d.min() < d[own] - 1e-6   # another marker or centroid is closer than its own sample

    directions = [(1, 1), (1, -1), (-1, 1), (-1, -1), (1, 0), (-1, 0), (0, 1), (0, -1)]
    distances = [11, 16, 24, 34, 46]   # points from the sample centre; first ring sits just outside the marker
    for i, ((x, y), text) in enumerate(zip(xy, texts)):
        best = None              # (score, annotation, box) for the best spot found so far
        for dist in distances:   # try nearer spots first
            for ux, uy in directions:
                ann = ax.annotate(
                    text, (x, y), xytext=(ux * dist, uy * dist), textcoords="offset points", fontsize=9,
                    ha="left" if ux > 0 else "right" if ux < 0 else "center",
                    va="bottom" if uy > 0 else "top" if uy < 0 else "center", zorder=6,
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.7, shrinkA=1, shrinkB=7)
                    if dist > 16 else None)   # leader line only for labels pushed further out
                ann.update_positions(renderer)
                box = Text.get_window_extent(ann, renderer)
                score = overlap(box) + (500 if ambiguous(box, i) else 0)
                if best is None or score < best[0]:
                    if best is not None:
                        best[1].remove()      # drop the earlier candidate, keep only the better one
                    best = (score, ann, box)
                else:
                    ann.remove()
                if score == 0:       # free spot found, no need to keep looking
                    break
            if best[0] == 0:
                break
        blocked.append(best[2])      # later labels must avoid this one too
        if best[0] > 0:
            print(f"  PCA label '{text}': no completely free spot, placed with the least overlap")


def run():
    out = Path(config.OUTPUT_DIR) / "pca"
    out.mkdir(parents=True, exist_ok=True)
    tpm = load_tpm()

    logged = np.log2(tpm + config.PCA_PSEUDOCOUNT)   # log scale, pseudocount avoids log(0)
    if 0 < config.PCA_TOP_GENES < len(logged):       # 0 means use all genes
        logged = logged.loc[logged.var(axis=1).sort_values(ascending=False).index[:config.PCA_TOP_GENES]]   # keep the most variable genes
    samples = list(logged.columns)
    groups = pd.Series({s: config.SAMPLES[s] for s in samples})

    # PCA on samples (rows); K-means on the first two PCs
    X = logged.T.values                              # rows = samples, columns = genes
    if config.PCA_SCALE:
        X = StandardScaler().fit_transform(X)        # each gene gets mean 0 and spread 1
    n_comp = max(2, min(config.PCA_COMPONENTS, len(samples) - 1))   # PCA can't give more components than samples - 1
    pca = PCA(n_components=n_comp, random_state=config.SEED)
    scores = pca.fit_transform(X)
    var_pct = pca.explained_variance_ratio_ * 100    # share of variation each component explains, in %
    k = config.N_CLUSTERS or max(2, groups.nunique())   # no N_CLUSTERS set = one cluster per group
    km = KMeans(n_clusters=k, random_state=config.SEED, n_init=10).fit(scores[:, :2])
    cid = km.labels_                                  # cluster number for each sample (0-based)
    centres = km.cluster_centers_

    # Tables
    pcs = [f"PC{i + 1}" for i in range(n_comp)]
    table = pd.DataFrame(scores, index=samples, columns=pcs).round(4)
    table.insert(0, "group", groups.values)
    table.insert(1, "cluster", cid + 1)               # shift to 1-based for the output file
    table.to_csv(out / "pca_scores.csv")
    pd.DataFrame({"component": pcs, "variance_percent": var_pct.round(2)}).to_csv(
        out / "pca_variance.csv", index=False)
    pd.crosstab(groups.values, cid + 1, rownames=["group"], colnames=["cluster"]).to_csv(
        out / "kmeans_vs_groups.csv")                 # shows how well clusters match the real groups

    short = {s: f"{config.GROUPS[groups[s]]['short']} rep {n}"     # e.g. "Control rep 1"
             for g in config.GROUPS for n, s in enumerate([s for s in samples if groups[s] == g], 1)}
    pd.DataFrame({"sample": samples, "short_name": [short[s] for s in samples],
                  "group": groups.values}).to_csv(out / "sample_key.csv", index=False)

    # Figure: colour = group, shape = cluster
    fig, ax = plt.subplots(figsize=(14, 8.5))
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.axhline(0, color="grey", linewidth=0.7, alpha=0.6)   # zero lines help read which side each sample is on
    ax.axvline(0, color="grey", linewidth=0.7, alpha=0.6)
    for i, s in enumerate(samples):
        ax.scatter(scores[i, 0], scores[i, 1], s=140, color=config.GROUPS[groups[s]]["colour"],
                   marker=MARKERS[cid[i] % len(MARKERS)], edgecolor="black", linewidth=0.9, zorder=3)
    ax.scatter(centres[:, 0], centres[:, 1], marker="X", s=190, color="black",
               edgecolor="white", linewidth=0.8, zorder=2)
    for dim, setter in ((0, ax.set_xlim), (1, ax.set_ylim)):   # add 15% padding around the points on each axis
        lo, hi = scores[:, dim].min(), scores[:, dim].max()
        pad = (hi - lo) * 0.15 + 1e-9                 # tiny extra so a single value doesn't give a zero-width axis
        setter(lo - pad, hi + pad)

    ax.set_xlabel(f"PC1: {var_pct[0]:.1f}% of variation between samples", fontsize=11, fontweight="bold")
    ax.set_ylabel(f"PC2: {var_pct[1]:.1f}% of variation between samples", fontsize=11, fontweight="bold")
    title = config.PCA_TITLE
    if "k-means" not in title.lower():               # add the clustering note only if the title doesn't already have it
        title = f"{title} with K-means clustering"
    ax.set_title(title, fontsize=14, fontweight="bold", pad=56)
    scale = "scaled per gene" if config.PCA_SCALE else "unscaled"
    genes = "all genes" if config.PCA_TOP_GENES == 0 else f"top {config.PCA_TOP_GENES} most variable genes"
    ax.text(0.5, 1.085, f"{logged.shape[0]:,} {genes}, log2(value + {config.PCA_PSEUDOCOUNT:g}), {scale}, "
                        f"{len(samples)} samples, K-means k = {k}",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=9, color="dimgrey")   # settings summary under the title
    fig.subplots_adjust(bottom=0.12, right=0.68, top=0.76)   # room for the title, summary and legends
    place_sample_labels(fig, ax, scores[:, :2], [short[s] for s in samples], centres)

    # Legends: each sits at its preferred height, pushed down if it would hit the one above
    names = [g for g in config.GROUPS if g in set(groups)]   # only groups that are actually in the data
    group_h = [Line2D([0], [0], marker="o", linestyle="None", markersize=10,
                      markerfacecolor=config.GROUPS[g]["colour"], markeredgecolor="black",
                      label=config.GROUPS[g]["label"]) for g in names]
    cluster_h = [Line2D([0], [0], marker=MARKERS[c % len(MARKERS)], linestyle="None", markersize=9,
                        color="black", label=f"Cluster {c + 1}") for c in range(k)]
    cluster_h.append(Line2D([0], [0], marker="X", linestyle="None", markersize=10, markerfacecolor="black",
                            markeredgecolor="white", label="Centroid"))
    key_h = [Line2D([0], [0], linestyle="None", label=f"{short[s]} = {s}") for s in samples]   # text-only entries, no marker
    specs = [(group_h, config.PCA_LEGEND_TITLE, 1.0, {"fontsize": 9}),
             (cluster_h, "K-means clusters", 0.55, {"fontsize": 9}),
             (key_h, "Sample key", 0.30, {"fontsize": 8, "handlelength": 0, "handletextpad": 0,
                                          "borderaxespad": 0})]
    to_axes = ax.transAxes.inverted()                # converts screen position back to axes coordinates
    legends = []
    for handles, title, pref_y, opts in specs:
        if legends:
            ax.add_artist(legends[-1])               # keep earlier legends on the plot when the next one is added
        fig.canvas.draw()
        y = pref_y
        if legends:
            bottom = to_axes.transform(legends[-1].get_window_extent(fig.canvas.get_renderer()).p0)[1]
            y = min(pref_y, bottom - 0.03)           # move down if the previous legend is in the way
        legends.append(ax.legend(handles=handles, title=title, loc="upper left", frameon=True,
                                 title_fontsize=10, bbox_to_anchor=(1.02, y), bbox_transform=ax.transAxes,
                                 **opts))

    fig.savefig(out / "pca_kmeans_figure.png", dpi=config.DPI, bbox_inches="tight", bbox_extra_artists=legends)   # bbox_extra_artists keeps the legends from being cut off
    plt.close(fig)