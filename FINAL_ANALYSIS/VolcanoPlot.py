# VolcanoPlot.py
# Volcano plot analysis

# Volcano plots from the DESeq2 results written by PyDeseq.py.
# x-axis: DESeq2 log2FoldChange
# y-axis: -log10(padj), Benjamini-Hochberg FDR from DESeq2
# Significant: padj < VOLCANO_SIG_CUTOFF and |log2FC| >= VOLCANO_FC_CUTOFF
# Each dot is one gene. Further right = higher in treated, further left = lower,
# higher up = smaller padj (more confident the change is real).

# ---- Imports ----
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                       # save figures without opening a window
import matplotlib.transforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config_file as config


# ---- Helpers: find the right DESeq2 results CSV ----
def _norm(text):
    # Lower case, letters and digits only, so CAF_CM, CAF-CM and caf.cm all match.
    return re.sub(r"[^0-9a-z]", "", str(text).lower())


def _has_deseq_columns(path):               # True only for CSVs with both a padj and a log2FoldChange column
    try:
        cols = pd.read_csv(path, nrows=0).columns   # reads just the header row
    except Exception:
        return False                        # unreadable file, skip it
    return "padj" in cols and "log2FoldChange" in cols


def find_deseq_file(treated, control):
    # Return (path, flip). flip=True means the file is control vs treated, so log2FC must be negated.
    # Uses VOLCANO_DESEQ_FILES from config if set for this comparison, otherwise searches OUTPUT_DIR
    # for a DESeq2 results CSV whose file name, after _norm(), contains '<treated>vs<control>'.
    manual = getattr(config, "VOLCANO_DESEQ_FILES", {}).get((treated, control))   # a path set by hand in config wins
    if manual:
        return Path(manual), False

    root = Path(config.OUTPUT_DIR)
    volcano_dir = (root / config.VOLCANO_FIG_DIR).resolve()
    csvs = [p for p in root.rglob("*.csv") if volcano_dir not in p.resolve().parents]   # every CSV under OUTPUT_DIR except the volcano folder
    forward = _norm(treated) + "vs" + _norm(control)    # e.g. "cafcmvscontrol"
    reverse = _norm(control) + "vs" + _norm(treated)

    for wanted, flip in ((forward, False), (reverse, True)):   # try treated-vs-control first, then the reverse
        hits = sorted(p for p in csvs if wanted in _norm(p.stem) and _has_deseq_columns(p))
        if hits:
            if len(hits) > 1:
                print(f"  More than one DESeq2 file matched, using the first: {[str(h) for h in hits]}")
            return hits[0], flip            # first match in alphabetical path order

    found = [str(p) for p in csvs if _has_deseq_columns(p)]   # listed in the error to help fix the config
    raise SystemExit(
        f"No DESeq2 results CSV found for {treated} vs {control} under {root}.\n"
        f"DESeq2 CSVs found: {found}\n"
        f"Set VOLCANO_DESEQ_FILES[('{treated}', '{control}')] = '<path>' in config_file.py."
    )


# ---- Helper: gene ID -> gene name ----
def id_to_name_map():
    # gene_id -> gene name, taken from the TPM file. load_deseq() only applies it if the
    # CSV's first column contains gene IDs that appear in this map.
    tpm = pd.read_csv(config.DATA_FILE, sep="\t", dtype=str,          # needs DATA_FILE in config_file.py
                      usecols=lambda c: c.strip() in ("gene_id", config.GENE_COLUMN))   # load only the gene_id and gene name columns
    tpm.columns = [c.strip() for c in tpm.columns]
    if "gene_id" not in tpm.columns:
        return {}                           # no gene_id column, so nothing to map
    return tpm.dropna().drop_duplicates("gene_id").set_index("gene_id")[config.GENE_COLUMN].to_dict()


# ---- Step 1: load one DESeq2 results table ----
# Gets gene names, drops genes with no padj, optionally drops non-coding RNA names,
# and returns log2FC, pvalue, padj and -log10(padj) per gene.
def load_deseq(treated, control):
    path, flip = find_deseq_file(treated, control)
    print(f"  DESeq2 results: {path}" + ("  (control vs treated: log2FC sign flipped)" if flip else ""))
    df = pd.read_csv(path)
    first = df.columns[0]                   # first column of the CSV, where the saved index ends up

    # Gene names: use GENE_COLUMN if it is a separate column; otherwise read the first column
    # and, if it holds gene IDs found in the TPM file, swap them for names.
    # For PyDeseq.py's CSVs the else branch runs, because the gene names are in the first column.
    if config.GENE_COLUMN in df.columns and first != config.GENE_COLUMN:
        names = df[config.GENE_COLUMN]
    else:
        ids = pd.read_csv(path, usecols=[0], dtype=str).iloc[:, 0].reindex(df.index)   # first column again, as text
        mapping = id_to_name_map()
        names = ids.map(mapping).fillna(ids) if mapping and ids.isin(mapping.keys()).any() else ids   # swap IDs for names where a match exists
    df.index = names.astype(str).values

    df = df.dropna(subset=["padj", "log2FoldChange"])            # DESeq2 leaves padj blank for some genes (e.g. removed by its independent filtering)
    df = df[~df.index.duplicated(keep="first")]                  # keep the first row for repeated gene names
    if config.VOLCANO_DROP_NONCODING:
        df = df[~df.index.to_series().str.match(config.VOLCANO_NONCODING_PATTERN, flags=re.IGNORECASE).values]   # drop names matching the non-coding pattern

    res = pd.DataFrame({
        "log2FC": -df["log2FoldChange"] if flip else df["log2FoldChange"],   # flip the sign if the file was control vs treated
        "pvalue": df["pvalue"] if "pvalue" in df.columns else np.nan,    # NaN if the file has no pvalue column
        "padj": df["padj"],
    })
    res["neg_log10_padj"] = -np.log10(np.maximum(res["padj"].astype(float), 1e-300))   # 1e-300 floor stops padj = 0 from becoming infinity
    return res


# ---- Step 2: draw one volcano plot ----
def run_volcano(treated, control, out):
    t_label = config.GROUPS[treated]["label"]
    c_label = config.GROUPS[control]["label"]
    print(f"\nDESeq2 volcano ({treated} vs {control})")
    res = load_deseq(treated, control)
    print(f"  {len(res):,} genes with a DESeq2 padj")

    # Split genes into up, down and not significant.
    # Note: this is a different rule from PyDeseq.py's Up/Down labels. Here padj uses strict "<"
    # and |log2FC| must be >= VOLCANO_FC_CUTOFF; PyDeseq.py uses "<=" and LFC_CUTOFF (None = no fold-change rule).
    y_col = "neg_log10_padj"
    y_label = r"$-\log_{10}$(adjusted P, BH FDR)"
    fc_cut = config.VOLCANO_FC_CUTOFF
    sig_cut = config.VOLCANO_SIG_CUTOFF
    up_mask = (res["log2FC"] >= fc_cut) & (res["padj"] < sig_cut)        # significant and at least fc_cut higher in treated
    down_mask = (res["log2FC"] <= -fc_cut) & (res["padj"] < sig_cut)     # significant and at least fc_cut lower in treated
    ns_mask = ~(up_mask | down_mask)        # everything else = not significant
    print(f"  FDR-significant (padj < {sig_cut}, |log2FC| >= {fc_cut}): "
          f"{up_mask.sum()} up, {down_mask.sum()} down")

    stem = re.sub(r"[^0-9A-Za-z]+", "_", f"{treated}_vs_{control}").strip("_")   # safe file name part, e.g. CAF_CM_vs_control
    res.sort_values("padj").round(6).to_csv(out / f"{config.VOLCANO_TABLE_PREFIX}{stem}.csv")   # gene table sorted by padj, values rounded to 6 decimals

    # Not-significant dots first (zorder 1), up/down dots on top (zorder 2)
    fig, ax = plt.subplots(figsize=config.VOLCANO_FIG_SIZE)
    ax.scatter(res.loc[ns_mask, "log2FC"], res.loc[ns_mask, y_col], color=config.VOLCANO_NS_COLOUR,
               s=config.VOLCANO_NS_SIZE, alpha=0.55, edgecolors="none",
               label=f"Not significant ({ns_mask.sum()})", zorder=1)
    ax.scatter(res.loc[down_mask, "log2FC"], res.loc[down_mask, y_col], color=config.VOLCANO_DOWN_COLOUR,
               s=config.VOLCANO_SIG_SIZE, alpha=0.85, edgecolors="none",
               label=f"Down-regulated ({down_mask.sum()})", zorder=2)
    ax.scatter(res.loc[up_mask, "log2FC"], res.loc[up_mask, y_col], color=config.VOLCANO_UP_COLOUR,
               s=config.VOLCANO_SIG_SIZE, alpha=0.85, edgecolors="none",
               label=f"Up-regulated ({up_mask.sum()})", zorder=2)
    # Dashed lines mark the padj cutoff (horizontal) and the fold-change cutoffs (vertical)
    ax.axhline(-np.log10(sig_cut), color="black", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(fc_cut, color="black", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(-fc_cut, color="black", linestyle="--", linewidth=0.9, alpha=0.7)

    # Labels: the same rule on every plot, no hand-picked genes.
    # Top N significant genes per direction, ranked by padj (ties: larger |log2FC|).
    # Only up or down genes can be picked, so not-significant genes are never labelled.
    to_label = []
    for direction, mask, n in (("up", up_mask, config.VOLCANO_LABEL_TOP_N_UP),
                               ("down", down_mask, config.VOLCANO_LABEL_TOP_N_DOWN)):
        if int(n) <= 0:                     # 0 = no labels for this direction
            continue
        ranked = res.loc[mask].assign(abs_fc=res.loc[mask, "log2FC"].abs())   # extra column used only for the tie-break
        top = ranked.sort_values(["padj", "abs_fc"], ascending=[True, False]).head(int(n)).index.tolist()   # smallest padj first
        print(f"  Top {len(top)} {direction}-regulated genes by padj: {', '.join(top)}")
        to_label += top

    # Draw a bigger highlighted dot on top of each labelled gene
    points = []
    for gene in to_label:
        gx, gy = res.loc[gene, "log2FC"], res.loc[gene, y_col]
        ax.scatter(gx, gy, color=config.VOLCANO_HIGHLIGHT_COLOUR, edgecolor="black", linewidth=1.1,
                   s=config.VOLCANO_HIGHLIGHT_SIZE, zorder=4)
        points.append((gene, gx, gy))
    labelled = len(points)
    print(f"  Labelled {labelled} genes")

    ax.set_xlabel(rf"$\log_2$ Fold Change ({t_label} vs. {c_label})",
                  fontsize=config.VOLCANO_AXIS_FONT_SIZE, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=config.VOLCANO_AXIS_FONT_SIZE, fontweight="bold")
    title = config.VOLCANO_TITLES.get((treated, control)) or f"Volcano plot: {t_label} vs {c_label}"   # custom title from config, else built from the group labels
    if "volcano" not in title.lower():      # make sure every title says it's a volcano plot
        title = f"Volcano plot: {title}"
    ax.set_title(title, fontsize=config.VOLCANO_TITLE_FONT_SIZE, fontweight="bold", pad=12)
    ax.legend(frameon=True, facecolor="white", edgecolor="black", fontsize=config.VOLCANO_LEGEND_FONT_SIZE,
              loc="upper left")
    ax.spines["top"].set_visible(False)     # remove the top and right border lines
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    place_labels(fig, ax, points)   # after layout, so label positions are final

    figure_path = out / f"{config.VOLCANO_FILE_PREFIX}{stem}.png"
    fig.savefig(figure_path, dpi=config.DPI, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {figure_path}")


# ---- Step 3: place gene labels without overlaps ----
def place_labels(fig, ax, points):
    # Place gene labels so they do not overlap each other, the labelled dots, the legend or the plot edge.
    # Each label tries offsets at increasing distance in 8 directions and keeps the first free spot.
    # If no spot is free, it uses the spot with the least overlap.
    # Unlabelled dots are not avoided.
    fig.canvas.draw()                       # draw once so sizes and positions can be measured
    renderer = fig.canvas.get_renderer()
    ax_box = ax.get_window_extent(renderer)
    legend = ax.get_legend()
    blocked = [legend.get_window_extent(renderer)] if legend is not None else []   # labels must stay off the legend
    dot_r = 9  # pixels around each labelled dot kept free
    for _, gx, gy in points:
        px, py = ax.transData.transform((gx, gy))   # data position -> pixel position
        blocked.append(matplotlib.transforms.Bbox([[px - dot_r, py - dot_r], [px + dot_r, py + dot_r]]))

    directions = [(1, 1), (-1, 1), (1, -1), (-1, -1), (1, 0), (-1, 0), (0, 1), (0, -1)]
    distances = [14, 24, 36, 50, 66, 84, 105]   # offsets in points, nearest first
    pad = 3                                     # extra gap around each box, in pixels

    def overlap_area(box):                      # how much a label box overlaps blocked areas
        area = 0.0
        for b in blocked:
            w = min(box.x1 + pad, b.x1) - max(box.x0 - pad, b.x0)
            h = min(box.y1 + pad, b.y1) - max(box.y0 - pad, b.y0)
            if w > 0 and h > 0:
                area += w * h
        # anything outside the axes counts as overlap
        out_w = max(0, ax_box.x0 - box.x0) + max(0, box.x1 - ax_box.x1)
        out_h = max(0, ax_box.y0 - box.y0) + max(0, box.y1 - ax_box.y1)
        return area + (out_w + out_h) * 1000    # heavy penalty so labels stay inside the plot

    # Place the most significant genes (highest dots) first
    for gene, gx, gy in sorted(points, key=lambda p: -p[2]):
        best = None                             # (score, annotation, box) for the best spot so far
        for dist in distances:
            for ux, uy in directions:
                dx, dy = ux * dist, uy * dist
                ann = ax.annotate(
                    gene, xy=(gx, gy), xytext=(dx, dy), textcoords="offset points",
                    ha="left" if ux > 0 else "right" if ux < 0 else "center",
                    va="bottom" if uy > 0 else "top" if uy < 0 else "center",
                    fontsize=config.VOLCANO_LABEL_FONT_SIZE, fontweight="bold", color="black",
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="black", lw=0.7, alpha=0.9),
                    arrowprops=dict(arrowstyle="->", color="black", lw=0.8), zorder=5)
                ann.update_positions(renderer)
                ann.update_bbox_position_size(renderer)   # size the white box before measuring it
                box = ann.get_bbox_patch().get_window_extent(renderer)   # measure the whole white box, not just the text
                score = overlap_area(box)
                if best is None or score < best[0]:
                    if best is not None:
                        best[1].remove()        # drop the earlier candidate, keep the better one
                    best = (score, ann, box)
                else:
                    ann.remove()
                if score == 0:                  # free spot found, stop searching
                    break
            if best[0] == 0:
                break
        blocked.append(best[2])                 # later labels must avoid this one
        if best[0] > 0:
            print(f"  {gene}: no completely free spot for the label, placed with the least overlap")


# ---- Step 4: run every comparison ----
def run(results=None):                      # results from main.py isn't used here: the DESeq2 CSVs are read from disk instead
    out = Path(config.OUTPUT_DIR) / config.VOLCANO_FIG_DIR
    out.mkdir(parents=True, exist_ok=True)
    for treated, control in config.VOLCANO_COMPARISONS:   # one plot per comparison
        run_volcano(treated, control, out)