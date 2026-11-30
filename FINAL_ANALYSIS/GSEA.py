# GSEA.py
# The paper used single-sample GSEA on TCGA samples (violin plots, Mann–Whitney test).
# This script does something different: preranked GSEA on our own DESeq2 results, shown as a bar plot.
# Every tested gene is ranked by its DESeq2 Wald statistic.
# Gene sets come from a local .gmt file (GENE_SETS_GMT) if one is set, otherwise gseapy downloads GENE_SETS.

# ---- Imports ----
# GSEA asks whether genes in a known set (e.g. "Hypoxia") tend to go up or down together.
import os
import re
import pandas as pd
import matplotlib
matplotlib.use("Agg")                       # save figures without opening a window
import matplotlib.pyplot as plt
import gseapy as gp                         # package that runs GSEA
import config_file as config


# ---- Helper: fix gene set name typo ----
def clean_term(term):
    # Fix a doubled first letter in a gene-set name,'Pperoxisome' -> 'Peroxisome'.
    return re.sub(r"^([A-Za-z])\1", r"\1", term, flags=re.IGNORECASE)   # also trims real names starting with a doubled letter


# ---- Helper: choose the gene set source ----
# Local .gmt file if set, otherwise the library named in GENE_SETS.
def gene_set_source():
    # Local .gmt file if GENE_SETS_GMT is set (no internet needed), else the gseapy library name.
    if config.GENE_SETS_GMT:
        if not os.path.exists(config.GENE_SETS_GMT):
            raise SystemExit(f"GENE_SETS_GMT not found: {config.GENE_SETS_GMT}")
        return config.GENE_SETS_GMT, os.path.splitext(os.path.basename(config.GENE_SETS_GMT))[0]   # (file path, file name for the title)
    return config.GENE_SETS, config.GENE_SETS                       # (library name, same name for the title)


def run(results):
    # ---- Step 1: set up ----
    treat, ctrl = config.GSEA_CONTRAST                              # currently ("CAF_CM", "control")
    out = os.path.join(config.OUTPUT_DIR, config.GSEA_FIG_DIR)
    os.makedirs(out, exist_ok=True)
    treat_name = config.GROUPS[treat]["short"]                      # short label, currently "CM"
    ctrl_name = config.GROUPS[ctrl]["short"]                        # currently "Control"

    # ---- Step 2: rank all genes ----
    # Uses every gene with a Wald stat, not just significant ones, so small shared changes still count.
    de = results["de"][f"{treat}_vs_{ctrl}"]                        # DESeq2 table for this comparison
    ranking = de["stat"].dropna().sort_values(ascending=False)      # Wald stat, high (up in treated) to low (down in treated)

    # ---- Step 3: run preranked GSEA ----
    # Checks if each set's genes bunch at the top or bottom of the ranking.
    source, set_name = gene_set_source()
    gsea = gp.prerank(rnk=ranking, gene_sets=source, min_size=config.GSEA_MIN_SIZE,   # skip sets with too few genes in the ranking...
                      max_size=config.GSEA_MAX_SIZE, permutation_num=config.GSEA_PERMUTATIONS,   # ...or too many; number of permutations for p-values
                      seed=config.SEED, outdir=None, threads=config.GSEA_THREADS, verbose=False)   # seed = repeatable; outdir=None = gseapy writes no files

    # ---- Step 4: tidy and save results ----
    # NES = enrichment score normalized so sets of different sizes can be compared (+ = up in treated).
    # NOM p-val = p-value from the permutations. FDR q-val = corrected for testing many sets.
    res = gsea.res2d[["Term", "NES", "NOM p-val", "FDR q-val"]].copy()   # keep the 4 columns used here
    res[["NES", "NOM p-val", "FDR q-val"]] = res[["NES", "NOM p-val", "FDR q-val"]].astype(float)   # make them numbers
    res["Term"] = res["Term"].map(clean_term)          # fixes names in CSV and plot
    res = res.sort_values("NES", ascending=False)                   # highest NES first
    res.to_csv(os.path.join(out, f"gsea_{treat}_vs_{ctrl}.csv"), index=False)
    print(f"{(res['FDR q-val'] < config.GSEA_FDR_CUTOFF).sum()} gene sets with FDR < {config.GSEA_FDR_CUTOFF}")   # number of sets passing the FDR cutoff

    # ---- Step 5: pick sets for the plot ----
    # Chosen by NES, not FDR, so some bars may not pass the FDR cutoff (those get no star).
    top = pd.concat([res.head(config.N_PATHWAYS), res.tail(config.N_PATHWAYS)]).drop_duplicates("Term")   # top and bottom N_PATHWAYS, no repeats
    top = top.sort_values("NES")                                    # bars draw bottom-up, so highest ends on top
    colors = [config.COLORS["Up"] if n > 0 else config.COLORS["Down"] for n in top.NES]   # COLORS["Up"] if NES > 0, else COLORS["Down"]

    # ---- Step 6: draw the bar plot ----
    fig, ax = plt.subplots(figsize=(8, 0.3 * len(top) + 1.5))     # height grows with number of bars
    ax.barh(top.Term, top.NES, color=colors)                       # one bar per gene set, length = NES
    for i, q in enumerate(top["FDR q-val"]):
        if q < config.GSEA_FDR_CUTOFF:
            nes = top.NES.iloc[i]
            ax.text(nes, i, " *" if nes > 0 else "* ", va="center", ha="left" if nes > 0 else "right")   # star at the bar's outer end
    ax.axvline(0, color="black", lw=0.8)                            # right = higher in treated, left = higher in control
    ax.set_xlabel(f"Normalized enrichment score\n(+ = higher in {treat_name}, - = higher in {ctrl_name})")
    # Title built from config: gene-set library, contrast (short labels) and FDR cutoff
    ax.set_title(f"GSEA ({set_name}): {treat_name} vs {ctrl_name}  (* FDR < {config.GSEA_FDR_CUTOFF})")
    ax.tick_params(axis="y", labelsize=8)                           # smaller gene set names
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"GSEA_{treat}_vs_{ctrl}.png"), dpi=config.DPI, bbox_inches="tight")
    plt.close(fig)
    return res