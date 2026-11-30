# config_file.py

# All settings for the analysis. Change the paths, samples and groups below for a different dataset.
# Every analysis file reads its settings from here, so they need no edits.

# 1. Input and output files
# Salmon count and TPM tables, plus the output folder. The folder name has a space before the slash.
# That space is part of the real path, so leave it as is.
COUNTS_FILE = "/Users/vedangi/PycharmProjects/RNASeq_ColorectalCancerOrganoids /FINAL_ANALYSIS/salmon.merged.gene_counts.tsv"
TPM_FILE = "/Users/vedangi/PycharmProjects/RNASeq_ColorectalCancerOrganoids /FINAL_ANALYSIS/salmon.merged.gene_tpm.tsv"
DATA_FILE = TPM_FILE                        # PCA.py and VolcanoPlot.py read the TPM file under this name
OUTPUT_DIR = "/Users/vedangi/PycharmProjects/RNASeq_ColorectalCancerOrganoids /FINAL_ANALYSIS/results"
GENE_COLUMN = "gene_name"                   # column in the Salmon tables that holds gene names
SEED = 42                                   # random seed, so PCA and K-means give the same result each run

# 2. Samples and groups
# Maps each sample ID to its group. Sample IDs must match the count table column names.
SAMPLES = {
"SRR23714726": "control",
"SRR23714727": "control",
"SRR23714728": "control",
"SRR23714729": "CAF_coculture",
"SRR23714730": "CAF_coculture",
"SRR23714731": "CAF_coculture",
"SRR23714732": "CAF_CM",
"SRR23714733": "CAF_CM",
"SRR23714734": "CAF_CM",
}

# Display name, short plot label and plot colour for each group.
GROUPS = {
    "control":       {"label": "Control (no treatment)",      "short": "Control", "colour": "#1f77b4"},
    "CAF_coculture": {"label": "CAF co-culture (CAF)",        "short": "CAF",     "colour": "#d95f02"},
    "CAF_CM":        {"label": "CAF-conditioned medium (CM)", "short": "CM",      "colour": "#dd1c77"},
}

# Stops the script early if a sample uses a group name that isn't defined in GROUPS.
_unknown_groups = sorted(set(SAMPLES.values()) - set(GROUPS))
if _unknown_groups:
    raise SystemExit(f"These groups are used in SAMPLES but not defined in GROUPS: {_unknown_groups}")

# 3. Contrasts
# Each contrast is written as (treated, control). Every non-control group gets compared to control.
CONTROL = "control"
CONTRASTS = [(group, CONTROL) for group in GROUPS if group != CONTROL]
EXTRA_CONTRASTS = [("CAF_coculture", "CAF_CM")]   # one extra head-to-head comparison
CONTRASTS += EXTRA_CONTRASTS                      # combine the automatic and extra contrasts

# 4. Gene filtering and significance cutoffs
# Used by PyDeseq.py
MIN_CPM = 1.0                # a gene must reach this counts-per-million in enough samples to be kept
MIN_SAMPLES_CPM = 3          # the number of samples that must reach MIN_CPM
PADJ_CUTOFF = 0.05           # adjusted p-value (BH FDR) cutoff for calling a gene significant
LFC_CUTOFF = None            # log2 fold-change cutoff. None turns this filter off.

# 5. PCA and K-means
# Used by PCA.py
PCA_TITLE = "Principal component analysis (PCA) of gene expression"
PCA_LEGEND_TITLE = "Biological condition"
PCA_TOP_GENES = 0            # 0 uses all genes. A number uses only that many of the most variable genes.
PCA_PSEUDOCOUNT = 1.0        # added to every value before the log2 transform
PCA_SCALE = True             # True scales each gene to the same spread before PCA
PCA_COMPONENTS = 5           # number of principal components to calculate
N_CLUSTERS = None            # number of K-means clusters. None uses one cluster per group.

# 6. Heatmap
N_HEATMAP = 10                                              # number of genes in the heatmap
HEATMAP_GROUP_ORDER = ["control", "CAF_CM", "CAF_coculture"]  # order of the groups in the heatmap

# 7. Volcano plots (DESeq2 results from PyDeseq.py: log2FoldChange vs -log10(padj, BH FDR))
VOLCANO_COMPARISONS = [("CAF_CM", "control"), ("CAF_coculture", "control")]   # comparisons to plot
VOLCANO_FIG_DIR = "volcano"                  # subfolder of OUTPUT_DIR
VOLCANO_FILE_PREFIX = "volcano_"             # start of each plot file name
VOLCANO_TABLE_PREFIX = "volcano_table_"      # start of each table file name
VOLCANO_DESEQ_FILES = {}                     # empty = find the PyDeseq CSV automatically; else (treated, control): "path"
VOLCANO_DROP_NONCODING = True                # drop non-coding RNA names
VOLCANO_NONCODING_PATTERN = r"^(RNU\d|RNY\d|RN7S|SNOR[AD]|MIR\d|LINC\d|Y_RNA)"   # gene name patterns for non-coding RNA
VOLCANO_SIG_CUTOFF = PADJ_CUTOFF             # same cutoff as the heatmap
VOLCANO_FC_CUTOFF = 1.0                      # minimum |log2 fold change| (1 = 2-fold)
# Labels: same rule on every volcano, no hand-picked genes.
# Top N FDR-significant genes per direction, ranked by padj. 0 = no labels for that direction.
VOLCANO_LABEL_TOP_N_UP = 5
VOLCANO_LABEL_TOP_N_DOWN = 0
VOLCANO_LABEL_OFFSETS = [(10, 8), (-35, 10), (12, -8), (10, 12), (-38, -10), (12, 5), (-35, 6), (-32, 10)]   # (x, y) offsets for label placement
VOLCANO_TITLES = {                           # empty = automatic title
    ("CAF_coculture", "control"):
        "Volcano plot: Differentially Expressed Genes in Patient #MS CRC Mini-Colons\nCultured with Autologous CAFs",
}
# Colours and sizes. Up = higher in treated, down = lower in treated, NS = not significant (grey).
VOLCANO_UP_COLOUR = "#B2182B"
VOLCANO_DOWN_COLOUR = "#2166AC"
VOLCANO_NS_COLOUR = "#BDBDBD"
VOLCANO_HIGHLIGHT_COLOUR = "gold"            # colour of the labelled genes
VOLCANO_FIG_SIZE = (9, 7.5)                  # width and height in inches
VOLCANO_NS_SIZE = 18
VOLCANO_SIG_SIZE = 26
VOLCANO_HIGHLIGHT_SIZE = 65
VOLCANO_AXIS_FONT_SIZE = 12
VOLCANO_TITLE_FONT_SIZE = 13
VOLCANO_LEGEND_FONT_SIZE = 10
VOLCANO_LABEL_FONT_SIZE = 9.5

# 8. Figures
DPI = 150                                    # image resolution, used when saving figures

# 9. GSEA
GSEA_CONTRAST = ("CAF_CM", "control")       # the comparison GSEA uses
GSEA_FIG_DIR = "gsea"                        # subfolder of OUTPUT_DIR
TREATMENT = "CAF-CM"                         # hyphenated treatment name. Not the same as the group key CAF_CM.
GENE_SETS = "MSigDB_Hallmark_2020"           # Hallmark gene sets: 50 curated sets of broad biological processes
GSEA_PERMUTATIONS = 1000                     # number of permutations
GSEA_FDR_CUTOFF = 0.25                       # FDR cutoff for GSEA results
GSEA_MIN_SIZE = 15                           # smallest gene set to keep
GSEA_MAX_SIZE = 500                          # largest gene set to keep
GSEA_THREADS = 4                             # number of threads GSEA uses
N_PATHWAYS = 10                              # number of pathways
COLORS = {"Up": "red", "Down": "blue"}       # colours keyed by the Up and Down labels from PyDeseq.py
GENE_SETS_GMT = ""   # path to a local .gmt file. Leave empty to download GENE_SETS (needs internet).