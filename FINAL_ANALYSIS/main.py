# main.py
#   Run this script to perform all the analyses for this project.
#   Settings are in config_file.py
#   Outputs go to the results folder specified in config_file.py

import os                                   # used only to create the output folder
import config_file as config                # short alias so settings read as config.OUTPUT_DIR
import PCA                                  # sample PCA plots
import PyDeseq                              # Python version of DESeq2 for differential expression
import VolcanoPlot                          # volcano plot built from the DESeq2 results
from FINAL_ANALYSIS import GSEA, heatmap    # both modules live in the FINAL_ANALYSIS folder

# Creates the output folder if it's missing. exist_ok=True stops it from erroring if the folder already exists.
os.makedirs(config.OUTPUT_DIR, exist_ok=True)

# Independent of the other steps, so it can run first.
print("\n== PCA ==")
PCA.run()

# Returns the DESeq2 results table. The next three steps all use it, so this must run before them.
print("\n== DESeq2 ==")
results = PyDeseq.run()

# Reads the DESeq2 results and plots the top genes as a heatmap.
print("\n== Heatmap ==")
heatmap.run(results)

# Plots fold change against significance for every gene in the results.
print("\n== Volcano plot ==")
VolcanoPlot.run(results)

# Gene set enrichment analysis. Uses the same results table, so it also depends on DESeq2 finishing first.
print("\n== GSEA ==")
GSEA.run(results)

print(f"\nDone. Outputs are in {config.OUTPUT_DIR}/")