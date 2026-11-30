RNASeq_ColorectalCancerOrganoids

Mini-Colon RNA-seq Analysis: nf-core Processing and Python Differential Expression (GSE226723)

Paper I looked at:

Lorenzo-Martín, L. F., et al. (2025). Patient-derived mini-colons enable long-term modeling of tumor–microenvironment complexity. Nature Biotechnology, 43, 727–736. https://doi.org/10.1038/s41587-024-02301-4

Goal: Run the RNA-seq SRR files through the nf-core RNAseq pipeline (STAR/Salmon). Analyze the results in Python.

Note: The paper analyzed its data in R (edgeR, limma-voom). This analysis uses Python (pyDESeq2), so the results will differ from the paper.

Steps for pipeline:

Understand Data
Set up SDSC Expanse Terminal
Downloading FASTQ files
Running Pipeline
Download results to own computer

1. Data: GEO Samples and Experimental Groups

Look at the NCBI GEO entry GSE226723 to identify the conditions and the SRR files for each one. For example:

Control SRR files: SRR23714726, SRR23714727, SRR23714728

CAF co-culture SRR files: SRR23714729, SRR23714730, SRR23714731

CAF-conditioned medium (CM) SRR files: SRR23714732, SRR23714733, SRR23714734

2. Setting Up the SDSC Expanse Terminal

Need username, Slurm account/allocation, Project Directory:

Username: <your_username>

Slurm account:

Project Directory: <project_dir>

SRA Toolkit Version: 2.10.9

Get a shell:

Option A: Log in to the Expanse portal (Open OnDemand) with ACCESS credentials and open Clusters > Expanse Shell Access.
Option B: SSH from a laptop. When I was running this program, the SSH key did not work, so I used Option A.

Confirm the account and modules:

Run squeue with your username to check your jobs, then load the SRA Toolkit module named sratoolkit/2.10.9/rn4humf.

3. Downloading and Converting the FASTQ Files

The SRA files were downloaded with prefetch into the sra folder. They were converted to FASTQ files with fasterq-dump and compressed to .fastq.gz files.

Read layout: Each SRR has its own file, as the RNA data runs are single-end.

4. Running the nf-core/rnaseq Pipeline

For this project, I chose the nf-core/rnaseq pipeline, version 3.14.0, with the STAR/Salmon pathway (aligner star_salmon). The paper used STAR 2.7.0e for alignment.

Step 1 of running the pipeline: Samplesheet

run_rnaseq.sh creates samplesheet.csv from the FASTQ files. Use absolute paths. Strandedness is set to auto.

Step 2: Launch with sbatch

Submit the job by running sbatch followed by run_rnaseq.sh. Check the job with squeue for the job ID, showing the job ID, name, state, and time limit. Check the final status with sacct for the job ID, showing the job ID, name, state, elapsed time, and exit code. The job is finished when the state is COMPLETED and the exit code is 0:0. My run took about 3 hours.

The pipeline produces:

results/star_salmon/salmon.merged.gene_counts.tsv: gene counts (needed for the analysis)
results/star_salmon/salmon.merged.gene_tpm.tsv: gene TPM values (needed for the PCA)
results/multiqc/star_salmon/multiqc_report.html: quality control summary (read quality, alignment rate, strandedness, duplication)

5. Downloading the Results to Your Laptop

First identify the files you need for your analysis and only download those: the gene counts file and the gene TPM file. Confirm in the Expanse terminal that both files exist in the results/star_salmon folder.

Download with the portal file browser:

In Expanse, click Files to see your home directory.
Click on "Change Directory" and edit the pathname: <project_dir>/results/star_salmon
Click the file once.
Click Download in the top right.

The counts file is about 1.2 MB and the TPM file is about 1.9 MB from my pipeline, so both should download without issues. Then check if your file is downloaded on the computer.

6. Running the Python Analysis: Configuration, Scripts, and Results

Input Configuration:

All settings are in config_file.py. You don't pass arguments on the command line. Before running, set:

COUNTS_FILE and TPM_FILE: the paths to the gene counts and TPM files
OUTPUT_DIR: the folder for results (change this for each new dataset so older results are not overwritten)
SAMPLES: each sample ID and its group
GROUPS: the group names and labels
CONTRASTS and VOLCANO_COMPARISONS: which groups to compare
PADJ_CUTOFF: the adjusted p-value cutoff (default 0.05)
VOLCANO_FC_CUTOFF: the minimum fold change for the volcano plot (default 1, which is 2-fold)

To change a threshold or a sample group, change config_file.py. You don't need to edit the analysis scripts.

Changing samples and groups (for more groups or a different dataset):

Make these changes in config_file.py only. The analysis scripts read the group names from the config.

SAMPLES: list each sample ID and the name of its group. Every group name used here must also appear in GROUPS.
GROUPS: define each group once, with its label (full name shown on plots), short (short name used in heatmap and PCA labels) and colour (hex code).
CONTROL: set this to the name of your control group.
CONTRASTS is built automatically: each non-control group is compared against CONTROL. Add any other pair to EXTRA_CONTRASTS, for example ("CAF_coculture", "CAF_CM").
These settings are typed by hand, so update them to match your group names. They are not built automatically:
HEATMAP_GROUP_ORDER: the column order in the heatmap
VOLCANO_COMPARISONS and VOLCANO_TITLES: one volcano plot per pair
GSEA_CONTRAST: the one comparison that GSEA uses
If a name here does not match a group in GROUPS, the plot may fail or show the wrong comparison, so check the output after each change.
Check that every group has enough samples for DESeq2. The current dataset has three samples per group.
Set OUTPUT_DIR to a new folder before running a new dataset.

Installing the packages:

I had installed these package versions. The versions used for these results were Python 3.9.6, pydeseq2 0.4.12, gseapy 1.3.2, pandas 2.1.4, numpy 1.26.4, scipy 1.13.1, matplotlib 3.9.4, seaborn 0.13.2, scikit-learn 1.6.1, and anndata 0.10.9.

Running the script:

Run main.py with Python. It runs the PCA, PyDESeq2, heatmap, volcano, and GSEA steps in that order.

Run it from the project folder (the one that contains config_file.py, main.py and FINAL_ANALYSIS). It prints "Done" when it finishes, and all outputs go to the OUTPUT_DIR folder set in config_file.py.

Running the scripts:

config_file.py: settings for all the scripts (paths, samples, groups, cutoffs)
main.py: runs everything in order
PyDeseq.py: runs DESeq2 for each comparison and writes the results tables
PCA.py: runs a PCA on the TPM values and plots the samples
VolcanoPlot.py: plots the DESeq2 results as volcano plots
FINAL_ANALYSIS/heatmap.py: makes heatmaps of the differentially expressed genes
FINAL_ANALYSIS/GSEA.py: runs gene set enrichment analysis (GSEA) with MSigDB Hallmark gene sets

Results on the scripts:

Differential Expression DESeq2 (de folder): One row per gene.
baseMean is how abundant the gene is overall.
log2FoldChange shows how much the gene changed. +1 means twice as high in the treated group.
stat is the Wald statistic.
pvalue is the chance of seeing this change if there is no real difference.
padj is the p-value corrected for testing many genes.
PCA (pca folder): A scatterplot with one dot per sample. Samples close together have similar expression overall.
Volcano plot (volcano folder): A V-shaped scatterplot with one dot per gene. The x-axis is log2 fold change and the y-axis is -log10(padj). Colored dots in the upper corners pass both cutoffs.
Heatmap (figures folder): A grid where each row is a gene and each column is a sample. Red means high expression and blue means low.
GSEA (gsea folder): Instead of single genes, it looks at whole pathways. It uses the MSigDB Hallmark gene sets to identify which genes are associated with biological processes.
Positive NES: the pathway is higher in the treated group.
Negative NES: the pathway is higher in the control group.
