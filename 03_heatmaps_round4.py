"""
03 - Round 4: heatmaps of the OXPHOS and the mitochondrially encoded genes
=========================================================================

Cleaned version of RNA_seq_alldata_2.ipynb, reduced to the analysis that is needed
for the final heatmaps. All replicates are kept here, this is not the version with
the outliers removed.

Round 4 asks whether the transcriptional response to a higher mtDNA copy number
depends on the retrograde signalling pathway. Three comparisons are made, each
time the strain with the extra copies of MIP1, ABF2 and RIM1 ("triple addition")
against its own reference strain:

  1. triple addition                   vs  wild type
  2. triple addition in bmh2 deletion  vs  bmh2 deletion
  3. triple addition in rtg2 deletion  vs  rtg2 deletion

Steps:
  1. loading the round 4 counts
  2. filtering of lowly expressed genes
  3. DE analysis with pyDESeq2, all replicates
  4. heatmaps of the log2 fold change for the OXPHOS genes and for the
     mitochondrially encoded genes, with a dot where padj < 0.1
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


## ----------------------------------- paths ----------------------------------- ##

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
DF_DIR = BASE / "dataframes" / "round4"      # every table of the round 4 analysis
PLOT_DIR = BASE / "results" / "plots"

DF_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)


## --------------------------------- strains ----------------------------------- ##

"""
| MMY116_2c | wild type                                      | Haploid |
| AFY101    | additional Mip1 Abf2 Rim1                      | Haploid |  triple addition
| AFY109    | deletion bmh2                                  | Haploid |
| AFY111    | additional Mip1 Abf2 Rim1, deletion bmh2       | Haploid |  triple addition + bmh2
| AFY115    | deletion rtg2                                  | Haploid |
| AFY117    | additional Mip1 Abf2 Rim1, deletion rtg2       | Haploid |  triple addition + rtg2
"""

STRAIN_TO_GROUP = {
    'MMY116_2c': 'wild type haploid',
    'AFY101':    'triple addition',
    'AFY109':    'bmh2 deletion',
    'AFY111':    'triple addition bmh2 deletion',
    'AFY115':    'rtg deletion',
    'AFY117':    'triple addition rtg deletion',
}

metadata_columns = ['gene_id', 'gene_name', 'gene_chr', 'gene_start', 'gene_end',
                    'gene_strand', 'gene_length', 'gene_biotype', 'gene_description', 'Family']


## ------------------------------ loading the data ------------------------------ ##

file_path = DATA / "RNA_Seq_Novogene" / "round4" / "gene_count.xlsx"
Data = pd.read_excel(file_path)

sample_columns = [col for col in Data.columns if col not in metadata_columns]
print('samples in round 4:', len(sample_columns))

# mitochondrially encoded genes
mit_genes_list = Data.loc[Data['gene_chr'] == 'Mito', 'gene_id'].tolist()
print('mitochondrially encoded genes:', len(mit_genes_list))

# only rows with a complete set of counts and a gene length are kept.
# NOTE: the original notebook used Data.dropna(), which also drops a gene when one
# of the annotation columns (gene_description, Family) is empty. The check is
# restricted to the columns that are actually used.
Data = Data.dropna(subset=sample_columns + ['gene_length']).copy()

df_genes = Data[['gene_id'] + sample_columns + ['gene_length']].set_index('gene_id')


## ------------------------------- filtering ------------------------------------ ##

# genes are kept if they have at least 30 counts in at least 3 samples
filtered_data = df_genes[((df_genes[sample_columns] >= 30).sum(axis=1) >= 3)].copy()

print(f'genes before filtering: {len(df_genes)}, after filtering: {len(filtered_data)}')

# the background list of all tested genes
pd.DataFrame({'gene': filtered_data.index}).to_csv(DF_DIR / "background_genes_round4.csv",
                                                   index=False)


## ------------------------------- the metadata --------------------------------- ##

# the strain is the part of the sample name before the last "_r"
strain_per_sample = pd.Series(sample_columns, index=sample_columns).str.replace(
    r'_r\d+$', '', regex=True)

metadata = pd.DataFrame({
    'Condition': strain_per_sample.map(STRAIN_TO_GROUP),
    'Replicate': pd.Series(sample_columns, index=sample_columns)
                   .str.extract(r'_r(\d+)$')[0].astype(int).values,
})

if metadata['Condition'].isna().any():
    raise ValueError('unknown strain in: '
                     f'{metadata.index[metadata["Condition"].isna()].tolist()}')

# pyDESeq2 joins factor and level with "_" when it builds the design matrix column
# names, so the level names use "-" instead. The contrasts below use the same spelling.
metadata['Condition'] = metadata['Condition'].str.replace(' ', '-', regex=False)

# counts: genes as columns, samples as rows, in the same order as the metadata
metadata = metadata.sort_index()
counts = filtered_data[sample_columns].T.loc[metadata.index]

# the wild type is the reference level. All comparisons give an explicit contrast,
# so the reference level only decides how the model is parameterised.
metadata["Condition"] = pd.Categorical(
    metadata["Condition"],
    categories=['wild-type-haploid', 'bmh2-deletion', 'rtg-deletion',
                'triple-addition', 'triple-addition-bmh2-deletion',
                'triple-addition-rtg-deletion'],
    ordered=True)

print(metadata.to_string())


## ------------------------------ DESeq2 analysis ------------------------------- ##

# all replicates are used here, nothing is removed
dds_haploid = DeseqDataSet(counts=counts,
                           metadata=metadata,
                           design_factors=["Replicate", "Condition"])   # replicate = batch

dds_haploid.deseq2()

"""
The three comparisons, each strain with the triple addition against its own
reference strain. The order inside the contrast matters: ["Condition", A, B]
compares A against B, so a positive log2FoldChange means higher in A.
"""

contrasts = {
    "triple_vs_wt":   ("triple-addition", "wild-type-haploid"),
    "bmh2":           ("triple-addition-bmh2-deletion", "bmh2-deletion"),
    "rtg":            ("triple-addition-rtg-deletion", "rtg-deletion"),
}

results = {}
for name, (level_a, level_b) in contrasts.items():
    stat = DeseqStats(dds_haploid, contrast=["Condition", level_a, level_b])
    stat.summary()                              # the statistical test runs here
    results[name] = stat.results_df.copy()

    sig = results[name][results[name].padj < 0.1].sort_values(by='padj')
    results[name].to_csv(DF_DIR / f"round4_results_{name}_all_genes.csv")
    sig.to_csv(DF_DIR / f"round4_results_{name}_significant.csv")

    print(f'{name}: {len(sig)} significant genes (padj < 0.1), '
          f'up: {(sig["log2FoldChange"] > 0).sum()}, down: {(sig["log2FoldChange"] < 0).sum()}')


## --------------------------- the two gene sets -------------------------------- ##

# OXPHOS subunits
oxphos = pd.read_csv(DATA / "Proteomics_data" / "oxphosMt.csv", header=0)
oxphos_list = oxphos['gene_id'].tolist()

gene_sets = {
    "Oxphos genes": [g for g in oxphos_list if g in results["triple_vs_wt"].index],
    "Mitochondrial genes": [g for g in mit_genes_list if g in results["triple_vs_wt"].index],
}

for set_name, genes in gene_sets.items():
    for name in contrasts:
        results[name].loc[genes].to_csv(
            DF_DIR / f"round4_{name}_{set_name.split()[0].lower()}.csv")


## --------------------------------- heatmaps ----------------------------------- ##

"""
The heatmap shows the log2 fold change of the three comparisons for one gene set.
A black dot marks the genes with padj < 0.1. The colour scale is symmetric around
zero, so white always means "no change".
"""

row_labels = {
    "triple_vs_wt": "Triple addition vs WT",
    "rtg":          "Triple addition - RTG2 vs WT",
    "bmh2":         "Triple addition - BMH2 vs WT",
}
row_order = ["triple_vs_wt", "rtg", "bmh2"]

for set_name, genes in gene_sets.items():

    # rows = the comparisons, columns = the genes
    lfc = pd.DataFrame({row_labels[n]: results[n].loc[genes, "log2FoldChange"]
                        for n in row_order}).T
    padj = pd.DataFrame({row_labels[n]: results[n].loc[genes, "padj"]
                         for n in row_order}).T

    lim = np.nanmax(np.abs(lfc.values))          # symmetric colour scale, 0 = white

    fig, ax = plt.subplots(figsize=(0.35 * len(genes) + 2, 2.4))
    im = ax.imshow(lfc.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")

    # a dot for every significant gene (a missing padj is never significant)
    rows, cols = np.where(padj.values < 0.1)
    ax.scatter(cols, rows, s=12, c="black")

    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=90)
    ax.set_yticks(range(len(row_order)))
    ax.set_yticklabels(lfc.index)
    fig.colorbar(im, ax=ax, label="log2 fold change")
    ax.set_title(f'{set_name} - dot: padj < 0.1')

    plt.tight_layout()
    stem = set_name.split()[0].lower()
    plt.savefig(PLOT_DIR / f"round4_{stem}_heatmap.png", dpi=300)
    plt.savefig(PLOT_DIR / f"round4_{stem}_heatmap.eps")
    plt.show()

    lfc.to_csv(DF_DIR / f"round4_{stem}_heatmap_log2FoldChange.csv")
    padj.to_csv(DF_DIR / f"round4_{stem}_heatmap_padj.csv")

print('\ndone - the heatmaps are in', PLOT_DIR)
