"""
01 - Quality control, preprocessing and DESeq2 analysis (RNA-seq rounds 1-3)
===========================================================================

Bulk RNA-seq analysis for yeast. The question behind the analysis: how is the
mitochondrial DNA (mtDNA) copy number regulated? Strains were created in which the
limiting factors Mip1, Abf2 and Rim1 were either deleted (diploid, hemizygous
deletions) or added as extra copies (haploid, additions). Here the effect of these
mutations on the transcriptome is analysed.

What this script does:

1. the counts of the three experimental rounds are combined
2. quality control
     - total mapped reads per sample
     - fraction of mitochondrially encoded reads per sample
3. filtering of lowly expressed genes (the criterion is set in one place, see
   "FILTERING CRITERION" below)
4. TPM normalization, with the TPM counts per replicate for the genes of interest
5. PCA analysis, PC1 against PC2
6. DE analysis with pyDESeq2 and the number of up- and downregulated genes

Every table that the analysis needs is written to the folder `dataframes/`, which
is what 02_figures_4_and_5.py reads. The figures go to `results/plots/`.

Environment: python 3.9 with pandas, numpy, scanpy, anndata, scikit-learn,
pydeseq2 (0.4.x), matplotlib, seaborn, openpyxl.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import anndata as ad
import scanpy as sc

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


## ----------------------------------- paths ----------------------------------- ##

# all paths are relative to this script, so the folder can be moved or shared
# without changing anything in the code

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
DF_DIR = BASE / "dataframes"          # every table the analysis needs
PLOT_DIR = BASE / "results" / "plots"

DF_DIR.mkdir(parents=True, exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)


## =========================== FILTERING CRITERION ============================== ##

"""
A gene is kept only if it has at least MIN_COUNTS counts in at least MIN_SAMPLES
samples. Genes that do not fulfil this are filtered out before the normalization
and before DESeq2, because a gene that is seen in only one or two samples cannot
be tested reliably.

These are the only two numbers that define the filtering, they are set here so
that the criterion does not have to be searched for in the code.
"""

MIN_COUNTS = 30        # a gene needs at least this many counts ...
MIN_SAMPLES = 3        # ... in at least this many samples

## ============================================================================== ##


## --------------------------------- strains ----------------------------------- ##

"""
| ASY20     | WT_diploid                       | Diploid |
| ASY46     | Double_Deletion  (Mip1 Abf2)     | Diploid |
| AFY3      | Triple_Deletion  (Mip1 Abf2 Rim1)| Diploid |
| MMY116_2c | WT_haploid                       | Haploid |
| ASY59_4   | Double_Addition  "original"      | Haploid |
| AFY98_1   | Double_Addition  "new 1"         | Haploid |
| AFY98_2   | Double_Addition  "new 2"         | Haploid |
| AFY57     | Triple_Addition  "original"      | Haploid |
| AFY101_2  | Triple_Addition  "new 1"         | Haploid |
| AFY102    | Triple_Addition  "new 2"         | Haploid |
| AFY074    | 2x Triple_Addition               | Haploid |

AFY25 (quadruple deletion) and AFY55_5 (quadruple addition) are excluded, because
no effect was observed for them.
"""

DROP_SAMPLES = ['AFY25_r1', 'AFY55_5_r1', 'AFY25_r2', 'AFY55_5_r2', 'AFY25_r3', 'AFY55_5_r3']

# strain -> group. The mapping is explicit (instead of startswith) so that a strain
# can never fall into the wrong group by accident.
STRAIN_TO_GROUP = {
    'MMY116_2c': 'wild type haploid',
    'ASY20':     'wild type diploid',
    'ASY59_4':   'double addition',
    'AFY98_1':   'double addition "new 1"',
    'AFY98_2':   'double addition "new 2"',
    'AFY57':     'triple addition',
    'AFY101_2':  'triple addition "new 1"',
    'AFY102':    'triple addition "new 2"',
    'AFY074':    '2x triple addition',
    'ASY46':     'double deletion',
    'AFY3':      'triple deletion',
}

group_colors = {
    'wild type haploid': 'k',
    'wild type diploid': 'dimgrey',
    'double addition': 'turquoise',
    'double addition "new 1"': 'lightblue',
    'double addition "new 2"': 'cornflowerblue',
    'triple addition "new 1"': 'plum',
    'triple addition "new 2"': 'orchid',
    'triple addition': 'darkviolet',
    '2x triple addition': 'darkred',
    'double deletion': 'indigo',
    'triple deletion': 'navy',
}

haploid_strains = ['MMY116_2c', 'ASY59_4', 'AFY57', 'AFY98_1', 'AFY98_2',
                   'AFY101_2', 'AFY102', 'AFY074']
diploid_strains = ['ASY20', 'ASY46', 'AFY3']

# columns of the Novogene count tables that are not samples
metadata_columns = ['gene_id', 'gene_name', 'gene_chr', 'gene_start', 'gene_end',
                    'gene_strand', 'gene_length', 'gene_biotype', 'gene_description', 'Family']


## ------------------------------ loading the data ------------------------------ ##

"""
The three rounds are merged on gene_id. The gene annotation is taken from round 2,
which has the most genes. Genes that were only called in some rounds (the "novel."
genes) are removed.
"""

file_path_1 = DATA / "RNA_Seq_Novogene" / "round1" / "original_data" / "gene_count.xls"
file_path_2 = DATA / "RNA_Seq_Novogene" / "round2" / "original_data" / "Gene_Counts.xlsx"
file_path_3 = DATA / "RNA_Seq_Novogene" / "round3" / "gene_count.csv"

# round 1 is a tab separated file although it has the ending .xls
Data1 = pd.read_csv(file_path_1, sep='\t')
Data2 = pd.read_excel(file_path_2)
Data3 = pd.read_csv(file_path_3, header=0, sep=";")

samples_data1 = [col for col in Data1.columns if col not in metadata_columns]
samples_data2 = [col for col in Data2.columns if col not in metadata_columns]
samples_data3 = [col for col in Data3.columns if col not in metadata_columns]

metadata_data2 = Data2[metadata_columns].drop_duplicates(subset='gene_id')

combined = pd.merge(Data1[['gene_id'] + samples_data1],
                    Data2[['gene_id'] + samples_data2],
                    on='gene_id', how='outer', suffixes=('_1', '_2'))
combined = pd.merge(combined, Data3[['gene_id'] + samples_data3], on='gene_id', how='outer')

data_all_rounds = pd.merge(combined, metadata_data2, on='gene_id', how='outer')

novel_genes_ids = data_all_rounds.loc[
    data_all_rounds['gene_id'].str.startswith('novel.'), 'gene_id']
print('genes that are not in all three rounds:', len(novel_genes_ids))

data_all_rounds = data_all_rounds[~data_all_rounds['gene_id'].isin(novel_genes_ids)].copy()
data_all_rounds.drop(columns=DROP_SAMPLES, inplace=True)

sample_columns = [col for col in data_all_rounds.columns if col not in metadata_columns]

# only rows with a complete set of counts and a gene length are kept.
# NOTE: in the original notebook this was data_all_rounds.dropna(), which also looks
# at the annotation columns (gene_description, Family), so a gene could be lost only
# because its annotation was missing. The check is restricted to what is used.
n_before = len(data_all_rounds)
data_all_rounds = data_all_rounds.dropna(subset=sample_columns + ['gene_length']).copy()
print(f'genes before dropping incomplete rows: {n_before}, after: {len(data_all_rounds)}')
print(f'number of samples: {len(sample_columns)}')

# mitochondrially encoded genes
mit_genes = data_all_rounds[data_all_rounds['gene_chr'] == 'Mito']
mito_genes_list = mit_genes['gene_id'].tolist()
print('mitochondrially encoded genes:', len(mito_genes_list))

# the gene annotation, needed later for the gene_id <-> gene_name translation
gene_annotation = data_all_rounds[['gene_id', 'gene_name', 'gene_chr', 'gene_length']].copy()
gene_annotation['is_mitochondrial'] = gene_annotation['gene_chr'] == 'Mito'
gene_annotation.to_csv(DF_DIR / "gene_annotation.csv", index=False)


## ---------------------------- the sample metadata ----------------------------- ##

# the strain is the part of the sample name before the last "_r", the replicate the
# number after it
strain_per_sample = pd.Series(sample_columns, index=sample_columns).str.replace(
    r'_r\d+$', '', regex=True)
replicate_per_sample = pd.Series(sample_columns, index=sample_columns).str.extract(
    r'_r(\d+)$')[0].astype(int)

if not strain_per_sample.isin(STRAIN_TO_GROUP).all():
    raise ValueError('unknown strain in: '
                     f'{strain_per_sample[~strain_per_sample.isin(STRAIN_TO_GROUP)].tolist()}')

sample_info = pd.DataFrame({
    'Strain': strain_per_sample,
    'Condition': strain_per_sample.map(STRAIN_TO_GROUP),
    'Replicate': replicate_per_sample,
    'Ploidy': np.where(strain_per_sample.isin(diploid_strains), 'diploid', 'haploid'),
})
sample_info.index.name = 'Sample'


## ------------------------------ quality control ------------------------------- ##

"""
Two things are checked per sample:

  - the total number of mapped reads: a sample with far fewer reads than the rest
    was sequenced badly
  - the fraction of mitochondrially encoded reads: if this is too high it suggests
    dying or stressed cells
"""

tot_mapped_reads = data_all_rounds[sample_columns].sum()
mit_reads = mit_genes[sample_columns].sum()
frac_mit = mit_reads / tot_mapped_reads

qc = sample_info.copy()
qc['total_mapped_reads'] = tot_mapped_reads
qc['mito_reads'] = mit_reads
qc['fraction_mito_reads'] = frac_mit
qc = qc.sort_values(by=['Condition', 'Replicate'])
qc.to_csv(DF_DIR / "qc_per_sample.csv")

bar_colors = [group_colors[g] for g in qc['Condition']]

# ---- total mapped reads per sample ----
plt.figure(figsize=(18, 8))
plt.bar(qc.index, qc['total_mapped_reads'], color=bar_colors)
plt.ylabel('total mapped reads', fontsize=14)
plt.xlabel('sample', fontsize=14)
plt.title('Total mapped reads per sample', fontsize=16)
plt.xticks(rotation=90)
plt.axhline(qc['total_mapped_reads'].median(), color='red', linestyle='--',
            label=f"median = {qc['total_mapped_reads'].median():.2e}")
handles = [plt.Rectangle((0, 0), 1, 1, color=group_colors[g]) for g in group_colors]
plt.legend(handles + [plt.Line2D([], [], color='red', linestyle='--')],
           list(group_colors.keys()) + ['median'], title="sample groups",
           bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=8)
plt.tight_layout()
plt.savefig(PLOT_DIR / "qc_total_mapped_reads_per_sample.png", dpi=300)
plt.show()

# ---- fraction of mitochondrially encoded reads per sample ----
plt.figure(figsize=(18, 8))
bars = plt.bar(qc.index, qc['fraction_mito_reads'], color=bar_colors)
plt.ylabel('mitochondrially encoded reads / total mapped reads', fontsize=14)
plt.xlabel('sample', fontsize=14)
plt.title('Fraction of mitochondrially encoded reads per sample', fontsize=16)
plt.xticks(rotation=90)
for bar, value in zip(bars, qc['fraction_mito_reads']):
    # get_x() centers the text on the bar, get_height() puts it just above the bar
    plt.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.002,
             f'{value:.3f}', ha='center', va='bottom', rotation=90, fontsize=7)
handles = [plt.Rectangle((0, 0), 1, 1, color=group_colors[g]) for g in group_colors]
plt.legend(handles, group_colors.keys(), title="sample groups",
           bbox_to_anchor=(1.01, 1), loc='upper left', fontsize=8)
plt.tight_layout()
plt.savefig(PLOT_DIR / "qc_fraction_mito_reads_per_sample.png", dpi=300)
plt.show()

# ---- the two against each other ----
plt.figure(figsize=(10, 6))
for group, color in group_colors.items():
    sub = qc[qc['Condition'] == group]
    plt.scatter(np.log10(sub['total_mapped_reads']), sub['fraction_mito_reads'],
                alpha=0.8, label=group, color=color)
plt.xlabel('log10(total mapped reads)', fontsize=12)
plt.ylabel('fraction of mitochondrially encoded reads', fontsize=12)
plt.title('Quality control: mitochondrial fraction vs sequencing depth', fontsize=14)
plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(PLOT_DIR / "qc_frac_mito_vs_total_reads.png", dpi=300)
plt.show()


## ------------------------------- filtering ------------------------------------ ##

# the criterion itself is defined at the top of the script, under
# "FILTERING CRITERION"

df_genes = data_all_rounds[['gene_id'] + sample_columns + ['gene_length']].set_index('gene_id')

n_samples_passing = (df_genes[sample_columns] >= MIN_COUNTS).sum(axis=1)
keep = n_samples_passing >= MIN_SAMPLES
filtered_genes = df_genes[keep].copy()

print(f'\nfiltering criterion: at least {MIN_COUNTS} counts in at least {MIN_SAMPLES} samples')
print(f'genes before filtering: {len(df_genes)}')
print(f'genes after filtering:  {len(filtered_genes)}')
print(f'genes removed:          {len(df_genes) - len(filtered_genes)}')

# a plot that shows what the criterion does: for every gene, in how many samples it
# reaches MIN_COUNTS. Everything left of the line is thrown away.
plt.figure(figsize=(9, 5))
plt.hist(n_samples_passing, bins=np.arange(-0.5, len(sample_columns) + 1.5, 1),
         color='silver', edgecolor='white')
plt.axvline(MIN_SAMPLES - 0.5, color='red', linestyle='--',
            label=f'criterion: >= {MIN_COUNTS} counts in >= {MIN_SAMPLES} samples')
plt.xlabel(f'number of samples in which a gene reaches {MIN_COUNTS} counts')
plt.ylabel('number of genes')
plt.title(f'Filtering: {len(filtered_genes)} of {len(df_genes)} genes are kept')
plt.yscale('log')
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(PLOT_DIR / "qc_filtering_criterion.png", dpi=300)
plt.show()

# the background list of all tested genes, needed for enrichment analyses
pd.DataFrame({'gene': filtered_genes.index}).to_csv(
    DF_DIR / "background_genes_round123.csv", index=False)

filtered_genes[sample_columns].to_csv(DF_DIR / "counts_filtered.csv")


## --------------------------- TPM normalization -------------------------------- ##

def read_counts2tpm_(df, sample_cols):
    """convert read counts to TPM (transcripts per million)"""

    result = df.copy()                                 # copy, otherwise names get lost
    sample_reads = result[sample_cols]
    gene_len = pd.to_numeric(result['gene_length'], errors='coerce').values

    # normalize by gene length (1e3 converts the gene length to kb)
    normalize_by_genelength = sample_reads.values * 1e3 / gene_len[:, np.newaxis]

    # the scaling factor normalizes for the sequencing depth
    scaling_factor = np.sum(normalize_by_genelength, axis=0).reshape(1, -1) / 1e6

    tpm = normalize_by_genelength / scaling_factor
    return pd.DataFrame(tpm, columns=sample_cols, index=sample_reads.index)


TPM_MasterCount = read_counts2tpm_(filtered_genes, sample_columns)

# check that the normalization is correct: every column has to sum to 1e6
print('\ncolumn sums of the TPM matrix (should all be 1e6):',
      TPM_MasterCount.sum(axis=0).round(1).unique())

TPM_MasterCount.to_csv(DF_DIR / "tpm_round123.csv")


## ------------------------- TPM counts per replicate --------------------------- ##

"""
Two views of the normalized counts:

  1. the TPM distribution of every sample, to see that the normalization worked and
     that no replicate sticks out
  2. the TPM of the genes of interest per condition, split by replicate - this is
     the plot from the original notebook
"""

# ---- 1. TPM distribution per sample ----
tpm_long = np.log10(TPM_MasterCount + 1)
order = qc.index.tolist()

plt.figure(figsize=(18, 7))
plt.boxplot([tpm_long[s].values for s in order], labels=order, showfliers=False)
plt.ylabel('log10(TPM + 1)', fontsize=13)
plt.xlabel('sample', fontsize=13)
plt.title('TPM counts per sample and replicate', fontsize=15)
plt.xticks(rotation=90)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(PLOT_DIR / "qc_tpm_per_sample.png", dpi=300)
plt.show()

# ---- 2. TPM of the genes of interest, per condition and replicate ----

"""
Genes of interest:

  Sir2 = YDL042C      Pim1 = YBL022C      Mip1 = YOR330C      Rim1 = YCR028C-A
  Hmi1 = YOL095C      Abf2 = YMR072W      Cim1 = YOR114W      Mrx6 = YNL295W

Mitochondrially encoded:

  COX1 = Q0045        COX2 = Q0250        COB  = Q0105        VAR1 = Q0140
"""

genes_of_interest = {
    'Sir2': 'YDL042C', 'Pim1': 'YBL022C', 'Mip1': 'YOR330C', 'Rim1': 'YCR028C-A',
    'Hmi1': 'YOL095C', 'Abf2': 'YMR072W', 'Cim1': 'YOR114W', 'Mrx6': 'YNL295W',
    'COX1': 'Q0045', 'COX2': 'Q0250', 'COB': 'Q0105', 'VAR1': 'Q0140',
}

tpm_counts = TPM_MasterCount.T                      # samples as rows
tpm_counts = tpm_counts.join(sample_info[['Condition', 'Replicate']])

# the TPM of the genes of interest, saved as one table
goi_present = {name: gid for name, gid in genes_of_interest.items()
               if gid in TPM_MasterCount.index}
missing = sorted(set(genes_of_interest) - set(goi_present))
if missing:
    print('genes of interest that did not pass the filtering:', missing)

tpm_goi = tpm_counts[list(goi_present.values()) + ['Condition', 'Replicate']].copy()
tpm_goi = tpm_goi.rename(columns={gid: name for name, gid in goi_present.items()})
tpm_goi.to_csv(DF_DIR / "tpm_genes_of_interest.csv")

n = len(goi_present)
fig, axes = plt.subplots((n + 2) // 3, 3, figsize=(22, 4.5 * ((n + 2) // 3)), sharex=True)
for ax, (name, gid) in zip(np.ravel(axes), goi_present.items()):
    sns.barplot(data=tpm_counts, x='Condition', y=gid, hue='Replicate',
                palette='tab20', alpha=0.85, dodge=True, ax=ax, errorbar=None)
    ax.set_title(f'{name} ({gid})', fontsize=13)
    ax.set_ylabel('TPM', fontsize=11)
    ax.set_xlabel('')
    ax.tick_params(axis='x', rotation=90, labelsize=8)
    ax.legend_.remove() if ax.get_legend() else None
for ax in np.ravel(axes)[n:]:
    ax.set_visible(False)

handles, labels = np.ravel(axes)[0].get_legend_handles_labels()
fig.legend(handles, labels, title='Replicate', loc='center right', fontsize=9)
fig.suptitle('TPM counts per condition and replicate, genes of interest', fontsize=17)
plt.tight_layout(rect=(0, 0, 0.94, 0.98))
plt.savefig(PLOT_DIR / "qc_tpm_genes_of_interest_per_replicate.png", dpi=300)
plt.show()


## -------------------------------- PCA analysis -------------------------------- ##

# the PCA runs on the log10 TPM values of the 500 most variable genes

TPM_count_log = np.log10(TPM_MasterCount + 1).T      # samples as rows, genes as columns

adata = ad.AnnData(
    X=TPM_count_log.values,
    obs=pd.DataFrame(index=TPM_count_log.index),
    var=pd.DataFrame(index=TPM_count_log.columns),
)
adata.uns['log1p'] = {'base': 10}

sc.pp.highly_variable_genes(adata, n_top_genes=500, flavor='seurat', inplace=True)
adata_hvg = adata[:, adata.var['highly_variable']].copy()

n_comps = min(len(sample_columns) - 1, 23)
sc.pp.pca(adata_hvg, n_comps=n_comps)

pca_coordinates = adata_hvg.obsm['X_pca']
explained_variance_ratio = adata_hvg.uns['pca']['variance_ratio']

# how many components would be needed for 90% of the variance
n_min = int(np.argmax(np.cumsum(explained_variance_ratio) > 0.90)) + 1
print(f'\nPC1 explains {explained_variance_ratio[0]:.2%}, '
      f'PC2 explains {explained_variance_ratio[1]:.2%} of the variance')
print(f'{n_min} components would be needed for 90% of the variance')

pca_df = sample_info.copy()
pca_df['PC1'] = pca_coordinates[:, 0]
pca_df['PC2'] = pca_coordinates[:, 1]
pca_df.to_csv(DF_DIR / "pca_coordinates.csv")

custom_palette = {
    'wild type haploid': 'silver',
    'wild type diploid': 'dimgrey',
    'double addition': 'salmon',
    'double addition "new 1"': 'pink',
    'double addition "new 2"': 'red',
    'triple addition "new 1"': 'orange',
    'triple addition "new 2"': 'darkorange',
    'triple addition': 'sandybrown',
    '2x triple addition': 'darkred',
    'double deletion': 'blue',
    'triple deletion': 'navy',
}

plt.figure(figsize=(9, 6))
sns.scatterplot(data=pca_df, x='PC1', y='PC2',
                hue='Condition', style=pca_df['Replicate'].astype(str),
                palette=custom_palette, s=70, alpha=0.9)
plt.xlabel(f"PC1 ({explained_variance_ratio[0]:.2%})", fontsize=12)
plt.ylabel(f"PC2 ({explained_variance_ratio[1]:.2%})", fontsize=12)
plt.title("PCA, PC1 vs PC2", fontsize=14)
plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig(PLOT_DIR / "pca_PC1_PC2.png", dpi=300)
plt.show()


## --------------------- differentially expressed genes ------------------------- ##

"""
DE analysis with pyDESeq2, the python implementation of DESeq2. The haploid strains
are compared with the haploid wild type and the diploid strains with the diploid
wild type. The replicate is used as a batch factor in the design.

NOTE on the condition names: pyDESeq2 builds the names of the design matrix columns
by joining factor and level with "_", so an underscore inside a level name makes the
contrast ambiguous. The level names therefore use "-" instead of "_", and the
contrasts below use the same spelling.
"""

# DESeq2 works on the raw counts, not on TPM. Genes are the columns, samples the rows.
counts = filtered_genes[sample_columns].T

metadata = sample_info[['Condition', 'Replicate']].copy()
metadata['Condition'] = metadata['Condition'].map(
    lambda g: g.replace(' ', '_').replace('"', '').replace('_', '-'))

metadata = metadata.sort_index()
counts = counts.loc[metadata.index]
metadata.to_csv(DF_DIR / "sample_metadata.csv")

is_haploid = sample_info.loc[metadata.index, 'Ploidy'].eq('haploid').values

counts_haploid, metadata_haploid = counts[is_haploid], metadata[is_haploid].copy()
counts_diploid, metadata_diploid = counts[~is_haploid], metadata[~is_haploid].copy()

print(f'\nhaploid samples: {len(metadata_haploid)}, diploid samples: {len(metadata_diploid)}')

# the wild type is the reference level (the first category). Every comparison below
# gives an explicit contrast, so the reference level only decides how the model is
# parameterised, not the results.
metadata_haploid["Condition"] = pd.Categorical(
    metadata_haploid["Condition"],
    categories=["wild-type-haploid", "double-addition", "double-addition-new-1",
                "double-addition-new-2", "triple-addition", "triple-addition-new-1",
                "triple-addition-new-2", "2x-triple-addition"],
    ordered=True)

metadata_diploid["Condition"] = pd.Categorical(
    metadata_diploid["Condition"],
    categories=["wild-type-diploid", "double-deletion", "triple-deletion"],
    ordered=True)

# dds.obs holds the metadata, dds.X the count matrix and dds.var the gene IDs
dds_haploid = DeseqDataSet(counts=counts_haploid, metadata=metadata_haploid,
                           design_factors=["Replicate", "Condition"])
dds_diploid = DeseqDataSet(counts=counts_diploid, metadata=metadata_diploid,
                           design_factors=["Replicate", "Condition"])

# the dispersion estimation and the model fit run here
dds_haploid.deseq2()
dds_diploid.deseq2()


## ------------------------------ the contrasts --------------------------------- ##

"""
Every strain is compared with its corresponding wild type. The order inside the
contrast matters: ["Condition", A, B] compares A against B, so a positive
log2FoldChange means that the gene is higher in A (the mutant) than in B (the
wild type).
"""

haploid_contrasts = {
    'haploid_double_add':        "double-addition",
    'haploid_double_add_new_1':  "double-addition-new-1",
    'haploid_double_add_new_2':  "double-addition-new-2",
    'haploid_triple_add':        "triple-addition",
    'haploid_triple_add_new_1':  "triple-addition-new-1",
    'haploid_triple_add_new_2':  "triple-addition-new-2",
    'haploid_triple_add_2x':     "2x-triple-addition",
}

diploid_contrasts = {
    'diploid_double_del': "double-deletion",
    'diploid_triple_del': "triple-deletion",
}

results = {}

for name, level in haploid_contrasts.items():
    stat = DeseqStats(dds_haploid, contrast=["Condition", level, "wild-type-haploid"])
    stat.summary()                              # the statistical test runs here
    results[name] = stat.results_df.copy()      # stores the result as a dataframe

for name, level in diploid_contrasts.items():
    stat = DeseqStats(dds_diploid, contrast=["Condition", level, "wild-type-diploid"])
    stat.summary()
    results[name] = stat.results_df.copy()


## ------------------- up- and downregulated genes, results --------------------- ##

"""
Two tables are written per comparison:

  - the full table with all genes (deseq_*_all_genes.csv), this is what
    02_figures_4_and_5.py reads, because it needs the fold change of every gene,
    also of the ones that are not significant
  - the significant genes only (deseq_*_significant.csv), padj < 0.1
"""

PADJ_CUTOFF = 0.1

counts_de = []
for name, df in results.items():
    df.to_csv(DF_DIR / f"deseq_{name}_all_genes.csv")

    sig = df[df.padj < PADJ_CUTOFF].sort_values(by='padj', ascending=True)
    sig.to_csv(DF_DIR / f"deseq_{name}_significant.csv")

    up = int((sig["log2FoldChange"] > 0).sum())
    down = int((sig["log2FoldChange"] < 0).sum())
    counts_de.append({"Comparison": name, "Upregulated": up, "Downregulated": down,
                      "Total": up + down})
    print(f'{name}: {up + down} significant genes (padj < {PADJ_CUTOFF}), '
          f'up: {up}, down: {down}')

df_counts = pd.DataFrame(counts_de)
df_counts.to_csv(DF_DIR / "number_of_DE_genes.csv", index=False)

fig, ax = plt.subplots(figsize=(12, 6))
df_counts.set_index("Comparison")[["Downregulated", "Upregulated"]].plot(
    kind="bar", stacked=True, color=["tab:blue", "tab:orange"], ax=ax, alpha=0.85)
for container in ax.containers:
    ax.bar_label(container, label_type='center', fontsize=9)
plt.ylabel("number of DE genes")
plt.xlabel("comparison (strain vs its wild type)")
plt.xticks(rotation=45, ha="right")
plt.title(f"Up- and downregulated genes per strain (padj < {PADJ_CUTOFF})")
plt.grid(axis="y", linestyle="--", alpha=0.6)
plt.tight_layout()
plt.savefig(PLOT_DIR / "deseq_up_and_downregulated_genes.png", dpi=300)
plt.show()


## --------------------------- the mtDNA copy numbers --------------------------- ##

"""
The measured mtDNA concentration per strain, normalised on the corresponding wild
type. This table is the x-axis of all the figures in the next script, so it is
written out here once and read back there. That way the copy numbers are defined
in exactly one place.

On AFY3: `mtDNA per strain for Kim.xlsx` gives 0.66 and the older
`Strains Overview(Strain informations).csv` gives 0.55. The published figures used
0.66, and the newer file carries its own standard deviation for AFY3, so 0.66 is
used here. The switch below is only there in case the lab says otherwise.
"""

USE_STRAIN_OVERVIEW_FOR_AFY3 = False       # set to True to use 0.55 for AFY3

copy_number_file = DATA / "RNA_Seq_Novogene" / "extra" / "mtDNA per strain for Kim.xlsx"
new_copy_number = pd.read_excel(copy_number_file, header=1)

# the strain names in the copy number file are written differently than in the
# count tables, so they are translated here
strain_mapping = {
    'ASY020': 'ASY20', 'ASY046': 'ASY46', 'AFY003': 'AFY3', 'MMY116': 'MMY116_2c',
    'ASY059': 'ASY59_4', 'AFY057': 'AFY57', 'AFY098-1': 'AFY98_1',
    'AFY098-2': 'AFY98_2', 'AFY101-2': 'AFY101_2', 'AFY102-1': 'AFY102',
    'AFY074-1': 'AFY074', 'AFY074': 'AFY074',
}

new_copy_number = new_copy_number.rename(
    columns={"mtDNA concentration norm. On WT": "mtDNA concentration norm on WT"})
new_copy_number['Strain'] = new_copy_number['Strain'].map(lambda s: strain_mapping.get(s, s))

# the value can be stored with a comma as the decimal separator
new_copy_number['mtDNA concentration norm on WT'] = (
    new_copy_number['mtDNA concentration norm on WT']
    .astype(str).str.replace(",", ".").astype(float))

new_copy_number = new_copy_number[['Strain', 'mtDNA concentration norm on WT', 'St.Dev']]
new_copy_number = new_copy_number[new_copy_number['Strain'].isin(STRAIN_TO_GROUP)]

if USE_STRAIN_OVERVIEW_FOR_AFY3:
    new_copy_number.loc[new_copy_number['Strain'] == 'AFY3',
                        'mtDNA concentration norm on WT'] = 0.55

new_copy_number['Group'] = new_copy_number['Strain'].map(STRAIN_TO_GROUP)
new_copy_number['Ploidy'] = np.where(
    new_copy_number['Strain'].isin(diploid_strains), 'diploid', 'haploid')

new_copy_number.to_csv(DF_DIR / "strain_copy_number.csv", index=False)

print('\nmtDNA concentration normalised on the wild type:')
print(new_copy_number.to_string(index=False))

print('\ndone')
print('  tables  ->', DF_DIR)
print('  figures ->', PLOT_DIR)
