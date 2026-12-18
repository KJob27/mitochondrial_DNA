"""
How are mitochondrially encoded and OXPHOS genes affected by a higher mtDNA concentration,
and does this response depend on retrograde signalling (RTG2, BMH2)?

RNA-seq round 4 contains the haploid wild type and the strain with two copies of ABF2,
MIP1 and RIM1 ("triple addition", higher mtDNA concentration), each also with a deletion
of RTG2 or BMH2, two regulators of the retrograde pathway (3 replicates each):

  MMY116_2c  wild type          AFY101  triple addition
  AFY115     rtg2 deletion      AFY117  triple addition + rtg2 deletion
  AFY109     bmh2 deletion      AFY111  triple addition + bmh2 deletion

Every strain with the triple addition is compared with the strain it was made in
(pyDESeq2, design ~ Replicate + Condition):

  1. triple addition                  vs  wild type
  2. triple addition + rtg2 deletion  vs  rtg2 deletion
  3. triple addition + bmh2 deletion  vs  bmh2 deletion

Each comparison therefore shows the effect of the higher mtDNA concentration in one
background: with intact retrograde signalling (1) and without Rtg2 (2) or Bmh2 (3).

Heatmaps of the log2 fold change of the three comparisons, written to results/plots/:

  heatmap_oxphos         nuclear-encoded OXPHOS subunits (oxphosMt.csv without the
                         mitochondrially encoded ones)
  heatmap_mito_encoded   mitochondrially encoded genes (chromosome "Mito" in the counts)

Stars give the adjusted p-value: · < 0.1, * < 0.05, ** < 0.01, *** < 0.001.
The values behind the heatmaps are written to dataframes/ (round4_heatmap_oxphos.csv,
round4_heatmap_mito_encoded.csv).

This script runs on its own, it does not need 01 or 02.
"""

# load packages

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


## ----------------------------------- paths ----------------------------------- ##

BASE = Path(__file__).resolve().parent          # all paths are relative to this script
DATA = BASE / "data"
DF_DIR = BASE / "dataframes"
PLOT_DIR = BASE / "results" / "plots"
DF_DIR.mkdir(exist_ok=True)
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# input data

# RNA-seq read counts, round 4
COUNTS_ROUND_4 = DATA / "RNA_Seq_Novogene" / "round4" / "gene_count.xlsx"
# OXPHOS subunits: gene_name and gene_id
OXPHOS_GENES = DATA / "Proteomics_data" / "oxphosMt.csv"


## --------------------------------- strains ----------------------------------- ##

# strain -> DESeq2 condition ("-" instead of "_", as pyDESeq2 uses "_" in its design matrix)
STRAIN_TO_CONDITION = {
    'MMY116_2c': 'wild-type-haploid',
    'AFY101':    'triple-addition',
    'AFY115':    'rtg-deletion',
    'AFY117':    'triple-addition-rtg-deletion',
    'AFY109':    'bmh2-deletion',
    'AFY111':    'triple-addition-bmh2-deletion',
}

# comparison: (column label in the heatmaps, strain with the triple addition, its reference)
COMPARISONS = {
    'TA_vs_WT':        ('Triple addition vs corresp. WT',
                        'triple-addition', 'wild-type-haploid'),
    'TA_rtg2_vs_rtg2': ('Triple addition - RTG2 vs corresp. WT',
                        'triple-addition-rtg-deletion', 'rtg-deletion'),
    'TA_bmh2_vs_bmh2': ('Triple addition - BMH2 vs corresp. WT',
                        'triple-addition-bmh2-deletion', 'bmh2-deletion'),
}

# mitochondrially encoded OXPHOS subunits (COX1, ATP8, ATP6, COB, OLI1, COX2, COX3);
# they are left out of the OXPHOS heatmap and shown in the mitochondrial one
MITO_ENCODED_OXPHOS = ['Q0045', 'Q0080', 'Q0085', 'Q0105', 'Q0130', 'Q0250', 'Q0275']

# filtering: a gene is kept if it has at least MIN_COUNTS counts in at least MIN_SAMPLES samples
MIN_COUNTS = 30
MIN_SAMPLES = 3


## --------------------------- loading the count table -------------------------- ##

# extra columns
ANNOTATION_COLUMNS = ['gene_id', 'gene_name', 'gene_chr', 'gene_start', 'gene_end',
                      'gene_strand', 'gene_length', 'gene_biotype', 'gene_description', 'Family']

data = pd.read_excel(COUNTS_ROUND_4)
sample_columns = [col for col in data.columns if col not in ANNOTATION_COLUMNS]

mito_encoded_genes = data.loc[data['gene_chr'] == 'Mito', 'gene_id'].tolist()

data = data.dropna(subset=sample_columns)
counts = data.set_index('gene_id')[sample_columns]
counts = counts[(counts >= MIN_COUNTS).sum(axis=1) >= MIN_SAMPLES]

print(f'samples: {len(sample_columns)}, genes with >= {MIN_COUNTS} counts in '
      f'>= {MIN_SAMPLES} samples: {len(counts)}')


## ------------------------------ sample metadata ------------------------------- ##

# sample names are <strain>_r<replicate>, e.g. AFY117_r2
samples = pd.Index(sample_columns)
metadata = pd.DataFrame({
    'Condition': samples.str.replace(r'_r\d+$', '', regex=True).map(STRAIN_TO_CONDITION),
    'Replicate': samples.str.extract(r'_r(\d+)$')[0].astype(int).values,
}, index=samples)

if metadata['Condition'].isna().any():
    raise ValueError(f'samples without a condition: '
                     f'{metadata.index[metadata["Condition"].isna()].tolist()}')

metadata = metadata.sort_index()
metadata['Condition'] = pd.Categorical(
    metadata['Condition'],
    categories=['wild-type-haploid', 'bmh2-deletion', 'rtg-deletion', 'triple-addition',
                'triple-addition-bmh2-deletion', 'triple-addition-rtg-deletion'],
    ordered=True)

counts = counts.T.loc[metadata.index]           # DESeq2 needs samples as rows


## ---------------------------------- DESeq2 ------------------------------------ ##

dds = DeseqDataSet(counts=counts, metadata=metadata,
                   design_factors=['Replicate', 'Condition'])    # replicate = batch
dds.deseq2()

# ["Condition", A, B] compares A with B: a positive log2FoldChange means higher in the
# strain with the triple addition than in its reference
results = {}
for name, (label, condition, reference) in COMPARISONS.items():
    stat = DeseqStats(dds, contrast=['Condition', condition, reference])
    stat.summary()
    results[name] = stat.results_df


## ------------------------------- gene sets ------------------------------------ ##

oxphos_genes = [g for g in pd.read_csv(OXPHOS_GENES)['gene_id']
                if g not in MITO_ENCODED_OXPHOS]


## -------------------------------- heatmaps ------------------------------------ ##

def stars(p):
    if pd.isna(p): return ""
    if p < 0.001: return "***"
    if p < 0.01:  return "**"
    if p < 0.05:  return "*"
    if p < 0.1:   return "·"
    return ""


def heatmap(gene_set, title, filename, lim=2):
    """log2 fold change of the three comparisons, genes in the order of the count table"""
    genes = [g for g in counts.columns if g in set(gene_set)]
    lfc = pd.DataFrame({name: results[name].loc[genes, 'log2FoldChange'] for name in COMPARISONS})
    padj = pd.DataFrame({name: results[name].loc[genes, 'padj'] for name in COMPARISONS})
    n_genes, n_comp = lfc.shape

    fig, ax = plt.subplots(figsize=(6, 0.25 * n_genes + 1.5))
    im = ax.imshow(lfc.values, cmap="RdGy", vmin=-lim, vmax=lim, aspect="auto")

    for i in range(n_genes):
        for j in range(n_comp):
            color = "white" if abs(lfc.iat[i, j]) > 0.6 * lim else "black"   # readable on dark cells
            ax.text(j, i, stars(padj.iat[i, j]), ha="center", va="center", fontsize=9, color=color)

    ax.xaxis.tick_top()                         # comparison names on top
    ax.set_xticks(range(n_comp), [COMPARISONS[name][0] for name in COMPARISONS],
                  rotation=45, ha="left")
    ax.set_yticks(range(n_genes), genes)
    fig.colorbar(im, ax=ax, label="LFC", shrink=0.5, pad=0.02)

    key = [Line2D([], [], linestyle="none", label=label) for label in
           ["padj", "·    < 0.1", "*    < 0.05", "**   < 0.01", "***  < 0.001"]]
    ax.legend(handles=key, loc="upper left", bbox_to_anchor=(1.02, 0.25), frameon=False,
              handlelength=0, fontsize=9)
    ax.set_title(title, pad=10)

    fig.savefig(PLOT_DIR / f'{filename}.png', dpi=300, bbox_inches="tight")
    fig.savefig(PLOT_DIR / f'{filename}.eps', bbox_inches="tight")
    plt.close(fig)

    table = lfc.add_prefix('log2FC_').join(padj.add_prefix('padj_'))
    table.insert(0, 'gene_name', data.set_index('gene_id').loc[genes, 'gene_name'])
    table.to_csv(DF_DIR / f'round4_{filename}.csv', index_label='gene_id')

    print(f'\n{title}: {n_genes} genes')
    for name in COMPARISONS:
        print(f'   {name:16s} higher: {(lfc[name] > 0).sum():2d}, lower: {(lfc[name] < 0).sum():2d}, '
              f'padj < 0.05: {(padj[name] < 0.05).sum()}')


heatmap(oxphos_genes, "Nuclear-encoded OXPHOS genes", "heatmap_oxphos")
heatmap(mito_encoded_genes, "Mitochondrially encoded genes", "heatmap_mito_encoded")

print('\ndone, figures in', PLOT_DIR)
