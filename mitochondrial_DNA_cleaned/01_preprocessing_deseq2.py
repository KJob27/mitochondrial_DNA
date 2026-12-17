"""
01 - RNA-seq: count matrix, sample metadata and DESeq2 (sequencing rounds 1-3)
==============================================================================

Combines the Novogene count tables of the three sequencing rounds into one count
matrix, builds the sample metadata (condition and replicate per sample) and runs
pyDESeq2. Every strain is compared with its own wild type:

  haploid strains with additional copies of MIP1, ABF2 (and RIM1)  vs  haploid wild type
  diploid strains with hemizygous deletions of MIP1, ABF2 (and RIM1)  vs  diploid wild type

The log2 fold changes are the input of 02_figures_4abd_5ab.py (figures 4a, 4b, 5a).

Output, written to dataframes/:
  counts_filtered.csv       raw counts after filtering (samples x genes), DESeq2 input
  sample_metadata.csv       Condition and Replicate per sample, DESeq2 input
  gene_annotation.csv       gene_id, gene_name, gene_chr (Mito = mitochondrially encoded)
  deseq2_<comparison>.csv   DESeq2 result of one strain against its wild type

Environment: Python 3.9 with pandas, numpy, pydeseq2 0.4.12, openpyxl.
"""

from pathlib import Path

import pandas as pd

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


## ----------------------------------- paths ----------------------------------- ##

BASE = Path(__file__).resolve().parent          # all paths are relative to this script
DATA = BASE / "data"
OUT = BASE / "dataframes"
OUT.mkdir(exist_ok=True)

# input data: Novogene read counts per gene, one table per sequencing round
# round 1, tab separated despite the .xls ending
COUNTS_ROUND_1 = DATA / "RNA_Seq_Novogene" / "round1" / "original_data" / "gene_count.xls"
# round 2
COUNTS_ROUND_2 = DATA / "RNA_Seq_Novogene" / "round2" / "original_data" / "Gene_Counts.xlsx"
# round 3, semicolon separated
COUNTS_ROUND_3 = DATA / "RNA_Seq_Novogene" / "round3" / "gene_count.csv"


## --------------------------------- strains ----------------------------------- ##

# strain -> DESeq2 condition. The level names use "-" instead of "_", because
# pyDESeq2 joins factor and level with "_" in the names of its design matrix.
STRAIN_TO_CONDITION = {
    # haploid
    'MMY116_2c': 'wild-type-haploid',
    'ASY59_4':   'double-addition',            # 2x (ABF2 + MIP1)
    'AFY98_1':   'double-addition-new-1',      # 2x (ABF2 + MIP1), second clone
    'AFY98_2':   'double-addition-new-2',      # 2x (ABF2 + MIP1), third clone
    'AFY57':     'triple-addition',            # 2x (ABF2 + MIP1 + RIM1)
    'AFY101_2':  'triple-addition-new-1',      # 2x (ABF2 + MIP1 + RIM1), second clone
    'AFY102':    'triple-addition-new-2',      # 2x (ABF2 + MIP1 + RIM1), third clone
    'AFY074':    '2x-triple-addition',         # 3x (ABF2 + MIP1 + RIM1)
    # diploid
    'ASY20':     'wild-type-diploid',
    'ASY46':     'double-deletion',            # HZ abf2/ABF2 mip1/MIP1
    'AFY3':      'triple-deletion',            # HZ abf2/ABF2 mip1/MIP1 rim1/RIM1
}
DIPLOID_STRAINS = ['ASY20', 'ASY46', 'AFY3']
WILD_TYPE = {'haploid': 'wild-type-haploid', 'diploid': 'wild-type-diploid'}

# AFY25 (quadruple deletion) and AFY55_5 (quadruple addition) are not part of the analysis
DROP_SAMPLES = ['AFY25_r1', 'AFY25_r2', 'AFY25_r3', 'AFY55_5_r1', 'AFY55_5_r2', 'AFY55_5_r3']

# comparison -> (model, condition). Each condition is compared with the wild type of its model.
COMPARISONS = {
    'haploid_double_add':       ('haploid', 'double-addition'),
    'haploid_double_add_new_1': ('haploid', 'double-addition-new-1'),
    'haploid_double_add_new_2': ('haploid', 'double-addition-new-2'),
    'haploid_triple_add':       ('haploid', 'triple-addition'),
    'haploid_triple_add_new_1': ('haploid', 'triple-addition-new-1'),
    'haploid_triple_add_new_2': ('haploid', 'triple-addition-new-2'),
    'haploid_triple_add_2x':    ('haploid', '2x-triple-addition'),
    'diploid_double_del':       ('diploid', 'double-deletion'),
    'diploid_triple_del':       ('diploid', 'triple-deletion'),
}

# filtering: a gene is kept if it has at least MIN_COUNTS counts in at least MIN_SAMPLES samples
MIN_COUNTS = 30
MIN_SAMPLES = 3


## --------------------------- loading the count tables ------------------------- ##

# columns of the Novogene tables that are not samples
ANNOTATION_COLUMNS = ['gene_id', 'gene_name', 'gene_chr', 'gene_start', 'gene_end',
                      'gene_strand', 'gene_length', 'gene_biotype', 'gene_description', 'Family']

data_1 = pd.read_csv(COUNTS_ROUND_1, sep='\t')
data_2 = pd.read_excel(COUNTS_ROUND_2)
data_3 = pd.read_csv(COUNTS_ROUND_3, header=0, sep=';')


def sample_columns_of(df):
    return [col for col in df.columns if col not in ANNOTATION_COLUMNS]


# the three rounds are merged on gene_id. The gene annotation is taken from round 2,
# which has the most genes.
counts_all = pd.merge(data_1[['gene_id'] + sample_columns_of(data_1)],
                      data_2[['gene_id'] + sample_columns_of(data_2)],
                      on='gene_id', how='outer', suffixes=('_1', '_2'))
counts_all = pd.merge(counts_all, data_3[['gene_id'] + sample_columns_of(data_3)],
                      on='gene_id', how='outer')

annotation = data_2[ANNOTATION_COLUMNS].drop_duplicates(subset='gene_id')
data_all_rounds = pd.merge(counts_all, annotation, on='gene_id', how='outer')

# genes that were only called in some rounds ("novel." genes) and the excluded samples
# are removed, as are genes without a complete set of counts
data_all_rounds = data_all_rounds[~data_all_rounds['gene_id'].str.startswith('novel.')]
data_all_rounds = data_all_rounds.drop(columns=DROP_SAMPLES)

sample_columns = sample_columns_of(data_all_rounds)
data_all_rounds = data_all_rounds.dropna(subset=sample_columns)

print(f'genes: {len(data_all_rounds)}, samples: {len(sample_columns)}')


## -------------------------------- filtering ----------------------------------- ##

counts = data_all_rounds.set_index('gene_id')[sample_columns]
keep = (counts >= MIN_COUNTS).sum(axis=1) >= MIN_SAMPLES
counts = counts[keep]          # kept as float, as in the original analysis: pyDESeq2 0.4
                               # gives slightly different dispersions for integer input

print(f'genes with >= {MIN_COUNTS} counts in >= {MIN_SAMPLES} samples: {len(counts)}')

gene_annotation = (data_all_rounds.set_index('gene_id')
                   .loc[counts.index, ['gene_name', 'gene_chr']])
gene_annotation.to_csv(OUT / "gene_annotation.csv")


## ------------------------------ sample metadata ------------------------------- ##

# sample names are <strain>_r<replicate>, e.g. AFY101_2_r7
samples = pd.Index(sample_columns)
strain_of_sample = pd.Series(samples.str.replace(r'_r\d+$', '', regex=True), index=samples)

unknown = sorted(set(strain_of_sample) - set(STRAIN_TO_CONDITION))
if unknown:
    raise ValueError(f'strains without a condition: {unknown}')

metadata = pd.DataFrame({
    'Condition': strain_of_sample.map(STRAIN_TO_CONDITION),
    'Replicate': samples.str.extract(r'_r(\d+)$')[0].astype(int).values,
}, index=samples)
metadata.index.name = 'Sample'

metadata = metadata.sort_index()
counts = counts.T.loc[metadata.index]               # DESeq2 needs samples as rows

counts.to_csv(OUT / "counts_filtered.csv")
metadata.to_csv(OUT / "sample_metadata.csv")


## ---------------------------------- DESeq2 ------------------------------------ ##

# one model for the haploid and one for the diploid strains, each with the design
# ~ Replicate + Condition (the replicate is used as batch factor). The wild type is the
# first category; every contrast below names both levels explicitly.

ploidy_of_sample = strain_of_sample[metadata.index].isin(DIPLOID_STRAINS).map(
    {True: 'diploid', False: 'haploid'})

models = {}
for ploidy, wild_type in WILD_TYPE.items():
    in_model = (ploidy_of_sample == ploidy).values
    metadata_model = metadata[in_model].copy()
    levels = [wild_type] + [c for _, (p, c) in COMPARISONS.items() if p == ploidy]
    metadata_model['Condition'] = pd.Categorical(metadata_model['Condition'],
                                                 categories=levels, ordered=True)
    print(f'{ploidy} model: {in_model.sum()} samples')

    dds = DeseqDataSet(counts=counts[in_model], metadata=metadata_model,
                       design_factors=['Replicate', 'Condition'])
    dds.deseq2()
    models[ploidy] = dds

# ["Condition", A, B] compares A with B: a positive log2FoldChange means higher in the
# strain than in its wild type
for name, (ploidy, condition) in COMPARISONS.items():
    stat = DeseqStats(models[ploidy], contrast=['Condition', condition, WILD_TYPE[ploidy]])
    stat.summary()
    stat.results_df.to_csv(OUT / f"deseq2_{name}.csv")

print('\ndone, tables in', OUT)
