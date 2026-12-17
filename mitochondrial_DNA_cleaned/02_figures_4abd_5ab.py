"""
02 - Dependence of RNA and protein levels on the mtDNA concentration
====================================================================

Figures 4a, 4b, 4d, 5a and 5b.

For one gene, each of the nine strains gives one point: the measured mtDNA
concentration of the strain (x) and the fold change of the gene in that strain (y),
both normalised on the respective wild type. RNA fold changes come from DESeq2
(01_preprocessing_deseq2.py), protein fold changes from the TMT proteomics. For every
gene and protein this gives

  slope   of a linear fit forced through (1, 1), where the wild type sits by definition
  rho     the Spearman correlation coefficient, with Benjamini-Hochberg adjusted p-values

Figures, written to results/plots/:

  figure_4a   fold change vs mtDNA concentration for tRNA-THR (tT(XXX)Q2) and MAK5 (YBR142W)
  figure_4b   RNA: rho vs adjusted p-value, mitochondrially vs nuclear encoded
  figure_4d   protein: the same
  figure_5a   RNA: OXPHOS subunits vs all other transcripts
  figure_5b   protein: OXPHOS subunits vs all other proteins

In 4b, 4d, 5a and 5b the dashed lines are the group means, the dotted line is an adjusted
p-value of 0.05, and the two groups are compared with a two-sided Fisher's exact test on
the sign of rho and with Cohen's d.

Tables, written to dataframes/: slope_spearman_RNA.csv, slope_spearman_protein.csv,
figure_4a_points.csv

Run 01_preprocessing_deseq2.py first.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from scipy.optimize import curve_fit
from scipy.stats import spearmanr, fisher_exact
from statsmodels.stats.multitest import multipletests


## ----------------------------------- paths ----------------------------------- ##

BASE = Path(__file__).resolve().parent          # all paths are relative to this script
DATA = BASE / "data"
DF_DIR = BASE / "dataframes"
PLOT_DIR = BASE / "results" / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# input data
# mtDNA concentration per strain, normalised on the respective wild type
MTDNA_PER_STRAIN = DATA / "RNA_Seq_Novogene" / "extra" / "mtDNA per strain for Kim.xlsx"
# TMT proteomics: one sheet with the haploid, one with the diploid strains
PROTEOMICS = DATA / "Proteomics_data" / "20250408_Kurt_MitoExperiments_UPDATED.xlsx"
PROTEOMICS_SHEET_HAPLOID = "20250330_Kurt_mito_Exp1_Deep"
PROTEOMICS_SHEET_DIPLOID = "20250330_Kurt_mito_Exp2_Deep"
# OXPHOS subunits: gene_name and gene_id
OXPHOS_GENES = DATA / "Proteomics_data" / "oxphosMt.csv"
# OXPHOS subunits: Complex and Protein (name)
OXPHOS_COMPLEXES = DATA / "Proteomics_data" / "OXPHOS.xlsx"

# written by 01_preprocessing_deseq2.py
GENE_ANNOTATION = DF_DIR / "gene_annotation.csv"
DESEQ2_RESULT = DF_DIR / "deseq2_{}.csv"


## --------------------------------- strains ----------------------------------- ##

# strain -> DESeq2 comparison against its wild type (written by 01)
STRAIN_TO_COMPARISON = {
    'ASY46':    'diploid_double_del',
    'AFY3':     'diploid_triple_del',
    'ASY59_4':  'haploid_double_add',
    'AFY98_1':  'haploid_double_add_new_1',
    'AFY98_2':  'haploid_double_add_new_2',
    'AFY57':    'haploid_triple_add',
    'AFY101_2': 'haploid_triple_add_new_1',
    'AFY102':   'haploid_triple_add_new_2',
    'AFY074':   'haploid_triple_add_2x',
}

# the strain names in MTDNA_PER_STRAIN are written differently than in the count tables
COPY_NUMBER_STRAIN_NAMES = {
    'ASY020': 'ASY20', 'ASY046': 'ASY46', 'AFY003': 'AFY3', 'MMY116': 'MMY116_2c',
    'ASY059': 'ASY59_4', 'AFY057': 'AFY57', 'AFY098-1': 'AFY98_1', 'AFY098-2': 'AFY98_2',
    'AFY101-2': 'AFY101_2', 'AFY102-1': 'AFY102', 'AFY074': 'AFY074',
}

# genes that are changed by the strain construction and not by the mtDNA copy number;
# they are removed before the correlation analysis
GENES_TO_REMOVE = [
    'YOR330C', 'YMR072W', 'YCR028C-A',                          # MIP1, ABF2, RIM1
    'YDR007W', 'YOR202W', 'YEL021W', 'YCL018W',                 # markers TRP1, HIS3, URA3, LEU2
    'YOR331C', 'YOR332W', 'YMR070W', 'YCR030C', 'YOR329W-A',    # neighbours of the modified loci
    'YMR071C',                                                  # TVP18, partly in the ABF2 promoter
    'RDN37-2',                                                  # rDNA repeat
]

# mitochondrially encoded proteins detected by the proteomics (AI1M, AI2M: COX1 intron-
# encoded proteins, CYB: Cob, RMAR: Var1)
MITO_ENCODED_PROTEINS = ['AI1M_YEAST', 'AI2M_YEAST', 'COX1_YEAST', 'COX2_YEAST',
                         'CYB_YEAST', 'RMAR_YEAST']

MIN_UNIQUE_PEPTIDES = 3     # proteins are used if identified with at least 3 unique peptides


## ---------------------------- functions ---------------------------------------- ##

def linear_through_1(x, a):
    """linear function through (1, 1), where the wild type is"""
    return a * x + (1 - a)


def correlate_with_mtdna(fold_change, mtdna, remove=()):
    """
    slope and Spearman correlation of the fold change with the mtDNA concentration

    fold_change  genes (or proteins) x strains
    mtdna        mtDNA concentration per strain
    remove       genes that are left out before the p-values are adjusted
    """
    x_all = mtdna[fold_change.columns].to_numpy(dtype=float)
    rows = []
    for key, values in fold_change.iterrows():
        y = values.to_numpy(dtype=float)
        ok = np.isfinite(y)
        x, y = x_all[ok], y[ok]
        if len(x) < 3:                      # a correlation needs at least three strains
            continue
        slope = curve_fit(linear_through_1, x, y, p0=[1])[0][0]
        rho, pval = spearmanr(x, y)
        rows.append({'id': key, 'slope': slope, 'corr_spear': rho, 'spear_pval': pval,
                     'n_strains': len(x)})

    res = pd.DataFrame(rows)
    res = res[~res['id'].isin(remove)].dropna(subset=['spear_pval']).copy()
    res['spear_padj'] = multipletests(res['spear_pval'], method='fdr_bh')[1]
    return res


def fisher_on_sign(rho_set, rho_rest):
    """two-sided Fisher's exact test on (rho > 0, rho <= 0) x (set, rest)"""
    table = [[int((rho_set > 0).sum()), int((rho_rest > 0).sum())],
             [int((rho_set <= 0).sum()), int((rho_rest <= 0).sum())]]
    return table, fisher_exact(table, alternative='two-sided')[1]


def cohens_d(a, b):
    """Cohen's d: difference of the means divided by sqrt((var_a + var_b) / 2)"""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)


def format_p(p):
    return f'{p:.1e}' if p < 0.001 else f'{p:.2f}'


def save(fig, name):
    fig.savefig(PLOT_DIR / f'{name}.png', dpi=300)
    fig.savefig(PLOT_DIR / f'{name}.eps')
    plt.close(fig)


## ------------------------- mtDNA concentration per strain ---------------------- ##

copy_number = pd.read_excel(MTDNA_PER_STRAIN, header=1)
copy_number['Strain'] = copy_number['Strain'].map(COPY_NUMBER_STRAIN_NAMES)
copy_number['mtDNA'] = (copy_number['mtDNA concentration norm. On WT']
                        .astype(str).str.replace(',', '.').astype(float))
mtdna = copy_number.set_index('Strain')['mtDNA']

missing = sorted(set(STRAIN_TO_COMPARISON) - set(mtdna.dropna().index))
if missing:
    raise ValueError(f'no mtDNA concentration in {MTDNA_PER_STRAIN.name} for {missing}')

print(f'mtDNA concentration, normalised on the respective wild type ({MTDNA_PER_STRAIN.name}):')
print(mtdna[list(STRAIN_TO_COMPARISON)].to_string(), '\n')


## ---------------------------- OXPHOS subunits ---------------------------------- ##

oxphos = pd.read_csv(OXPHOS_GENES)
oxphos['name'] = oxphos['gene_name'].str.upper()
oxphos_complex = pd.read_excel(OXPHOS_COMPLEXES, header=1)[['Complex', 'Protein']]
oxphos_complex['name'] = oxphos_complex['Protein'].astype(str).str.upper()
oxphos = oxphos.merge(oxphos_complex[['name', 'Complex']], on='name', how='left')

# RNA: by gene ID. Protein: the UniProt name is <protein>_YEAST, except for Cob (CYB_YEAST).
complex_of_gene = dict(zip(oxphos['gene_id'], oxphos['Complex']))
complex_of_protein = dict(zip(oxphos['name'] + '_YEAST', oxphos['Complex']))
complex_of_protein['CYB_YEAST'] = 'III'


## ======================== RNA: slope and Spearman ============================= ##

annotation = pd.read_csv(GENE_ANNOTATION, index_col='gene_id')

fold_change_rna = pd.DataFrame({
    strain: 2 ** pd.read_csv(str(DESEQ2_RESULT).format(name), index_col=0)['log2FoldChange']
    for strain, name in STRAIN_TO_COMPARISON.items()})

rna = correlate_with_mtdna(fold_change_rna, mtdna, remove=GENES_TO_REMOVE)
rna = rna.rename(columns={'id': 'gene'})
rna.insert(1, 'gene_name', rna['gene'].map(annotation['gene_name']))
rna['mito_encoded'] = rna['gene'].map(annotation['gene_chr']).eq('Mito')
rna['oxphos_complex'] = rna['gene'].map(complex_of_gene)
rna.to_csv(DF_DIR / "slope_spearman_RNA.csv", index=False)

print(f'RNA: {len(rna)} genes, {rna["mito_encoded"].sum()} mitochondrially encoded, '
      f'{rna["oxphos_complex"].notna().sum()} OXPHOS subunits')


## =========================== protein: slope and Spearman ====================== ##

"""
Proteins are used if their gene is part of the RNA analysis above (this also leaves out
the proteins of GENES_TO_REMOVE) and if they were identified with at least
MIN_UNIQUE_PEPTIDES unique peptides. The two replicates of each condition are averaged
and divided by the average of the respective wild type.
"""

GENE_COLUMN = 'Gene names  (ordered locus )'

# condition (column in the sheet) -> strain. Every condition was measured twice; pandas
# reads the second, identically named column as "<condition>.1".
HAPLOID_CONDITIONS = {
    'wild-type': None,
    'Double addition "original"': 'ASY59_4',
    'Double addition "new 1"': 'AFY98_1',
    'Double addition "new 2"': 'AFY98_2',
    'Triple addition "original"': 'AFY57',
    'Triple addition "new 1"': 'AFY101_2',
    'Triple addition "new 2"': 'AFY102',
    'Triple triple': 'AFY074',
}
DIPLOID_CONDITIONS = {
    'wild-type diploid': None,
    'Double deletion Mip1 Abf2': 'ASY46',
    'Triple deletion Mip1 Abf2 Rim1': 'AFY3',
}


def protein_fold_change(sheet, conditions, wild_type):
    """fold change (proteins x strains) against the wild type of the same experiment"""
    exp = pd.read_excel(PROTEOMICS, sheet_name=sheet)
    exp = exp[exp[GENE_COLUMN].isin(rna['gene']) & (exp['UniqID'] >= MIN_UNIQUE_PEPTIDES)]
    mean = pd.DataFrame({cond: exp[[cond, f'{cond}.1']].mean(axis=1) for cond in conditions})
    fc = mean.drop(columns=wild_type).div(mean[wild_type], axis=0)
    fc.index = exp['Protein'].values
    return fc.rename(columns=conditions)


fold_change_protein = pd.concat(
    [protein_fold_change(PROTEOMICS_SHEET_HAPLOID, HAPLOID_CONDITIONS, 'wild-type'),
     protein_fold_change(PROTEOMICS_SHEET_DIPLOID, DIPLOID_CONDITIONS, 'wild-type diploid')],
    axis=1)

protein = correlate_with_mtdna(fold_change_protein, mtdna)
protein = protein.rename(columns={'id': 'protein'})
protein['mito_encoded'] = protein['protein'].isin(MITO_ENCODED_PROTEINS)
protein['oxphos_complex'] = protein['protein'].map(complex_of_protein)
protein.to_csv(DF_DIR / "slope_spearman_protein.csv", index=False)

print(f'protein: {len(protein)} proteins, {protein["mito_encoded"].sum()} mitochondrially '
      f'encoded, {protein["oxphos_complex"].notna().sum()} OXPHOS subunits\n')


## ============================== FIGURE 4a ===================================== ##

EXAMPLE_GENES = [   # gene ID, name, colour, marker
    ('tT(XXX)Q2', 'tRNA-THR', 'firebrick', '^'),
    ('YBR142W',   'MAK5',     'dimgrey',   'D'),
]

fig, axes = plt.subplots(2, 1, figsize=(4.5, 7), sharex=True, sharey=True)
points = []
for ax, (gene, name, color, marker) in zip(axes, EXAMPLE_GENES):
    y = fold_change_rna.loc[gene].dropna()
    x = mtdna[y.index]
    slope = curve_fit(linear_through_1, x, y, p0=[1])[0][0]
    rho = spearmanr(x, y)[0]

    x_fit = np.linspace(x.min(), x.max(), 100)
    ax.scatter(x, y, marker=marker, color=color, s=45, zorder=3)
    ax.plot(x_fit, linear_through_1(x_fit, slope), color=color)
    ax.text(0.03, 0.96, f'{name}\nSpearman correlation = {rho:.2f}\nslope = {slope:.2f}',
            transform=ax.transAxes, va='top', fontsize=9, color=color)
    ax.set_ylabel('estimated mean\nRNA fold change')

    points.append(pd.DataFrame({'gene': gene, 'gene_name': name, 'strain': y.index,
                                'mtDNA_concentration': x.values, 'fold_change': y.values}))
    print(f'figure 4a, {name} ({gene}): Spearman rho = {rho:.2f}, slope = {slope:.2f}')

axes[-1].set_xlabel('mtDNA conc. norm. on resp. wild type')
fig.tight_layout()
save(fig, 'figure_4a')
pd.concat(points).to_csv(DF_DIR / "figure_4a_points.csv", index=False)


## ------------------------------ volcano plots --------------------------------- ##

COMPLEX_MARKERS = {'I': 'v', 'II': 'D', 'III': 'o', 'IV': 's', 'V': '^'}
REST_COLOR = '#c8c8c8'


def volcano(res, key, in_set, set_label, rest_label, set_color, title, filename,
            by_complex=False, highlight=()):
    """
    Spearman rho against the adjusted p-value

    res         slope/Spearman table, one row per gene or protein (column `key`)
    in_set      boolean Series, the group that is compared with all other rows
    by_complex  draw the group with one marker per OXPHOS complex, mitochondrially
                encoded subunits with a black edge (figure 5)
    highlight   (id, label, colour, marker) of single genes drawn on top (figure 4b)
    """
    res = res.assign(y=-np.log10(res['spear_padj']))
    group, rest = res[in_set], res[~in_set]
    table, p = fisher_on_sign(group['corr_spear'], rest['corr_spear'])
    d = cohens_d(group['corr_spear'], rest['corr_spear'])

    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    ax.scatter(rest['corr_spear'], rest['y'], s=10, color=REST_COLOR, label=rest_label)

    if by_complex:
        handles = [Line2D([], [], linestyle='', marker='o', markersize=4, color=REST_COLOR,
                          label=rest_label)]
        for cx, marker in COMPLEX_MARKERS.items():
            sub = group[group['oxphos_complex'] == cx]
            if sub.empty:
                continue
            edges = np.where(sub['mito_encoded'], 'black', set_color)
            ax.scatter(sub['corr_spear'], sub['y'], marker=marker, s=32, color=set_color,
                       edgecolors=edges, linewidths=1.2, zorder=3)
            handles.append(Line2D([], [], linestyle='', marker=marker, markersize=6,
                                  color=set_color, label=f'Complex {cx}'))
        handles.append(Line2D([], [], linestyle='', marker='s', markersize=6,
                              markerfacecolor='none', markeredgecolor='black',
                              label='mitochondrially encoded'))
    else:
        ax.scatter(group['corr_spear'], group['y'], s=14, color=set_color, label=set_label,
                   zorder=3)

    for gene, label, color, marker in highlight:
        row = res[res[key] == gene]
        ax.scatter(row['corr_spear'], row['y'], marker=marker, s=70, color=color,
                   edgecolors='black', label=label, zorder=4)

    ax.axhline(-np.log10(0.05), linestyle=':', linewidth=1, color='black')
    ax.axvline(group['corr_spear'].mean(), linestyle='--', linewidth=1, color=set_color)
    ax.axvline(rest['corr_spear'].mean(), linestyle='--', linewidth=1, color='grey')

    ax.set_xlim(-1.08, 1.08)
    ax.set_xlabel('Spearman correlation')
    ax.set_ylabel('-log$_{10}$ (p-adj)')
    ax.set_title(f'{title}\nFisher\'s exact test p = {format_p(p)}, Cohen\'s d = {d:.2f}',
                 fontsize=11)
    # framealpha=1: no transparency, which the .eps format does not support
    ax.legend(handles=handles if by_complex else None, fontsize=8, loc='upper center',
              framealpha=1)
    fig.tight_layout()
    save(fig, filename)

    print(f'{title}: {len(group)} {set_label} vs {len(rest)} {rest_label}')
    print(f'   mean rho {group["corr_spear"].mean():.3f} vs {rest["corr_spear"].mean():.3f}, '
          f'rho > 0 / <= 0: {table[0][0]}/{table[1][0]} vs {table[0][1]}/{table[1][1]}')
    print(f'   Fisher\'s exact test p = {p:.2e}, Cohen\'s d = {d:.2f}')


## ============================== FIGURE 4b ===================================== ##

volcano(rna, 'gene', rna['mito_encoded'],
        set_label='mitochondrially encoded', rest_label='nuclear encoded',
        set_color='firebrick', title='Figure 4b - RNA', filename='figure_4b',
        highlight=[(gene, f'{name} ({gene})', color, marker)
                   for gene, name, color, marker in EXAMPLE_GENES])


## ============================== FIGURE 4d ===================================== ##

volcano(protein, 'protein', protein['mito_encoded'],
        set_label='mitochondrially encoded', rest_label='nuclear encoded',
        set_color='firebrick', title='Figure 4d - protein', filename='figure_4d')


## ============================== FIGURE 5a ===================================== ##

volcano(rna, 'gene', rna['oxphos_complex'].notna(),
        set_label='OXPHOS subunits', rest_label='all other transcripts',
        set_color='darkorchid', title='Figure 5a - RNA', filename='figure_5a',
        by_complex=True)


## ============================== FIGURE 5b ===================================== ##

volcano(protein, 'protein', protein['oxphos_complex'].notna(),
        set_label='OXPHOS subunits', rest_label='all other proteins',
        set_color='darkorchid', title='Figure 5b - protein', filename='figure_5b',
        by_complex=True)

print('\ndone, figures in', PLOT_DIR)
