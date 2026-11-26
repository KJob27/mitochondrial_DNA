"""
02 - Slope / Spearman analysis and the panels 4a, 4b and 4d
===========================================================

This script takes the DE tables written by 01_qc_preprocessing_deseq.py and the
proteomics data and asks, for every gene and every protein, how its expression
depends on the mtDNA concentration.

The idea is always the same:

  for one gene, every strain gives one point (mtDNA concentration of the strain,
  fold change of the gene in that strain). Both are normalised on the corresponding
  wild type. The dependence is then described by
     - a linear fit that is forced through (1,1), because the wild type has by
       definition fold change 1 at copy number 1 -> the slope
     - the Spearman correlation coefficient of the same points -> rho

A slope of 1 means the RNA follows the mtDNA copy number exactly, a slope of 0
means it is fully compensated.

Panels produced here:

  figure 4a   fold change vs mtDNA concentration for one mitochondrially encoded
              RNA (tRNA-Thr, tT(XXX)Q2) and one nuclear encoded RNA (MAK5, YBR142W)
  figure 4b   RNA level: volcano, Spearman rho against the adjusted p-value, for
              nuclear encoded (grey) and mitochondrially encoded (red) genes
  figure 4d   protein level: the same volcano

Statistics:
  - Benjamini-Hochberg adjusted p-values of the Spearman correlation, calculated
    once over all genes (resp. all proteins)
  - two-sided Fisher's exact test on the 2x2 table (rho > 0 / rho <= 0) x
    (mitochondrially encoded / nuclear encoded); the contingency table is computed
    from the data
  - Cohen's d as the effect size
These are always printed. Whether they are also drawn as a histogram panel under
the volcano is controlled by SHOW_HISTOGRAM below.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from scipy.stats import spearmanr, pearsonr, fisher_exact
from statsmodels.stats.multitest import multipletests


## --------------------------------- options ------------------------------------ ##

# the distributions of rho as a histogram under the volcano ("frequency part").
# The Fisher test and Cohen's d are printed either way.
SHOW_HISTOGRAM = False


## ----------------------------------- paths ----------------------------------- ##

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
DF_DIR = BASE / "dataframes"          # the tables written by script 01
PLOT_DIR = BASE / "results" / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)


## ------------------------------- the fits ------------------------------------- ##

def linear_through_1(x, a):
    """linear fit that goes through the point (1,1), where the wild type sits"""
    return a * x + (1 - a)


def mm_through_1(x, Km):
    """Michaelis-Menten fit that goes through (1,1), to see saturation effects"""
    Vmax = Km + 1
    return (Vmax * x) / (Km + x)


def cohens_d(a, b):
    """effect size between two distributions, with the pooled standard deviation"""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan
    pooled = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    if pooled == 0:
        return np.nan
    return (a.mean() - b.mean()) / pooled


def fisher_on_sign(values_set, values_rest):
    """
    two-sided Fisher's exact test on the 2x2 table

                       set     rest
        rho >  0        a        b
        rho <= 0        c        d

    the table is built from the data, so it always matches the current analysis
    """
    a = int((values_set > 0).sum())
    c = int((values_set <= 0).sum())
    b = int((values_rest > 0).sum())
    d = int((values_rest <= 0).sum())
    table = pd.DataFrame({"set": [a, c], "rest": [b, d]}, index=["rho > 0", "rho <= 0"])
    odds, pval = fisher_exact(table.to_numpy(), alternative="two-sided")
    return table, odds, pval


def stars(p):
    """significance stars as they are used in the figure legends"""
    if pd.isna(p):
        return "n.s."
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


## --------------------------- loading the DE tables ---------------------------- ##

# the DE table of every strain, as written by 01_qc_preprocessing_deseq.py.
# the keys are the strain names, because the mtDNA concentration is given per strain.
strain_to_table = {
    "ASY46":    "diploid_double_del",
    "AFY3":     "diploid_triple_del",
    "ASY59_4":  "haploid_double_add",
    "AFY98_1":  "haploid_double_add_new_1",
    "AFY98_2":  "haploid_double_add_new_2",
    "AFY57":    "haploid_triple_add",
    "AFY101_2": "haploid_triple_add_new_1",
    "AFY102":   "haploid_triple_add_new_2",
    "AFY074":   "haploid_triple_add_2x",
}

# short labels of the mutations, used in the plots
strain_to_mutation = {
    "ASY46": "DD", "AFY3": "TD",
    "ASY59_4": "DA_1", "AFY98_1": "DA_2", "AFY98_2": "DA_3",
    "AFY57": "TA_1", "AFY101_2": "TA_2", "AFY102": "TA_3",
    "AFY074": "2xTA",
}

deg_map = {strain: pd.read_csv(DF_DIR / f"deseq_{name}_all_genes.csv", index_col=0)
           for strain, name in strain_to_table.items()}

# the mtDNA concentration per strain, normalised on the corresponding wild type
copy_number = pd.read_csv(DF_DIR / "strain_copy_number.csv")
copy_number_of_strain = dict(zip(copy_number['Strain'],
                                 copy_number['mtDNA concentration norm on WT']))

gene_annotation = pd.read_csv(DF_DIR / "gene_annotation.csv")
mito_genes_list = gene_annotation.loc[gene_annotation['is_mitochondrial'], 'gene_id'].tolist()

print('strains:', list(deg_map))
print('copy numbers:', {s: copy_number_of_strain[s] for s in deg_map})


## ------------------------ genes excluded from the analysis -------------------- ##

"""
These genes are removed before the correlation analysis. They are not informative
about the mtDNA copy number, because they are themselves changed by the strain
construction:

  MIP1 (YOR330C), ABF2 (YMR072W), RIM1 (YCR028C-A)  the added/deleted factors
  TRP1 (YDR007W), HIS3 (YOR202W), URA3 (YEL021W),
  LEU2 (YCL018W)                                    the auxotrophic markers
  YOR331C, YOR332W, YMR071C, YMR070W, YCR030C,
  YOR329W-A                                         direct neighbours of the
                                                    insertion/deletion sites
  RDN37-2                                           rDNA repeat, not reliably quantified
"""

genes_to_remove = [
    'YOR330C', 'YMR072W', 'YCR028C-A',
    'YDR007W', 'YOR202W', 'YEL021W', 'YCL018W',
    'YOR331C', 'YOR332W', 'YMR071C', 'YMR070W', 'YCR030C', 'YOR329W-A',
    'RDN37-2',
]

# the same genes at the protein level, plus the protein names of the three factors
proteins_to_remove = [g + '_YEAST' for g in genes_to_remove] + \
                     ['MIP1_YEAST', 'ABF2_YEAST', 'RIM1_YEAST']


## ============================== FIGURE 4 a ==================================== ##

"""
Fold change against mtDNA concentration for single genes. The data are fitted with
a linear slope through (1,1) (where the wild type is) and, to check for saturation,
with a Michaelis-Menten curve that also goes through (1,1).

tT(XXX)Q2  mitochondrially encoded tRNA-Thr  (red in the paper)
YBR142W    MAK5, nuclear encoded             (grey in the paper)
"""

example_genes = {
    "tT(XXX)Q2": ("tRNA-Thr (mitochondrially encoded)", "firebrick"),
    "YBR142W":   ("MAK5 (nuclear encoded)", "dimgrey"),
}


def fold_change_table(gene):
    """collects (strain, copy number, fold change) for one gene over all strains"""
    rows = []
    for strain, df in deg_map.items():
        if gene not in df.index:
            continue
        log2fc = df.loc[gene, 'log2FoldChange']
        if not np.isfinite(log2fc):
            continue
        rows.append({'Strain': strain,
                     'Copy_number_on_WT': copy_number_of_strain[strain],
                     'FoldChange': 2 ** log2fc,
                     'Mutation': strain_to_mutation[strain]})
    return pd.DataFrame(rows)


fig, axes = plt.subplots(2, 1, figsize=(6, 9), sharex=True)
example_tables = []

for ax, (gene, (label, color)) in zip(axes, example_genes.items()):
    df_gene = fold_change_table(gene)
    df_gene.insert(0, 'Gene', gene)
    example_tables.append(df_gene)

    x = df_gene['Copy_number_on_WT'].values
    y = df_gene['FoldChange'].values

    # linear fit through (1,1)
    popt_lin, _ = curve_fit(linear_through_1, x, y, p0=[1])
    slope = popt_lin[0]

    # Michaelis-Menten fit through (1,1)
    popt_mm, _ = curve_fit(mm_through_1, x, y, p0=[np.median(x)])
    Km = popt_mm[0]

    rho, rho_p = spearmanr(x, y)

    x_fit = np.linspace(x.min(), x.max(), 100)

    ax.scatter(x, y, color=color, s=35, zorder=3)
    for _, row in df_gene.iterrows():
        ax.annotate(row['Mutation'], (row['Copy_number_on_WT'], row['FoldChange']),
                    fontsize=7, color='grey',
                    textcoords="offset points", xytext=(4, 4))

    ax.plot(x_fit, linear_through_1(x_fit, slope), 'r-',
            label=f"linear fit, slope = {slope:.2f}")
    ax.plot(x_fit, mm_through_1(x_fit, Km), 'b-',
            label=f"Michaelis-Menten, $K_m$ = {Km:.2f}")
    ax.plot(x_fit, x_fit, 'k--', alpha=0.7, label="slope = 1")

    ax.set_title(f"{gene} - {label}\nSpearman $\\rho$ = {rho:.2f} (p = {rho_p:.3f})",
                 fontsize=11)
    ax.set_ylabel("fold change (normalised on WT)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    print(f'\n{gene}: slope = {slope:.3f}, Km = {Km:.3f}, '
          f'Spearman rho = {rho:.3f} (p = {rho_p:.4f})')

axes[-1].set_xlabel("mtDNA concentration normalised on WT")
plt.tight_layout()
plt.savefig(PLOT_DIR / "figure_4a_foldchange_vs_copynumber.png", dpi=300)
plt.savefig(PLOT_DIR / "figure_4a_foldchange_vs_copynumber.eps")
plt.show()

pd.concat(example_tables, ignore_index=True).to_csv(
    DF_DIR / "figure_4a_example_genes.csv", index=False)


## ==================== slope and Spearman for all genes ======================== ##

"""
The same calculation as above, now for every gene. For each gene the fold changes
of all nine strains are collected and the slope, the Pearson and the Spearman
correlation are calculated.
"""

gene_data = {}
for strain, df in deg_map.items():
    n_copy = copy_number_of_strain[strain]
    fc = 2 ** df['log2FoldChange']
    fc = fc[np.isfinite(fc)]
    for gene, value in fc.items():
        gene_data.setdefault(gene, []).append((n_copy, value))

rows = []
for gene, values in gene_data.items():
    x = np.array([v[0] for v in values], dtype=float)
    y = np.array([v[1] for v in values], dtype=float)

    # a correlation over less than three strains is not meaningful
    if len(x) < 3:
        continue

    try:
        popt_lin, _ = curve_fit(linear_through_1, x, y, p0=[1])
        slope = popt_lin[0]
    except (RuntimeError, TypeError):
        slope = np.nan

    corr_spear, spear_pval = spearmanr(x, y)
    corr_pear, pear_pval = pearsonr(x, y)

    rows.append({"gene": gene,
                 "slope": slope,
                 "corr_pear": corr_pear,
                 "corr_spear": corr_spear,
                 "pear_pval": pear_pval,
                 "spear_pval": spear_pval,
                 "is_mitochondrial": gene in mito_genes_list,
                 "n_strains": len(x)})

df_slope_results = pd.DataFrame(rows)

# the genes that are changed by the strain construction are removed here
df_slope_results = df_slope_results[~df_slope_results['gene'].isin(genes_to_remove)]
df_slope_results = df_slope_results.dropna(subset=["pear_pval", "spear_pval"])

# the p-values are adjusted over all genes at once (Benjamini-Hochberg)
df_slope_results["pear_padj"] = multipletests(df_slope_results["pear_pval"], method="fdr_bh")[1]
df_slope_results["spear_padj"] = multipletests(df_slope_results["spear_pval"], method="fdr_bh")[1]

df_slope_results_mito = df_slope_results[df_slope_results["is_mitochondrial"]]
df_slope_results_nuclear = df_slope_results[~df_slope_results["is_mitochondrial"]]

df_slope_results.to_csv(DF_DIR / "slope_spearman_RNA.csv", index=False)

print(f'\nRNA level: {len(df_slope_results)} genes, '
      f'{len(df_slope_results_mito)} mitochondrially encoded')
print(f'mean rho mitochondrial: {df_slope_results_mito["corr_spear"].mean():.3f}')
print(f'mean rho nuclear:       {df_slope_results_nuclear["corr_spear"].mean():.3f}')


## --------------------------- the volcano panels ------------------------------- ##

def volcano(df_all, df_set, df_rest, set_label, rest_label, set_color, rest_color,
            title, filename, highlight=None, key_col="gene",
            value_col="corr_spear", padj_col="spear_padj"):
    """
    volcano of rho against -log10(adjusted p-value), with the mean of each group as
    a dashed line. With SHOW_HISTOGRAM the distributions of rho are drawn underneath.
    The Fisher test and Cohen's d are computed and printed either way.
    """
    # ---- statistics ----
    table, odds, pval = fisher_on_sign(df_set[value_col].dropna(),
                                       df_rest[value_col].dropna())
    d = cohens_d(df_set[value_col].dropna(), df_rest[value_col].dropna())

    n_rows = 2 if SHOW_HISTOGRAM else 1
    fig, axs = plt.subplots(n_rows, 1, figsize=(7, 4.5 * n_rows))
    axs = np.atleast_1d(axs)
    ax_v = axs[0]

    # ---- volcano ----
    ax_v.scatter(df_rest[value_col], -np.log10(df_rest[padj_col]),
                 s=10, alpha=0.5, color=rest_color, label=rest_label)
    ax_v.scatter(df_set[value_col], -np.log10(df_set[padj_col]),
                 s=12, color=set_color, label=set_label)

    ax_v.axhline(-np.log10(0.05), linestyle=":", linewidth=1, color="black",
                 label="adjusted p = 0.05")
    ax_v.axvline(df_set[value_col].mean(), linestyle="--", linewidth=1, color=set_color)
    ax_v.axvline(df_rest[value_col].mean(), linestyle="--", linewidth=1, color=rest_color)

    if highlight is not None:
        for gene, color in highlight.items():
            row = df_all[df_all[key_col] == gene]
            if len(row):
                ax_v.scatter(row[value_col], -np.log10(row[padj_col]),
                             s=55, facecolors='none', edgecolors=color,
                             linewidths=1.6, zorder=5, label=gene)

    ax_v.set_xlabel("Spearman correlation $\\rho$")
    ax_v.set_ylabel("-log10(adjusted p-value)")
    ax_v.set_title(f"{title}\nFisher's exact test: p = {pval:.2e} {stars(pval)}, "
                   f"Cohen's d = {d:.2f}", fontsize=10)
    ax_v.legend(fontsize=8)
    ax_v.grid(True, alpha=0.3)

    # ---- histograms, only if asked for ----
    if SHOW_HISTOGRAM:
        ax_h = axs[1]
        bins = np.linspace(-1, 1, 41)
        ax_h.hist(df_rest[value_col].dropna(), bins=bins, density=True,
                  color=rest_color, alpha=0.6, label=rest_label)
        ax_h.hist(df_set[value_col].dropna(), bins=bins, density=True,
                  color=set_color, alpha=0.6, label=set_label)
        ax_h.axvline(df_rest[value_col].mean(), linestyle="--", color=rest_color)
        ax_h.axvline(df_set[value_col].mean(), linestyle="--", color=set_color)
        ax_h.set_xlabel("Spearman correlation $\\rho$")
        ax_h.set_ylabel("density")
        ax_h.legend(fontsize=8)
        ax_h.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(PLOT_DIR / f"{filename}.png", dpi=300)
    plt.savefig(PLOT_DIR / f"{filename}.eps")
    plt.show()

    print(f'\n--- {title} ---')
    print(table.to_string())
    print(f'odds ratio = {odds:.3f}, Fisher p = {pval:.3e} {stars(pval)}, '
          f"Cohen's d = {d:.3f}")
    print(f'mean rho {set_label}: {df_set[value_col].mean():.3f}, '
          f'{rest_label}: {df_rest[value_col].mean():.3f}')
    return table, odds, pval, d


## ============================== FIGURE 4 b ==================================== ##

"""
RNA level. The two example genes of figure 4a are highlighted; their coordinates
are looked up in the result table, so they always match the current analysis.
"""

volcano(
    df_all=df_slope_results,
    df_set=df_slope_results_mito,
    df_rest=df_slope_results_nuclear,
    set_label="mitochondrially encoded",
    rest_label="nuclear encoded",
    set_color="firebrick",
    rest_color="silver",
    title="Figure 4b - RNA level",
    filename="figure_4b_RNA_spearman_volcano",
    highlight={"tT(XXX)Q2": "navy", "YBR142W": "darkgreen"},
)


## ========================= PROTEIN LEVEL (TMT data) =========================== ##

"""
The same analysis on the protein level. The proteomics data consist of two
experiments:

  experiment 1   the haploid strains with additional copies, normalised on the
                 haploid wild type
  experiment 2   the diploid strains with hemizygous deletions, normalised on the
                 diploid wild type

Only proteins that were identified with at least 3 unique peptides (UniqID >= 3)
are used. The two replicates of each condition are averaged before the fold change
is calculated.
"""

proteomics_file = DATA / "Proteomics_data" / "20250408_Kurt_MitoExperiments_UPDATED.xlsx"

exp1 = pd.read_excel(proteomics_file, sheet_name="20250330_Kurt_mito_Exp1_Deep")
exp2 = pd.read_excel(proteomics_file, sheet_name="20250330_Kurt_mito_Exp2_Deep")


def clean_column_names(columns):
    """removes punctuation and spaces from the column names of the proteomics sheets"""
    cleaned = []
    for col in columns:
        col = str(col)
        for ch in "()[]{}.,;:/\\-'\"":
            col = col.replace(ch, '')
        col = '_'.join(col.split())
        cleaned.append(col.strip('_'))
    return cleaned


MIN_UNIQUE_PEPTIDES = 3

exp1 = exp1[exp1['UniqID'] >= MIN_UNIQUE_PEPTIDES].copy()
exp2 = exp2[exp2['UniqID'] >= MIN_UNIQUE_PEPTIDES].copy()

exp1.columns = clean_column_names(exp1.columns)
exp2.columns = clean_column_names(exp2.columns)

# the two replicates of every condition (the second one has a "1" appended)
replicate_groups_exp1 = {
    "wildtype": ["wildtype", "wildtype1"],
    "Double_addition_original": ["Double_addition_original", "Double_addition_original1"],
    "Double_addition_new1": ["Double_addition_new_1", "Double_addition_new_11"],
    "Double_addition_new2": ["Double_addition_new_2", "Double_addition_new_21"],
    "Triple_addition_original": ["Triple_addition_original", "Triple_addition_original1"],
    "Triple_addition_new1": ["Triple_addition_new_1", "Triple_addition_new_11"],
    "Triple_addition_new2": ["Triple_addition_new_2", "Triple_addition_new_21"],
    "Triple_triple": ["Triple_triple", "Triple_triple1"],
}

replicate_groups_exp2 = {
    "wildtype_diploid": ["wildtype_diploid", "wildtype_diploid1"],
    "Double_deletion": ["Double_deletion_Mip1_Abf2", "Double_deletion_Mip1_Abf21"],
    "Triple_deletion": ["Triple_deletion_Mip1_Abf2_Rim1", "Triple_deletion_Mip1_Abf2_Rim11"],
}

averages_exp1 = pd.DataFrame(
    {group: exp1[cols].mean(axis=1) for group, cols in replicate_groups_exp1.items()})
averages_exp2 = pd.DataFrame(
    {group: exp2[cols].mean(axis=1) for group, cols in replicate_groups_exp2.items()})

# fold change against the corresponding wild type
fc_exp1 = averages_exp1.drop(columns="wildtype").div(averages_exp1["wildtype"], axis=0)
fc_exp1.insert(0, "Protein", exp1["Protein"].values)
fc_exp1 = fc_exp1.set_index("Protein")

fc_exp2 = averages_exp2.drop(columns="wildtype_diploid").div(
    averages_exp2["wildtype_diploid"], axis=0)
fc_exp2.insert(0, "Protein", exp2["Protein"].values)
fc_exp2 = fc_exp2.set_index("Protein")

# which condition of the proteomics belongs to which strain
exp1_condition_to_strain = {
    "Double_addition_original": "ASY59_4",
    "Double_addition_new1":     "AFY98_1",
    "Double_addition_new2":     "AFY98_2",
    "Triple_addition_original": "AFY57",
    "Triple_addition_new1":     "AFY101_2",
    "Triple_addition_new2":     "AFY102",
    "Triple_triple":            "AFY074",
}
exp2_condition_to_strain = {
    "Double_deletion": "ASY46",
    "Triple_deletion": "AFY3",
}

# the mitochondrially encoded proteins that were detected in the proteomics
mito_proteins = ['AI1M_YEAST', 'AI2M_YEAST', 'COX1_YEAST', 'COX2_YEAST',
                 'CYB_YEAST', 'RMAR_YEAST']

# the fold changes of both experiments are brought into one long table
long_frames = []
for fc_table, cond2strain in [(fc_exp1, exp1_condition_to_strain),
                              (fc_exp2, exp2_condition_to_strain)]:
    long = (fc_table.reset_index()
            .melt(id_vars=["Protein"], var_name="Condition", value_name="FoldChange"))
    long["Strain"] = long["Condition"].map(cond2strain)
    long_frames.append(long.dropna(subset=["Strain"]))

protein_long = pd.concat(long_frames, ignore_index=True)
protein_long["Copy_number_on_WT"] = protein_long["Strain"].map(copy_number_of_strain)
protein_long = protein_long[np.isfinite(protein_long["FoldChange"]) &
                            np.isfinite(protein_long["Copy_number_on_WT"])]

protein_long.to_csv(DF_DIR / "protein_fold_changes.csv", index=False)

rows = []
for protein, sub in protein_long.groupby("Protein"):
    x = sub["Copy_number_on_WT"].to_numpy(dtype=float)
    y = sub["FoldChange"].to_numpy(dtype=float)

    if len(x) < 3:
        continue

    try:
        popt_lin, _ = curve_fit(linear_through_1, x, y, p0=[1])
        slope = popt_lin[0]
    except (RuntimeError, TypeError):
        slope = np.nan

    corr_spear, spear_pval = spearmanr(x, y)
    corr_pear, pear_pval = pearsonr(x, y)

    rows.append({"protein": protein,
                 "slope": slope,
                 "corr_pear": corr_pear,
                 "corr_spear": corr_spear,
                 "pear_pval": pear_pval,
                 "spear_pval": spear_pval,
                 "is_mitochondrial": protein in mito_proteins,
                 "n_strains": len(x)})

df_slope_prot = pd.DataFrame(rows)
df_slope_prot = df_slope_prot[~df_slope_prot['protein'].isin(proteins_to_remove)]
df_slope_prot = df_slope_prot.dropna(subset=["pear_pval", "spear_pval"])

df_slope_prot["pear_padj"] = multipletests(df_slope_prot["pear_pval"], method="fdr_bh")[1]
df_slope_prot["spear_padj"] = multipletests(df_slope_prot["spear_pval"], method="fdr_bh")[1]

df_slope_prot_mito = df_slope_prot[df_slope_prot["is_mitochondrial"]]
df_slope_prot_nuclear = df_slope_prot[~df_slope_prot["is_mitochondrial"]]

df_slope_prot.to_csv(DF_DIR / "slope_spearman_protein.csv", index=False)

print(f'\nprotein level: {len(df_slope_prot)} proteins, '
      f'{len(df_slope_prot_mito)} mitochondrially encoded')


## ============================== FIGURE 4 d ==================================== ##

volcano(
    df_all=df_slope_prot,
    df_set=df_slope_prot_mito,
    df_rest=df_slope_prot_nuclear,
    set_label="mitochondrially encoded",
    rest_label="nuclear encoded",
    set_color="firebrick",
    rest_color="silver",
    title="Figure 4d - protein level",
    filename="figure_4d_protein_spearman_volcano",
    key_col="protein",
)

print('\ndone')
print('  tables  ->', DF_DIR)
print('  figures ->', PLOT_DIR)
