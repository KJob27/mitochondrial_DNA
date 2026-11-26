"""
04 - Check that the scripts reproduce the published numbers
===========================================================

Run this after 01 and 02. It compares what the scripts just produced against the
tables that the original notebooks exported (in `results_previous_run/`), and
against the numbers quoted in the paper.

Nothing is plotted and nothing is overwritten - the script only reads and prints.

What it checks:

  1. the same genes are in the analysis
  2. the Spearman correlation per gene is the same
  3. the slope per gene is the same
  4. the mean Spearman correlation of the mitochondrially encoded and the nuclear
     encoded genes matches what the paper reports
  5. the two example genes of figure 4a

A line that starts with OK means the check passed, a line that starts with
DIFFERENT means it did not - in that case the printed numbers say by how much.
"""

from pathlib import Path

import numpy as np
import pandas as pd


BASE = Path(__file__).resolve().parent
DF_DIR = BASE / "dataframes"
PREV_DIR = BASE / "results_previous_run"

# how close two numbers have to be to count as equal. 1e-6 is far below anything
# that would be visible in a figure.
TOLERANCE = 1e-6

# the numbers the paper quotes, rounded to two decimals. The paper only gives two
# decimals, so agreement is checked to within PAPER_TOLERANCE rather than exactly -
# a computed -0.0252 and a quoted -0.02 are the same number reported differently.
PAPER_MEAN_RHO_MITO = 0.42
PAPER_MEAN_RHO_NUCLEAR = -0.02
PAPER_TOLERANCE = 0.01

print("=" * 70)
print("Checking the new results against the original notebook export")
print("=" * 70)


## ------------------------------ loading --------------------------------------- ##

new_file = DF_DIR / "slope_spearman_RNA.csv"
old_file = PREV_DIR / "slope_results_cp_FC.csv"

if not new_file.exists():
    raise SystemExit(f"{new_file} not found - run 02_figures_4abd.py first")
if not old_file.exists():
    raise SystemExit(f"{old_file} not found - it should be in results_previous_run/")

new = pd.read_csv(new_file)
old = pd.read_csv(old_file)

print(f"\nnew (this analysis)        : {len(new)} genes")
print(f"old (original notebooks)   : {len(old)} genes")


## ---------------------------- 1. the same genes ------------------------------- ##

only_new = sorted(set(new["gene"]) - set(old["gene"]))
only_old = sorted(set(old["gene"]) - set(new["gene"]))

if not only_new and not only_old:
    print("\nOK        the same genes are in both analyses")
else:
    print(f"\nDIFFERENT gene sets differ: {len(only_new)} only new, {len(only_old)} only old")
    if only_new:
        print("          only in new:", only_new[:10])
    if only_old:
        print("          only in old:", only_old[:10])

both = new.merge(old[["gene", "corr_spear", "slope"]], on="gene", how="inner",
                 suffixes=("_new", "_old"))
print(f"          {len(both)} genes are in both and are compared below")


## ------------------- 2. and 3. the correlations and slopes -------------------- ##

for column, label in [("corr_spear", "Spearman correlation"), ("slope", "slope")]:
    diff = (both[f"{column}_new"] - both[f"{column}_old"]).abs()
    n_same = int((diff < TOLERANCE).sum())

    if n_same == len(both):
        print(f"\nOK        {label}: identical for all {len(both)} genes "
              f"(largest difference {diff.max():.1e})")
    else:
        print(f"\nDIFFERENT {label}: {len(both) - n_same} of {len(both)} genes differ")
        print(f"          largest difference {diff.max():.3e}, "
              f"mean {diff.mean():.3e}")
        worst = both.loc[diff.sort_values(ascending=False).index[:5],
                         ["gene", f"{column}_old", f"{column}_new"]]
        print(worst.to_string(index=False))


## ------------------------ 4. the numbers in the paper ------------------------- ##

mito = new[new["is_mitochondrial"]]
nuclear = new[~new["is_mitochondrial"]]

print("\n" + "-" * 70)
print("The numbers the paper quotes")
print("-" * 70)

for value, expected, label in [
    (mito["corr_spear"].mean(), PAPER_MEAN_RHO_MITO, "mean rho, mitochondrially encoded"),
    (nuclear["corr_spear"].mean(), PAPER_MEAN_RHO_NUCLEAR, "mean rho, nuclear encoded"),
]:
    agrees = abs(value - expected) <= PAPER_TOLERANCE
    print(f"{'OK       ' if agrees else 'DIFFERENT'} {label}: "
          f"{value:.4f}  (paper: {expected}, difference {abs(value - expected):.4f})")

print(f"          mitochondrially encoded genes in the analysis: {len(mito)}")


## --------------------------- 5. the example genes ----------------------------- ##

print("\n" + "-" * 70)
print("The two example genes of figure 4a")
print("-" * 70)

for gene in ["tT(XXX)Q2", "YBR142W"]:
    row = new[new["gene"] == gene]
    if row.empty:
        print(f"DIFFERENT {gene}: not in the analysis")
        continue
    r = row.iloc[0]
    old_row = old[old["gene"] == gene]
    old_rho = old_row["corr_spear"].iloc[0] if len(old_row) else np.nan
    same = abs(r["corr_spear"] - old_rho) < TOLERANCE
    print(f"{'OK       ' if same else 'DIFFERENT'} {gene}: "
          f"rho = {r['corr_spear']:.6f}, slope = {r['slope']:.4f}, "
          f"adjusted p = {r['spear_padj']:.4f}   (old rho = {old_rho:.6f})")


## -------------------------------- protein ------------------------------------- ##

prot_file = DF_DIR / "slope_spearman_protein.csv"
prot_old_file = PREV_DIR / "lists" / "slope_protein.csv"

print("\n" + "-" * 70)
print("Protein level")
print("-" * 70)

if prot_file.exists():
    prot = pd.read_csv(prot_file)
    print(f"proteins in the analysis: {len(prot)}, "
          f"mitochondrially encoded: {int(prot['is_mitochondrial'].sum())}")

    if prot_old_file.exists():
        prot_old = pd.read_csv(prot_old_file)
        key = "protein" if "protein" in prot_old.columns else prot_old.columns[1]
        merged = prot.merge(prot_old[[key, "corr_spear"]].rename(columns={key: "protein"}),
                            on="protein", how="inner", suffixes=("_new", "_old"))
        if len(merged):
            diff = (merged["corr_spear_new"] - merged["corr_spear_old"]).abs()
            n_same = int((diff < TOLERANCE).sum())
            print(f"{'OK       ' if n_same == len(merged) else 'DIFFERENT'} "
                  f"Spearman correlation: {n_same} of {len(merged)} proteins identical "
                  f"(largest difference {diff.max():.1e})")
        else:
            print("          no proteins in common with the old export, nothing to compare")
    else:
        print(f"          {prot_old_file.name} not found, nothing to compare against")
else:
    print(f"          {prot_file.name} not found - run 02_figures_4abd.py first")

print("\n" + "=" * 70)
print("If every line says OK, the scripts reproduce the published analysis.")
print("=" * 70)
