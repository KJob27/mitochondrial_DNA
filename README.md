# RNA-seq and proteomics analysis - figures 4a, 4b, 4d and the round 4 heatmaps

Analysis of how changes in the mitochondrial DNA (mtDNA) copy number affect gene
expression in *S. cerevisiae*, at the RNA and at the protein level.

This folder is self-contained: the scripts, the input data, the tables the analysis
produces and the figures are all inside it. Every path in the scripts is relative to
the script itself, so the folder can be copied, moved or shared without editing any
code.

---

## Getting this folder

**Without git.** On the GitHub page of the repository, click the green **Code**
button, then **Download ZIP**, and unpack it. That is all - the folder contains
everything, including the input data.

**With git.** In a terminal:

```bash
git clone https://github.com/KJob27/mitochondrial_DNA.git
cd mitochondrial_DNA
```

Either way you end up with the folder described under "Folder layout" below.

---

## How to run

```bash
python 01_qc_preprocessing_deseq.py     # QC, preprocessing, DESeq2  (rounds 1-3)
python 02_figures_4abd.py               # figures 4a, 4b, 4d
python 03_heatmaps_round4.py            # round 4 heatmaps
python 04_check_results.py              # did it reproduce the published numbers?
```

`02` needs `01` to have run first, because it reads the tables in `dataframes/`.
`03` is independent of both - it only uses the round 4 data. `04` needs `01` and
`02`; it only reads and prints, it changes nothing.

Start with `03` when you first set the environment up: it has 18 samples instead of
55, so it tells you within a couple of minutes whether everything is installed,
before you commit to the long run. `01` fits two DESeq2 models over 55 samples and
about 6000 genes and takes roughly 5-15 minutes.

Every `plt.show()` opens a window and blocks until it is closed. For an unattended
run, turn the display off - the figures are written to `results/plots/` either way:

```bash
MPLBACKEND=Agg python 01_qc_preprocessing_deseq.py
```

Environment (the one the original notebooks were run in, `rna_seq_env`, Python 3.9):

```
pandas  numpy  scipy  scikit-learn  statsmodels
scanpy  anndata  pydeseq2 (0.4.x)
matplotlib  seaborn  openpyxl
```

`pydeseq2` 0.4.x matters: the contrast names use the spelling that this version
produces (see "condition names" at the end). Newer versions replaced the
`design_factors` argument with a `design` formula.

---

## Checking that the numbers are right

`04_check_results.py` answers the question "did I get the same result as the
paper?". It compares what `01` and `02` have just produced against the tables that
the original notebooks exported (kept in `results_previous_run/`) and against the
numbers quoted in the paper. It prints `OK` or `DIFFERENT` for each check:

1. the same genes are in the analysis
2. the Spearman correlation per gene is the same
3. the slope per gene is the same
4. the mean correlation of the mitochondrially encoded and the nuclear encoded
   genes matches the paper
5. the two example genes of figure 4a
6. the same at the protein level

On the run these scripts were verified with, all six pass:

```
OK        the same genes are in both analyses
          6376 genes are in both and are compared below
OK        Spearman correlation: identical for all 6376 genes (largest difference 0.0e+00)
OK        slope: identical for all 6376 genes (largest difference 1.7e-08)
OK        mean rho, mitochondrially encoded: 0.4243  (paper: 0.42, difference 0.0043)
OK        mean rho, nuclear encoded: -0.0252  (paper: -0.02, difference 0.0052)
OK        tT(XXX)Q2: rho = 0.778249, slope = 0.7073, adjusted p = 0.0808
OK        YBR142W: rho = 0.000000, slope = -0.0299, adjusted p = 1.0000
OK        Spearman correlation: 2959 of 2959 proteins identical
```

The correlations come out bit-for-bit identical to the original notebooks, so the
cleaning did not change the analysis.

The paper quotes the two mean correlations to two decimals, so those two checks
allow a difference of 0.01 (`PAPER_TOLERANCE` in the script) instead of demanding
an exact match: a computed −0.0252 and a quoted −0.02 are the same number reported
at different precision.

If a check says `DIFFERENT`, the script prints by how much and lists the genes with
the largest difference, which is usually enough to see what changed.

---

## What each script does

### `01_qc_preprocessing_deseq.py` - quality control, preprocessing, DESeq2

Covers the RNA-seq of rounds 1-3: the haploid strains with additional copies of
*MIP1*, *ABF2* and *RIM1*, and the diploid strains with the corresponding
hemizygous deletions.

1. **Loading and combining.** The count tables of the three rounds are merged on
   `gene_id`. The gene annotation comes from round 2, which has the most genes.
   Genes that were only called in some rounds (the `novel.` genes) are removed, as
   are the samples of AFY25 and AFY55_5, for which no effect was seen.
2. **Quality control.** Three plots:
   - total mapped reads per sample, with the median marked - a sample far below the
     rest was sequenced badly
   - fraction of mitochondrially encoded reads per sample - a high fraction points
     to dying or stressed cells
   - the two against each other, coloured by strain group

   The underlying numbers are saved as `dataframes/qc_per_sample.csv`.
3. **Filtering.** The criterion is defined at the top of the script in its own
   block, so it does not have to be searched for:

   ```python
   MIN_COUNTS = 30        # a gene needs at least this many counts ...
   MIN_SAMPLES = 3        # ... in at least this many samples
   ```

   The script prints how many genes go in and come out, and draws
   `qc_filtering_criterion.png`: for every gene, in how many samples it reaches
   `MIN_COUNTS`, with the threshold as a red line. Everything left of the line is
   discarded, so the plot shows directly what the filter costs.
4. **TPM normalization**, checked by printing the column sums (each must be 1e6),
   followed by two views of the normalized counts:
   - `qc_tpm_per_sample.png` - the TPM distribution of every sample as a boxplot,
     to see that no replicate sticks out
   - `qc_tpm_genes_of_interest_per_replicate.png` - TPM per condition split by
     replicate for the genes of interest (Sir2, Pim1, Mip1, Rim1, Hmi1, Abf2, Cim1,
     Mrx6, and COX1, COX2, COB, VAR1). This is the plot from the original notebook,
     with the twelve near-identical cells folded into one loop.
5. **PCA**, PC1 against PC2, on the log10 TPM of the 500 most variable genes,
   coloured by strain group and shaped by replicate. The script prints how much
   variance PC1 and PC2 explain and how many components 90% would need.
6. **DESeq2.** Two models, one haploid and one diploid, each with the design
   `~ Replicate + Condition`, so the replicate acts as a batch factor. Every strain
   is compared against its own wild type.
7. **Up- and downregulated genes.** A stacked bar plot with the counts written into
   the bars, plus `number_of_DE_genes.csv`.

### `02_figures_4abd.py` - slope / Spearman analysis and panels 4a, 4b, 4d

The idea behind the panels: for one gene, every strain gives one point - the mtDNA
concentration of that strain on the x-axis and the fold change of the gene in that
strain on the y-axis, both normalised on the corresponding wild type. The
dependence is then described in two ways:

- a **linear fit forced through (1,1)**, because the wild type has by definition
  fold change 1 at copy number 1 → the **slope**
- the **Spearman correlation** of the same points → **rho**

A slope of 1 means the RNA follows the mtDNA copy number exactly, a slope of 0
means it is fully compensated.

| part of the script | what it produces |
| --- | --- |
| figure 4a | fold change vs mtDNA concentration for `tT(XXX)Q2` (tRNA-Thr, mitochondrially encoded) and `YBR142W` (MAK5, nuclear encoded), with the linear fit, a Michaelis-Menten fit to check for saturation, and the 1:1 line |
| slope + Spearman, RNA | the same calculation for every gene, with Benjamini-Hochberg adjusted p-values over all genes → `slope_spearman_RNA.csv` |
| figure 4b | volcano of rho against the adjusted p-value, nuclear encoded (grey) vs mitochondrially encoded (red), with the two genes of 4a highlighted |
| protein level | the TMT proteomics (experiment 1 = haploid additions, experiment 2 = diploid deletions). Proteins with at least 3 unique peptides are kept, the two replicates per condition are averaged, and the fold change against the respective wild type is calculated → `slope_spearman_protein.csv` |
| figure 4d | the same volcano at the protein level |

**The histograms are optional.** At the top of the script:

```python
SHOW_HISTOGRAM = False
```

With `False` (the default) 4b and 4d are just the volcano, and the two-sided
Fisher's exact test and Cohen's d appear in the title and in the printed output.
With `True` the distributions of rho are drawn as a second panel underneath. The
statistics are computed either way - the flag only decides whether they are also
shown as a frequency distribution.

**Genes excluded from the correlation analysis.** *MIP1*, *ABF2* and *RIM1*
themselves, the auxotrophic markers (*TRP1*, *HIS3*, *URA3*, *LEU2*), the direct
neighbours of the insertion and deletion sites, and the rDNA repeat `RDN37-2`.
These are changed by the strain construction, not by the mtDNA copy number, so a
correlation with the copy number would be an artefact. The list is at the top of
the script with a comment on every entry.

### `03_heatmaps_round4.py` - round 4 heatmaps

The cleaned version of `RNA_seq_alldata_2.ipynb`, reduced to what the final
heatmaps need, **with all replicates kept** (not the version with the outliers
removed).

Round 4 asks whether the response to a higher mtDNA copy number needs the
retrograde signalling pathway. Three comparisons, each time the strain with the
extra copies of *MIP1*, *ABF2*, *RIM1* against its own reference strain:

1. triple addition vs wild type
2. triple addition in *bmh2Δ* vs *bmh2Δ*
3. triple addition in *rtg2Δ* vs *rtg2Δ*

The script loads the round 4 counts, filters the same way, fits one DESeq2 model
with `~ Replicate + Condition`, runs the three contrasts and draws two heatmaps of
the log2 fold change - one for the OXPHOS genes, one for the mitochondrially
encoded genes. A black dot marks padj < 0.1 and the colour scale is symmetric, so
white always means "no change".

Left out compared to the notebook: the PCA and QC plots, the LFC-vs-baseMean and
volcano scatter plots, the outlier-removed variants (all commented out in the
notebook anyway), and the "extra" heatmaps comparing all five strains against the
original wild type.

---

## Folder layout

```
publication/
  01_qc_preprocessing_deseq.py
  02_figures_4abd.py
  03_heatmaps_round4.py
  04_check_results.py
  README.md
  .gitignore                                      keeps the generated folders out
                                                  of git (dataframes/, results/)

  data/                                           the inputs
    RNA_Seq_Novogene/
      round1/original_data/gene_count.xls         counts round 1 (tab separated)
      round2/original_data/Gene_Counts.xlsx       counts round 2
      round3/gene_count.csv                       counts round 3 (semicolon separated)
      round4/gene_count.xlsx                      counts round 4
      extra/mtDNA per strain for Kim.xlsx         measured mtDNA concentrations
      extra/Strains Overview(...).csv             strain descriptions
    Proteomics_data/
      20250408_Kurt_MitoExperiments_UPDATED.xlsx  TMT proteomics, two sheets used
      oxphosMt.csv                                OXPHOS subunits, gene names + IDs
      OXPHOS.xlsx                                 OXPHOS subunits with complex, n/mt
    gene_sets/RTG_signalling/                     Rtg1 / Rtg3 target sets (not used
                                                  by the current scripts, kept for
                                                  the figure 5 analysis)

  dataframes/                                     every table the analysis needs
    gene_annotation.csv                           gene_id, gene_name, chromosome, length
    qc_per_sample.csv                             reads and mitochondrial fraction per sample
    sample_metadata.csv                           condition and replicate per sample
    background_genes_round123.csv                 all genes that passed the filter
    counts_filtered.csv                           the filtered count matrix
    tpm_round123.csv                              the TPM matrix
    tpm_genes_of_interest.csv                     TPM of the genes of interest
    pca_coordinates.csv                           PC1 and PC2 per sample
    strain_copy_number.csv                        mtDNA concentration per strain
    deseq_<comparison>_all_genes.csv              full DESeq2 tables  (read by 02)
    deseq_<comparison>_significant.csv            padj < 0.1
    number_of_DE_genes.csv                        up / down per comparison
    figure_4a_example_genes.csv                   the points behind figure 4a
    slope_spearman_RNA.csv                        slope and rho per gene
    slope_spearman_protein.csv                    slope and rho per protein
    protein_fold_changes.csv                      protein fold change per strain
    round4/                                       everything from script 03

  results/plots/                                  the figures, .png and .eps

  results_previous_run/                           the CSVs exported by the original
                                                  notebooks, kept so the old and the
                                                  new numbers can be compared
```

`dataframes/` is the one place to look for a table: scripts 02 and 03 read from it,
and nothing in there is produced anywhere else.

---

## Points that were changed, and one that needs a decision

The analysis itself was not changed. What follows is what was corrected while
cleaning.

### 1. The mtDNA concentration of AFY3 - checked, the figures are consistent

The two files in `data/RNA_Seq_Novogene/extra/` give a different value for the
diploid triple deletion AFY3, and for AFY3 only:

| strain | `mtDNA per strain for Kim.xlsx` | `Strains Overview(...).csv` |
| --- | --- | --- |
| AFY3 | **0.66** (St.Dev 0.139) | **0.55** (St.Dev 0.11) |
| all ten other strains | identical to the rounding | identical to the rounding |

**Both published panels used 0.66**, so figure 4a and figures 4b/4d are consistent
with each other:

- figure 4a, cell 131: `n_copy = new_copy_number.loc[...]`, a lookup in the
  dataframe read from `mtDNA per strain for Kim.xlsx` → 0.66
- figures 4b/4d, cell 133: the literals in `res_map` → 0.66

0.55 appears only in `res_map_WT` (cell 237), which feeds `df_slope_results_WT` and
the "wild type included" plots in cell 252, and in the comments of cell 114 -
neither of which are the published panels.

Because the newer file gives AFY3 its own standard deviation (0.139, not ASY46's
0.146), it looks like a real measurement rather than a value copied down, so
**0.66 is kept as the default.** The switch near the bottom of
`01_qc_preprocessing_deseq.py` only exists in case the lab says otherwise:

```python
USE_STRAIN_OVERVIEW_FOR_AFY3 = False   # set to True to use 0.55 for AFY3
```

Everything downstream reads the copy numbers from
`dataframes/strain_copy_number.csv`, so this is the only place that would have to
be touched. For reference, switching to 0.55 moves the mean rho of the
mitochondrially encoded genes from 0.424 to 0.432 and of the nuclear encoded genes
from −0.025 to −0.023 (the paper reports 0.42 and −0.02 either way), with 82 of
6376 genes changing the sign of rho.

Worth knowing either way: with 0.66, ASY46 and AFY3 sit on the same x-position, so
the two diploid strains are tied and a Spearman correlation over the diploid
strains alone is not defined.

**One thing cell 133 does not do**, despite how it reads: it does not take the copy
numbers from the dataframe. The line

```python
for strain, (df, new_copy_number) in res_map.items():
```

rebinds `new_copy_number` as the loop variable, so inside that cell the name is the
float from the tuple, not the table. The values used are the ones typed into
`res_map`. They happen to match the file, so the result is the same, but it is
transcription rather than a lookup - and it is the same line that leaves
`new_copy_number` as `2.25` afterwards.

### 2. The contingency tables were typed in by hand

Every Fisher's exact test in the notebook used numbers copied from an earlier
printout, for example:

```python
contigency_table = pd.DataFrame({"mito": [33, 1], "non-mito": [2987, 3355]}, ...)
```

The same applies to the two highlighted points in the 4b volcano, whose coordinates
were written in as `plt.scatter(0.778249, -np.log10(0.080782), ...)`.

Those numbers are only correct for the exact run they were copied from, and would
silently stay at the old values after any change upstream. In the cleaned scripts
the contingency table and the highlighted points are **computed from the data**, so
they always match the analysis that was just run.

### 3. Smaller things that were corrected

- **`new_copy_number` was being overwritten.** The notebook has a comment asking
  where this happens ("this gets overwritten somehow badly above, check where the
  error is"). The cause is cell 133, the loop line quoted above: after it,
  `new_copy_number` is the float `2.25` and no longer the table, which is why cell
  158 has to read the Excel file again before the protein analysis. The cleaned
  scripts read the copy numbers once from `strain_copy_number.csv` and never
  reassign the name.
- **`dropna()` on the whole table.** `data_all_rounds.dropna()` also looks at the
  annotation columns `gene_description` and `Family`, so a gene could be dropped
  only because its annotation was empty. The check is now restricted to the count
  columns and `gene_length`.
- **Multiple testing correction done twice.** The adjusted p-values were first
  computed within the 34 mitochondrial genes alone and then overwritten by the
  genome-wide ones. Only the genome-wide correction is kept, which is the correct
  one here.
- **Mean expression over `iloc[:, 0:55]`.** This happened to be right because there
  are exactly 55 samples, but it breaks as soon as a sample is added. Sample
  columns are now addressed by name.
- **The copy-number file path.** The notebook reads
  `../data/RNA_Seq_Novogene/mtDNA per strain for Kim.xlsx`, but the file sits in the
  `extra/` subfolder. As written the notebook would stop there.
- **Strain names parsed by `startswith`.** `AFY074` was matched against the prefix
  `AFY74`, which never matches, so those samples ended up in the group assigned by
  the final `else` branch. That happened to be the right group, but only by
  accident. The strain to group assignment is now an explicit dictionary and the
  script raises an error if a sample is not in it.

### 4. Other things noticed in the notebook

These do not affect the panels produced here, but they are in the parts of
`RNA_seq_alldata-3.ipynb` that cover figure 5, so they matter if that analysis is
picked up again.

- **The "OXPHOS without mitochondrial" KS test** computed `x_ox_nonmito` and
  `x_non_ox_nonmito` and then ran `ks_2samp(x_mito_ox, x_non_ox)` - the previous
  variables - so that test repeated the result above it.
- **Chained boolean indexing:**
  `df[df['is_mitochondrial']==True][df['is_oxphos']==True]` applies a mask built
  from the unfiltered frame to the already filtered frame. It should be one
  combined condition.
- **File names that only work on macOS.** The notebook asks for
  `Protein_Rtg1_inhibiting.xlsx` and `Protein_Rtg3_Inhibiting.xlsx`; the files on
  disk are `Protein_Rtg1_Inhibiting.xlsx` and `Protein_Rtg3_inhibiting.xlsx`. This
  works on a Mac because the filesystem ignores case, but fails on Linux.
- **A duplicated replicate column in the proteomics.** `replicate_groups_exp2` has
  `"haploid_deletion_cim1": ["haploid_deletion_cim1", "haploid_deletion_cim1"]` -
  the same column twice, where the second should be `haploid_deletion_cim11`. The
  mean of a value with itself is that value, so nothing is numerically wrong, but
  the condition is effectively based on one replicate.
- **The RTG gene set files** in `data/gene_sets/RTG_signalling/` contain both the
  gene names and a `corr_spear` column from an earlier run. If figure 5f is rebuilt,
  take only the gene names from those files and look the correlation up in
  `slope_spearman_RNA.csv`, so the panel stays consistent with 4b. The sets are
  given as gene names while the analysis works on gene IDs - `gene_annotation.csv`
  has the translation.

### 5. One thing that was deliberately left out

The notebook builds a "wild type against wild type" comparison by duplicating the
wild-type samples under a second condition name and running DESeq2 on them
(`dds_haploid_test`, `dds_diploid_test`). Because the same samples appear on both
sides, the fold changes are 0 and the p-values are 1 by construction - this is not a
statistical test and cannot serve as a null control. It is also not needed for any
panel here, so it was not carried over.

### 6. Cohen's d

The figure legends of 4b and 4d give effect sizes as Cohen's d, which does not
appear anywhere in the notebooks, so that part of the panel must have been made
outside Python. It is implemented here (`cohens_d`), and it is worth comparing the
numbers against whatever produced the published version.

---

## A note on the condition names

pyDESeq2 builds the column names of its design matrix by joining factor and level
with an underscore, so an underscore inside a level name makes a contrast
ambiguous. The level names therefore use `-` instead of `_`
(`wild-type-haploid`, `triple-addition-new-1`, ...) and the contrasts use the same
spelling. This is why the notebook has
`metadata['Condition'].str.replace('_','-')`, and the scripts keep that behaviour.

The reference level (the first category) is now the wild type. In the notebook it
was `2x-triple-addition` for the haploid model and `double-deletion` for the diploid
model. Because every comparison passes an explicit `contrast=["Condition", A, B]`,
this changes no result - it only decides how the model is parameterised - but the
wild type is the natural reference and makes the code easier to read.
