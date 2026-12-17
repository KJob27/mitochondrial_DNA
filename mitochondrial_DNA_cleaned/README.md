# mtDNA copy number: RNA-seq and proteomics analysis (Fig. 4a, 4b, 4d, 5a, 5b)

Code for figures 4a, 4b, 4d, 5a and 5b of

> Benedikt A, Job K, *et al.* Retrograde signalling mediates cellular adaptation to mitochondrial
> DNA copy number alterations. *bioRxiv* (2026). https://doi.org/10.64898/2026.04.22.720057

This script provides the code for the analysis for investigating how mtDNA copy number affects the expression of mtDNA-encoded genes. Here,  transcriptomes of haploid and diploid strains with altered mtDNA copy number as well ass the corresponding proteome are analysed. Running the first script, 01_preprocessing_deseq2.py, preprocesses the data and performs the differential gene expression analysis to receive the log2fold changes needed for the further analysis in this script. 

## Datasets

1. /RNA_seq_Novogene: contains count matrices from RNAseq (4 rounds)
2. /Proteomics data: contains protein data and OXPHOS gene_id, gene_name and metadata



## Scripts


Here the following analysis is performed for the figures:

1. figure 4a: calculating the slope and Spearman correlation coefficient of this relative transcript (or protein) abundance and the relative mtDNA concentration
2. figure 4b: volcano plot of the spearman correlation of the mitochondrial encoded genes vs nuclear encoded genes
3. figure 4d: Same slope/spearman correlation calculation as above but for protein level
4. figure 5a: Same slope/spearman correlation analysis as above to understand how copy number changes affect the expression of nuclear-encoded OXPHOS genes
5. figure 5b: as 5a) but on protein level

## How to run

```bash
python 01_preprocessing_deseq2.py    # counts and sample metadata of RNA-seq rounds 1-3, DESeq2
python 02_figures_4abd_5ab.py        # Spearman correlation per gene and protein, figures
```

`01` writes its tables to `dataframes/`, `02` reads them and writes the figures to
`results/plots/`. Environment: Python 3.9 with pydeseq2 0.4.12, pandas, numpy, scipy,
statsmodels, matplotlib and openpyxl.

## Figures

| file in `results/plots/` | panel |
| --- | --- |
| `figure_4a` | RNA fold change vs mtDNA concentration for tRNA-THR (`tT(XXX)Q2`) and MAK5 (`YBR142W`) |
| `figure_4b` | RNA: Spearman correlation vs adjusted p-value, mitochondrially vs nuclear encoded genes |
| `figure_4d` | the same at the protein level |
| `figure_5a` | RNA: OXPHOS subunits vs all other transcripts |
| `figure_5b` | protein: OXPHOS subunits vs all other proteins |

## Data

| file in `data/` | content |
| --- | --- |
| `RNA_Seq_Novogene/round1/original_data/gene_count.xls` | RNA-seq read counts, round 1 (tab separated) |
| `RNA_Seq_Novogene/round2/original_data/Gene_Counts.xlsx` | RNA-seq read counts, round 2 |
| `RNA_Seq_Novogene/round3/gene_count.csv` | RNA-seq read counts, round 3 (semicolon separated) |
| `RNA_Seq_Novogene/extra/mtDNA per strain for Kim.xlsx` | mtDNA concentration per strain, normalised on the respective wild type |
| `Proteomics_data/20250408_Kurt_MitoExperiments_UPDATED.xlsx` | TMT proteomics, sheets `..._Exp1_Deep` (haploid) and `..._Exp2_Deep` (diploid) |
| `Proteomics_data/oxphosMt.csv` | OXPHOS subunits: gene name and gene ID |
| `Proteomics_data/OXPHOS.xlsx` | OXPHOS subunits: complex |
