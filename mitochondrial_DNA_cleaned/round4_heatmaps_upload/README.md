# mtDNA copy number: RNA-seq and proteomics analysis (Fig. 4a, 4b, 4d, 5a, 5b and RTG2/BMH2 heatmaps)

Code for figures 4a, 4b, 4d, 5a and 5b of

> Benedikt A, Job K, *et al.* Retrograde signalling mediates cellular adaptation to mitochondrial
> DNA copy number alterations. *bioRxiv* (2026). https://doi.org/10.64898/2026.04.22.720057

This script provides the code for the analysis for investigating how mtDNA copy number affects the expression of mtDNA-encoded genes. Here,  transcriptomes of haploid and diploid strains with altered mtDNA copy number as well ass the corresponding proteome are analysed. Running the first script, 01_preprocessing_deseq2.py, preprocesses the data and performs the differential gene expression analysis to receive the log2fold changes needed for the further analysis in this script. 



## How to run

```bash
python 01_preprocessing_deseq2.py    # counts and sample metadata of RNA-seq rounds 1-3, DESeq2
python 02_figures_4abd_5ab.py        # Spearman correlation per gene and protein, figures
python 03_heatmaps_rtg2_bmh2.py      # RNA-seq round 4: RTG2 and BMH2 deletions, heatmaps
```

`01` writes its tables to `dataframes/`, `02` reads them and writes the figures to
`results/plots/`. `03` runs on its own and writes to the same folders. Environment: Python 3.9 with pydeseq2 0.4.12, pandas, numpy, scipy,
statsmodels, matplotlib and openpyxl.

## Scripts/Figures

| file in `results/plots/` | panel |
| --- | --- |
| `figure_4a` | calculating the slope and Spearman correlation coefficient of this relative transcript (or protein) abundance and the relative mtDNA concentration (for tRNA-THR (`tT(XXX)Q2`) and MAK5 (`YBR142W`) |
| `figure_4b` | RNA: Volcano plot of the spearman correlation of the mitochondrial encoded genes vs nuclear encoded genes|
| `figure_4d` | Same slope/spearman correlation calculation as above but for protein level|
| `figure_5a` | RNA: Same slope/spearman correlation analysis as above to understand how copy number changes affect the expression of nuclear-encoded OXPHOS subunits vs all other genes |
| `figure_5b` | Same slope/spearman correlation analysis on the protein level: OXPHOS subunits vs all other proteins |
| `heatmap_mito_encoded` | `03`: log2 fold change of the mitochondrially encoded genes caused by the triple addition in the wild-type, rtg2 deletion and bmh2 deletion background |
| `heatmap_oxphos` | `03`: the same for the nuclear-encoded OXPHOS subunits |

## RTG2 and BMH2 deletions (`03_heatmaps_rtg2_bmh2.py`)

This script asks how mitochondrially encoded and OXPHOS genes are affected by a higher mtDNA
concentration, and whether this response depends on retrograde signalling. RNA-seq round 4
contains the haploid wild type (MMY116_2c) and the strain with two copies of *ABF2*, *MIP1* and
*RIM1* ("triple addition", AFY101, higher mtDNA concentration), each also with a deletion of
*RTG2* (AFY115, AFY117) or *BMH2* (AFY109, AFY111), two regulators of the retrograde pathway.
Every strain with the triple addition is compared with the strain it was made in (pyDESeq2,
design ~ Replicate + Condition, 3 replicates per strain):

1. triple addition vs wild type
2. triple addition + rtg2 deletion vs rtg2 deletion
3. triple addition + bmh2 deletion vs bmh2 deletion

Each comparison therefore shows the effect of the higher mtDNA concentration in one background.
The heatmaps show the log2 fold change of each comparison, with stars for the adjusted p-value.

What the heatmaps show:

- **Mitochondrially encoded genes (27):** with the triple addition most of them are higher than
  in the reference strain in the wild-type background (23 of 27, median log2 fold change +0.38)
  and in the rtg2 deletion background (27 of 27, median +0.46), but not in the bmh2 deletion
  background (11 of 27, median -0.02). Few single genes reach padj < 0.05: Q0160 (SCEI) in all
  three backgrounds and Q0182 in the wild-type background.
- **Nuclear-encoded OXPHOS subunits (36):** they barely change in any background (median log2
  fold change between -0.05 and +0.09, none with padj < 0.05). Only NDE2 and COX5B rise by more
  than 0.5 (log2), in the wild-type and the rtg2 deletion background.

## Data

| file in `data/` | content |
| --- | --- |
| `RNA_Seq_Novogene/round1/original_data/gene_count.xls` | RNA-seq read counts, round 1 (tab separated) |
| `RNA_Seq_Novogene/round2/original_data/Gene_Counts.xlsx` | RNA-seq read counts, round 2 |
| `RNA_Seq_Novogene/round3/gene_count.csv` | RNA-seq read counts, round 3 (semicolon separated) |
| `RNA_Seq_Novogene/round4/gene_count.xlsx` | RNA-seq read counts, round 4 (RTG2 and BMH2 deletions) |
| `RNA_Seq_Novogene/extra/mtDNA per strain for Kim.xlsx` | mtDNA concentration per strain, normalised on the respective wild type |
| `Proteomics_data/20250408_Kurt_MitoExperiments_UPDATED.xlsx` | TMT proteomics, sheets `..._Exp1_Deep` (haploid) and `..._Exp2_Deep` (diploid) |
| `Proteomics_data/oxphosMt.csv` | OXPHOS subunits: gene name and gene ID |
| `Proteomics_data/OXPHOS.xlsx` | OXPHOS subunits: complex |
