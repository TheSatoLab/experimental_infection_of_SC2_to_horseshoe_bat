# Differential expression analysis

This directory contains the R scripts and input files used for differential gene expression analysis in *Rhinolophus ferrumequinum* and *Mesocricetus auratus*.

## Software

Differential expression analysis was performed using R and the DESeq2 package.

## Input files

The input files are provided in the `input/` directory for each species.

| File | Description |
|---|---|
| `bat_count.txt` | Gene count matrix from the bat infection experiment |
| `bat_mock_count.txt` | Gene count matrix from a separate mock experiment |
| `sample_info_bat.txt` | Sample metadata for bats, including time points and batch information |
| `hamster_count.txt` | Gene count matrix from the hamster infection experiment |
| `sample_info_hamster.txt` | Sample metadata for hamsters |
| `gene_orthologs_hs_rf_ma_20251114.txt` | Ortholog mapping table for humans, bats, and hamsters |

## Differential expression analysis

Differential gene expression was analyzed using DESeq2 for the following comparisons:

- D4 versus D0
- D14 versus D0

For *Rhinolophus ferrumequinum*, gene count matrices from the infection experiment and a separate mock experiment were merged based on gene symbols. Batch was included as a covariate in the DESeq2 model (`~ con + batch`).

Differential expression results were subsequently filtered based on the ortholog mapping table for cross-species comparisons.

## Usage

Run `DESeq2_script.R` from the corresponding species directory in R.

The input files should be placed in the `input/` directory, and the results are saved in the `output/` directory.

## Output files

The analysis generates differential expression results for all analyzed genes and for genes included in the ortholog mapping table, as well as diagnostic and visualization plots, including PCA plots, MA plots, and volcano plots.

## Notes

File paths may need to be modified according to the user's computational environment.
