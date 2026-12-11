# RNA-seq preprocessing

This directory contains the scripts used for RNA-seq data preprocessing in *Rhinolophus ferrumequinum* and *Mesocricetus auratus*.

## Data availability

The raw RNA-seq data generated in this study have been deposited in the Gene Expression Omnibus (GEO) under accession number GSE329302.

## Computational environment

RNA-seq data preprocessing was performed on the SHIROKANE supercomputer at the Human Genome Center, The Institute of Medical Science, The University of Tokyo.

## Software

| Software                | Version   | Purpose                            |
| ----------------------- | --------- | ---------------------------------- |
| fastp                   | v0.23.4   | Read trimming                      |
| STAR                    | 2.7.11a   | Genome indexing and read alignment |
| featureCounts (Subread) | 2.0.6     | Gene-level read counting           |

## Reference genomes

| Species                     | Assembly accession |
| --------------------------- | ------------------ |
| *Rhinolophus ferrumequinum* | GCF_004115265.2    |
| *Mesocricetus auratus*      | GCF_017639785.1    |

The reference genome sequences and corresponding gene annotations were obtained from NCBI.

## Workflow

The preprocessing scripts are organized by species and were executed in the following order:

1. `01_make_STAR_index.sh`: Generation of the STAR genome index.
2. `02_RNAseq_pipeline.sh`: Read trimming using fastp, alignment to the reference genome using STAR, and gene-level read counting using featureCounts.
3. `03_count_matrix.sh`: Generation of a gene count matrix containing multiple samples using featureCounts.

The sample identifiers are provided in `sample_list.txt`.

## Additional mock samples

Additional mock samples of *Rhinolophus ferrumequinum* obtained from a separate experiment were included as day 0 (D0) samples. These samples are listed in `sample_list_additional_mock.txt`.

The gene count matrices from the two experiments were merged during downstream differential expression analysis.

## Notes

The scripts contain environment-specific settings for the SHIROKANE supercomputer. File paths, software locations, and job submission settings may need to be modified according to the user's computational environment.
