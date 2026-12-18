
# Module II — Alternative Splicing Analysis

Part of the Command Line Tools for Transcriptomics course.

## Overview

This module focuses on identifying and analyzing alternative
splicing patterns from short-read RNA-seq data.

## Dataset

- GEO accession: GSE83931
- Organism: Mus musculus
- Tissue: Hippocampus
- Conditions: 1, 2, and 4 months of development
- Initial rMATS comparison: 3 samples at 1 month versus 3 samples at 4 months

The Module II STAR batch uses all nine runs across the three conditions. The initial rMATS comparison uses the six 1-month and 4-month samples as a subset.

The 1-month and 4-month groups are not balanced by biological sex. Three 1-month samples are female, while the 4-month group contains one female and two males.

## Analysis Workflow

1. RNA-seq data preparation and STAR alignment
2. BAM integrity and read-characteristic validation
3. Isoform-level analysis with Cuffdiff2
4. Event-level alternative splicing analysis with rMATS
5. Intron-level analysis with MntJULiP
6. Intron retention analysis with IRFinder
7. Visualization using IGV and Jutils

### Initial rMATS Results

The junction-count skipped-exon analysis (`SE.MATS.JC.txt`) reported 20,588 events. Using `FDR < 0.05` and `|IncLevelDifference| >= 0.05`, the analysis identified 111 significant events:

| Result | Events |
|---|---:|
| Higher exon inclusion in the 1-month group | 56 |
| Higher exon inclusion in the 4-month group | 55 |

Here, `IncLevelDifference` is the mean inclusion level in group 1 minus the mean inclusion level in group 2. These are alternative splicing events, not counts of distinct genes.

The significant event table is exported to `SE.MATS.JC.significant_FDR0.05_dPSI0.05.tsv` by `scripts/19_summarize_rmats.sh`.

## Repository Organization

- Shared sample metadata and the Module II run list are in [`metadata/`](metadata/).
- The Module II course handout is kept in the local `documents/transcriptomics_M2_commands/` folder.
- Study notes are in [`../notes/Modulo_II/`](../notes/Modulo_II/).
- Analysis scripts shared across modules are in [`../scripts/`](../scripts/).

## Data Storage

Raw sequencing data, reference genomes, STAR indexes,
BAM files and generated results are stored outside
the Git repository.

Local paths are configured in [`../configs/paths.sh`](../configs/paths.sh).
See [`../configs/paths.example.sh`](../configs/paths.example.sh) for an example.

## Limitations

The rMATS analysis is exploratory. Sequencing layout, read lengths, sex imbalance, and event-level replication should be reviewed before biological interpretation.

## Status

In progress. Initial rMATS analysis completed; downstream event and gene-level review remains to be performed.

## Study Notes

- [Alternative splicing with rMATS](../notes/Modulo_II/01_rmats_alternative_splicing.md)

The note documents the checked event counts, current rMATS settings, and read-layout checks that remain before rerunning the analysis.
