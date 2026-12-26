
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

## Workflow Topics

1. RNA-seq data preparation and STAR alignment
2. BAM integrity and read-characteristic validation
3. Isoform-level analysis with Cuffdiff2
4. Event-level alternative splicing analysis with rMATS
5. Intron-level analysis with MntJULiP
6. Intron retention analysis with IRFinder
7. Visualization using IGV and Jutils

These are course topics and planned workflow stages, not a claim that every tool has produced a validated result in this repository. The results currently documented below are from the initial rMATS skipped-exon analysis.

### Initial rMATS Results

The junction-count skipped-exon analysis (`SE.MATS.JC.txt`) reported 20,588 events. Using `FDR < 0.05` and `|IncLevelDifference| >= 0.05`, the analysis identified 111 significant events:

| Result | Events |
|---|---:|
| Higher exon inclusion in the 1-month group | 56 |
| Higher exon inclusion in the 4-month group | 55 |

Here, `IncLevelDifference` is the mean inclusion level in group 1 minus the mean inclusion level in group 2. These are alternative splicing events, not counts of distinct genes.

The significant event table is exported to `SE.MATS.JC.significant_FDR0.05_dPSI0.05.tsv` by `scripts/19_summarize_rmats.sh`.

### IRFinder Workflow Status

The IRFinder scripts are retained in the repository to document the implemented workflow, but the workflow has not been validated end to end. Reference construction is currently blocked by available memory; therefore, quantification and downstream analyses have not been run.

| Script | Function | Status |
|---|---|---|
| `scripts/26_build_irfinder_reference.sh` | Build the IRFinder reference | Blocked by available memory |
| `scripts/27_run_irfinder_quantification.sh` | Quantify intron retention from BAM files | Waiting for the reference |
| `scripts/28_irfinder_diff.R` | Differential intron-retention analysis with DESeq2 | Prepared, not tested |
| `scripts/29_irfinder_visualization.R` | Generate deltaIR and volcano plots | Prepared, not tested |

## Repository Organization

- Shared sample metadata and the Module II run list are in [`metadata/`](metadata/).
- The Module II course handout is kept in the local `documents/transcriptomics_M2_commands/` folder.
- Analysis scripts shared across modules are in [`../scripts/`](../scripts/).

## Data Storage

Raw sequencing data, reference genomes, STAR indexes,
BAM files and generated results are stored outside
the Git repository.

Local paths are configured in [`../configs/paths.sh`](../configs/paths.sh).
See [`../configs/paths.example.sh`](../configs/paths.example.sh) for an example.

## Limitations

The rMATS analysis is exploratory. Sequencing layout, read lengths, sex imbalance, and event-level replication should be reviewed before biological interpretation. The IRFinder workflow is not validated and must not be presented as a completed analysis.

## Status

In progress. Initial rMATS analysis completed; downstream event and gene-level review remains to be performed. IRFinder reference construction is blocked by available memory, and the remaining IRFinder steps have not been tested.
