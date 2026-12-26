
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
7. Final visualization topics using IGV and Jutils

These are course topics and planned workflow stages, not a claim that every tool has produced a validated result in this repository. The results currently documented below are from the initial rMATS skipped-exon analysis.

### Initial rMATS Results

The junction-count skipped-exon analysis (`SE.MATS.JC.txt`) reported 20,588 events. Using `FDR < 0.05` and `|IncLevelDifference| >= 0.05`, the analysis identified 111 significant events:

| Result | Events |
|---|---:|
| Higher exon inclusion in the 1-month group | 56 |
| Higher exon inclusion in the 4-month group | 55 |

Here, `IncLevelDifference` is the mean inclusion level in group 1 minus the mean inclusion level in group 2. These are alternative splicing events, not counts of distinct genes.

The significant event table is exported to `SE.MATS.JC.significant_FDR0.05_dPSI0.05.tsv` by [`19_summarize_rmats.sh`](../scripts/19_summarize_rmats.sh).

### IGV Sashimi View

The [IGV screenshot](sashimi-plot.jpg) shows sample-level alignments and splice-junction arcs across the `Mbp` region on chromosome 18 (GRCm39), for the six samples in the initial 1-month versus 4-month comparison. It is an illustrative visualization for inspecting alignments; it is not a differential-splicing result, and it does not validate the IRFinder workflow.

### Final IGV and Jutils Scripts

These scripts document the final visualization topics in the Module II course workflow. The Jutils scripts are prepared but have not been tested against the analysis inputs; no Jutils plots or comparisons are presented as verified results.

| Script | Function | Status |
|---|---|---|
| [30_prepare_igv_sashimi.sh](../scripts/30_prepare_igv_sashimi.sh) | Prepare region-specific BAMs and annotation for an IGV sashimi view | Prepared; the script has not been validated |
| [31_jutils_convert.sh](../scripts/31_jutils_convert.sh) | Convert rMATS and optional MntJULiP results to Jutils TSVs | Prepared, not tested |
| [32_jutils_heatmaps.sh](../scripts/32_jutils_heatmaps.sh) | Generate filtered heatmaps for rMATS and MntJULiP results | Prepared, not tested |
| [33_jutils_unsupervised_heatmap.sh](../scripts/33_jutils_unsupervised_heatmap.sh) | Generate unsupervised heatmaps of top-variable events | Prepared, not tested |
| [34_jutils_pca.sh](../scripts/34_jutils_pca.sh) | Generate PCA plots from rMATS and MntJULiP results | Prepared, not tested |
| [35_jutils_venn.sh](../scripts/35_jutils_venn.sh) | Compare rMATS JC/JCEC events with MntJULiP DSR results | Prepared, not tested |

### IRFinder Workflow Status

The IRFinder scripts are retained in the repository to document the implemented workflow, but the workflow has not been validated end to end. Reference construction is currently blocked by available memory; therefore, quantification and downstream analyses have not been run.

| Script | Function | Status |
|---|---|---|
| [26_build_irfinder_reference.sh](../scripts/26_build_irfinder_reference.sh) | Build the IRFinder reference | Blocked by available memory |
| [27_run_irfinder_quantification.sh](../scripts/27_run_irfinder_quantification.sh) | Quantify intron retention from BAM files | Waiting for the reference |
| [28_irfinder_diff.R](../scripts/28_irfinder_diff.R) | Differential intron-retention analysis with DESeq2 | Prepared, not tested |
| [29_irfinder_visualization.R](../scripts/29_irfinder_visualization.R) | Generate deltaIR and volcano plots | Prepared, not tested |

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

The documented course workflow reaches the final IGV/Jutils visualization topics. The analysis itself remains in progress: initial rMATS results and an illustrative IGV view are available, but downstream event and gene-level review remains, Jutils scripts are untested, and IRFinder reference construction is blocked by available memory.
