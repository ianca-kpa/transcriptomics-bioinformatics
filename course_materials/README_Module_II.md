
# Module II — Alternative Splicing Analysis

**RNA-seq | Alternative Splicing | rMATS | MntJULiP | IRFinder | IGV | Jutils**

Practical alternative splicing analyses and workflow adaptations developed while following *Command Line Tools for Transcriptomics*, taught by Dr. Liliana Florea.

**Status:** rMATS, MntJULiP, IGV, and Jutils workflows executed; IRFinder remains pending.

## Overview

This module explores alternative splicing patterns from short-read RNA-seq data using complementary computational approaches.

The workflow covers three main levels of splicing analysis:

- **Isoform level:** Differential expression of complete transcripts.
- **Event level:** Differential inclusion of specific alternative splicing events.
- **Intron level:** Differential usage and abundance of splice junctions and excised introns.

An additional workflow addresses intron retention.

The module also introduces visualization and comparison methods using IGV and Jutils.

During the exercises, I adapted the original course commands for local execution on Ubuntu/WSL2, organized the analyses into reusable scripts, and documented computational limitations and troubleshooting steps.

## Dataset and Experimental Design

The analyses use publicly available mouse hippocampus RNA-seq data from [GEO accession GSE83931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83931).

- **Organism:** *Mus musculus*
- **Tissue:** Hippocampus
- **Reference genome:** GRCm39/mm39
- **Annotation:** GENCODE mouse release M30
- **Developmental stages:** 1, 2, and 4 months

### Sample Information

| Group | SRA accessions |
|---|---|
| 1 month | SRR3734796, SRR3734797, SRR3734798 |
| 2 months | SRR3734806, SRR3734807, SRR3734813 |
| 4 months | SRR3734820, SRR3734824, SRR3734825 |

The initial pairwise comparisons use six samples from the 1-month and 4-month groups.

The multi-condition MntJULiP workflow includes all nine samples.

### Experimental Design Limitations

The initial comparison is not balanced by biological sex.

All three 1-month samples are female, while the 4-month group contains one female and two male samples.

This imbalance limits the interpretation of differences between developmental stages. Covariate adjustment does not fully resolve the limitations of the experimental design.

Results are therefore interpreted as exploratory rather than causal evidence of age-associated alternative splicing.

## Workflow Overview

The module includes:

1. RNA-seq data preparation and STAR alignment.
2. BAM integrity and read-characteristic validation.
3. Isoform-level analysis with Cuffdiff2.
4. Event-level alternative splicing analysis with rMATS.
5. Intron-level analysis with MntJULiP.
6. Intron-retention workflow preparation with IRFinder.
7. Splice-junction inspection with IGV.
8. Result conversion and visualization with Jutils.
9. Cross-method comparison using Venn diagrams.

Completed and pending steps are documented separately below.

## RNA-seq Data Preparation

The Module II workflow includes nine RNA-seq samples covering three developmental stages.

The existing STAR reference genome index was reused to avoid unnecessary computational processing.

The preparation steps include:

- FASTQ preparation.
- STAR alignment.
- Coordinate-sorted BAM generation.
- Alignment integrity checks.
- Read-length inspection.
- Sample metadata organization.

The STAR reference uses the GRCm39 mouse genome and a consistent chromosome naming convention.

Large sequencing and alignment files are stored outside Git.

## Isoform-level Analysis — Cuffdiff2

Cuffdiff2 is introduced as a tool for differential transcript expression at the isoform level.

This approach investigates differences in transcript abundance and complements the local splicing-event analyses performed with rMATS and MntJULiP.

The main purpose of this section is to understand how isoform-level analysis differs from event-level and intron-level methods.

## Event-level Analysis — rMATS

rMATS identifies differential alternative splicing events between experimental conditions.

### Alternative Splicing Event Types

| Abbreviation | Event |
|---|---|
| SE | Skipped exon |
| A5SS | Alternative 5' splice site |
| A3SS | Alternative 3' splice site |
| MXE | Mutually exclusive exons |
| RI | Retained intron |

### Quantification Approaches

rMATS provides two main counting approaches.

**JC — Junction Counts**

Uses reads supporting splice junctions.

**JCEC — Junction Counts and Exon Counts**

Uses junction reads together with exon-body read counts where applicable.

JC and JCEC may produce different PSI estimates and statistical results.

Both were retained as separate datasets for downstream comparisons.

### Main Output Variables

| Variable | Description |
|---|---|
| PValue | Nominal statistical significance |
| FDR | Multiple-testing-adjusted significance |
| IncLevel1 | Inclusion levels for the first condition |
| IncLevel2 | Inclusion levels for the second condition |
| IncLevelDifference | Mean inclusion in group 1 minus mean inclusion in group 2 |

### Initial Skipped-exon Results

The initial JC skipped-exon analysis (`SE.MATS.JC.txt`) reported 20,588 events.

Using:

- `FDR < 0.05`
- `abs(IncLevelDifference) >= 0.05`

The analysis identified:

| Result | Events |
|---|---:|
| Higher inclusion in the 1-month group | 56 |
| Higher inclusion in the 4-month group | 55 |
| Total significant events | 111 |

These values represent alternative splicing events, not distinct genes.

### rMATS Scripts

| Script | Purpose |
|---|---|
| `17_extract_gsn_alignments.sh` | Prepare selected genomic alignments |
| `17a_check_read_lengths.sh` | Inspect read-length characteristics |
| `18_run_rmats.sh` | Execute rMATS |
| `19_summarize_rmats.sh` | Summarize and filter rMATS results |

## Intron-level Analysis — MntJULiP

MntJULiP investigates differential splicing using splice-junction information extracted from RNA-seq alignments.

The workflow includes pairwise, covariate-adjusted, and multi-condition analyses.

### Differential Splicing Ratio — DSR

DSR investigates changes in the relative utilization of introns within an intron group.

It is useful for exploring changes in splicing patterns, rather than only changes in the overall number of reads supporting a junction.

### Differential Splicing Abundance — DSA

DSA investigates differences in intron or splice-junction abundance between experimental conditions.

DSR and DSA provide complementary information and should not be treated as interchangeable.

### Analysis Configurations

| Analysis | Conditions | Covariates |
|---|---|---|
| Pairwise | 1 month vs. 4 months | None |
| Covariate-adjusted | 1 month vs. 4 months | Biological sex |
| Multi-condition | 1, 2, and 4 months | According to the configured analysis |

### MntJULiP Scripts

| Script | Purpose |
|---|---|
| `20_prepare_mntjulip_splice.sh` | Extract splice-junction information |
| `21_run_mntjulip.sh` | Run pairwise differential splicing analysis |
| `22_summarize_mntjulip.py` | Summarize MntJULiP results |
| `23_mntjulip-filter.sh` | Filter differential splicing results |
| `24_run_mntjulip_with_covariates.sh` | Include covariates in the statistical analysis |
| `25_run_multi-mntjulip.sh` | Run multi-condition analysis |

## Intron Retention — IRFinder

IRFinder was introduced to investigate intron retention using RNA-seq data.

The planned workflow includes:

1. Reference construction.
2. Quantification from existing BAM files.
3. Differential intron-retention analysis.
4. DeltaIR and volcano plot visualization.

### Current Status

Reference construction could not be completed because the available local memory was insufficient.

Existing BAM alignments and the STAR index were retained.

| Script | Function | Status |
|---|---|---|
| `26_build_irfinder_reference.sh` | Build IRFinder reference | Blocked by memory limitations |
| `27_run_irfinder_quantification.sh` | Quantify intron retention | Pending |
| `28_irfinder_diff.R` | Differential intron-retention analysis | Prepared, not tested |
| `29_irfinder_visualization.R` | DeltaIR and volcano plots | Prepared, not tested |

No IRFinder quantification or differential intron-retention results are reported in this repository.

## Splice Junction Visualization — IGV

Integrative Genomics Viewer (IGV) was used to inspect RNA-seq alignments and visualize splice-junction patterns.

The visualization workflow includes:

- Extraction of region-specific BAM files.
- BAM indexing.
- Extraction of gene-specific GENCODE annotation.
- Optional inclusion of PsiCLASS annotation.
- Manual examination of splice-junction support.

### Example: Mbp Gene

![IGV sashimi plot of Mbp](igv_Mbp_sashimi.jpg)

**Gene:** Mbp  
**Chromosome:** chr18  
**Reference genome:** GRCm39  
**Region:** chr18:82493271-82603762

The sashimi plot illustrates alignment coverage and splice-junction usage in the Mbp region across six samples from the initial pairwise comparison.

Arcs represent splice junctions, while associated counts indicate the number of supporting reads.

This visualization is useful for inspecting alternative splicing patterns but does not independently establish statistical significance.

## Alternative Splicing Visualization — Jutils

Jutils provides a standardized framework for visualizing alternative splicing results produced by different computational tools.

### Result Conversion

rMATS and MntJULiP results were converted into standardized TSV files.

The main datasets used for visualization are:

| Dataset | Tool | Information |
|---|---|---|
| JC | rMATS | Junction-based splicing events |
| JCEC | rMATS | Junction and exon-based splicing events |
| DSR | MntJULiP | Differential intron usage ratios |
| DSA | MntJULiP | Differential intron abundance |

Both JC and JCEC were analyzed independently to avoid mixing their quantification approaches.

### Statistically Filtered Heatmaps

Statistically filtered heatmaps visualize events selected using significance and effect-size thresholds.

| Dataset | Statistical criterion | Effect-size criterion |
|---|---|---|
| rMATS JC | q-value <= 0.05 | Absolute dPSI >= 0.05 |
| rMATS JCEC | q-value <= 0.05 | Absolute dPSI >= 0.05 |
| MntJULiP DSR | p-value <= 0.05 | Absolute dPSI >= 0.05 |
| MntJULiP DSA | p-value <= 0.05 | Fold-change threshold of 2 |

For DSR, aggregation can be used to select representative introns from groups containing multiple related events.

### MntJULiP DSR Heatmap

![MntJULiP DSR Z-score heatmap](mntjulip_DSR_heatmap_Zscore.png)

*Z-score-normalized intron-usage profiles from the MntJULiP DSR analysis. Rows represent splicing features and columns represent RNA-seq samples. Colors indicate relative differences in PSI within each feature.*

Z-score normalization centers and scales the PSI values for each feature.

This emphasizes relative differences between samples rather than absolute PSI values.

### Unsupervised Heatmaps

The unsupervised approach selects highly variable features without filtering them according to their statistical significance in the experimental comparison.

The default workflow uses the top 1,000 variable features.

This approach supports exploratory clustering and can reveal patterns that are not restricted to statistically significant events.

Separate visualizations were generated for JC, JCEC, DSR, and DSA.

### Technical Handling of Missing Values

Some MntJULiP DSR records contained missing PSI values.

These records caused errors during Jutils aggregation.

To address this issue, records without any valid PSI value were excluded from derived input copies.

The original MntJULiP output files were preserved.

Additional adjustments were necessary for PCA because some distinct intron groups produced duplicate feature labels.

These adaptations are documented as computational troubleshooting steps, not as changes to the underlying biological measurements.

## Principal Component Analysis

PCA was used to explore variation among samples based on their splicing profiles.

The analysis was performed independently for rMATS JC, rMATS JCEC, MntJULiP DSR, and MntJULiP DSA.

Each point represents one sample, and principal components summarize major directions of variation in the selected features.

### rMATS JC — PCA

![rMATS JC PCA](rmats_JC_PCA_PC1_PC2.png)

*Exploratory PCA of alternative splicing profiles based on junction-count measurements.*

### rMATS JCEC — PCA

![rMATS JCEC PCA](rmats_JCEC_PCA_PC1_PC2.png)

*Exploratory PCA based on junction and exon-count information.*

### MntJULiP DSR — PCA

![MntJULiP DSR PCA](mntjulip_DSR_PCA_PC1_PC2.png)

*Exploratory PCA of relative intron-usage profiles. A derived input file was used to handle missing PSI values and duplicated feature labels.*

### MntJULiP DSA — PCA

![MntJULiP DSA PCA](mntjulip_DSA_PCA_PC1_PC2.png)

*Exploratory PCA of intron-abundance profiles.*

### Interpretation

The PCA plots illustrate patterns of sample-level variation across the different datasets.

However, the 1-month and 4-month groups are not balanced by biological sex.

Therefore, separation between experimental conditions should not be attributed exclusively to developmental stage.

PCA is exploratory and does not independently demonstrate differential splicing or identify its biological cause.

## Cross-method Comparison — Venn Diagrams

Different splicing analysis tools use different statistical models, quantification approaches, and representations of splicing events.

Jutils was used to compare gene-level results obtained with rMATS and MntJULiP.

Two filtering strategies were explored.

### Common Filters

The same thresholds were applied to both tools:

- p-value <= 0.05.
- Absolute dPSI >= 0.05.

### Tool-specific Filters

Different thresholds were applied according to each tool:

- rMATS: q-value <= 0.05 and absolute dPSI >= 0.05.
- MntJULiP DSR: p-value <= 0.05 and absolute dPSI >= 0.05.

### rMATS JC vs. MntJULiP DSR

![rMATS JC vs MntJULiP DSR](rmats_JC_vs_mntjulip_DSR_venn.png)

*Gene-level comparison between rMATS JC and MntJULiP DSR using tool-specific thresholds.*

### rMATS JCEC vs. MntJULiP DSR

![rMATS JCEC vs MntJULiP DSR](rmats_JCEC_vs_mntjulip_DSR_venn.png)

*Gene-level comparison between rMATS JCEC and MntJULiP DSR using tool-specific thresholds.*

### Interpretation

The diagrams distinguish genes identified exclusively by each tool from those shared between methods.

Gene-level agreement does not necessarily mean agreement on the same alternative splicing event.

Different tools may identify distinct junctions or splicing changes within the same gene.

Shared genes therefore represent candidates for further investigation rather than definitive biological validation.

## Jutils Scripts and Execution Status

| Script | Function | Status |
|---|---|---|
| `30_prepare_igv_sashimi.sh` | Prepare region-specific BAMs and annotation | Executed |
| `31_jutils_convert.sh` | Convert rMATS and MntJULiP outputs | Executed |
| `32_jutils_heatmaps.sh` | Generate statistically filtered heatmaps | Executed; selected outputs reviewed |
| `33_jutils_unsupervised_heatmap.sh` | Generate heatmaps of variable features | Output figures generated |
| `34_jutils_pca.sh` | Generate PCA plots | Output figures generated for all four datasets |
| `35_jutils_venn.sh` | Compare gene sets between tools | Output figures generated |

Generated visualizations demonstrate the execution of these workflows, but do not replace full methodological review or computational reproducibility validation.

## Computational Adaptations

Several adjustments were introduced to run the workflows locally and troubleshoot errors:

- Configurable input and output paths.
- Reuse of existing reference indexes and BAM files.
- Input and metadata validation.
- Independent execution of analysis datasets.
- Separation of JC and JCEC results.
- Handling of missing PSI values.
- Resolution of duplicated feature labels for visualization.
- Preservation of original analysis files.
- Execution logs and error reporting.
- Reusable parameters for feature selection.

These modifications were intended to improve traceability and practical execution without replacing the statistical analyses performed by the original tools.

## Repository Organization

Shared accession lists and sample metadata are available in:

[metadata/](metadata/)

Analysis scripts are available in:

[../scripts/](../scripts/)

Machine-specific paths are configured in `configs/paths.sh`, which is excluded from version control.

A [configuration template](../configs/paths.example.sh) is provided for adapting the workflows to another computer.

Raw sequencing data, reference genomes, STAR indexes, BAM files, and large generated results are stored outside Git.

Selected figures and documentation are included to illustrate the analyses.

See [Environment and execution](ENVIRONMENT.md) for software dependencies and configuration details.

## Limitations

This module documents practical transcriptomics training rather than a fully validated biological study.

The main limitations include:

- Small sample sizes.
- Unbalanced biological sex across developmental stages.
- Potential differences between tool-specific statistical models.
- Missing PSI values in selected MntJULiP results.
- Modified input copies required for some visualizations.
- Incomplete environment provenance for selected analyses.
- Memory limitations preventing IRFinder reference construction.

Clustering patterns and statistical significance should be interpreted alongside the underlying experimental design and read-level evidence.

## Future Improvements

Planned improvements include:

- Further review of significant splicing events by genomic coordinates.
- Comparison of corresponding events identified by different tools.
- Additional inspection of selected genes using IGV.
- Improved documentation of software versions.
- Further validation of modified visualization workflows.
- Exploration of sex-associated variation in sample clustering.
- Completion of the IRFinder workflow when a compatible reference becomes available.

## Acknowledgements

This module is based on *Command Line Tools for Transcriptomics*, taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

The original course materials and examples were used as learning references.

The workflows were adapted and reorganized for local execution on Ubuntu/WSL2 as part of my practical bioinformatics training.

This is an independent learning repository and is not an official Johns Hopkins University or Coursera resource.

---

[Back to the main repository](../README.md)
