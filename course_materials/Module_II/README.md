# Module II — Alternative Splicing Analysis

**RNA-seq | Alternative Splicing | rMATS | MntJULiP | IRFinder | IGV | Jutils**

Practical alternative splicing analyses and workflow adaptations developed while following *Command Line Tools for Transcriptomics*, taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

**Status:** rMATS, MntJULiP, IGV, and Jutils workflows executed. Read-length and sequencing-layout validation completed for the six samples used in the primary comparison. IRFinder remains pending.

## 1. Overview

This module explores alternative splicing patterns from short-read RNA-seq data using complementary computational approaches.

The workflow covers three main levels of transcriptomic analysis:

- **Isoform level:** Differential abundance of complete transcripts.
- **Event level:** Differential inclusion of specific alternative splicing events.
- **Intron level:** Differential usage and abundance of splice junctions and excised introns.

An additional workflow addresses intron retention.

The module also introduces methods for visualizing and comparing alternative splicing results using IGV and Jutils.

I adapted the original course commands for local execution on Ubuntu/WSL2, organized the analyses into reusable scripts, and introduced validation checks, error handling, and execution logging.

The repository documents both successful analyses and the technical challenges encountered during the learning process.

## 2. Dataset and Experimental Design

The analyses use publicly available mouse hippocampus RNA-seq data from [GEO accession GSE83931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83931).

- **Organism:** *Mus musculus*
- **Tissue:** Hippocampus
- **Reference genome:** GRCm39/mm39
- **Reference annotation:** GENCODE mouse release M30
- **Developmental stages:** 1, 2, and 4 months

### Sample Information

| Group | SRA accession | Biological sex |
|---|---|---|
| 1 month | SRR3734796 | Female |
| 1 month | SRR3734797 | Female |
| 1 month | SRR3734798 | Female |
| 2 months | SRR3734806 | Female |
| 2 months | SRR3734807 | — |
| 2 months | SRR3734813 | Female |
| 4 months | SRR3734820 | Female |
| 4 months | SRR3734824 | Male |
| 4 months | SRR3734825 | Male |

The main pairwise comparison uses the six samples from the 1-month and 4-month groups.

The MntJULiP multiway analysis includes all nine samples. Biological sex remains to be confirmed for SRR3734807 against the original sample metadata.

### Experimental Design Limitations

The primary comparison is not balanced by biological sex.

All three 1-month samples are female, whereas the 4-month group contains one female and two male samples.

This imbalance complicates the interpretation of differences between developmental stages.

Although a covariate-adjusted MntJULiP analysis was performed, including sex as a covariate does not fully resolve the limitations of the experimental design.

Consequently, the results are interpreted as exploratory rather than causal evidence of age-associated changes in alternative splicing.

## 3. Workflow Overview

The module includes:

1. RNA-seq data preparation and STAR alignment.
2. BAM integrity and read-characteristic validation.
3. Isoform-level analysis with Cuffdiff2.
4. Event-level alternative splicing analysis with rMATS.
5. Intron-level differential splicing analysis with MntJULiP.
6. Intron-retention workflow preparation with IRFinder.
7. Splice-junction visualization with IGV.
8. Result conversion and visualization with Jutils.
9. Cross-method comparison using Venn diagrams.

Completed analyses, validation checks, and pending steps are documented separately below.

## 4. RNA-seq Data Preparation and Validation

The Module II STAR workflow covers nine RNA-seq samples across three developmental stages.

The existing STAR genome index was reused to avoid unnecessary computational processing.

Preparation includes:

- FASTQ processing.
- STAR alignment.
- Coordinate-sorted BAM generation.
- BAM integrity checks.
- Read-length validation.
- Sequencing-layout verification.
- Sample metadata organization.

### 4.1. Read Alignment Validation

The six BAM files used in the rMATS pairwise comparison were examined using SAMtools and AWK.

The validation assessed:

- Basic BAM structural integrity.
- Read-length distribution.
- Single-end or paired-end alignment flags.
- Consistency of read characteristics across samples.

The analysis examined all primary mapped alignments in each BAM file.

Unmapped, secondary, and supplementary alignments were excluded.

### Validation Results

| Sample | Primary mapped alignments | Read length | Layout | BAM integrity |
|---|---:|---|---|---|
| SRR3734796 | 11,467,042 | 100 nt | Single-end | Passed |
| SRR3734797 | 13,020,598 | 100 nt | Single-end | Passed |
| SRR3734798 | 12,158,904 | 100 nt | Single-end | Passed |
| SRR3734820 | 12,535,845 | 100 nt | Single-end | Passed |
| SRR3734824 | 12,538,149 | 100 nt | Single-end | Passed |
| SRR3734825 | 15,101,891 | 100 nt | Single-end | Passed |
| **Total** | **76,822,429** | **100 nt** | **Single-end** | **Passed** |

All inspected sequences were exactly 100 nucleotides long.

Their SAM flags were consistent with single-end sequencing.

These observations support the compatibility of the rMATS settings:

```bash
-t single
--readLength 100
```

The `samtools quickcheck` assessment supports basic BAM structural integrity but does not constitute exhaustive alignment validation.

The observed read-length distribution describes primary mapped alignments rather than all reads in the original FASTQ files.

Additional quality-control procedures, including sequencing quality and strandedness assessment, would be required for a comprehensive RNA-seq quality evaluation.

### 4.2. Read Validation Script

The validation is implemented in:

[`17a_check_read_lengths.sh`](../../scripts/short_reads/alignment/17a_check_read_lengths.sh)

The script supports multiple inspection modes:

| Mode | Scope |
|---|---|
| `one_sample` | First N alignments from one sample |
| `six_samples` | First N alignments from six samples |
| `full_file` | All primary mapped alignments from one sample |
| `all_samples_full` | All primary mapped alignments from six samples |

The complete six-sample validation used `all_samples_full`.

The validation was performed on existing BAMs without modifying their contents.

## 5. Isoform-level Analysis — Cuffdiff2

Cuffdiff2 is introduced as a method for investigating differential transcript expression at the isoform level.

This approach evaluates changes in transcript abundance and complements event-level and intron-level analyses.

The main practical Cuffdiff2 differential expression results are documented in the [Module I README](../Module_I/README.md).

In Module II, isoform-level analysis provides the conceptual foundation for understanding how alternative transcript expression differs from local splicing-event detection.

## 6. Event-level Analysis — rMATS

rMATS identifies differential alternative splicing events between experimental conditions.

### 6.1. Alternative Splicing Event Types

| Abbreviation | Event |
|---|---|
| SE | Skipped exon |
| A5SS | Alternative 5′ splice site |
| A3SS | Alternative 3′ splice site |
| MXE | Mutually exclusive exons |
| RI | Retained intron |

### 6.2. Quantification Approaches

rMATS provides two main counting approaches.

**JC — Junction Counts**

Uses reads supporting splice junctions to estimate event inclusion.

**JCEC — Junction Counts and Exon Counts**

Combines junction counts with exon-body read counts where applicable.

JC and JCEC may produce different inclusion estimates and statistical results.

Both were retained as independent datasets for downstream visualization and comparison.

### 6.3. Main Output Variables

| Variable | Description |
|---|---|
| `PValue` | Nominal statistical significance |
| `FDR` | Multiple-testing-adjusted significance |
| `IncLevel1` | Inclusion estimates for group 1 |
| `IncLevel2` | Inclusion estimates for group 2 |
| `IncLevelDifference` | Mean inclusion in group 1 minus mean inclusion in group 2 |

Positive `IncLevelDifference` values indicate greater inclusion in the first group, corresponding to the 1-month condition in the primary comparison.

### 6.4. Statistical Criteria

Differential splicing events were selected using:

- `FDR < 0.05`
- `abs(IncLevelDifference) >= 0.05`

These criteria combine multiple-testing-adjusted statistical significance with a minimum inclusion-level difference.

### 6.5. rMATS Results

The original rMATS output files were examined for all five alternative splicing event types.

| Event type | JC total | JC significant | JCEC total | JCEC significant |
|---|---:|---:|---:|---:|
| SE | 20,588 | 111 | 21,218 | 132 |
| A3SS | 11,984 | 32 | 12,013 | 31 |
| A5SS | 8,677 | 28 | 8,718 | 33 |
| MXE | 1,941 | 31 | 2,006 | 35 |
| RI | 6,319 | 40 | 6,374 | 44 |
| **Total** | **49,509** | **242** | **50,329** | **275** |

The totals represent event records rather than distinct genes.

Individual genes may contain multiple alternative splicing events.

The number of significant events differs between JC and JCEC, illustrating the influence of read-counting approaches on statistical results.

A higher number of detected events does not necessarily indicate that one approach is more accurate.

### 6.6. Skipped Exon Results

Among the 111 significant JC skipped-exon events:

- 56 showed greater inclusion in the 1-month group.
- 55 showed greater inclusion in the 4-month group.

JCEC identified 132 significant skipped-exon events using the same statistical criteria.

### 6.7. Execution Validation

The rMATS execution log was inspected for potential read-processing problems.

The log reported:

- `NOT_EXPECTED_READ_LENGTH: 0`
- `NOT_PAIRED: 0`

Together with the independent BAM validation, these observations support the compatibility of the configured read length and single-end layout with the input alignments.

They do not independently validate every aspect of the statistical model or the biological interpretation.

### 6.8. rMATS Scripts

| Script | Purpose |
|---|---|
| [`17_extract_gsn_alignments.sh`](../../scripts/short_reads/alignment/17_extract_gsn_alignments.sh) | Prepare selected genomic alignments |
| [`17a_check_read_lengths.sh`](../../scripts/short_reads/alignment/17a_check_read_lengths.sh) | Inspect read lengths and sequencing layout |
| [`18_run_rmats.sh`](../../scripts/short_reads/alternative_splicing/rmats/18_run_rmats.sh) | Execute rMATS |
| [`19_summarize_rmats.sh`](../../scripts/short_reads/alternative_splicing/rmats/19_summarize_rmats.sh) | Summarize and filter rMATS results |

## 7. Intron-level Analysis — MntJULiP

MntJULiP investigates differential splicing using splice-junction information extracted from RNA-seq alignments.

The workflow includes pairwise, covariate-adjusted, and multi-condition analyses.

### 7.1. Differential Splicing Ratio — DSR

DSR investigates differences in the relative usage of introns within an intron group.

This approach is useful for detecting changes in splice-junction utilization rather than focusing exclusively on overall junction abundance.

### 7.2. Differential Splicing Abundance — DSA

DSA investigates differences in intron or splice-junction abundance between conditions.

DSR and DSA provide complementary information and should not be interpreted as equivalent statistical measurements.

### 7.3. Analysis Configurations

| Analysis | Conditions | Covariates |
|---|---|---|
| Pairwise | 1 month vs. 4 months | None |
| Covariate-adjusted | 1 month vs. 4 months | Biological sex |
| Multiway | 1, 2, and 4 months | As configured in the analysis |

### 7.4. Execution Validation

The execution logs were inspected for the three MntJULiP analyses.

| Analysis | Samples processed | Candidate introns processed |
|---|---:|---:|
| Pairwise | 6 | 330,835 |
| Covariate-adjusted | 6 | 330,835 |
| Multiway | 9 | 402,470 |

The multiway execution log explicitly confirms that nine samples were processed.

This supports the inclusion of all intended samples in the multi-condition analysis.

### 7.5. Differential Splicing Ratio Results

The MntJULiP `diff_spliced_groups.txt` files were examined using nominal and FDR-adjusted statistical thresholds.

| Analysis | Groups tested | p-value < 0.05 | q-value < 0.05 |
|---|---:|---:|---:|
| Pairwise | 9,741 | 313 | 0 |
| Covariate-adjusted | 10,555 | 137 | 0 |
| Multiway | 9,591 | 144 | 0 |

No tested intron group reached FDR-adjusted significance at 0.05 in these analyses.

The nominally significant groups may still be explored for hypothesis generation, but they should not be described as FDR-significant findings.

### 7.6. Intron-level Records

The corresponding `diff_spliced_introns.txt` files contained:

| Analysis | Intron records |
|---|---:|
| Pairwise | 20,451 |
| Covariate-adjusted | 22,219 |
| Multiway | 20,111 |

Intron records and tested intron groups represent different units of analysis.

Multiple intron records may belong to the same group.

Consequently, group-level statistical significance should not be interpreted as independent evidence for every intron within that group.

### 7.7. Interpretation of Covariate Adjustment

Including biological sex changed the statistical results and the number of intron groups tested.

However, differences in the number of nominally significant groups cannot be interpreted as direct evidence of a biological sex effect.

The small sample size and unbalanced experimental design remain important limitations.

### 7.8. DSA Results

DSA outputs were generated and converted into standardized Jutils files for visualization.

However, a complete independent summary of the original DSA statistical tests has not yet been incorporated into this documentation.

The DSR group-level results reported above should not be interpreted as DSA statistics.

### 7.9. MntJULiP Scripts

| Script | Purpose |
|---|---|
| [`20_prepare_mntjulip_splice.sh`](../../scripts/short_reads/alternative_splicing/mntjulip/20_prepare_mntjulip_splice.sh) | Extract splice-junction information |
| [`21_run_mntjulip.sh`](../../scripts/short_reads/alternative_splicing/mntjulip/21_run_mntjulip.sh) | Run pairwise differential splicing |
| [`22_summarize_mntjulip.py`](../../scripts/short_reads/alternative_splicing/mntjulip/22_summarize_mntjulip.py) | Summarize analysis results |
| [`23_mntjulip-filter.sh`](../../scripts/short_reads/alternative_splicing/mntjulip/23_mntjulip-filter.sh) | Filter differential splicing results |
| [`24_run_mntjulip_with_covariates.sh`](../../scripts/short_reads/alternative_splicing/mntjulip/24_run_mntjulip_with_covariates.sh) | Run covariate-adjusted analysis |
| [`25_run_multi-mntjulip.sh`](../../scripts/short_reads/alternative_splicing/mntjulip/25_run_multi-mntjulip.sh) | Run multi-condition analysis |

## 8. Intron Retention — IRFinder

IRFinder was introduced to investigate intron retention using RNA-seq data.

The planned workflow includes:

1. Reference construction.
2. Quantification from existing BAM files.
3. Differential intron-retention analysis.
4. DeltaIR and volcano plot visualization.

### Current Status

Reference construction could not be completed because the available local memory was insufficient.

Existing BAM alignments and the STAR index were preserved.

| Script | Purpose | Status |
|---|---|---|
| [`26_build_irfinder_reference.sh`](../../scripts/short_reads/alternative_splicing/irfinder/26_build_irfinder_reference.sh) | Build IRFinder reference | Blocked by memory limitations |
| [`27_run_irfinder_quantification.sh`](../../scripts/short_reads/alternative_splicing/irfinder/27_run_irfinder_quantification.sh) | Quantify intron retention | Pending |
| [`28_irfinder_diff.R`](../../scripts/short_reads/alternative_splicing/irfinder/28_irfinder_diff.R) | Differential intron-retention analysis | Prepared, not tested |
| [`29_irfinder_visualization.R`](../../scripts/short_reads/alternative_splicing/irfinder/29_irfinder_visualization.R) | Generate deltaIR and volcano plots | Prepared, not tested |

No IRFinder quantification or differential intron-retention results are reported in this repository.

## 9. Splice Junction Visualization — IGV

Integrative Genomics Viewer (IGV) was used to inspect RNA-seq alignments and visualize splice-junction patterns.

The workflow includes:

- Extraction of region-specific BAM files.
- BAM indexing.
- Extraction of gene-specific GENCODE annotation.
- Optional inclusion of PsiCLASS annotation.
- Manual inspection of splice-junction support.

### Example: Mbp Gene

**Gene:** *Mbp*  
**Chromosome:** chr18  
**Reference genome:** GRCm39  
**Region:** chr18:82493271-82603762

The sashimi plot illustrates alignment coverage and splice-junction usage across samples in the initial pairwise comparison.

Arcs represent splice junctions, while associated counts indicate supporting reads.

This visualization helps inspect alternative splicing patterns but does not independently establish statistical significance.

## 10. Alternative Splicing Visualization — Jutils

Jutils provides a standardized framework for visualizing alternative splicing results produced by different computational tools.

### 10.1. Result Conversion

Results from rMATS and MntJULiP were converted into standardized TSV files.

| Dataset | Tool | Information |
|---|---|---|
| JC | rMATS | Junction-based event inclusion |
| JCEC | rMATS | Junction- and exon-based event inclusion |
| DSR | MntJULiP | Relative intron usage |
| DSA | MntJULiP | Intron or splice-junction abundance |

JC and JCEC were analyzed separately to preserve their different quantification approaches.

### 10.2. Statistically Filtered Heatmaps

Heatmaps were generated using statistical and effect-size thresholds.

| Dataset | Statistical criterion | Effect-size criterion |
|---|---|---|
| rMATS JC | q-value <= 0.05 | Absolute dPSI >= 0.05 |
| rMATS JCEC | q-value <= 0.05 | Absolute dPSI >= 0.05 |
| MntJULiP DSR | p-value <= 0.05 | Absolute dPSI >= 0.05 |
| MntJULiP DSA | p-value <= 0.05 | Fold-change threshold of 2 |

These filters were based on the course demonstration.

The DSR heatmaps use nominal statistical thresholds because the examined DSR analysis did not identify FDR-significant groups.

### MntJULiP DSR Heatmap

*Z-score-normalized PSI profiles from MntJULiP DSR. Rows represent splicing features and columns represent RNA-seq samples. Colors indicate relative differences in PSI within each feature.*

Z-score normalization emphasizes relative patterns between samples rather than the absolute magnitude of PSI.

### 10.3. Unsupervised Heatmaps

The unsupervised approach selects highly variable features without using statistical significance from the experimental comparison as the selection criterion.

The workflow supports selection of the top variable features, with 1,000 features used as the default configuration.

Unsupervised heatmap outputs were generated for JC, JCEC, DSR, and DSA.

These visualizations support exploratory clustering but should not be interpreted as evidence that the selected events are differentially spliced.

### 10.4. Technical Handling of Missing Values

Some MntJULiP DSR records contained missing PSI values.

These records caused errors during Jutils aggregation.

To address this issue, derived input files were created in which records without any valid PSI value were excluded.

The original MntJULiP results were preserved.

Additional changes were necessary for PCA because distinct intron groups could produce duplicate feature labels.

The modified files were used for visualization only and did not replace the original statistical analysis outputs.

## 11. Principal Component Analysis

PCA was used to explore sample-level variation in the alternative splicing datasets.

Separate analyses were performed for:

- rMATS JC.
- rMATS JCEC.
- MntJULiP DSR.
- MntJULiP DSA.

Each point represents a sample, and the principal components summarize major directions of variation among the selected features.

### rMATS JC — PCA

*Exploratory PCA of alternative splicing profiles using junction-count information.*

### rMATS JCEC — PCA

*Exploratory PCA using junction and exon-count information.*

### MntJULiP DSR — PCA

*Exploratory PCA of relative intron-usage profiles. A derived input file was used to handle missing PSI values and duplicate feature labels.*

### MntJULiP DSA — PCA

*Exploratory PCA of intron-abundance profiles.*

### Interpretation

The PCA plots allow exploratory comparison of sample similarities across the different datasets.

However, the primary experimental groups are not balanced by biological sex.

Therefore, separation between samples should not be attributed exclusively to developmental stage.

PCA is exploratory and does not independently demonstrate differential splicing or identify the biological factors responsible for observed patterns.

## 12. Cross-method Comparison — Venn Diagrams

Different splicing analysis tools use different quantification strategies, statistical models, and representations of alternative splicing events.

Jutils was used to compare gene sets identified by rMATS and MntJULiP DSR.

Two filtering strategies were considered.

### Common Filters

Both tools were evaluated using:

- p-value <= 0.05.
- Absolute dPSI >= 0.05.

### Tool-specific Filters

The filtering criteria were adapted to each tool:

- **rMATS:** q-value <= 0.05 and absolute dPSI >= 0.05.
- **MntJULiP DSR:** nominal p-value <= 0.05 and absolute dPSI >= 0.05.

### rMATS JC vs. MntJULiP DSR

*Gene-level comparison between rMATS JC and MntJULiP DSR using tool-specific statistical thresholds.*

### rMATS JCEC vs. MntJULiP DSR

*Gene-level comparison between rMATS JCEC and MntJULiP DSR using tool-specific statistical thresholds.*

### Interpretation

The Venn diagrams identify genes reported exclusively by each tool and genes shared between methods.

Gene-level overlap does not necessarily indicate agreement on the same alternative splicing event.

Different tools may identify distinct junctions or splicing changes within the same gene.

Furthermore, because the MntJULiP DSR gene set was selected using nominal significance, overlap should be interpreted as exploratory rather than independent statistical confirmation.

## 13. Jutils Scripts and Execution Status

| Script | Function | Status |
|---|---|---|
| [`30_prepare_igv_sashimi.sh`](../../scripts/short_reads/visualization/30_prepare_igv_sashimi.sh) | Prepare region-specific BAMs and annotation | Executed |
| [`31_jutils_convert.sh`](../../scripts/short_reads/visualization/31_jutils_convert.sh) | Convert rMATS and MntJULiP outputs | Executed |
| [`32_jutils_heatmaps.sh`](../../scripts/short_reads/visualization/32_jutils_heatmaps.sh) | Generate statistically filtered heatmaps | Outputs generated |
| [`33_jutils_unsupervised_heatmap.sh`](../../scripts/short_reads/visualization/33_jutils_unsupervised_heatmap.sh) | Generate variable-feature heatmaps | Outputs generated |
| [`34_jutils_pca.sh`](../../scripts/short_reads/visualization/34_jutils_pca.sh) | Generate PCA plots | Outputs generated for all four datasets |
| [`35_jutils_venn.sh`](../../scripts/short_reads/visualization/35_jutils_venn.sh) | Compare gene sets between tools | Outputs generated |

The generated figures document execution of the visualization workflows, but they do not substitute for full methodological validation.

## 14. Computational Adaptations

Several modifications were introduced while adapting the workflows for local execution:

- Configurable input and output paths.
- Reuse of existing genome indexes and BAM files.
- Input and sample metadata validation.
- Read-length and sequencing-layout checks.
- Independent execution of selected analysis datasets.
- Separation of JC and JCEC results.
- Handling of missing PSI values.
- Resolution of duplicate feature labels for visualization.
- Preservation of original analysis outputs.
- Execution logs and error handling.
- Reusable parameters for feature selection.

These modifications were intended to improve traceability and practical execution without changing the underlying statistical models of the original tools.

## 15. Repository Organization

Shared accession lists and sample metadata are available in:

[metadata/](../metadata/)

Analysis scripts are available in:

[../../scripts/](../../scripts/)

Machine-specific paths are configured in `configs/paths.sh`, which is excluded from version control.

A [configuration template](../../configs/paths.example.sh) is provided for adapting the workflows to another computer.

Raw sequencing data, reference genomes, STAR indexes, BAM files, and most generated outputs are stored outside Git.

Selected figures and documentation are retained to illustrate the analyses.

See [Environment and execution](../ENVIRONMENT.md) for software dependencies and configuration details.

## 16. Limitations

This module documents practical transcriptomics training rather than a fully validated biological study.

The main limitations include:

- Small sample sizes.
- Unbalanced biological sex across developmental stages.
- Incomplete assessment of some sequencing quality characteristics.
- Differences between event-level and intron-level statistical methods.
- Different significance criteria across tools.
- Missing PSI values in selected MntJULiP outputs.
- Modified input copies required for some visualizations.
- Incomplete software environment provenance for selected analyses.
- Memory limitations preventing IRFinder reference construction.

Although read-length and sequencing-layout checks were completed for the six primary BAM files, these checks do not replace comprehensive RNA-seq quality control.

Sample clustering, nominal statistical significance, and cross-method overlap should be interpreted alongside the experimental design and read-level evidence.

## 17. Future Improvements

Planned improvements include:

- Reviewing selected significant events by gene identifiers and genomic coordinates.
- Comparing corresponding splicing events identified by different tools.
- Performing additional IGV inspection of candidate genes.
- Documenting the original MntJULiP DSA statistical results.
- Recording exact software versions and computational environments.
- Exploring the influence of biological sex on sample clustering.
- Improving workflow portability and execution documentation.
- Completing IRFinder analysis when a compatible reference becomes available.

## 18. Acknowledgements

This module is based on *Command Line Tools for Transcriptomics*, taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

The original course materials and examples were used as learning references.

The workflows were adapted and reorganized for local execution on Ubuntu/WSL2 as part of my practical bioinformatics training.

This is an independent learning repository and is not an official Johns Hopkins University or Coursera resource.

---

[Back to the main repository](../../README.md)