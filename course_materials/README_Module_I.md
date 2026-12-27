
# Module I — RNA-seq Analysis and Differential Expression

**RNA-seq | STAR | PsiCLASS | Cuffdiff2 | DESeq2 | R | Bash | Python**

Practical RNA-seq analyses and workflow adaptations developed while following *Bioinformatics Methods for Transcriptomics*, taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

**Course:** [Bioinformatics Methods for Transcriptomics](https://www.coursera.org/learn/bioinformatics-methods-for-transcriptomics)

**Status:** Main genome-wide analyses completed; corrected DESeq2 workflow pending rerun.

## About This Module

This module covers the main stages of RNA-seq analysis, from sequencing data preparation and alignment to transcript assembly, annotation, and differential expression.

I followed the course exercises and adapted the workflows for local execution on Ubuntu/WSL2. Since the original commands were designed for a computing cluster, several adjustments were necessary to accommodate the available computational resources.

I organized the analyses into numbered scripts and introduced configurable paths, input validation, intermediate-file checks, and result summaries.

The repository documents both the analyses performed and the methodological or computational limitations encountered.

## Dataset and Experimental Design

The genome-wide analysis uses publicly available mouse hippocampus RNA-seq data from [GEO accession GSE83931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83931).

- **Organism:** *Mus musculus*
- **Tissue:** Hippocampus
- **Reference genome:** GRCm39/mm39
- **Reference annotation:** GENCODE mouse release M30
- **Comparison:** 1-month-old versus 4-month-old mice
- **Biological replicates:** Three per condition

### Sample Information

| Condition | SRA accession | Biological sex |
|---|---|---|
| 1 month | SRR3734796 | Female |
| 1 month | SRR3734797 | Female |
| 1 month | SRR3734798 | Female |
| 4 months | SRR3734820 | Female |
| 4 months | SRR3734824 | Male |
| 4 months | SRR3734825 | Male |

### Experimental Design Limitations

The two groups are not balanced by biological sex.

All three 1-month samples are female, whereas the 4-month group includes one female and two male samples.

Two DESeq2 models were considered:

- **Unadjusted model:** `~ condition`
- **Sex-adjusted model:** `~ sex + condition`

The additive sex-adjusted model includes sex as a covariate but does not eliminate the limitations of the experimental design or estimate a sex-by-condition interaction.

Consequently, the comparisons are treated as exploratory and are not interpreted as causal evidence of developmental effects.

## RNA-seq Analysis Workflow

### Step 1 — Sequencing Data Retrieval

Selected SRA accessions were retrieved from the NCBI Sequence Read Archive.

The workflow uses:

- `prefetch` to download sequencing data.
- `fasterq-dump` to convert SRA files into FASTQ.
- Sample metadata to organize experimental conditions.

Download and conversion are maintained as separate steps to simplify execution and troubleshooting.

### Step 2 — Reference Genome Preparation

The reference genome was obtained from GRCm39/mm39 together with the corresponding GENCODE M30 annotation.

A STAR genome index was generated using reduced-memory settings:

```bash
--genomeSAsparseD 16
--genomeSAindexNbases 12
```

These parameters helped accommodate local memory constraints.

The index was built from the reference FASTA without incorporating a GTF annotation during index generation.

The existing index is reused for compatible downstream analyses.

### Step 3 — RNA-seq Read Alignment

RNA-seq reads were aligned to the reference genome using STAR.

The workflow produces coordinate-sorted BAM files for downstream analyses.

Alignment assessment includes:

- Input reads and read length.
- Unique mapping rate.
- Multimapping rate.
- Unmapped reads.
- Mismatch rate.
- Splice-junction information.

#### Example: STAR Alignment Statistics

The following statistics were recorded for sample **SRR3734796**.

| Alignment metric | Result |
|---|---:|
| Input reads | 11,851,553 |
| Average read length | 100 bp |
| Uniquely mapped reads | 89.79% |
| Reads mapped to multiple loci | 6.96% |
| Reads unmapped: too short | 2.15% |
| Mismatch rate per base | 0.27% |
| Splice-junction occurrences | 1,641,050 |

These values describe one sample rather than aggregate performance across all six samples.

### Step 4 — Transcript Assembly with PsiCLASS

PsiCLASS was used to assemble transcripts from RNA-seq alignments.

The workflow includes:

- Transcript reconstruction.
- Consensus transcript model generation.
- GTF preparation.
- Annotation using GENCODE.
- Transcript assembly summaries.

The resulting annotation was used in downstream differential expression analyses.

### Step 5 — Differential Expression with Cuffdiff2

Cuffdiff2 was used to investigate differential gene and transcript expression between the experimental conditions.

The analysis uses genome-wide BAM files and the PsiCLASS transcript annotation.

The workflow includes:

- Differential gene expression.
- Differential isoform expression.
- Statistical significance assessment.
- Extraction of significant results.

For the reported results, significance was defined using:

- `status == "OK"`
- `significant == "yes"`

### Step 6 — Differential Expression with DESeq2

DESeq2 was used for gene-level differential expression analysis.

The workflow involves:

1. Raw-count matrix preparation or import.
2. Sample metadata validation.
3. Construction of the DESeq2 dataset.
4. Normalization and dispersion estimation.
5. Model fitting and hypothesis testing.
6. Benjamini–Hochberg FDR correction.
7. Result filtering and visualization.

Two model configurations were evaluated.

**Unadjusted model:** `~ condition`

This model evaluates differences between age groups without including biological sex as a covariate.

**Sex-adjusted model:** `~ sex + condition`

This model includes biological sex as an additional explanatory variable.

The two models represent different statistical analyses and should not be interpreted interchangeably.

## Genome-wide Differential Expression Results

The following results originate from previously executed analyses.

| Analysis | Gene records | Significant genes |
|---|---:|---:|
| Cuffdiff2 | 14,214 | 261 |
| DESeq2 — unadjusted | 14,214 | 249 |
| DESeq2 — sex-adjusted | 14,214 | 124 |

Cuffdiff2 also reported **207 significant isoforms**.

For DESeq2, significance was defined as `padj <= 0.05`.

The previously executed unadjusted DESeq2 analysis contained:

- 1,313 genes with `pvalue <= 0.05`.
- 249 genes with `padj <= 0.05`.

### Comparison Between Methods

Significant gene sets were compared using gene identifiers.

| Comparison | Shared significant genes |
|---|---:|
| DESeq2 unadjusted vs. sex-adjusted | 85 |
| Cuffdiff2 vs. DESeq2 sex-adjusted | 76 |

These comparisons illustrate differences in the results obtained from alternative analytical methods and statistical models.

Overlap between significant gene sets is not sufficient to establish biological validity.

Similarly, the reduction in the number of significant genes after including sex in the DESeq2 model should not be interpreted as direct evidence of a biological sex effect.

## DESeq2 Workflow Status and Reproducibility

The DESeq2 scripts have been reorganized to improve consistency between the unadjusted and sex-adjusted analyses.

It is important to distinguish previously executed analyses from current script implementations.

### Previously Executed Unadjusted Analysis

The previously verified unadjusted DESeq2 analysis imported an existing raw-count matrix and fitted:

`~ condition`

It did not recount reads from BAM files.

Reported outputs remain under:

`$BASEDIR/DESeq2_genomewide/unadjusted/`

### Previously Executed Sex-adjusted Analysis

A previous DESeq2 execution fitted:

`~ sex + condition`

The statistical results from that execution were inspected and verified, but complete software environment provenance is not available.

The corresponding results remain under:

`$BASEDIR/results-proj1/DESeq2/Results/`

### Current Script Organization

**Script `13b_run_deseq2_with_sex.R`**

This script is designed to:

- Read genome-wide BAM files.
- Use the PsiCLASS annotation.
- Generate gene-level raw counts with `summarizeOverlaps()`.
- Validate sample metadata.
- Fit the sex-adjusted DESeq2 model.
- Export raw counts and statistical results.

The raw-count matrix itself is not statistically adjusted for sex. Adjustment occurs through the model design formula.

The corrected script has been prepared but not rerun.

**Script `13_run_deseq2.R`**

The current implementation fits the unadjusted model using a shared raw-count matrix expected from script 13b.

Expected input:

`$BASEDIR/DESeq2_genomewide/sex_adjusted/Results/raw_counts.1mo_4mo.A.psiclass.csv`

Because script 13b has not generated this file, script 13 has not been rerun in its current form.

### Archived Raw-count Matrix

A previously generated count matrix is available at:

[count_matrices/raw_counts.1mo_4mo.psiclass.csv](count_matrices/raw_counts.1mo_4mo.psiclass.csv)

The archived matrix uses sample identifiers ending in `.so.bam`, while the current script expects identifiers ending in `_Aligned.sortedByCoord.out.bam`.

Therefore, the archived matrix cannot be used directly without reconciling sample identifiers and confirming compatibility with the current workflow.

The current scripts should not be described as having reproduced historical DESeq2 results until the corrected workflow has been executed and verified.

## Analysis Outputs and File Locations

The genome-wide analyses use the external data directory configured through `$BASEDIR`.

| Analysis | Location | Status |
|---|---|---|
| STAR alignments | `$BASEDIR/STAR/BAM/` | Existing alignments |
| PsiCLASS annotation | `$BASEDIR/PsiCLASS/WithGeneNames/psiclass_vote.withStrand.gtf` | Used in downstream analyses |
| Cuffdiff2 | `$BASEDIR/Cuffdiff/` | Results available |
| DESeq2 unadjusted | `$BASEDIR/DESeq2_genomewide/unadjusted/` | Previously verified results |
| DESeq2 sex-adjusted | `$BASEDIR/results-proj1/DESeq2/Results/` | Previously verified results |
| Corrected DESeq2 workflow | `$BASEDIR/DESeq2_genomewide/sex_adjusted/` | Planned destination; not rerun |

The corrected script 13b creates its own output directory and checks for existing destinations.

The planned destination should not be created manually before executing that script.

## Data Validation and Quality Control

Several checks were introduced while adapting the workflow for local execution:

- Input file verification.
- Sample identifier consistency.
- BAM integrity checks.
- Inspection of BAM sorting information.
- STAR alignment statistics.
- Sample metadata validation.
- Count-matrix compatibility checks.
- Statistical result inspection.
- Output directory checks before rerunning analyses.

These checks improve traceability but do not replace a complete quality-control assessment.

Checking BAM integrity or declared sorting order does not independently establish complete alignment provenance.

## Data Visualization

### Principal Component Analysis

PCA was used to explore variation among RNA-seq samples.

This method summarizes the main sources of variability in the analyzed expression matrix.

Sample clustering may reflect experimental conditions, biological covariates, technical factors, or combinations of these.

Because biological sex is unbalanced between the age groups, PCA separation should not be attributed exclusively to developmental stage.

### Volcano Plots

Volcano plots were used to visualize differential expression results by combining:

- Log2 fold change.
- Statistical significance.
- Identification of genes meeting selected thresholds.

These plots help explore the distribution of differential expression effects and identify candidates for further investigation.

### Statistical Result Summaries

Additional scripts support filtering according to:

- Nominal p-value.
- Adjusted p-value.
- Log2 fold change.
- Gene identifiers and annotations.

## Repository Organization

This module shares scripts, reference configurations, and sample metadata with the broader transcriptomics project.

### Metadata

Shared metadata are located in [metadata/](metadata/).

The six-sample Module I accession list is:

`metadata/selected_runs.txt`

Module II uses a separate accession list containing nine samples.

### Main Analysis Scripts

| Script | Purpose |
|---|---|
| `01_extract_sra_accessions.sh` | Extract SRA identifiers from metadata |
| `02_download_sra.sh` | Download sequencing data |
| `03_convert_sra_to_fastq.sh` | Convert SRA files into FASTQ |
| `04_generate_star_index.sh` | Generate a STAR reference index |
| `05a_test_star_alignment.sh` | Test STAR alignment on one sample |
| `05b_align_all_samples_star.sh` | Batch alignment for the Module II sample set |
| `06a_run_psiclass.sh` | Perform transcript assembly |
| `06b_download_reference_annotation.sh` | Prepare reference annotation files |
| `07_annotate_transcripts.sh` | Annotate assembled transcript models |
| `08_summarize_psiclass.sh` | Summarize transcript assembly outputs |
| `08_summarize_psiclass.py` | Produce additional PsiCLASS summaries |
| `09_run_cuffdiff.sh` | Execute Cuffdiff2 |
| `10_summarize_cuffdiff.sh` | Summarize Cuffdiff2 results |
| `11_sort_bam_by_read_name.sh` | Prepare queryname-sorted BAM files |
| `12_check_sorted_bam.sh` | Check BAM integrity and declared sorting order |
| `13_run_deseq2.R` | Run unadjusted DESeq2 from the shared count matrix |
| `13b_run_deseq2_with_sex.R` | Generate the count matrix and run sex-adjusted DESeq2 |
| `14_summarize_deseq2.sh` | Summarize DESeq2 results |
| `15_add_gene_names.sh` | Add gene annotations |
| `16_filter_deseq2.sh` | Explore differential expression thresholds |

### Important Script Notes

Some scripts were developed or modified while working through different parts of the course:

- Script 02 defaults to the Module I six-sample accession list.
- Script 03 defaults to the Module II list and requires an override for Module I.
- Script 05b performs Module II batch alignment rather than reproducing the original six-sample Module I alignment workflow.
- Scripts 11 and 12 are BAM-sorting exercises currently configured for the regional project directory.
- Scripts 14–16 currently reference legacy DESeq2 results rather than corrected genome-wide output directories.

These distinctions avoid implying that every script can be executed sequentially without configuration changes.

## Regional Final Project

A separate practical project was developed as part of the same training.

The [Final Project notebook](Final_Project_Module_I/RNAseq_Module_I_Final_Project.ipynb) analyzes a course-prepared dataset covering approximately **3.4 Mb of mouse chromosome 7**.

This dataset is distinct from the genome-wide SRA analyses described above.

The regional workflow includes:

1. Input and metadata validation.
2. STAR reference indexing.
3. Read alignment.
4. Alignment inspection.
5. Transcript assembly with PsiCLASS.
6. Transcript annotation.
7. Differential expression analysis with Cuffdiff2.
8. Gene-level analysis with DESeq2.
9. Result summaries and interpretation.

### Recorded Regional Results

| Metric | Recorded result |
|---|---:|
| PsiCLASS consensus loci | 168 |
| PsiCLASS consensus transcripts | 211 |
| Loci in the DESeq2 result table | 142 |
| DESeq2 loci with unadjusted p <= 0.05 | 6 |
| DESeq2 loci with adjusted p <= 0.05 | 3 |
| Cuffdiff2 FDR-significant loci | 4 |

These values come from saved notebook outputs and have not been regenerated using the corrected single-end counting settings.

They should not be presented as newly validated results or combined with genome-wide differential expression counts.

See the [Final Project README](Final_Project_Module_I/README.md).

## Tools and Technologies

**Programming:** R, Python, Bash.

**Computational environment:** Ubuntu/WSL2, Conda, Jupyter, Git/GitHub.

**Sequencing data processing:** NCBI SRA Toolkit, STAR, SAMtools.

**Transcriptomics:** PsiCLASS, Cuffdiff2, DESeq2, Bioconductor.

**R and Bioconductor:** GenomicFeatures, GenomicAlignments, Rsamtools, SummarizedExperiment, txdbmaker, ggplot2, EnhancedVolcano.

**Analysis and visualization:** Raw-count matrices, differential expression, normalization, hypothesis testing, BH/FDR correction, PCA, volcano plots, and statistical filtering.

## Reproducibility and Limitations

This repository documents practical learning and computational workflow development.

It is not presented as a fully validated biological study.

### Reproducibility

The scripts provide a structured record of reference preparation, read processing, transcript assembly, and differential expression.

However:

- Some historical analyses lack complete software environment provenance.
- The corrected DESeq2 workflow has not been rerun.
- Some scripts depend on course utilities stored locally.
- Several scripts require machine-specific configuration.
- Different analyses use separate data directories or historical output structures.

The available documentation therefore does not establish fully reproducible end-to-end execution for every analysis.

### Experimental Limitations

The primary biological limitations are:

- Small sample size.
- Unbalanced biological sex across conditions.
- Limited ability to separate developmental differences from sex-associated variation.
- Exploratory interpretation of differential expression results.

Differences in statistical significance across methods or models are not, by themselves, evidence of biological validity.

## Future Improvements

Planned improvements include:

- Regenerating the shared raw-count matrix using corrected script 13b.
- Rerunning unadjusted and sex-adjusted DESeq2 from the shared matrix.
- Recording software versions and computational environments.
- Improving compatibility between sample identifiers and count matrices.
- Extending validation across RNA-seq samples.
- Reviewing differential expression results and their biological context.
- Improving workflow portability.

## Acknowledgements

This repository is based on *Bioinformatics Methods for Transcriptomics*, taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

The original course materials and examples were used as learning references. Scripts and workflows were adapted for local execution and reorganized as part of my practical training.

This is an independent learning repository and is not an official Johns Hopkins University or Coursera resource.

---

[Back to the main repository](../README.md)
