# Module I — Regional chromosome 7 Final Project

*Course: Bioinformatics Methods for Transcriptomics (Johns Hopkins University, Coursera)*  
*Dataset: course-prepared mouse hippocampus RNA-seq*

This note describes the regional Final Project, which analyzes approximately 3.4 Mb of mouse chromosome 7. It is separate from the six whole-genome SRA runs used in the main Module I analyses.

## Step-by-step workflow

The [Final Project notebook](../Final_Project/RNAseq_Module_I_Final_Project.ipynb) contains the analysis:

1. Validate the six FASTQ inputs, metadata, reference FASTA, and regional GTF.
2. Build a regional STAR index and align the reads.
3. Inspect the alignment outputs and BAM integrity.
4. Assemble transcripts with PsiCLASS and annotate the resulting GTF.
5. Run Cuffdiff2 for gene- and transcript-level comparisons.
6. Count reads at the gene level and run DESeq2.
7. Review the saved summaries and answer the project questions.

The notebook can be opened from this project directory or the repository root. Analysis outputs are placed under `results-proj1/`; the `results` subdirectory contains the generated workflow results.

## Inputs and experimental design

The project uses six course-prepared samples: three 1-month and three 4-month mouse samples. The reference covers a region of chromosome 7 using GRCm39 and the corresponding GENCODE M30 annotation.

The six FASTQ files contain one read per record. The notebook therefore supplies one FASTQ per sample to STAR and uses `singleEnd = TRUE` and `fragments = FALSE` for gene-level counting. If replacing the supplied inputs, verify the read layout and keep STAR and counting settings consistent.

The course-prepared regional inputs are distinct from the original study's SRA runs and should not be replaced by the genome-wide data without changing the analysis design.

## Recorded results

The following values are saved in the notebook and have not been regenerated using the corrected single-end counting settings:

| Metric | Recorded result |
|---|---:|
| PsiCLASS consensus loci | 168 |
| PsiCLASS consensus transcripts | 211 |
| Loci in the DESeq2 result table | 142 |
| DESeq2 loci with unadjusted `p <= 0.05` | 6 |
| DESeq2 loci with adjusted `p <= 0.05` | 3 |
| Cuffdiff2 FDR-significant loci | 4 |

These are regional results and must not be combined with the 14,214-gene genome-wide analyses. PsiCLASS loci and distinct reference gene names are also different quantities.

## Reproducibility and rerun precautions

The current notebook uses single-end counting settings, but its saved DESeq2 table predates the corrected count run. Regenerate the count matrix and DESeq2 results before interpreting those saved DESeq2 values as current.

The notebook reuses existing output files. If inputs or parameters change, select a fresh output directory or deliberately regenerate the affected steps. Check that the selected output directory does not contain files from a previous configuration.

Dependencies and local executable paths are described in [Environment and execution](../../ENVIRONMENT.md). The reference FASTA, GTF, FASTQs, notebook, and project metadata are retained with the project; generated indexes, BAMs, and analysis results are excluded from Git.
