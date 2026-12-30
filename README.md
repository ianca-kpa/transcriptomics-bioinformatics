
# Transcriptomics & Bioinformatics

**RNA-seq | Differential Expression | Alternative Splicing | R | Python | Bash**

This repository is my practical learning portfolio in transcriptomics and bioinformatics. It brings together RNA-seq analysis workflows, computational exercises, workflow adaptations, exploratory results, and methodological documentation.

The project was developed while following transcriptomics training taught by Dr. Liliana Florea at Johns Hopkins University through Coursera.

**Portfolio status:** Main course analyses completed; selected workflow improvements and validation steps remain in progress.

## About the Project

My goal with this project is to strengthen my practical skills in RNA-seq analysis, differential expression, alternative splicing, and scientific data visualization.

The original course workflows were designed for a computing cluster. I adapted them for local execution on Ubuntu/WSL2, working with limited computational resources.

During this process, I organized commands into numbered scripts and introduced:

- Configurable data and software paths.
- Input file and sample metadata validation.
- BAM integrity and alignment checks.
- Memory-efficient reference indexing.
- Automated result summaries and filtering.
- Execution logs and error handling.
- Reusable scripts for downstream analyses and visualization.

Beyond following the exercises, the project gave me opportunities to troubleshoot computational workflows, compare analytical approaches, and document methodological limitations.

## Modules

| Module | Topics | Status |
|---|---|---|
| [Module I](course_materials/Module_I/README.md) | RNA-seq processing, transcript assembly, and differential expression | Main analyses completed; corrected DESeq2 workflow pending rerun |
| [Module II](course_materials/Module_II/README.md) | Alternative splicing, intron usage, and visualization | rMATS, MntJULiP, IGV, and Jutils analyses performed; IRFinder pending |

## Dataset and Experimental Design

The genome-wide analyses use publicly available mouse hippocampus RNA-seq data from [GEO accession GSE83931](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83931).

- **Organism:** *Mus musculus*
- **Tissue:** Hippocampus
- **Reference genome:** GRCm39/mm39
- **Reference annotation:** GENCODE mouse release M30
- **Developmental stages:** 1, 2, and 4 months

The main pairwise comparison involves three 1-month and three 4-month samples. Module II additionally includes three samples from the 2-month group.

**Experimental limitation:** All three 1-month samples are female, while the 4-month group contains one female and two male samples. This imbalance limits the interpretation of differences associated with developmental stage.

The results are therefore presented as exploratory analyses rather than causal evidence of age-related effects.

## Module I — RNA-seq and Differential Expression

The first module covers the main stages of a genome-wide RNA-seq workflow:

- SRA data retrieval and FASTQ preparation.
- Reference genome indexing with STAR.
- RNA-seq read alignment and alignment inspection.
- Transcript assembly with PsiCLASS.
- Transcript annotation using GENCODE.
- Differential expression analysis with Cuffdiff2 and DESeq2.
- Statistical analysis and false discovery rate correction.
- PCA, volcano plots, and result summaries.

### Recorded Genome-wide Results

| Analysis | Gene records | Significant genes |
|---|---:|---:|
| Cuffdiff2 | 14,214 | 261 |
| DESeq2 — unadjusted model | 14,214 | 249 |
| DESeq2 — sex-adjusted model | 14,214 | 124 |

Cuffdiff2 also reported 207 significant isoforms.

The DESeq2 analyses used two model configurations:

- `~ condition`
- `~ sex + condition`

These results originate from previously executed analyses.

The DESeq2 scripts have since been reorganized to improve count-matrix consistency, but the corrected workflow has not yet been rerun.

For details on methods, results, and reproducibility limitations, see the [Module I README](course_materials/Module_I/README.md).

### Regional Final Project

A separate [Jupyter notebook](course_materials/Module_I/Final_Project/RNAseq_Module_I_Final_Project.ipynb) documents a regional RNA-seq analysis covering approximately 3.4 Mb of mouse chromosome 7.

The notebook includes:

- Reference genome preparation.
- STAR read alignment.
- Transcript assembly and annotation.
- Differential expression analysis.
- Statistical result summaries.

This regional teaching dataset is distinct from the genome-wide analyses.

Its saved differential expression results have not been regenerated using the corrected single-end counting settings.

See the [Final Project README](course_materials/Module_I/Final_Project/README.md).

## Module II — Alternative Splicing

The second module extends the workflow to alternative splicing analysis at different computational levels.

| Tool | Analysis level | Main purpose |
|---|---|---|
| Cuffdiff2 | Isoform | Differential transcript expression |
| rMATS | Event | Differential alternative splicing |
| MntJULiP | Intron | Differential intron usage and abundance |
| IRFinder | Intron retention | Retained-intron quantification and differential analysis |
| IGV | Visualization | Inspection of alignments and splice junctions |
| Jutils | Visualization | Heatmaps, PCA, sashimi plots, and cross-method comparisons |

### rMATS

rMATS was used to investigate event-level alternative splicing between the 1-month and 4-month groups.

The initial junction-count skipped-exon analysis identified:

| Metric | Result |
|---|---:|
| Total skipped-exon events | 20,588 |
| Significant events | 111 |
| Higher exon inclusion at 1 month | 56 |
| Higher exon inclusion at 4 months | 55 |

Significance criteria:

- FDR < 0.05
- Absolute inclusion-level difference >= 0.05

These values represent splicing events rather than distinct genes.

Both junction-count (JC) and junction-plus-exon-count (JCEC) results were subsequently converted for downstream visualization.

### MntJULiP

MntJULiP was used to explore intron-level splicing patterns.

The workflow includes:

- Splice-junction extraction.
- Pairwise differential splicing analysis.
- Covariate-adjusted analysis.
- Multi-condition analysis.
- Differential splicing ratio (DSR).
- Differential splicing abundance (DSA).

DSR and DSA provide complementary information about intron usage and abundance.

### Jutils

Results from rMATS and MntJULiP were converted into standardized Jutils TSV files.

The visualization workflow includes:

- Statistically filtered heatmaps.
- Unsupervised heatmaps.
- Principal component analysis.
- Independent visualization of JC and JCEC results.
- DSR and DSA visualization.
- Gene-level comparisons using Venn diagrams.

Several adaptations were introduced to handle missing values, duplicated feature labels, independent dataset execution, and result logging.

These visualizations are exploratory and do not independently establish biological significance.

### IRFinder

An additional workflow was prepared for intron-retention analysis using IRFinder.

However, reference construction could not be completed because the local computational environment does not provide sufficient memory.

The IRFinder scripts are retained for documentation and future execution, but no IRFinder quantification or differential intron-retention results are reported.

Further details are available in the [Module II README](course_materials/Module_II/README.md).

## Selected Visualizations

The following figures illustrate some of the analyses performed during Module II.

### Splice Junction Visualization — IGV

![IGV sashimi plot of the Mbp gene](course_materials/Module_II/figures/igv_Mbp_sashimi.jpg)

*IGV sashimi plot of the Mbp region across six mouse hippocampus RNA-seq samples. It illustrates alignment coverage and splice-junction support but does not independently establish differential splicing.*

### Principal Component Analysis — MntJULiP DSR

![MntJULiP DSR PCA](course_materials/Module_II/figures/mntjulip_DSR_PCA_PC1_PC2.png)

*Exploratory PCA of intron-usage profiles derived from MntJULiP DSR results. The experimental groups are unbalanced by biological sex, limiting interpretation of sample separation as an age-associated effect.*

### Cross-method Comparison — rMATS and MntJULiP

![rMATS JCEC versus MntJULiP DSR](course_materials/Module_II/figures/rmats_JCEC_vs_mntjulip_DSR_venn.png)

*Gene-level overlap between rMATS JCEC and MntJULiP DSR using tool-specific statistical thresholds. Shared genes do not necessarily represent identical alternative splicing events.*

More figures and methodological details are available in the [Module II documentation](course_materials/Module_II/README.md).

## Repository Structure

```text
transcriptomics-bioinformatics/
├── configs/
│   └── paths.example.sh
├── scripts/
│   ├── path_config.py
│   ├── shared/
│   │   ├── 01_extract_sra_accessions.sh
│   │   ├── 02_download_sra.sh
│   │   ├── 03_convert_sra_to_fastq.sh
│   │   └── 06b_download_reference_annotation.sh
│   └── short_reads/
│       ├── alignment/
│       ├── alternative_splicing/
│       │   ├── irfinder/
│       │   ├── mntjulip/
│       │   └── rmats/
│       ├── differential_expression/
│       ├── transcript_assembly/
│       └── visualization/
├── course_materials/
│   ├── metadata/
│   ├── Module_I/
│   │   ├── count_matrices/
│   │   ├── Final_Project/
│   │   ├── Notes/
│   │   └── README.md
│   ├── Module_II/
│   │   ├── figures/
│   │   ├── Final_Project/
│   │   ├── Notes/
│   │   └── README.md
│   ├── ENVIRONMENT.md
├── .gitignore
└── README.md
```

## Configuration and Data Storage

The analysis scripts use machine-specific paths defined in `configs/paths.sh`, which is excluded from version control.

A configuration example is provided in [configs/paths.example.sh](configs/paths.example.sh).

Large computational files are stored outside the Git repository, including:

- SRA and FASTQ files from the genome-wide workflow.
- Reference genomes and STAR indexes.
- BAM alignment files.
- Intermediate analysis files.
- Most generated results.

The regional Final Project includes a small course-prepared teaching dataset.

Selected figures, scripts, metadata, and documentation are retained in the repository.

Course-provided command references and utilities are maintained locally rather than duplicated in this repository.

See [Environment and execution](course_materials/ENVIRONMENT.md) for additional information.

## Tools and Technologies

**Programming and scripting:** R, Python, Bash.

**Computational environment:** Ubuntu/WSL2, Linux, Conda, Jupyter, Git/GitHub.

**RNA-seq processing:** SRA Toolkit, STAR, SAMtools, PsiCLASS.

**Differential expression:** Cuffdiff2, DESeq2, Bioconductor.

**Alternative splicing:** rMATS, MntJULiP, IRFinder workflow preparation.

**Statistical analysis:** Differential expression, hypothesis testing, multiple-testing correction, fold changes, PSI, and PCA.

**Scientific visualization:** ggplot2, volcano plots, heatmaps, IGV, Jutils, and Venn diagrams.

## Limitations and Future Work

This repository documents practical bioinformatics training and workflow development rather than a fully validated biological study.

Important limitations include:

- Small sample sizes.
- Unbalanced biological sex across developmental stages.
- Incomplete software environment provenance for some historical analyses.
- Selected workflow adaptations requiring further validation.
- Local memory limitations affecting IRFinder reference construction.

Future improvements include:

- Rerunning the corrected DESeq2 workflow.
- Recording software versions and computational environments.
- Reviewing significant alternative splicing events at the gene and genomic-coordinate levels.
- Comparing results obtained with different splicing analysis methods.
- Improving portability and computational reproducibility.

## Acknowledgements

This repository is based on transcriptomics training taught by Dr. Liliana Florea at Johns Hopkins University through Coursera, including:

- [Bioinformatics Methods for Transcriptomics](https://www.coursera.org/learn/bioinformatics-methods-for-transcriptomics)
- *Command Line Tools for Transcriptomics*

The workflows were adapted and reorganized for local execution as part of my practical training.

This is an independent learning repository and is not an official Johns Hopkins University or Coursera resource.
