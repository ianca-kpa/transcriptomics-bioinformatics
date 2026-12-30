
# Environment and Execution

The workflows were developed on Ubuntu using Windows Subsystem for Linux (WSL2).

The computational environment combines Bash, Python, R, Conda, and Jupyter.

The original course exercises were designed for a computing cluster. Selected workflows were adapted for local execution with limited memory and storage resources.

## Software Dependencies

### RNA-seq Processing

| Software | Purpose |
|---|---|
| SRA Toolkit | Sequencing data retrieval and FASTQ conversion |
| STAR | Reference indexing and RNA-seq alignment |
| SAMtools | BAM processing, sorting, indexing, and validation |
| PsiCLASS | Transcript assembly |
| Cuffdiff2 | Differential expression |

### Alternative Splicing

| Software | Purpose |
|---|---|
| rMATS | Event-level differential alternative splicing |
| MntJULiP | Differential intron usage and abundance |
| IRFinder | Intron-retention workflow; not completed |
| Jutils | Heatmaps, PCA, and cross-method comparisons |
| IGV | Alignment inspection and sashimi plots |

### R and Bioconductor

The workflow uses R packages including:

- DESeq2
- GenomicFeatures
- GenomicAlignments
- Rsamtools
- SummarizedExperiment
- txdbmaker
- ggplot2
- EnhancedVolcano

### Python and Jupyter

Python tools and libraries used across the exercises include:

- NumPy
- pandas
- Matplotlib
- Jupyter
- IPython

Jutils also requires additional Python dependencies, including packages for statistical analysis, visualization, and PCA.

## Conda Environments

Separate Conda environments are used to manage dependencies and reduce conflicts between tools.

| Environment | Main purpose |
|---|---|
| `transcriptomics` | R, Python, and transcriptomics analyses |
| `psiclass` | Transcript assembly |
| `mj-cov` | MntJULiP analyses |
| `irfinder` | Intron-retention workflow preparation |

Some tools are installed independently of Conda.

The environment used for an analysis should be recorded alongside its results.

## Local Configuration

The scripts use a machine-specific configuration file.

Create it from the provided template:

```bash
cp configs/paths.example.sh configs/paths.sh
```

Edit `configs/paths.sh` to match local storage and software installation paths.

This file is excluded from version control.

The Python summary scripts read their paths from this same file, so there is no separate Python path configuration.

The external data directory is configured using:

```bash
BASEDIR="/path/to/transcriptomics-data"
```

The example configuration also includes paths for STAR, PsiCLASS, Cuffdiff2, annotations, BAM files, and differential expression results.
`MNTJULIP_SOFTWARE_DIR` points to the local MntJULiP installation used by the filtering script.

Additional paths may be required by individual Module II workflows.

## Reference Genome and Annotation

The genome-wide analyses use:

- Reference genome: GRCm39/mm39.
- Reference annotation: GENCODE mouse release M30.
- FASTA: `GRCm39.primary_assembly.genome.fa`.
- GTF: `gencode.vM30.annotation.gtf`.

Reference files and chromosome naming conventions must remain consistent across alignment, annotation, and downstream analyses.

The primary genome-wide STAR reference and annotation are stored outside the repository.

## Memory-efficient STAR Index

The STAR genome index was generated using reduced-memory settings:

```bash
--genomeSAsparseD 16
--genomeSAindexNbases 12
```

The index was generated from the reference FASTA without incorporating a GTF during index construction.

The existing index is reused across compatible analyses.

Index construction parameters should be documented together with the reference genome version.

## rMATS Configuration

The rMATS workflow requires the appropriate RNA-seq alignment files, sample-group lists, and compatible annotation.

The Module II pairwise comparison uses three 1-month and three 4-month samples.

Both JC and JCEC outputs are retained for subsequent analysis and visualization.

Read layout, read length, annotation compatibility, and rMATS version should be documented for each run.

## MntJULiP Configuration

MntJULiP is used for intron-level differential splicing analysis.

The workflow includes:

- Extraction of splice-junction information from existing alignments.
- Pairwise comparisons.
- Covariate-adjusted analysis.
- Multi-condition analysis.
- DSR and DSA result generation.

The input splice files and sample metadata must correspond to the same analysis design.

The interpretation of sex-adjusted results remains limited by the unbalanced experimental design.

## Jutils Configuration

The Jutils scripts require a local installation of `jutils.py`.

For example:

```bash
JUTILS_PY="$HOME/software/Jutils/jutils.py"
```

Optional environment variables supported by the visualization scripts include:

```bash
JUTILS_DATA_DIR="/path/to/Jutils/input"
JUTILS_META_FILE="/path/to/sample_metadata.tsv"
JUTILS_OUTPUT_DIR="/path/to/Jutils/output"
```

The exact variables supported may differ between individual scripts.

### Input Files

The visualization workflows use standardized TSV files generated from rMATS and MntJULiP:

- `rmats_JC_results.tsv`
- `rmats_JCEC_results.tsv`
- `mntjulip_DSR_results.tsv`
- `mntjulip_DSA_results.tsv`

The raw MntJULiP conversion files are retained separately.

### Sample Metadata

The metadata file associates sample identifiers with experimental conditions.

Sample names in the metadata must match those contained in the standardized TSV files.

Additional columns may be used for visualization annotations, such as biological sex.

### Execution and Logging

Visualization scripts support independent execution of selected datasets.

The workflows include input validation, execution logs, and separate output directories.

For some MntJULiP DSR visualizations, derived TSV copies were prepared to handle missing PSI values and duplicate feature labels.

Original result files were retained without modification.

## IGV Configuration

The IGV workflow uses region-specific BAM files generated from existing coordinate-sorted alignments.

BAM indexes allow efficient navigation to selected genomic regions.

The prepared example focuses on the mouse Mbp gene:

```text
chr18:82493271-82603762
```

The reference genome assembly and chromosome naming must match the BAM alignment coordinates.

## IRFinder Memory Limitation

The IRFinder reference-building workflow could not be completed because the available local memory was insufficient.

The reference-building modes attempted in this project require more memory than the local environment provides.

The existing STAR index and BAM alignments have been retained.

IRFinder scripts are documented for future execution using a compatible prebuilt reference or a computational environment with sufficient resources.

No IRFinder quantification or differential intron-retention results have been generated.

## Data Storage

Large computational files are maintained outside Git:

- SRA files.
- Genome-wide FASTQ files.
- Reference genomes and annotations.
- STAR indexes.
- BAM alignment files.
- Intermediate analysis files.
- Large generated results.

The repository contains scripts, documentation, selected metadata, small teaching inputs, and representative figures.

The Module I Final Project includes a separate course-prepared regional dataset.

## Recording the Computational Environment

Create a directory for environment documentation:

```bash
mkdir -p course_materials/environment
```

Export the Conda environments:

```bash
conda env export -n transcriptomics --no-builds \
    > course_materials/environment/transcriptomics.yml

conda env export -n psiclass --no-builds \
    > course_materials/environment/psiclass.yml

conda env export -n mj-cov --no-builds \
    > course_materials/environment/mntjulip.yml

conda env export -n irfinder --no-builds \
    > course_materials/environment/irfinder.yml
```

Record selected software versions:

```bash
STAR --version \
    > course_materials/environment/STAR-version.txt

samtools --version \
    > course_materials/environment/SAMtools-version.txt

python --version \
    > course_materials/environment/Python-version.txt 2>&1

Rscript --version \
    > course_materials/environment/R-version.txt 2>&1
```

Additional tool versions should be recorded using their supported version commands and corresponding environments.

Review exported files before committing them to avoid including sensitive or unnecessary machine-specific information.

## Reproducibility

The repository provides organized scripts, configurable paths, metadata, input checks, and methodological documentation.

However, some historical analyses lack complete software environment provenance, and not every corrected workflow has been rerun.

The project should therefore be considered a documented learning portfolio rather than a fully validated end-to-end computational pipeline.

[Back to the main repository](../README.md)
