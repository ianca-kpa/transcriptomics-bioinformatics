# Environment and execution

The workflow was developed on Ubuntu/WSL2 using Bash, Python, R,
Jupyter, and Conda.

Several scripts use absolute local paths. Review these paths before
running the workflow on another machine.

## Dependencies

| Component | Purpose |
|---|---|
| SRA Toolkit | SRA download and FASTQ conversion |
| STAR | Reference indexing and alignment |
| SAMtools | BAM inspection and sorting |
| PsiCLASS | Transcript assembly |
| Cuffdiff2 | Differential expression |
| numpy, pandas, matplotlib, IPython | Notebook processing and display |
| DESeq2 | Differential expression |
| GenomicFeatures, GenomicAlignments, Rsamtools | Annotation and counting |
| SummarizedExperiment, txdbmaker | Count objects and transcript databases |
| EnhancedVolcano, ggplot2 | Figures in the whole-genome scripts |
| rMATS (`rmats.py`) | Event-level alternative splicing analysis in Module II |

The notebook expects PsiCLASS in a Conda environment named `psiclass`
and Rscript in an environment named `transcriptomics`.

Some tools may be installed outside Conda. Course utilities such as
`add_gn_name` are kept in the local `documents/transcriptomics_M1_commands/`
directory and must be obtained from the course resources.

The Module II rMATS script expects `rmats.py` to be available on `PATH`.
Record the rMATS version and the environment used for each run alongside
the results; the script and the local path configuration do not pin software versions.

## Record the analysis environment

Run these commands on the machine used for the analysis, from the
repository root:

```bash
mkdir -p course_materials/environment

conda env export -n transcriptomics --no-builds > course_materials/environment/transcriptomics.yml
conda env export -n psiclass --no-builds > course_materials/environment/psiclass.yml

STAR --version > course_materials/environment/STAR-version.txt
samtools --version > course_materials/environment/SAMtools-version.txt