# Module I — Transcript assembly and annotation with PsiCLASS

*Course: Bioinformatics Methods for Transcriptomics (Johns Hopkins University, Coursera)*  
*Dataset: GSE83931, mouse hippocampus RNA-seq*

This note documents the genome-wide transcript assembly stage between STAR alignment and downstream differential-expression analysis. Keep the six-sample Module I assembly separate from the nine-sample Module II run and the regional chromosome 7 Final Project.

## Step-by-step workflow

1. Confirm that the coordinate-sorted STAR BAMs and the selected accession list refer to the same samples.
2. Confirm that the configured PsiCLASS output directory is empty or contains only files intended for reuse. The assembly script refuses to overwrite recognized existing outputs.
3. Run the validation-only mode before launching the assembler:

   ```bash
   PSICLASS_CHECK_ONLY=1 ./scripts/short_reads/transcript_assembly/06a_run_psiclass.sh
   ```

4. Run `scripts/short_reads/transcript_assembly/06a_run_psiclass.sh` for the six Module I samples. The script checks the sample list, BAM files, BAM integrity, coordinate-sort headers, and expected sample count before calling PsiCLASS.
5. Annotate the consensus transcript models with `scripts/short_reads/transcript_assembly/07_annotate_transcripts.sh`.
6. Inspect the final GTF and run the PsiCLASS summary script if the corresponding input exists.

## Samples and inputs

The default Module I list is `course_materials/metadata/selected_runs.txt` and contains:

| Condition | SRA runs |
|---|---|
| 1 month | `SRR3734796`, `SRR3734797`, `SRR3734798` |
| 4 months | `SRR3734820`, `SRR3734824`, `SRR3734825` |

The scripts use the coordinate-sorted BAMs under `$STAR_BAM_DIR` and the annotation configured as `$REFERENCE_GTF`. The default expected sample count is six. Module II uses a different nine-sample list; it requires an explicit sample-list override, a separate output directory, and `PSICLASS_EXPECTED_SAMPLES=9`.

The sample groups are unbalanced by sex: all 1-month samples are female, while the 4-month group contains one female and two males. Transcript assembly does not correct this design limitation.

## Scripts and outputs

| Script | Purpose |
|---|---|
| [`06a_run_psiclass.sh`](../../../scripts/short_reads/transcript_assembly/06a_run_psiclass.sh) | Validate inputs and run PsiCLASS |
| [`07_annotate_transcripts.sh`](../../../scripts/short_reads/transcript_assembly/07_annotate_transcripts.sh) | Add gene names and strand information to the consensus annotation |
| [`08_summarize_psiclass.sh`](../../../scripts/short_reads/transcript_assembly/08_summarize_psiclass.sh) | Print basic assembly counts |
| [`08_summarize_psiclass.py`](../../../scripts/short_reads/transcript_assembly/08_summarize_psiclass.py) | Write a tab-separated assembly summary |

The default assembly directory is `$PSICLASS_DIR`. The main outputs include:

- `bamlist.psiclass` — validated BAM paths passed to PsiCLASS.
- `psiclass_vote.gtf` — consensus assembly.
- `psiclass.log` — PsiCLASS standard output and error log.
- `WithGeneNames/psiclass_vote.gtf` and `WithGeneNames/psiclass_vote.withStrand.gtf` — annotated outputs.
- `WithGeneNames/psiclass_summary.tsv` — summary from the Python script.

The Python summary script reads `PSICLASS_DIR` from the shared `configs/paths.sh` through [`path_config.py`](../../../scripts/path_config.py). It counts unique genes and transcripts, genes with multiple transcripts, and multi- and single-exon transcripts.

## Validation and overwrite behavior

`06a_run_psiclass.sh` checks that the BAM list contains the expected number of unique SRA accessions, every BAM is non-empty, `samtools quickcheck` succeeds, and the BAM header declares coordinate sorting. The validation-only option performs these checks without launching PsiCLASS.

Before assembly, the script refuses to proceed if the BAM list, log, or matching GTF outputs already exist. Review or choose a separate output directory before rerunning; do not remove previous results merely to make a run proceed.

`07_annotate_transcripts.sh` requires the reference GTF, the consensus GTF, `add-genename`, and the course `add-strand` utility. It uses temporary outputs and validates the resulting GTF before replacing the annotation files.

## Results and reproducibility status

The genome-wide annotated PsiCLASS GTF is used by the downstream analyses documented in the [Cuffdiff2 note](02_cuffdiff2_differential_expression.md) and the [DESeq2 notes](03_deseq2_differential_expression.md). This note does not add a genome-wide transcript or gene count: verify the current GTF and summary output before recording new counts.

The regional chromosome 7 project uses a different FASTA, GTF, and dataset. Do not mix its assembly counts with the genome-wide PsiCLASS results; see the [regional Final Project note](06_regional_final_project.md).

## Next steps

- Confirm the selected list, BAM set, and output directory before any rerun.
- Record the PsiCLASS, SAMtools, and annotation-utility versions with the results.
- Keep separate output directories and sample lists for Module I and Module II.

*Commands and paths are summarized from the repository scripts. Verify the local `configs/paths.sh` and external inputs before execution.*
