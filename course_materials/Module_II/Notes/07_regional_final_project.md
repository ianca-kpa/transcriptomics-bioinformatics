# Module II — Regional alternative-splicing Final Project

*Course: Command Line Tools for Transcriptomics (Johns Hopkins University, Coursera)*  
*Dataset: course-provided regional mouse hippocampus BAM files*  
*Tools: MntJULiP `junc`/DSR/DSA and rMATS*

This assessment uses six regional BAM files supplied for the course. Its results are separate from the genome-wide Module II analyses and must not be mixed with their event or intron counts.

## Step-by-step workflow

The [Final Project notebook](../Final_Project/RNAseq_Module_II_Final_Project.ipynb) contains the project workflow:

1. Check the course-provided regional BAMs and GENCODE regional annotation.
2. Inspect spliced alignments and CIGAR operations.
3. Extract introns with MntJULiP `junc`.
4. Run MntJULiP DSR and DSA analyses.
5. Run rMATS at the skipped-exon event level.
6. Recompute the assessment summaries from the regional result files and answer the project questions.

The notebook's execution switches are disabled by default to preserve existing outputs. Enable a step only after confirming the input files and selecting an output location that will not overwrite results.

## Inputs and scope

The notebook expects six course-provided regional BAM files and `gencode.vM30.region.gtf` under its `data_raw/` directory. These BAMs may differ from the genome-wide BAMs produced by the main Module II pipeline. Use the course regional inputs when reproducing the assessment values.

The project writes results under `results-proj2/`, which may point to external storage through a local symlink. Large BAM files and generated results are not all tracked in the repository; verify the exact local inputs before running.

## Assessment results recorded in the notebook

The following values are reported as confirmed assessment results in the notebook. They are not a claim that the current saved local files have been independently regenerated:

| Analysis | Recorded result |
|---|---:|
| `junc` introns in `1mo_Rep2` | 1,099 |
| MntJULiP DSR groups tested | 47 |
| MntJULiP DSR groups with p <= 0.05 | 5 |
| MntJULiP DSR introns with p <= 0.05 and `abs(dPSI) >= 0.05` | 8 |
| MntJULiP DSA introns with p <= 0.05, excluding NA | 30 |
| MntJULiP DSA annotated genes | 6 |
| rMATS JC skipped-exon events tested | 78 |
| rMATS JC events with FDR <= 0.05 | 1 |
| rMATS JC events with p <= 0.05 and `abs(dPSI) >= 0.05` | 4 |
| Distinct genes among nominal rMATS events | 3 |

Nominal p-value and effect-size filters produce a different set from FDR filtering. A MntJULiP *bunch* and an rMATS skipped-exon event are different statistical units and should be interpreted separately before comparing genes or events.

## Reproducibility and limitations

The notebook notes a 100% assessment score, but that score documents completion of the exercise and does not establish computational reproducibility. Exact source BAMs, command-line flags, and software versions still need to be recorded for a reproducible rerun.

The regional sample size is small, software versions may differ from the assessment environment, and there is no independent biological validation. Keep regional outputs separate from genome-wide results.

## Next steps

- [ ] Confirm the six regional BAMs and annotation are the course-provided inputs.
- [ ] If rerunning, enable only the intended analysis switches and use an empty output destination.
- [ ] Record `samtools`, `junc`, MntJULiP, and rMATS versions and the exact command settings.
- [ ] Verify the recomputed tables before replacing any reported result.

*The status and reported assessment values are transcribed from the [regional project notebook](../Final_Project/RNAseq_Module_II_Final_Project.ipynb).*
