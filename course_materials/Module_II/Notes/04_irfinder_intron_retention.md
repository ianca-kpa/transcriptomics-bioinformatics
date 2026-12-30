# Module II — Intron retention with IRFinder

*Dataset: GSE83931 — mouse hippocampus RNA-seq*  
*Analysis: intron-retention quantification and differential analysis*

IRFinder was prepared as an additional intron-retention workflow. No IRFinder quantification or differential intron-retention results are currently reported.

## Planned workflow

1. Build or obtain an IRFinder reference compatible with the GRCm39 genome and GENCODE M30 annotation.
2. Quantify intron retention from the validated STAR BAMs.
3. Run differential intron-retention analysis.
4. Generate and inspect deltaIR and volcano plots.
5. Record reference provenance, software versions, input BAMs, filters, and outputs.

## Inputs and scripts

The reference-building script reads `$REFERENCE_FASTA` and `$REFERENCE_GTF` from `configs/paths.sh`. It creates `$BASEDIR/reference/irfinder_starref` and requires IRFinder, STAR, SAMtools, and BEDTools in the `irfinder` Conda environment.

| Script | Purpose | Current status |
|---|---|---|
| [`26_build_irfinder_reference.sh`](../../../scripts/short_reads/alternative_splicing/irfinder/26_build_irfinder_reference.sh) | Build an IRFinder reference and STAR index | Blocked by local memory |
| [`27_run_irfinder_quantification.sh`](../../../scripts/short_reads/alternative_splicing/irfinder/27_run_irfinder_quantification.sh) | Quantify intron retention | Pending |
| [`28_irfinder_diff.R`](../../../scripts/short_reads/alternative_splicing/irfinder/28_irfinder_diff.R) | Differential intron-retention analysis | Prepared, not tested |
| [`29_irfinder_visualization.R`](../../../scripts/short_reads/alternative_splicing/irfinder/29_irfinder_visualization.R) | Generate deltaIR and volcano plots | Prepared, not tested |

The reference builder refuses to reuse an existing output directory. Confirm the inputs and destination before attempting another build; do not remove an existing reference unless it has been reviewed and backed up.

## Current blocker

The prior reference construction could not be completed because the available local memory was insufficient. Existing STAR indexes and BAM alignments were preserved. Since no compatible IRFinder reference is available in the documented workflow, the quantification and downstream differential analysis remain blocked.

Potential ways forward are a compatible prebuilt reference or an environment with sufficient memory. The reference assembly, annotation version, and chromosome naming must match the alignments.

## Result status and interpretation

There are no verified IRFinder counts, differential results, or visualizations to interpret. The presence of scripts does not mean the analysis completed. Do not report IRFinder findings until all workflow stages have run successfully and their inputs and outputs have been checked.

## Next steps

- [ ] Confirm an available memory-compliant reference strategy.
- [ ] Build or validate a compatible reference without overwriting existing files.
- [ ] Run quantification, differential analysis, and visualization in sequence.
- [ ] Update the [Module II README](../README.md) with verified results or a continuing blocker.

*Status summarized from the repository documentation; no IRFinder analysis was executed for this note.*
