# Module II — Differential splicing with MntJULiP

*Dataset: GSE83931 — mouse hippocampus RNA-seq*  
*Primary comparison: 1 month (Month1) vs 4 months (Month4)*

This note documents the genome-wide intron-level analyses. They are distinct from the regional assessment notebook, which uses course-provided BAM files and has different result counts.

## Step-by-step workflow

1. Validate the coordinate-sorted STAR BAMs, reference GTF, and sample lists.
2. Extract splice-junction information from the BAMs with `scripts/short_reads/alternative_splicing/mntjulip/20_prepare_mntjulip_splice.sh`.
3. Run the pairwise analysis without covariates using `scripts/short_reads/alternative_splicing/mntjulip/21_run_mntjulip.sh`.
4. Run the sex-covariate comparison using `scripts/short_reads/alternative_splicing/mntjulip/24_run_mntjulip_with_covariates.sh`.
5. Run the three-condition analysis using `scripts/short_reads/alternative_splicing/mntjulip/25_run_multi-mntjulip.sh`.
6. Inspect logs and distinguish group-level DSR statistics from per-intron DSA statistics.
7. Summarize and filter results only after verifying which analysis directory is being read.

The scripts use the `mj-cov` Conda environment and paths from `configs/paths.sh`. Check the expected output directory before running: the analysis scripts refuse to overwrite existing result directories or logs.

## Inputs and comparison design

The pairwise comparison uses six samples:

| Condition | SRA runs |
|---|---|
| Month1 | `SRR3734796`, `SRR3734797`, `SRR3734798` |
| Month4 | `SRR3734820`, `SRR3734824`, `SRR3734825` |

`20_prepare_mntjulip_splice.sh` extracts `.splice` files and writes `$BASEDIR/MntJULiP/splicepaths.mntjulip.tsv`. The pairwise script uses this list and `$REFERENCE_GTF`.

The covariate-adjusted and multi-condition scripts use separate metadata lists under the repository's `data/MntJULip/` location. Confirm that these files and their sample IDs match the BAMs before running them. The multi-condition analysis includes the 1-, 2-, and 4-month groups.

All 1-month samples are female; the 4-month group has one female and two males. Covariate adjustment does not remove this design limitation.

## DSR and DSA

- **Differential splicing ratio (DSR)** tests relative usage of introns within an intron group. The group-level statistics are in `diff_spliced_groups.txt`; the corresponding intron records are in `diff_spliced_introns.txt`.
- **Differential splicing abundance (DSA)** tests differences in intron or splice-junction abundance. Its results are represented separately, including `diff_introns.txt`.

These are complementary analyses, not interchangeable statistics. A group-level DSR result does not mean every intron record in that group is an independent significant finding.

## Execution results recorded

The Module II documentation reports the following execution and DSR summaries:

| Analysis | Samples | Candidate introns | Groups tested | Groups with p < 0.05 | Groups with q < 0.05 | Intron records |
|---|---:|---:|---:|---:|---:|---:|
| Pairwise | 6 | 330,835 | 9,741 | 313 | 0 | 20,451 |
| Covariate-adjusted | 6 | 330,835 | 10,555 | 137 | 0 | 22,219 |
| Multi-condition | 9 | 402,470 | 9,591 | 144 | 0 | 20,111 |

None of the reported DSR groups reached `q < 0.05`. Nominal p-values are exploratory and should not be described as FDR-significant results.

The Module II README notes that DSA outputs were generated and converted for visualization, but a complete independent summary of the original DSA tests is still missing. Do not substitute DSR counts for DSA statistics.

## Scripts and outputs

| Script | Purpose |
|---|---|
| [`20_prepare_mntjulip_splice.sh`](../../../scripts/short_reads/alternative_splicing/mntjulip/20_prepare_mntjulip_splice.sh) | Extract pairwise splice files and create the splice-list TSV |
| [`21_run_mntjulip.sh`](../../../scripts/short_reads/alternative_splicing/mntjulip/21_run_mntjulip.sh) | Pairwise DSR/DSA without covariates |
| [`22_summarize_mntjulip.py`](../../../scripts/short_reads/alternative_splicing/mntjulip/22_summarize_mntjulip.py) | Summarize results and produce QC tables |
| [`23_mntjulip-filter.sh`](../../../scripts/short_reads/alternative_splicing/mntjulip/23_mntjulip-filter.sh) | Apply result filters |
| [`24_run_mntjulip_with_covariates.sh`](../../../scripts/short_reads/alternative_splicing/mntjulip/24_run_mntjulip_with_covariates.sh) | Pairwise analysis with biological-sex covariate |
| [`25_run_multi-mntjulip.sh`](../../../scripts/short_reads/alternative_splicing/mntjulip/25_run_multi-mntjulip.sh) | Multi-condition analysis |

The pairwise result directory is `$BASEDIR/MntJULiP/Ctrl-vs-Test/`; the covariate-adjusted and multi-condition runs use separate directories. Preserve the existing outputs and logs when testing new settings.

## Interpretation and limitations

The reported counts describe different units: candidate introns, tested intron groups, and individual intron records. They are not directly comparable as if they were the same event count.

The sample size is small and sex is unbalanced across age groups. A change in the number of nominally significant groups after adding sex as a covariate is not direct evidence of a biological sex effect. Cross-method comparisons should match gene IDs and genomic coordinates where possible; gene-level overlap alone does not establish that the tools detected the same event.

## Next steps

- [ ] Independently summarize the original DSA statistics and filters.
- [ ] Verify the covariate and multi-condition metadata lists against their BAM inputs.
- [ ] Record MntJULiP, `junc`, Conda, and R/Python environment versions for reruns.
- [ ] Review selected candidate events with coordinates and read-level evidence.

See the [rMATS note](01_rmats_alternative_splicing.md) for the event-level comparison and the [Jutils note](06_jutils_visualization_and_cross_method_comparison.md) for cross-method visualizations.
