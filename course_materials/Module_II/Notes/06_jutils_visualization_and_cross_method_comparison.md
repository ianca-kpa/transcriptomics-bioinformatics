# Module II — Jutils visualization and cross-method comparisons

*Dataset: GSE83931 — mouse hippocampus RNA-seq*  
*Inputs: rMATS JC/JCEC and MntJULiP DSR/DSA*

This note documents the standardized conversion and exploratory visualizations used to compare alternative-splicing outputs. JC and JCEC, and DSR and DSA, remain separate data types throughout the workflow.

## Step-by-step workflow

1. Confirm the rMATS and MntJULiP input directories and the sample metadata used for each analysis.
2. Convert the result tables to standardized Jutils TSV files with [`31_jutils_convert.sh`](../../../scripts/short_reads/visualization/31_jutils_convert.sh).
3. Generate filtered heatmaps and unsupervised heatmaps using [`32_jutils_heatmaps.sh`](../../../scripts/short_reads/visualization/32_jutils_heatmaps.sh) and [`33_jutils_unsupervised_heatmap.sh`](../../../scripts/short_reads/visualization/33_jutils_unsupervised_heatmap.sh).
4. Generate PCA plots for JC, JCEC, DSR, and DSA with [`34_jutils_pca.sh`](../../../scripts/short_reads/visualization/34_jutils_pca.sh).
5. Generate gene-set Venn diagrams for the selected rMATS and MntJULiP comparisons with [`35_jutils_venn.sh`](../../../scripts/short_reads/visualization/35_jutils_venn.sh).
6. Check each output against its source results and record whether filters are nominal or FDR-adjusted.

The conversion script takes an rMATS result directory and an optional MntJULiP result directory. It writes under `$BASEDIR/Jutils/`. Set `JUTILS_PY` if the local Jutils installation is not found by the script.

## Datasets and filtering

| Dataset | Source | Information |
|---|---|---|
| JC | rMATS | Junction-based event inclusion |
| JCEC | rMATS | Junction- and exon-count event inclusion |
| DSR | MntJULiP | Relative intron usage |
| DSA | MntJULiP | Intron or splice-junction abundance |

The filtered heatmap criteria recorded in the Module II documentation are:

| Dataset | Statistical criterion | Effect-size criterion |
|---|---|---|
| rMATS JC | q-value <= 0.05 | `abs(dPSI) >= 0.05` |
| rMATS JCEC | q-value <= 0.05 | `abs(dPSI) >= 0.05` |
| MntJULiP DSR | p-value <= 0.05 | `abs(dPSI) >= 0.05` |
| MntJULiP DSA | p-value <= 0.05 | fold-change threshold of 2 |

The examined genome-wide DSR analyses had no groups with q-value < 0.05, so the DSR heatmaps used nominal p-value filtering. Label those visualizations as exploratory.

## Generated visualizations

- Filtered heatmaps for rMATS JC/JCEC and MntJULiP DSR/DSA.
- Unsupervised heatmaps using the top 1,000 variable features.
- PCA plots for all four datasets.
- Venn diagrams comparing rMATS JC or JCEC with MntJULiP DSR.

Representative checked-in figures include:

- [MntJULiP DSR heatmap](../figures/mntjulip_DSR_heatmap_Zscore.png)
- [MntJULiP DSR PCA](../figures/mntjulip_DSR_PCA_PC1_PC2.png)
- [rMATS JCEC and MntJULiP DSR overlap](../figures/rmats_JCEC_vs_mntjulip_DSR_venn.png)

The images illustrate generated outputs; they do not independently validate the statistical models or support causal claims.

## Technical handling and interpretation

Some DSR records contain missing PSI values, and distinct intron groups can produce duplicate feature labels. Derived input copies were prepared for visualization to handle missing values and duplicate labels. The original MntJULiP result files were preserved.

PCA and unsupervised heatmaps are exploratory and do not establish differential splicing. The sample groups are unbalanced by biological sex, so sample separation cannot be attributed exclusively to developmental stage.

Venn diagrams compare gene sets, not necessarily matching splicing events. Different tools may identify different events within the same gene. The nominally filtered MntJULiP DSR set is not independent FDR confirmation of rMATS findings.

## Next steps

- [ ] Record the exact input files and filter settings for each generated figure.
- [ ] Review event overlap by gene ID and genomic coordinates rather than gene name alone.
- [ ] Preserve the original result tables when making derived visualization inputs.
- [ ] Record Jutils and Python environment versions.

See the [MntJULiP note](03_mntjulip_differential_splicing.md), the [rMATS note](01_rmats_alternative_splicing.md), and the [Module II README](../README.md).
