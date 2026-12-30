# Module II — Splice-junction inspection with IGV

*Dataset: GSE83931 — mouse hippocampus RNA-seq*  
*Example locus: `Mbp`, GRCm39, `chr18:82493271-82603762`*

This note covers the region-focused IGV preparation and visual inspection. It is a read-level review of alignments, not a standalone statistical test for differential splicing.

## Step-by-step workflow

1. Confirm that the coordinate-sorted BAMs, indexes, and GENCODE GTF use the same reference assembly and chromosome naming.
2. Run [`30_prepare_igv_sashimi.sh`](../../../scripts/short_reads/visualization/30_prepare_igv_sashimi.sh) to extract the `Mbp` region and annotation.
3. Open the prepared region-specific BAMs in IGV using the matching GRCm39 reference.
4. Inspect coverage and splice-junction arcs across samples, then compare the visual evidence with the relevant event-level or intron-level result tables.
5. Record the locus, sample IDs, reference, and any relevant junction support when saving an observation.

## Inputs and outputs

The script reads coordinate-sorted BAMs from `$STAR_BAM_DIR` and the reference annotation from `$REFERENCE_GTF`. It uses SAMtools to validate BAMs, index them when needed, and extract the configured region.

The output directory is `$BASEDIR/IGV/Mbp/`. It contains region-specific BAMs and indexes and the gene-specific GENCODE annotation. A PsiCLASS annotation is included when the configured annotated GTF is available.

The checked-in example figure is:

![IGV sashimi plot of the Mbp region](../figures/igv_Mbp_sashimi.jpg)

## Interpretation and limitations

Coverage and splice-junction arcs show read support in the selected region. They can help check whether a candidate event is visible in the alignments, but visual inspection does not establish statistical significance, validate the full RNA-seq experiment, or resolve the sex imbalance in the 1mo-versus-4mo comparison.

Use the reference genome and annotation matching the BAMs. Do not compare tracks produced against incompatible assemblies or chromosome naming conventions.

## Next steps

- [ ] Inspect selected rMATS and MntJULiP candidates by gene ID and genomic coordinates.
- [ ] Record which samples and junctions support each observation.
- [ ] Keep visual evidence separate from event-level statistical results.

*The `Mbp` region and workflow are documented in the [Module II README](../README.md).*
