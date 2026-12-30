# Module II — STAR Genome Index and Reference Annotation

**Topic:** RNA-seq alignment and reference annotation  
**Genome assembly:** *Mus musculus* — GRCm39 (mm39)  
**Gene annotation:** GENCODE vM30  
**Aligner:** STAR v2.7.11b

## 1. Overview

STAR (Spliced Transcripts Alignment to a Reference) is a splice-aware aligner commonly used for RNA sequencing data. Before aligning RNA-seq reads, STAR requires a genome index generated from a reference genome.

The genome index allows STAR to locate sequencing reads within the reference genome and identify alignments that may span exon–exon junctions.

In this module, I used the mouse reference genome GRCm39 and the corresponding GENCODE vM30 annotation.

The workflow follows the alignment approach used in the course, with local adaptations to the computational environment and directory structure.

## 2. Reference genome and gene annotation

Two reference components are relevant to RNA-seq analysis:

### Reference genome — GRCm39

GRCm39 is the mouse reference genome assembly. It provides the nucleotide sequences used by STAR to align RNA-seq reads.

The reference genome is supplied in FASTA format.

### Gene annotation — GENCODE vM30

GENCODE vM30 provides information about annotated genes, transcripts, exons and other genomic features corresponding to GRCm39.

The annotation is typically supplied in GTF format.

The genome assembly and gene annotation serve different purposes:

| Reference component | Format | Main purpose |
|---|---|---|
| GRCm39 | FASTA | Provides genomic sequences for read alignment |
| GENCODE vM30 | GTF | Provides annotated gene and transcript structures |

The annotation must correspond to the same genome assembly used for alignment.

## 3. Generating the STAR genome index

The STAR genome index is generated using the `genomeGenerate` mode.

The essential command is:

```bash
STAR \
    --runThreadN 2 \
    --runMode genomeGenerate \
    --genomeDir "$STAR_INDEX_DIR" \
    --genomeFastaFiles "$REFERENCE_FASTA" \
    --genomeSAsparseD 16 \
    --genomeSAindexNbases 12
```

### Explanation of the parameters

| Parameter | Description |
|---|---|
| `--runThreadN 2` | Uses two threads for index generation |
| `--runMode genomeGenerate` | Activates genome-index generation |
| `--genomeDir` | Specifies the destination directory |
| `--genomeFastaFiles` | Provides the reference genome FASTA |
| `--genomeSAsparseD 16` | Controls suffix-array sparsity and memory requirements |
| `--genomeSAindexNbases 12` | Controls part of the suffix-array indexing structure |

The genome index is generated once and can be reused for aligning multiple samples against the same reference genome.

A different genome assembly or index configuration may require a separate index.

## 4. Using gene annotation during index generation

STAR can generate a genome index either with or without a GTF annotation.

If a GTF is supplied during genome-index generation, STAR can incorporate known splice junctions into its splice junction database.

For example:

```bash
STAR \
    --runThreadN 2 \
    --runMode genomeGenerate \
    --genomeDir "$STAR_INDEX_DIR" \
    --genomeFastaFiles "$REFERENCE_FASTA" \
    --sjdbGTFfile "$REFERENCE_GTF" \
    --sjdbOverhang 99 \
    --genomeSAsparseD 16 \
    --genomeSAindexNbases 12
```

Two additional parameters are used:

- **`--sjdbGTFfile`** specifies the GTF annotation containing known exon–intron structures.
- **`--sjdbOverhang 99`** specifies an overhang of 99 nucleotides, corresponding to a read length of 100 nucleotides minus one.

Including known splice junctions can assist splice-aware alignment, particularly around annotated exon boundaries.

However, providing a GTF during index generation is not mandatory.

STAR can identify splice junctions directly from RNA-seq alignments without requiring an annotation-derived splice junction database.

For the course workflow, the genome index was generated using the reference FASTA without incorporating the GTF at this stage.

The GENCODE annotation was used separately in downstream transcriptomic analyses.

## 5. Inspecting the generated index

STAR writes several files to the genome-index directory, including `genomeParameters.txt`.

This file records the parameters used during index generation.

It can be inspected with:

```bash
cat "$STAR_INDEX_DIR/genomeParameters.txt"
```

For an index generated without an annotation-derived splice junction database, relevant entries may include:

```text
sjdbGTFfile       -
sjdbOverhang      0
sjdbFileChrStartEnd -
```

These entries indicate that no GTF-derived splice junction database was incorporated when the index was generated.

They do not indicate that the index is invalid.

The index configuration should be evaluated in relation to the intended alignment workflow.

## 6. Alignment and downstream analysis

After the index has been generated, STAR can align the RNA-seq reads using the indexed reference genome.

A typical command for single-end reads is:

```bash
STAR \
    --runThreadN 2 \
    --genomeDir "$STAR_INDEX_DIR" \
    --readFilesIn "$FASTQ_FILE" \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMstrandField intronMotif \
    --outFileNamePrefix "$OUTPUT_PREFIX"
```

The output includes a coordinate-sorted BAM file containing the read alignments.

STAR also generates log files that can be used to inspect alignment statistics, including mapping rates and read counts.

The resulting BAM files can serve as inputs for downstream tools, depending on their requirements:

| Tool | Main application |
|---|---|
| PsiCLASS | Transcript assembly |
| Cuffdiff2 | Differential expression |
| DESeq2 | Differential gene expression using count data |
| rMATS | Differential alternative-splicing events |
| MntJULiP | Intron-level splicing analyses |
| IRFinder | Intron-retention analysis |

These tools may use a GTF annotation independently of whether it was incorporated into the STAR genome index.

Using a reference genome and gene annotation with compatible coordinates remains essential.

## 7. Computational considerations

Genome-index generation can require substantial computational resources, particularly for mammalian genomes.

The STAR parameters `--genomeSAsparseD` and `--genomeSAindexNbases` influence index structure and memory requirements.

The computational environment used for this project is Ubuntu through WSL2, with a Conda environment containing the RNA-seq analysis tools.

Before generating a new index, I should verify:

1. The reference FASTA exists and is readable.
2. The destination directory is correctly configured.
3. Sufficient memory and disk space are available.
4. The intended genome assembly is being used.
5. The index-generation parameters are appropriate for the workflow.

Existing indexes should be preserved when evaluating alternative configurations.

## 8. Reproducibility

To reproduce an alignment analysis, it is important to record:

- Reference genome assembly and source.
- Gene annotation version, when applicable.
- STAR version.
- Genome-index generation parameters.
- Input FASTQ files and sample identifiers.
- Read layout and expected read length.
- Alignment parameters.
- STAR log files and alignment quality-control results.

The `genomeParameters.txt` file is particularly useful because it documents how an existing index was generated.

For downstream analyses, the provenance of the reference annotation should also be recorded separately.

## 9. Key concepts

**Reference genome versus gene annotation**

A genome FASTA provides the nucleotide sequences, while a GTF describes annotated genomic features.

**Splice-aware alignment**

STAR can identify alignments that span exon–exon junctions, including junctions not previously annotated.

**Annotation-assisted indexing**

A compatible GTF may be supplied during index generation to incorporate known splice junctions, but this is an optional configuration.

**Reference consistency**

The alignment reference and downstream annotation should correspond to compatible genome coordinates and chromosome naming conventions.

**Reproducibility**

Recording the index parameters, STAR version, reference files and alignment settings helps explain and reproduce the analysis.

---

*This note summarizes the STAR genome-index generation concepts and reference configuration used in the Johns Hopkins University transcriptomics coursework, with adaptations to my local RNA-seq workflow.*