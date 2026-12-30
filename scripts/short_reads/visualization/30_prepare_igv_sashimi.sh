
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Prepare IGV sashimi plot inputs
# Adapted from the instructor's com.viz script
# Input: Coordinate-sorted STAR BAMs and GENCODE annotation
# Output: Region-specific BAMs, indexes and gene annotation
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

# 2. Choose the gene and genomic region (GRCm39)
GENE="Mbp"
REGION="chr18:82493271-82603762"
THREADS=2

BAMDIR="$STAR_BAM_DIR"
ANNOT="$REFERENCE_GTF"
OUTDIR="${BASEDIR}/IGV/${GENE}"

command -v samtools >/dev/null || {
    echo "ERROR: samtools not found." >&2
    exit 1
}

[[ -s "$ANNOT" ]] || {
    echo "ERROR: Missing GTF: $ANNOT" >&2
    exit 1
}

mkdir -p "$OUTDIR"

# 3. Extract the gene's GENCODE annotation
GENE_GTF="${OUTDIR}/${GENE}.gencode.gtf"

awk -F '\t' -v gene="$GENE" '
  $0 !~ /^#/ && NF >= 9 {
    n = split($9, attributes, ";")
    for (i = 1; i <= n; i++) {
      gsub(/^[[:space:]]+|[[:space:]]+$/, "", attributes[i])
      if (attributes[i] == "gene_name \"" gene "\"") {
        print
        break
      }
    }
  }
' "$ANNOT" > "$GENE_GTF"

[[ -s "$GENE_GTF" ]] || {
    echo "ERROR: Gene not found in GTF: $GENE" >&2
    exit 1
}

# 4. Optionally extract PsiCLASS annotation
if [[ -n "${PSICLASS_DIR:-}" ]]; then
    PSICLASS_GTF="${PSICLASS_DIR}/WithGeneNames/psiclass_vote.withStrand.gtf"

    if [[ -s "$PSICLASS_GTF" ]]; then
        grep -w "$GENE" "$PSICLASS_GTF" \
            > "${OUTDIR}/${GENE}.psiclass.gtf" || true
    fi
fi

# 5. Find existing coordinate-sorted STAR BAMs
shopt -s nullglob
bams=("${BAMDIR}"/*_Aligned.sortedByCoord.out.bam)

((${#bams[@]} > 0)) || {
    echo "ERROR: No coordinate-sorted BAMs found in $BAMDIR" >&2
    exit 1
}

# 6. Extract alignments for the selected region
for bam in "${bams[@]}"; do
    name="$(basename "$bam" _Aligned.sortedByCoord.out.bam)"
    region_bam="${OUTDIR}/${GENE}.${name}.bam"

    echo "Preparing $name ..."

    samtools quickcheck "$bam" || {
        echo "ERROR: Invalid input BAM: $bam" >&2
        exit 1
    }

    # Index the original BAM only if needed
    if [[ ! -s "${bam}.bai" && ! -s "${bam%.bam}.bai" ]]; then
        samtools index -@ "$THREADS" "$bam"
    fi

    # Extract the selected genomic region
    if [[ ! -e "$region_bam" ]]; then
        samtools view -@ "$THREADS" -b \
            -o "$region_bam" \
            "$bam" "$REGION"
    fi

    samtools quickcheck "$region_bam" || {
        echo "ERROR: Invalid extracted BAM: $region_bam" >&2
        exit 1
    }

    # Index the extracted BAM
    if [[ ! -s "${region_bam}.bai" &&
          ! -s "${region_bam%.bam}.bai" ]]; then
        samtools index -@ "$THREADS" "$region_bam"
    fi
done

echo "IGV files prepared in: $OUTDIR"
echo "Open the region in IGV: $REGION"
