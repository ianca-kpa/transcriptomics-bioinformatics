
#!/usr/bin/env bash
set -e

## STAR genome index generation

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

mkdir -p "$STAR_INDEX_DIR"

# Generate STAR genome index
# --runThreadN: Number of threads to use
# --runMode genomeGenerate: Generate genome index
# --genomeDir: Directory to store the genome index
# --genomeFastaFiles: Path to the genome FASTA file
# --genomeSAsparseD: Sparse index parameter
# --genomeSAindexNbases: Number of bases for the suffix array index

STAR --runThreadN 2 \
     --runMode genomeGenerate \
     --genomeDir "$STAR_INDEX_DIR" \
     --genomeFastaFiles "$REFERENCE_FASTA" \
     --genomeSAsparseD 16 \
     --genomeSAindexNbases 12

echo "STAR genome index completed!"