
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Generate STAR genome index
#
# Genome: GRCm39 primary assembly
# Annotation: GENCODE vM30
# Read length: 100 bp
# ============================================================

# 1. Load project configuration
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"

source "${PROJECT_DIR}/configs/paths.sh"

: "${STAR_INDEX_DIR:?STAR_INDEX_DIR is not defined}"
: "${REFERENCE_FASTA:?REFERENCE_FASTA is not defined}"
: "${REFERENCE_GTF:?REFERENCE_GTF is not defined}"

# 2. Validate software and reference files
command -v STAR >/dev/null 2>&1 || {
    echo "ERROR: STAR is not installed or not in PATH." >&2
    exit 1
}

for file in "$REFERENCE_FASTA" "$REFERENCE_GTF"; do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: Missing or empty reference: $file" >&2
        exit 1
    fi
done

# Protect against deleting an unexpected directory.
EXPECTED_INDEX="/mnt/d/Bioinformatics/transcriptomics-data/reference/star_index"
STAR_INDEX_DIR="${STAR_INDEX_DIR%/}"

if [[ "$STAR_INDEX_DIR" != "$EXPECTED_INDEX" ]]; then
    echo "ERROR: Unexpected STAR index directory:" >&2
    echo "$STAR_INDEX_DIR" >&2
    exit 1
fi

if [[ -L "$STAR_INDEX_DIR" ]]; then
    echo "ERROR: STAR index directory is a symbolic link." >&2
    exit 1
fi

if [[ -e "$STAR_INDEX_DIR" && ! -d "$STAR_INDEX_DIR" ]]; then
    echo "ERROR: STAR index path is not a directory." >&2
    exit 1
fi

# 3. Display configuration
echo "=== STAR genome index generation ==="
echo "STAR: $(STAR --version)"
echo "FASTA: $REFERENCE_FASTA"
echo "GTF: $REFERENCE_GTF"
echo "Index: $STAR_INDEX_DIR"
echo "Threads: 2"
echo "Read length: 100 bp"
echo "sjdbOverhang: 99"
echo

free -h

# Warn if WSL has limited memory.
MEM_KIB="$(awk '/^MemTotal:/ {print $2}' /proc/meminfo)"

if (( MEM_KIB < 16 * 1024 * 1024 )); then
    echo
    echo "WARNING: Less than 16 GiB of RAM available to Linux."
    echo "STAR genome generation may fail due to insufficient memory."
    echo "The existing index will be preserved if generation fails."
    echo
fi

# 4. Create a temporary index directory

INDEX_PARENT="$(dirname "$STAR_INDEX_DIR")"
mkdir -p "$INDEX_PARENT"

TEMP_INDEX="$(mktemp -d "${INDEX_PARENT}/.star_index_build.XXXXXXXX")"

cleanup() {
    if [[ -n "${TEMP_INDEX:-}" && -d "$TEMP_INDEX" ]]; then
        rm -rf -- "$TEMP_INDEX"
    fi
}

trap cleanup EXIT

# 5. Generate genome index
# Generate STAR genome index
# --runThreadN: Number of threads to use
# --runMode genomeGenerate: Generate genome index
# --genomeDir: Directory to store the genome index
# --genomeFastaFiles: Path to the genome FASTA file
# --sjdbGTFfile: Path to the GTF annotation file
# --sjdbOverhang: Read length minus 1 (for 100 bp reads, use 99)
# --genomeSAsparseD: Sparse index parameter
# --genomeSAindexNbases: Number of bases for the suffix array index

STAR \
    --runMode genomeGenerate \
    --runThreadN 2 \
    --genomeDir "$TEMP_INDEX" \
    --genomeFastaFiles "$REFERENCE_FASTA" \
    --sjdbGTFfile "$REFERENCE_GTF" \
    --sjdbOverhang 99 \
    --genomeSAsparseD 16 \
    --genomeSAindexNbases 12

# 6. Validate the generated index
for file in Genome SA SAindex genomeParameters.txt; do
    if [[ ! -s "$TEMP_INDEX/$file" ]]; then
        echo "ERROR: Incomplete STAR index: $file" >&2
        exit 1
    fi
done

if ! grep -Eq '^sjdbOverhang[[:space:]]+99[[:space:]]*$' \
    "$TEMP_INDEX/genomeParameters.txt"; then
    echo "ERROR: Incorrect sjdbOverhang." >&2
    exit 1
fi

if ! grep -E '^sjdbGTFfile[[:space:]]+' \
    "$TEMP_INDEX/genomeParameters.txt" \
    | grep -Fq "$REFERENCE_GTF"; then
    echo "ERROR: GTF annotation was not recorded." >&2
    exit 1
fi

# 7. Replace the old index only after successful validation
echo "New index validated successfully."

if [[ -d "$STAR_INDEX_DIR" ]]; then
    echo "Removing previous STAR index..."
    rm -rf -- "$STAR_INDEX_DIR"
fi

mv -T -- "$TEMP_INDEX" "$STAR_INDEX_DIR"

# Temporary directory no longer exists after moving.
TEMP_INDEX=""

echo
echo "STAR genome index completed!"
echo "Saved to: $STAR_INDEX_DIR"


