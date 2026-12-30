
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# IRFinder - Build reference from FASTA and GTF
# Input: Genome FASTA and annotation GTF
# Output: IRFinder reference with a new STAR index
# ============================================================

# 1. Activate Conda environment
source "${HOME}/miniconda3/etc/profile.d/conda.sh"
conda activate irfinder

set -u

# 2. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

FASTA="$REFERENCE_FASTA"
ANNOT="$REFERENCE_GTF"
OUTDIR="${BASEDIR}/reference/irfinder_starref"

THREADS=2

# 3. Validate input files
for file in "$FASTA" "$ANNOT"; do
    [[ -s "$file" ]] || {
        echo "ERROR: Missing input: $file" >&2
        exit 1
    }
done

for tool in IRFinder STAR samtools bedtools; do
    command -v "$tool" >/dev/null || {
        echo "ERROR: Missing executable: $tool" >&2
        exit 1
    }
done

if [[ -e "$OUTDIR" || -L "$OUTDIR" ]]; then
    echo "ERROR: Reference directory already exists: $OUTDIR" >&2
    exit 1
fi

# 4. Prepare reference directory
mkdir -p "$OUTDIR"

ln -s "$FASTA" "${OUTDIR}/genome.fa"
ln -s "$ANNOT" "${OUTDIR}/transcripts.gtf"

# 5. Build IRFinder reference and STAR index
IRFinder -m BuildRefProcess \
    -r "$OUTDIR" \
    -t "$THREADS" \
    -j 99

echo "IRFinder reference completed: $OUTDIR"
