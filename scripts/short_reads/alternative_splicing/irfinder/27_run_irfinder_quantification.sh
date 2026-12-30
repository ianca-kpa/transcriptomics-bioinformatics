
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# IRFinder - Intron retention quantification
# Input: Name-sorted BAM files and IRFinder reference
# Output: Intron retention results for each sample
# ============================================================

# 1. Activate Conda environment
source "${HOME}/miniconda3/etc/profile.d/conda.sh"
conda activate irfinder

set -u

# 2. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

SORTED_DIR="${BASEDIR}/results-proj1/Sorted"
WORKDIR="${BASEDIR}/IRFinder"
IRFIDX="${BASEDIR}/reference/irfinder_starref"

THREADS=2

# 3. Validate input files and reference
command -v IRFinder >/dev/null || {
    echo "ERROR: IRFinder not found." >&2
    exit 1
}

for file in \
    "$IRFIDX/IRFinder/ref-cover.bed" \
    "$IRFIDX/IRFinder/ref-sj.ref"; do

    [[ -s "$file" ]] || {
        echo "ERROR: IRFinder reference is missing or incomplete: $file" >&2
        exit 1
    }
done

mkdir -p "$WORKDIR"

# 4. Quantify intron retention for each sample
bams=("$SORTED_DIR"/*.so.bam)

[[ -f "${bams[0]}" ]] || {
    echo "ERROR: No name-sorted BAM files found." >&2
    exit 1
}

for bam in "${bams[@]}"; do
    sample="$(basename "$bam" .so.bam)"

    OUTDIR="${WORKDIR}/${sample}"
    LOG="${WORKDIR}/irfinder.${sample}.log"

    if [[ -e "$OUTDIR" || -e "$LOG" ]]; then
        echo "ERROR: Output already exists for $sample" >&2
        exit 1
    fi

    echo "Running IRFinder: $sample"

    if ! IRFinder -m BAM \
        -r "$IRFIDX" \
        -t "$THREADS" \
        -d "$OUTDIR" \
        "$bam" > "$LOG" 2>&1; then

        echo "ERROR: IRFinder failed for $sample" >&2
        tail -n 40 "$LOG" >&2
        exit 1
    fi
done

echo "IRFinder quantification completed!"
