
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# MntJULiP - Multi-way comparison
# Input: .splice files and metadata TSV
# Output: Differential splicing results
# ============================================================

# 1. Activate Conda environment
source "${HOME}/miniconda3/etc/profile.d/conda.sh"
conda activate mj-cov

set -u

# 2. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

WORKDIR="$MNTJULIP_DIR"
RUN_PY="${HOME}/software/MntJULiP/run.py"
JUNC="${HOME}/software/MntJULiP/bin/junc"
ANNOT="$REFERENCE_GTF"

SPLICE_LIST="${PROJECT_DIR}/data/MntJULip/splicepaths.multi.mntjulip.tsv"

OUTDIR="${WORKDIR}/Multi-way"
LOG="${WORKDIR}/mntjulip.multi-way.log"
THREADS="${THREADS:-2}"

# 3. Validate input files
for file in "$SPLICE_LIST" "$ANNOT" "$RUN_PY"; do
    [[ -s "$file" ]] || {
        echo "ERROR: Missing input: $file" >&2
        exit 1
    }
done

# Check metadata: at least three experimental conditions
awk -F '\t' '
NR == 1 {
    if (NF != 2 || $1 != "sample" || $2 != "condition")
        invalid = 1
    next
}
{
    if (NF != 2 || $1 == "" || $2 == "" ||
        index($0, "\r") || seen[$1]++)
        invalid = 1

    groups[$2] = 1
    samples++
}
END {
    for (g in groups) n++
    if (invalid || samples < 3 || n < 3) exit 1
}
' "$SPLICE_LIST" || {
    echo "ERROR: Invalid multi-way metadata." >&2
    exit 1
}

# 4. Check or generate splice files
while IFS=$'\t' read -r splice condition; do
    [[ "$splice" == "sample" ]] && continue

    if [[ -s "$splice" ]]; then
        echo "Found splice file: $splice"
        continue
    fi

    id="$(basename "$splice" .splice)"
    bam="${STAR_BAM_DIR}/${id}_Aligned.sortedByCoord.out.bam"

    if [[ ! -s "$bam" ]]; then
        bam="${BASEDIR}/STAR/Multi/${id}_Aligned.sortedByCoord.out.bam"
    fi

    if [[ ! -s "$bam" ]]; then
        echo "ERROR: Missing BAM for $id" >&2
        exit 1
    fi

    [[ -x "$JUNC" ]] || {
        echo "ERROR: junc executable not found: $JUNC" >&2
        exit 1
    }

    mkdir -p "$(dirname "$splice")"

    echo "Generating splice file: $id"

    if ! "$JUNC" "$bam" -a > "${splice}.tmp"; then
        rm -f -- "${splice}.tmp"
        echo "ERROR: Failed to generate splice file for $id" >&2
        exit 1
    fi

    mv -- "${splice}.tmp" "$splice"

done < "$SPLICE_LIST"

# 5. Prevent overwriting
if [[ -e "$OUTDIR" || -L "$OUTDIR" ||
      -e "$LOG" || -L "$LOG" ]]; then
    echo "ERROR: Output already exists." >&2
    exit 1
fi

# 6. Run MntJULiP
echo "Running MntJULiP multi-way analysis..."

if ! python3 "$RUN_PY" \
    --splice-list "$SPLICE_LIST" \
    --anno-file "$ANNOT" \
    --out-dir "$OUTDIR" \
    --num-threads "$THREADS" \
    > "$LOG" 2>&1; then

    echo "ERROR: MntJULiP failed." >&2
    tail -n 40 "$LOG" >&2
    exit 1
fi

echo "MntJULiP analysis completed: $OUTDIR"
