
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# MntJULiP - Pairwise analysis without covariates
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
ANNOT="$REFERENCE_GTF"

SPLICE_LIST="${WORKDIR}/splicepaths.mntjulip.tsv"

OUTDIR="${WORKDIR}/Ctrl-vs-Test"
LOG="${WORKDIR}/mntjulip.Ctrl_vs_Test.log"
THREADS="${THREADS:-2}"

# 3. Validate input files
for file in "$SPLICE_LIST" "$ANNOT" "$RUN_PY"; do
    [[ -s "$file" ]] || {
        echo "ERROR: Missing input: $file" >&2
        exit 1
    }
done

# Check metadata: exactly two experimental conditions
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
    if (invalid || samples < 2 || n != 2) exit 1
}
' "$SPLICE_LIST" || {
    echo "ERROR: Invalid pairwise metadata." >&2
    exit 1
}

# Check referenced splice files
while IFS=$'\t' read -r splice rest; do
    [[ "$splice" == "sample" ]] && continue

    [[ -s "$splice" ]] || {
        echo "ERROR: Missing splice file: $splice" >&2
        exit 1
    }
done < "$SPLICE_LIST"

# 4. Prevent overwriting
if [[ -e "$OUTDIR" || -L "$OUTDIR" ||
      -e "$LOG" || -L "$LOG" ]]; then
    echo "ERROR: Output already exists." >&2
    exit 1
fi

# 5. Run MntJULiP
echo "Running MntJULiP pairwise analysis..."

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
