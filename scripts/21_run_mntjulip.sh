
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# Module II - MntJULiP: pairwise analysis
# Comparison: Month 1 vs Month 4
# Input: .splice files and TSV created by script 20
# Output: DSA and DSR results
# ============================================================

# 1. Activate the Conda environment

CONDA_SH="${HOME}/miniconda3/etc/profile.d/conda.sh"

if [[ ! -f "$CONDA_SH" ]]; then
    echo "ERROR: Conda initialization not found: $CONDA_SH" >&2
    exit 1
fi

source "$CONDA_SH"

if [[ "${CONDA_DEFAULT_ENV:-}" != "mj-cov" ]]; then
    conda activate mj-cov
fi

set -u


# 2. Load central project paths

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"

source "${PROJECT_DIR}/configs/paths.sh"

WORKDIR="${BASEDIR}/MntJULiP"
SPLICE_LIST="${WORKDIR}/splicepaths.mntjulip.tsv"
ANNOT="$REFERENCE_GTF"
RUN_PY="${HOME}/software/MntJULiP/run.py"

OUTDIR="${WORKDIR}/Ctrl-vs-Test"
LOG="${WORKDIR}/mntjulip.Ctrl_vs_Test.log"

THREADS=2


# 3. Check required inputs

for file in "$SPLICE_LIST" "$ANNOT" "$RUN_PY"; do
    if [[ ! -s "$file" ]]; then
        echo "ERROR: Missing or empty input: $file" >&2
        exit 1
    fi
done

# Check TSV header and experimental design
if ! awk -F '\t' '
    NR == 1 {
        if (NF != 2 || $1 != "sample" ||
            $2 != "condition") exit 1
        next
    }

    NF != 2 || $1 == "" ||
    ($2 != "Month1" && $2 != "Month4") {
        exit 1
    }

    {
        count[$2]++
        n++
    }

    END {
        if (n != 6 ||
            count["Month1"] != 3 ||
            count["Month4"] != 3) exit 1
    }
' "$SPLICE_LIST"; then
    echo "ERROR: Invalid splice-list format or groups." >&2
    exit 1
fi

# Check each .splice file
while IFS=$'\t' read -r splice condition; do

    [[ "$splice" == "sample" ]] && continue

    if [[ ! -s "$splice" ]]; then
        echo "ERROR: Missing or empty file: $splice" >&2
        exit 1
    fi

done < "$SPLICE_LIST"


# 4. Prevent accidental overwriting

if [[ -e "$OUTDIR" ]]; then
    echo "ERROR: Output directory already exists: $OUTDIR" >&2
    echo "Review or rename it before starting a new analysis." >&2
    exit 1
fi


# 5. Run MntJULiP

echo "MntJULiP comparison: Month1 vs Month4"
echo "Input list: $SPLICE_LIST"
echo "Annotation: $ANNOT"
echo "Output: $OUTDIR"
echo "Threads: $THREADS"
echo "Log: $LOG"

if ! python "$RUN_PY" \
    --splice-list "$SPLICE_LIST" \
    --anno-file "$ANNOT" \
    --out-dir "$OUTDIR" \
    --num-threads "$THREADS" \
    > "$LOG" 2>&1; then

    echo "ERROR: MntJULiP failed." >&2
    tail -n 40 "$LOG" >&2
    exit 1
fi

echo "MntJULiP analysis completed!"
echo "Results saved in: $OUTDIR"
