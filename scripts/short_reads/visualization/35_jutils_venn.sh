
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Jutils Venn diagrams
# Adapted from the instructor's com.jutils-venn script
# Compare rMATS JC/JCEC separately with MntJULiP DSR
# Outputs: Common-filter and tool-specific-filter diagrams
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

: "${BASEDIR:?ERROR: BASEDIR is not defined.}"

# 2. Locate input files and Jutils
if [[ -d "${PROJECT_DIR}/data/Jutils/rMATS/Ctrl-vs-Test" ]]; then
    DEFAULT_INPUT_DIR="${PROJECT_DIR}/data/Jutils"
else
    DEFAULT_INPUT_DIR="${BASEDIR}/Jutils"
fi

INPUT_DIR="${JUTILS_DATA_DIR:-$DEFAULT_INPUT_DIR}"
OUTBASE="${JUTILS_OUTPUT_DIR:-${BASEDIR}/Jutils/Venn}"
JUTILS="${JUTILS_PY:-${HOME}/software/Jutils/jutils.py}"
DSR_TSV="${INPUT_DIR}/MntJULiP/Ctrl-vs-Test/mntjulip_DSR_results.tsv"

SELECTION="all"

case "${1:-}" in
    "") ;;
    --only-jc) SELECTION="JC" ;;
    --only-jcec) SELECTION="JCEC" ;;
    *)
        echo "Usage: $0 [--only-jc|--only-jcec]" >&2
        exit 1
        ;;
esac

[[ $# -le 1 ]] || {
    echo "ERROR: Too many arguments." >&2
    exit 1
}

[[ -f "$JUTILS" ]] || {
    echo "ERROR: Jutils not found: $JUTILS" >&2
    exit 1
}

[[ -s "$DSR_TSV" ]] || {
    echo "ERROR: Missing TSV: $DSR_TSV" >&2
    exit 1
}

# 3. Run Venn diagrams with logs
run_venn() {
    local method="$1"
    local mode="$2"
    local list_file="$3"
    local outdir="${OUTBASE}/${method}/${mode}"
    local prefix="rmats_${method}_mntjulip_DSR_${mode}"
    local log="${outdir}/${prefix}.log"
    shift 3

    mkdir -p "$outdir"

    local -a cmd=(
        python3 "$JUTILS" venn-diagram
        --tsv-file-list "$list_file"
        --out-dir "$outdir"
        --prefix "$prefix"
        "$@"
    )

    echo "Generating Venn: rMATS ${method} vs MntJULiP DSR (${mode})"

    if {
        echo "Started: $(date -Is)"
        echo "Method: rMATS ${method} vs MntJULiP DSR"
        echo "Filter mode: ${mode}"
        echo "Input list: ${list_file}"
        cat "$list_file"
        printf 'Command:'
        printf ' %q' "${cmd[@]}"
        printf '\n'
        "${cmd[@]}"
        echo "Finished: $(date -Is)"
    } > "$log" 2>&1; then
        echo "Completed: ${outdir}"
    else
        echo "ERROR: Venn failed. Log: $log" >&2
        tail -n 25 "$log" >&2
        return 1
    fi
}

# 4. Prepare file lists as in the instructor's examples
run_method() {
    local method="$1"
    local rmats_tsv="${INPUT_DIR}/rMATS/Ctrl-vs-Test/rmats_${method}_results.tsv"
    local listdir="${OUTBASE}/${method}/lists"
    local common_list="${listdir}/tsvfile.list"
    local specific_list="${listdir}/tsvfile.annot.list"

    [[ -s "$rmats_tsv" ]] || {
        echo "ERROR: Missing TSV: $rmats_tsv" >&2
        return 1
    }

    mkdir -p "$listdir"

    # Common thresholds are supplied on the command line.
    printf '%s\n%s\n' "$rmats_tsv" "$DSR_TSV" > "$common_list"

    # Per-program thresholds follow the instructor's annotated list format.
    printf "%s\t%s\t'%s'\n" \
        "$rmats_tsv" "rMATS_${method}" \
        "--q-val 0.05 --dpsi 0.05" > "$specific_list"

    printf "%s\t%s\t'%s'\n" \
        "$DSR_TSV" "MntJULiP_DSR" \
        "--p-val 0.05 --q-val 1.0 --dpsi 0.05" >> "$specific_list"

    local errors=0

    # Apply the same filters to both programs
    run_venn "$method" "common" "$common_list" \
        --p-value 0.05 \
        --q-value 1.0 \
        --dpsi 0.05 || errors=$((errors + 1))

    # Apply filters calibrated for each program
    run_venn "$method" "specific" "$specific_list" \
        || errors=$((errors + 1))

    (( errors == 0 ))
}

failures=0

# 5. rMATS JC versus MntJULiP DSR
if [[ "$SELECTION" == all || "$SELECTION" == JC ]]; then
    run_method "JC" || failures=$((failures + 1))
fi

# 6. rMATS JCEC versus MntJULiP DSR
if [[ "$SELECTION" == all || "$SELECTION" == JCEC ]]; then
    run_method "JCEC" || failures=$((failures + 1))
fi

# 7. List generated diagrams
printf '\nGenerated Venn files:\n'

find "$OUTBASE" -type f \
    \( -name '*.png' -o -name '*.pdf' -o -name '*.txt' \) -print

if (( failures > 0 )); then
    echo "WARNING: $failures comparisons failed. Check logs." >&2
    exit 1
fi

echo "Jutils Venn diagrams completed."
