#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Unsupervised Jutils heatmaps
# Based on the instructor's Jutils heatmap workflow
# Datasets: rMATS JC/JCEC and MntJULiP DSR/DSA
# Selection: top variable events (no statistical filtering)
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

: "${BASEDIR:?ERROR: BASEDIR is not defined.}"

# 2. Locate input files and tools
if [[ -d "${PROJECT_DIR}/data/Jutils/rMATS/Ctrl-vs-Test" ]]; then
    DEFAULT_INPUT_DIR="${PROJECT_DIR}/data/Jutils"
else
    DEFAULT_INPUT_DIR="${BASEDIR}/Jutils"
fi

INPUT_DIR="${JUTILS_DATA_DIR:-$DEFAULT_INPUT_DIR}"
META_FILE="${JUTILS_META_FILE:-${PROJECT_DIR}/data/Jutils/Ctrl-vs-Test_meta.tsv}"
JUTILS="${JUTILS_PY:-${HOME}/software/Jutils/jutils.py}"
OUTBASE="${JUTILS_OUTPUT_DIR:-${BASEDIR}/Jutils/Unsupervised}"
TOP=1000
SELECTION="all"

# 3. Optional arguments
while (($#)); do
    case "$1" in
        --only-jc)   SELECTION="JC" ;;
        --only-jcec) SELECTION="JCEC" ;;
        --only-dsr)  SELECTION="DSR" ;;
        --only-dsa)  SELECTION="DSA" ;;
        --top)
            [[ $# -ge 2 ]] || { echo "ERROR: --top requires a number." >&2; exit 1; }
            TOP="$2"
            shift
            ;;
        *)
            echo "Usage: $0 [--only-jc|--only-jcec|--only-dsr|--only-dsa] [--top N]" >&2
            exit 1
            ;;
    esac
    shift
done

[[ "$TOP" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: --top must be a positive integer." >&2
    exit 1
}
[[ -f "$JUTILS" ]] || { echo "ERROR: Jutils not found: $JUTILS" >&2; exit 1; }
[[ -s "$META_FILE" ]] || { echo "ERROR: Missing metadata: $META_FILE" >&2; exit 1; }

# 4. Generate one heatmap set per dataset
run_heatmap() {
    local label="$1" input="$2" prefix="$3" format="$4"
    local outdir="${OUTBASE}/${prefix}_top${TOP}"
    local logfile="${outdir}/${prefix}_top${TOP}.log"

    [[ -s "$input" ]] || { echo "ERROR: Missing input: $input" >&2; return 1; }
    mkdir -p "$outdir"

    local -a cmd=(
        python3 "$JUTILS" heatmap
        --tsv-file "$input"
        --meta-file "$META_FILE"
        --unsupervised --top "$TOP"
        --out-dir "$outdir"
        --prefix "${prefix}_top${TOP}"
    )
    [[ "$format" == "pdf" ]] && cmd+=(--pdf)

    echo "Generating unsupervised heatmap: $label"
    if {
        echo "Started: $(date -Is)"
        echo "Dataset: $label"
        echo "Input: $input"
        echo "Metadata: $META_FILE"
        printf 'Command:'; printf ' %q' "${cmd[@]}"; printf '\n'
        "${cmd[@]}"
    } > "$logfile" 2>&1; then
        echo "Finished: $(date -Is)" >> "$logfile"
        echo "Completed: $label -> $outdir"
    else
        echo "Failed: $(date -Is)" >> "$logfile"
        echo "ERROR: $label failed; see $logfile" >&2
        tail -n 20 "$logfile" >&2
        return 1
    fi
}

# 5. Create a DSR copy excluding records with no PSI values
prepare_dsr_copy() {
    local input="${INPUT_DIR}/MntJULiP/Ctrl-vs-Test/mntjulip_DSR_results.tsv"
    local output="${OUTBASE}/mntjulip_DSR_valid_PSI.tsv"

    [[ -s "$input" ]] || { echo "ERROR: Missing DSR TSV: $input" >&2; return 1; }
    mkdir -p "$OUTBASE"

    awk -F '\t' '
        BEGIN { OFS = FS }
        /^#/ { print; next }
        $1 == "GeneName" {
            for (i = 1; i <= NF; i++) if ($i == "PSI") psi_col = i
            if (!psi_col) { print "ERROR: PSI column missing" > "/dev/stderr"; exit 1 }
            print
            next
        }
        {
            n = split($psi_col, x, ",")
            valid = 0
            for (i = 1; i <= n; i++) {
                if (x[i] !~ /^(nan|NaN|NA|\.|)$/) { valid = 1; break }
            }
            if (valid) print
        }
    ' "$input" > "$output"

    printf '%s\n' "$output"
}

failures=0

# 6. Run JC and JCEC independently
if [[ "$SELECTION" == "all" || "$SELECTION" == "JC" ]]; then
    run_heatmap "rMATS JC" "${INPUT_DIR}/rMATS/Ctrl-vs-Test/rmats_JC_results.tsv" \
        "rmats_JC" pdf || failures=$((failures + 1))
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "JCEC" ]]; then
    run_heatmap "rMATS JCEC" "${INPUT_DIR}/rMATS/Ctrl-vs-Test/rmats_JCEC_results.tsv" \
        "rmats_JCEC" pdf || failures=$((failures + 1))
fi

# 7. Run MntJULiP DSR and DSA independently
if [[ "$SELECTION" == "all" || "$SELECTION" == "DSR" ]]; then
    if DSR_INPUT="$(prepare_dsr_copy)"; then
        run_heatmap "MntJULiP DSR" "$DSR_INPUT" \
            "mntjulip_DSR" png || failures=$((failures + 1))
    else
        failures=$((failures + 1))
    fi
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "DSA" ]]; then
    run_heatmap "MntJULiP DSA" "${INPUT_DIR}/MntJULiP/Ctrl-vs-Test/mntjulip_DSA_results.tsv" \
        "mntjulip_DSA" png || failures=$((failures + 1))
fi

# 8. Summary
find "$OUTBASE" -type f \( -name '*.pdf' -o -name '*.png' \) -print
if ((failures > 0)); then
    echo "WARNING: $failures heatmap analyses failed." >&2
    exit 1
fi
echo "Unsupervised Jutils heatmaps completed."
