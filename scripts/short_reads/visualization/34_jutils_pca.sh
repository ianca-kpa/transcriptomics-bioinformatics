#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - PCA with Jutils
# Based on the instructor's com.jutils-pca workflow
# Input: rMATS JC/JCEC and MntJULiP DSR/DSA TSV files
# Output: Separate PCA plots and execution logs
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

: "${BASEDIR:?ERROR: BASEDIR is not defined.}"

# 2. Configure inputs and outputs
if [[ -d "${PROJECT_DIR}/data/Jutils/rMATS/Ctrl-vs-Test" ]]; then
    DEFAULT_INPUT_DIR="${PROJECT_DIR}/data/Jutils"
else
    DEFAULT_INPUT_DIR="${BASEDIR}/Jutils"
fi

INPUT_DIR="${JUTILS_DATA_DIR:-$DEFAULT_INPUT_DIR}"
META_FILE="${JUTILS_META_FILE:-${PROJECT_DIR}/data/Jutils/Ctrl-vs-Test_meta.tsv}"
JUTILS="${JUTILS_PY:-${HOME}/software/Jutils/jutils.py}"
OUTBASE="${JUTILS_OUTPUT_DIR:-${BASEDIR}/Jutils/PCA}"

SELECTION="all"
UNSUPERVISED=false
TOP=1000

# 3. Parse optional arguments
while (($#)); do
    case "$1" in
        --only-jc)   SELECTION="JC" ;;
        --only-jcec) SELECTION="JCEC" ;;
        --only-dsr)  SELECTION="DSR" ;;
        --only-dsa)  SELECTION="DSA" ;;
        --unsupervised) UNSUPERVISED=true ;;
        --top)
            [[ $# -ge 2 ]] || { echo "ERROR: --top requires a number." >&2; exit 1; }
            TOP="$2"
            UNSUPERVISED=true
            shift
            ;;
        *)
            echo "Usage: $0 [--only-jc|--only-jcec|--only-dsr|--only-dsa] [--unsupervised] [--top N]" >&2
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
[[ -s "$META_FILE" ]] || { echo "ERROR: Metadata not found: $META_FILE" >&2; exit 1; }
mkdir -p "$OUTBASE"

# 4. Prepare a DSR copy with unique group labels
prepare_dsr_copy() {
    local input="${INPUT_DIR}/MntJULiP/Ctrl-vs-Test/mntjulip_DSR_results.tsv"
    local output="${OUTBASE}/mntjulip_DSR_results_unique_groups.tsv"

    [[ -s "$input" ]] || {
        echo "ERROR: DSR TSV not found: $input" >&2
        return 1
    }

    awk -F '\t' '
        BEGIN { OFS = FS }
        /^#/ { print; next }
        $1 == "GeneName" {
            for (i = 1; i <= NF; i++) {
                if ($i == "GeneName") gene_col = i
                if ($i == "GroupID") group_col = i
                if ($i == "PSI") psi_col = i
            }
            if (!gene_col || !group_col || !psi_col) {
                print "ERROR: Required DSR columns are missing." > "/dev/stderr"
                exit 1
            }
            print
            next
        }
        {
            n = split($psi_col, values, ",")
            valid = 0
            for (i = 1; i <= n; i++) {
                value = values[i]
                gsub(/^[[:space:]]+|[[:space:]]+$/, "", value)
                if (value != "" && value != "nan" && value != "NaN" &&
                    value != "NA" && value != ".") {
                    valid = 1
                }
            }
            if (valid) {
                # Tag gene labels with the group ID; leave all measurements intact.
                $gene_col = $gene_col "__" $group_col
                print
            } else {
                excluded++
            }
        }
        END {
            print "Excluded DSR rows without valid PSI: " excluded + 0 > "/dev/stderr"
        }
    ' "$input" > "$output"

    [[ -s "$output" ]] || return 1
    printf '%s\n' "$output"
}

# 5. Generate PCA plots using the instructor's filters
run_pca() {
    local label="$1" input="$2" prefix="$3" dataset="$4"
    local mode="all"
    local -a filters=(--p-value 1.0 --q-value 1.0)

    [[ -s "$input" ]] || {
        echo "ERROR: Missing TSV: $input" >&2
        return 1
    }

    if [[ "$UNSUPERVISED" == true ]]; then
        mode="top${TOP}"
        filters=(--unsupervised --top "$TOP")
    elif [[ "$dataset" != "DSA" ]]; then
        filters+=(--dpsi 0.0)
    fi

    if [[ "$dataset" == "DSR" ]]; then
        filters+=(--aggregate)
    fi

    local outdir="${OUTBASE}/${prefix}_${mode}"
    local logfile="${outdir}/${prefix}_${mode}.log"
    mkdir -p "$outdir"

    local -a cmd=(
        python3 "$JUTILS" pca
        --tsv-file "$input"
        --meta-file "$META_FILE"
        "${filters[@]}"
        --label-point
        --out-dir "$outdir"
        --prefix "${prefix}_${mode}"
    )

    echo "Generating PCA: $label ($mode)"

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
        echo "ERROR: PCA failed for $label. Log: $logfile" >&2
        tail -n 25 "$logfile" >&2
        return 1
    fi
}

# 6. Run selected PCA analyses
failures=0

if [[ "$SELECTION" == "all" || "$SELECTION" == "JC" ]]; then
    run_pca "rMATS JC" \
        "${INPUT_DIR}/rMATS/Ctrl-vs-Test/rmats_JC_results.tsv" \
        "rmats_JC" "JC" || failures=$((failures + 1))
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "JCEC" ]]; then
    run_pca "rMATS JCEC" \
        "${INPUT_DIR}/rMATS/Ctrl-vs-Test/rmats_JCEC_results.tsv" \
        "rmats_JCEC" "JCEC" || failures=$((failures + 1))
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "DSR" ]]; then
    if dsr_input="$(prepare_dsr_copy)"; then
        run_pca "MntJULiP DSR" "$dsr_input" \
            "mntjulip_DSR_aggregated_unique" "DSR" || failures=$((failures + 1))
    else
        failures=$((failures + 1))
    fi
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "DSA" ]]; then
    run_pca "MntJULiP DSA" \
        "${INPUT_DIR}/MntJULiP/Ctrl-vs-Test/mntjulip_DSA_results.tsv" \
        "mntjulip_DSA" "DSA" || failures=$((failures + 1))
fi

# 7. List generated PCA plots
printf '\nGenerated PCA plots:\n'
find "$OUTBASE" -type f \( -name '*.png' -o -name '*.pdf' \) -print

if ((failures > 0)); then
    echo "WARNING: $failures PCA analyses failed. Check the logs." >&2
    exit 1
fi

echo "Jutils PCA completed."
