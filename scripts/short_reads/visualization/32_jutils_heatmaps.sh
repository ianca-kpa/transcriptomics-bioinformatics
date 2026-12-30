#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Supervised heatmaps with Jutils
# Based on the instructor's com.jutils-heatmap script
# Inputs: rMATS JC/JCEC and MntJULiP DSR/DSA TSV files
# Outputs: Separate heatmaps and logs for each dataset
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

: "${BASEDIR:?ERROR: BASEDIR is not defined.}"

# 2. Locate Jutils input files
if [[ -d "${PROJECT_DIR}/data/Jutils/rMATS/Ctrl-vs-Test" ]]; then
    DEFAULT_WORKDIR="${PROJECT_DIR}/data/Jutils"
else
    DEFAULT_WORKDIR="${BASEDIR}/Jutils"
fi

WORKDIR="${JUTILS_DATA_DIR:-$DEFAULT_WORKDIR}"
META_FILE="${JUTILS_META_FILE:-${PROJECT_DIR}/data/Jutils/Ctrl-vs-Test_meta.tsv}"
JUTILS_SCRIPT="${JUTILS_PY:-${HOME}/software/Jutils/jutils.py}"

RMATS_DIR="${WORKDIR}/rMATS/Ctrl-vs-Test"
MNT_DIR="${WORKDIR}/MntJULiP/Ctrl-vs-Test"

# Run everything by default, or select one dataset to avoid reruns
SELECTION="all"
case "${1:-}" in
    "") ;;
    --only-jc)   SELECTION="JC" ;;
    --only-jcec) SELECTION="JCEC" ;;
    --only-dsr)  SELECTION="DSR" ;;
    --only-dsa)  SELECTION="DSA" ;;
    *)
        echo "Usage: $0 [--only-jc|--only-jcec|--only-dsr|--only-dsa]" >&2
        exit 1
        ;;
esac

[[ -f "$JUTILS_SCRIPT" ]] || {
    echo "ERROR: Jutils not found: $JUTILS_SCRIPT" >&2
    exit 1
}
[[ -s "$META_FILE" ]] || {
    echo "ERROR: Metadata not found: $META_FILE" >&2
    exit 1
}

# 3. Run Jutils and log parameters even if the tool is silent
run_heatmap() {
    local label="$1" input="$2" outdir="$3" prefix="$4"
    shift 4

    [[ -s "$input" ]] || {
        echo "ERROR: Missing TSV: $input" >&2
        return 1
    }

    mkdir -p "$outdir"
    local logfile="${outdir}/${prefix}.log"
    local -a cmd=(
        python3 "$JUTILS_SCRIPT" heatmap
        --tsv-file "$input"
        --meta-file "$META_FILE"
        --out-dir "$outdir"
        --prefix "$prefix"
        "$@"
    )

    echo "Generating heatmap: $label"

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
        echo "ERROR: $label failed. See $logfile" >&2
        tail -n 25 "$logfile" >&2
        return 1
    fi
}

# 4. Remove all-NA DSR PSI rows from a COPY, never from original TSV
prepare_dsr_copy() {
    local input="${MNT_DIR}/mntjulip_DSR_results.tsv"
    local output="${MNT_DIR}/mntjulip_DSR_results_valid_PSI.tsv"

    [[ -s "$input" ]] || {
        echo "ERROR: Missing DSR TSV: $input" >&2
        return 1
    }

    awk -F '\t' '
        BEGIN { OFS = FS }
        /^#/ { print; next }
        $1 == "GeneName" {
            for (i = 1; i <= NF; i++) {
                if ($i == "PSI") psi_col = i
            }
            if (!psi_col) {
                print "ERROR: PSI column not found" > "/dev/stderr"
                exit 1
            }
            print
            next
        }
        {
            n = split($psi_col, x, ",")
            valid = 0
            for (i = 1; i <= n; i++) {
                if (x[i] !~ /^(nan|NaN|NA|\.|)$/) {
                    valid = 1
                    break
                }
            }
            if (valid) print
            else excluded++
        }
        END {
            print "DSR rows excluded (all PSI missing): " excluded + 0 > "/dev/stderr"
        }
    ' "$input" > "$output"

    printf '%s\n' "$output"
}

failures=0

# 5. rMATS: same instructor cutoffs for JC and JCEC
if [[ "$SELECTION" == "all" || "$SELECTION" == "JCEC" ]]; then
    run_heatmap "rMATS JCEC" "${RMATS_DIR}/rmats_JCEC_results.tsv" \
        "${RMATS_DIR}/H_JCEC" "rmats_JCEC" \
        --q-value 0.05 --dpsi 0.05 --pdf || failures=$((failures + 1))
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "JC" ]]; then
    run_heatmap "rMATS JC" "${RMATS_DIR}/rmats_JC_results.tsv" \
        "${RMATS_DIR}/H_JC" "rmats_JC" \
        --q-value 0.05 --dpsi 0.05 --pdf || failures=$((failures + 1))
fi

# 6. MntJULiP: retain the instructor's DSR and DSA workflows
if [[ "$SELECTION" == "all" || "$SELECTION" == "DSR" ]]; then
    if DSR_CLEAN="$(prepare_dsr_copy)"; then
        run_heatmap "MntJULiP DSR" "$DSR_CLEAN" \
            "${MNT_DIR}/H_DSR" "mntjulip_DSR" \
            --p-value 0.05 --dpsi 0.05 --aggregate || failures=$((failures + 1))
    else
        failures=$((failures + 1))
    fi
fi

if [[ "$SELECTION" == "all" || "$SELECTION" == "DSA" ]]; then
    run_heatmap "MntJULiP DSA" "${MNT_DIR}/mntjulip_DSA_results.tsv" \
        "${MNT_DIR}/H_DSA" "mntjulip_DSA" \
        --p-value 0.05 --fold-change 2.0 || failures=$((failures + 1))
fi

# 7. Summary
if ((failures > 0)); then
    echo "WARNING: $failures heatmap analyses failed." >&2
    exit 1
fi

echo "Selected Jutils heatmaps completed."
