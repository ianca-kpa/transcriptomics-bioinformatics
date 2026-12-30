
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Jutils result conversion
# Adapted from the instructor's com.jutils-convert
#
# Inputs:
#   rMATS results directory
#   MntJULiP results directory (optional)
#
# Outputs:
#   Unified TSV files for Jutils visualization
# ============================================================

# 1. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

# 2. Read input directories
if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: $0 <rmats_dir> [mntjulip_dir]" >&2
    exit 1
fi

RMATS_DIR="$1"
MNTJULIP_DIR="${2:-}"

# 3. Locate Jutils
JUTILS_PY="${JUTILS_PY:-}"

if [[ -z "$JUTILS_PY" ]]; then
    for candidate in \
        "$HOME/software/Jutils/jutils.py" \
        "$HOME/Jutils/jutils.py" \
        "${PROJECT_DIR}/Jutils/jutils.py"; do

        if [[ -f "$candidate" ]]; then
            JUTILS_PY="$candidate"
            break
        fi
    done
fi

[[ -f "$JUTILS_PY" ]] || {
    echo "ERROR: Jutils not found." >&2
    echo "Set JUTILS_PY to the path of jutils.py." >&2
    exit 1
}

# 4. Set output directory
OUTBASE="${BASEDIR}/Jutils"
mkdir -p "$OUTBASE"

# 5. Convert rMATS results
[[ -d "$RMATS_DIR" ]] || {
    echo "ERROR: rMATS directory not found: $RMATS_DIR" >&2
    exit 1
}

OUT_RMATS="${OUTBASE}/rMATS/$(basename "$RMATS_DIR")"

mkdir -p "$OUT_RMATS"

echo "Converting rMATS results..."

python3 "$JUTILS_PY" convert-results \
    --rmats-dir "$RMATS_DIR" \
    --out-dir "$OUT_RMATS"

echo "rMATS conversion completed: $OUT_RMATS"

# 6. Convert MntJULiP results (optional)
if [[ -n "$MNTJULIP_DIR" ]]; then

    [[ -d "$MNTJULIP_DIR" ]] || {
        echo "ERROR: MntJULiP directory not found: $MNTJULIP_DIR" >&2
        exit 1
    }

    OUT_MNTJULIP="${OUTBASE}/MntJULiP/$(basename "$MNTJULIP_DIR")"

    mkdir -p "$OUT_MNTJULIP"

    echo "Converting MntJULiP results..."

    python3 "$JUTILS_PY" convert-results \
        --mntjulip-dir "$MNTJULIP_DIR" \
        --out-dir "$OUT_MNTJULIP"

    echo "MntJULiP conversion completed: $OUT_MNTJULIP"
fi

# 7. List generated files
echo
echo "Generated TSV files:"

find "$OUTBASE" -type f -name "*.tsv" -print

echo
echo "Jutils conversion completed!"
