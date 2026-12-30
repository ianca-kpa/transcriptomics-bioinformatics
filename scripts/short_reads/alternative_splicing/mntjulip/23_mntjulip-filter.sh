
#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"
source "${PROJECT_DIR}/configs/paths.sh"

SWDIR="${MNTJULIP_SOFTWARE_DIR:-${HOME}/software/MntJULiP}"
FILTER_SCRIPT="${SWDIR}/filter_DSR_introns.py"
WORKDIR="${MNTJULIP_DIR}/Ctrl-vs-Test"

if [[ ! -f "$FILTER_SCRIPT" ]]; then
    echo "ERROR: MntJULiP filter script not found: $FILTER_SCRIPT" >&2
    exit 1
fi

if [[ ! -d "$WORKDIR" ]]; then
    echo "ERROR: MntJULiP results directory not found: $WORKDIR" >&2
    exit 1
fi

python3 "$FILTER_SCRIPT" \
    --dir "$WORKDIR" \
    --pvalue 0.05 \
    --qvalue 1.0 \
    --dpsi 0.05
