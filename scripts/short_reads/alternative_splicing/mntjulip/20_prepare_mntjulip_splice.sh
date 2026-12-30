
#!/usr/bin/env bash
set -eo pipefail

# ============================================================
# Module II - Prepare splice junction files for MntJULiP
# Input: STAR BAM files (6 samples)
# Output: .splice files and splice-list TSV
# Comparison: Month 1 vs Month 4
# ============================================================

# 1. Activate the MntJULiP Conda environment
CONDA_SH="${HOME}/miniconda3/etc/profile.d/conda.sh"

if [[ ! -f "$CONDA_SH" ]]; then
    echo "ERROR: Conda initialization not found: $CONDA_SH" >&2
    exit 1
fi

source "$CONDA_SH"

# Avoid reactivating an already active environment
if [[ "${CONDA_DEFAULT_ENV:-}" != "mj-cov" ]]; then
    conda activate mj-cov
fi

# Enable strict undefined-variable checking
# after Conda initialization
set -u


# 2. Load project paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

BAMDIR="$STAR_BAM_DIR"
WORKDIR="$MNTJULIP_DIR"
SPLICE_DIR="${WORKDIR}/splice"
SPLICE_LIST="${WORKDIR}/splicepaths.mntjulip.tsv"

mkdir -p "$SPLICE_DIR"


# 3. Locate the junc executable
MNTJULIP_HOME="${MNTJULIP_SOFTWARE_DIR:-${HOME}/software/MntJULiP}"

if [[ -x "${MNTJULIP_HOME}/bin/junc" ]]; then
    JUNC="${MNTJULIP_HOME}/bin/junc"
elif command -v junc >/dev/null 2>&1; then
    JUNC="$(command -v junc)"
else
    echo "ERROR: junc executable not found." >&2
    echo "Check: find \"${MNTJULIP_HOME}\" -type f -name junc" >&2
    exit 1
fi

echo "Using junc: $JUNC"


# 4. Define experimental samples
CTRL_IDS=(
    SRR3734796
    SRR3734797
    SRR3734798
)

TEST_IDS=(
    SRR3734820
    SRR3734824
    SRR3734825
)

ALL_IDS=("${CTRL_IDS[@]}" "${TEST_IDS[@]}")


# 5. Check BAM files before processing
for id in "${ALL_IDS[@]}"; do
    bam="${BAMDIR}/${id}_Aligned.sortedByCoord.out.bam"

    if [[ ! -s "$bam" ]]; then
        echo "ERROR: Missing or empty BAM: $bam" >&2
        exit 1
    fi
done


# 6. Clean up temporary files if execution fails
TEMP_FILE=""
TEMP_LIST=""

cleanup() {
    [[ -z "$TEMP_FILE" ]] || rm -f -- "$TEMP_FILE"
    [[ -z "$TEMP_LIST" ]] || rm -f -- "$TEMP_LIST"
}

trap cleanup EXIT


# 7. Extract splice junctions
for id in "${ALL_IDS[@]}"; do

    bam="${BAMDIR}/${id}_Aligned.sortedByCoord.out.bam"
    splice="${SPLICE_DIR}/${id}.splice"

    # Preserve previously generated files
    if [[ -s "$splice" ]]; then
        echo "SKIP: $splice already exists and is not empty."
        continue
    fi

    if [[ -e "$splice" ]]; then
        echo "ERROR: Existing empty file: $splice" >&2
        exit 1
    fi

    echo "Extracting junctions for $id ..."

    TEMP_FILE="$(mktemp "${SPLICE_DIR}/.${id}.splice.XXXXXX")"

    "$JUNC" "$bam" -a > "$TEMP_FILE"

    if [[ ! -s "$TEMP_FILE" ]]; then
        echo "ERROR: Empty splice output for $id." >&2
        exit 1
    fi

    mv -- "$TEMP_FILE" "$splice"
    TEMP_FILE=""

    echo "Created: $splice ($(wc -l < "$splice") lines)"
done


# 8. Generate MntJULiP splice-list (TSV)
TEMP_LIST="$(mktemp "${WORKDIR}/.splicepaths.XXXXXX")"

printf 'sample\tcondition\n' > "$TEMP_LIST"

# Control: Month 1
for id in "${CTRL_IDS[@]}"; do
    printf '%s\t%s\n' \
        "${SPLICE_DIR}/${id}.splice" \
        "Month1" >> "$TEMP_LIST"
done

# Test: Month 4
for id in "${TEST_IDS[@]}"; do
    printf '%s\t%s\n' \
        "${SPLICE_DIR}/${id}.splice" \
        "Month4" >> "$TEMP_LIST"
done

mv -- "$TEMP_LIST" "$SPLICE_LIST"
TEMP_LIST=""

echo
echo "Splice preparation completed!"
echo "Input list: $SPLICE_LIST"
echo

column -t -s $'\t' "$SPLICE_LIST" 2>/dev/null \
    || cat "$SPLICE_LIST"
