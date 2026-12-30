
#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Module II - Validate RNA-seq alignments before rMATS
#
# Checks:
#   1. BAM integrity
#   2. Read length distribution
#   3. Single-end or paired-end alignment flags
#
# Available modes:
#   one_sample      : first N alignments from one sample
#   six_samples     : first N alignments from all six samples
#   full_file       : all alignments from one sample
#   all_samples_full: all alignments from all six samples
# ============================================================

# ------------------------------------------------------------
# 1. Analysis settings
# ------------------------------------------------------------

MODE="all_samples_full"

SAMPLE_ID="SRR3734796"
MAX_READS=10000

# ------------------------------------------------------------
# 2. Load project configuration
# ------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(git -C "$SCRIPT_DIR" rev-parse --show-toplevel)"

source "${PROJECT_DIR}/configs/paths.sh"

SAMTOOLS="/usr/bin/samtools"

# ------------------------------------------------------------
# 3. Validate dependencies
# ------------------------------------------------------------

[[ -x "$SAMTOOLS" ]] || {
    echo "ERROR: SAMtools not found: $SAMTOOLS" >&2
    exit 1
}

[[ "$MAX_READS" =~ ^[1-9][0-9]*$ ]] || {
    echo "ERROR: MAX_READS must be a positive integer." >&2
    exit 1
}

# ------------------------------------------------------------
# 4. Define samples
# ------------------------------------------------------------

SAMPLE_IDS=(
    SRR3734796
    SRR3734797
    SRR3734798
    SRR3734820
    SRR3734824
    SRR3734825
)

# ------------------------------------------------------------
# 5. Validate a BAM file
# ------------------------------------------------------------

check_bam() {
    local id="$1"
    local limit="$2"

    local bam="${STAR_BAM_DIR}/${id}_Aligned.sortedByCoord.out.bam"
    local -a statuses

    [[ -s "$bam" ]] || {
        echo "ERROR: Missing BAM: $bam" >&2
        return 1
    }

    "$SAMTOOLS" quickcheck -v "$bam" || {
        echo "ERROR: BAM integrity check failed: $bam" >&2
        return 1
    }

    echo
    echo "========================================"
    echo "Sample: $id"

    if (( limit == 0 )); then
        echo "Scope: complete BAM"
    else
        echo "Scope: first $limit primary mapped alignments"
    fi

    echo "BAM integrity: OK"
    echo "========================================"

    # Exclude unmapped, secondary and supplementary alignments.
    # Read lengths are based on SAM SEQ, not CIGAR reference span.
    # A full-file scan may take some time for large BAM files.

    set +e

    "$SAMTOOLS" view -F 2308 "$bam" |
    awk -v limit="$limit" '

        $10 != "*" {

            len = length($10)
            lengths[len]++

            total++
            sum_length += len

            if (total == 1 || len < min_len)
                min_len = len

            if (total == 1 || len > max_len)
                max_len = len

            # SAM FLAG bit 0x1 indicates a paired template.
            flag = $2 + 0

            if (flag % 2 == 1) {
                paired++

                if (int(flag / 64) % 2 == 1)
                    read1++

                if (int(flag / 128) % 2 == 1)
                    read2++
            } else {
                unpaired++
            }

            if (limit > 0 && total >= limit)
                exit
        }

        END {
            if (total == 0) {
                print "ERROR: No usable alignments found." \
                    > "/dev/stderr"
                exit 1
            }

            print ""
            print "Read length distribution:"

            for (len = min_len; len <= max_len; len++) {
                if (len in lengths) {
                    printf "  %d nt: %d (%.2f%%)\n",
                        len,
                        lengths[len],
                        100 * lengths[len] / total
                }
            }

            print ""
            print "Read length summary:"
            printf "  Minimum: %d nt\n", min_len
            printf "  Maximum: %d nt\n", max_len
            printf "  Mean: %.2f nt\n", sum_length / total
            printf "  Reads with 100 nt: %d (%.2f%%)\n",
                lengths[100],
                100 * lengths[100] / total

            print ""
            print "Sequencing layout (SAM flags):"
            printf "  Total primary mapped alignments: %d\n", total
            printf "  Paired: %d (%.2f%%)\n",
                paired, 100 * paired / total
            printf "  Unpaired: %d (%.2f%%)\n",
                unpaired, 100 * unpaired / total

            if (paired > 0) {
                printf "  First-in-pair: %d\n", read1
                printf "  Last-in-pair: %d\n", read2
            }

            print ""
            print "Interpretation:"

            if (paired == 0)
                print "  Consistent with SINGLE-END alignment."
            else if (unpaired == 0)
                print "  Consistent with PAIRED-END alignment."
            else
                print "  WARNING: Mixed paired/unpaired flags."

            if (length(lengths) == 1 && lengths[100] == total)
                print "  All inspected reads have length 100 nt."
            else
                print "  WARNING: Read lengths are not uniformly 100 nt."

            print ""
        }
    '

    statuses=("${PIPESTATUS[@]}")

    set -e

    if (( statuses[1] != 0 )); then
        echo "ERROR: AWK analysis failed: $id" >&2
        return 1
    fi

    if (( statuses[0] != 0 )); then
        if (( limit > 0 && statuses[0] == 141 )); then
            : # Expected SIGPIPE after reading a limited subset.
        else
            echo "ERROR: SAMtools failed: $id" >&2
            return 1
        fi
    fi
}

# ------------------------------------------------------------
# 6. Run selected mode
# ------------------------------------------------------------

case "$MODE" in

    one_sample)
        check_bam "$SAMPLE_ID" "$MAX_READS"
        ;;

    six_samples)
        for id in "${SAMPLE_IDS[@]}"; do
            check_bam "$id" "$MAX_READS"
        done
        ;;

    full_file)
        check_bam "$SAMPLE_ID" 0
        ;;

    all_samples_full)
        for id in "${SAMPLE_IDS[@]}"; do
            check_bam "$id" 0
        done
        ;;

    *)
        echo "ERROR: Invalid MODE: $MODE" >&2
        exit 1
        ;;
esac

echo
echo "Read validation completed."
