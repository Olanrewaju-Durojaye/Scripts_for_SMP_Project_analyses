#!/bin/bash

# ============================================================
# Umbrella-sampling PMF block-convergence analysis
#
# Reconstructs PMFs using progressively increasing amounts of
# accumulated production sampling from every successfully
# completed umbrella window:
#
#       2 ns, 4 ns, 6 ns, 8 ns, 10 ns
#
# The replica-specific -zprof0 value is extracted automatically
# from the final CHAPERONg-generated PMF.
#
# Original simulation files are NOT modified.
# ============================================================

set -e

TIMES=(2000 4000 6000 8000 10000)

OUTDIR="Block_Convergence"

FINAL_PMF="Data_Analysis_PMF/PMF_profile_XminYminAdjusted.xvg"

echo
echo "============================================================"
echo " Umbrella-sampling PMF block-convergence analysis"
echo "============================================================"
echo

# ------------------------------------------------------------
# Check required files
# ------------------------------------------------------------

for f in tpr_files.dat pullf_files.dat "$FINAL_PMF"; do
    if [ ! -f "$f" ]; then
        echo "ERROR: Required file '$f' not found."
        exit 1
    fi
done

# ------------------------------------------------------------
# Extract replica-specific zprof0 from original WHAM command
# ------------------------------------------------------------

ZPROF0=$(grep "gmx wham" "$FINAL_PMF" \
    | grep -- "-zprof0" \
    | sed -n 's/.*-zprof0[[:space:]]\+\([^[:space:]]\+\).*/\1/p' \
    | head -1)

if [ -z "$ZPROF0" ]; then
    echo "ERROR: Could not extract -zprof0 from $FINAL_PMF"
    exit 1
fi

echo "Replica-specific zprof0: $ZPROF0"
echo

# ------------------------------------------------------------
# Verify successful-window lists
# ------------------------------------------------------------

NTPR=$(wc -l < tpr_files.dat)
NPULL=$(wc -l < pullf_files.dat)

echo "Successfully completed umbrella windows:"
echo "  TPR entries:   $NTPR"
echo "  pullf entries: $NPULL"

if [ "$NTPR" -ne "$NPULL" ]; then
    echo "ERROR: tpr_files.dat and pullf_files.dat contain different numbers of entries."
    exit 1
fi

echo

mkdir -p "$OUTDIR"

# ------------------------------------------------------------
# Generate accumulated-sampling PMFs
# ------------------------------------------------------------

for TIME in "${TIMES[@]}"; do

    NS=$((TIME / 1000))

    BLOCKDIR="$OUTDIR/${NS}ns"
    DATADIR="$BLOCKDIR/pullf"

    mkdir -p "$DATADIR"

    echo "------------------------------------------------------------"
    echo "Preparing ${NS}-ns/window PMF"
    echo "------------------------------------------------------------"

    NEWLIST="$BLOCKDIR/pullf_${NS}ns.dat"
    : > "$NEWLIST"

    while IFS= read -r FILE; do

        if [ ! -f "$FILE" ]; then
            echo "ERROR: Cannot find umbrella pull file:"
            echo "       $FILE"
            exit 1
        fi

        BASENAME=$(basename "$FILE")
        OUTFILE="$DATADIR/$BASENAME"

        # Keep XVG metadata and only data points from time 0
        # through the requested accumulated sampling time.
        awk -v cutoff="$TIME" '
            /^[@#]/ {
                print
                next
            }
            NF >= 2 && $1 <= cutoff {
                print
            }
        ' "$FILE" > "$OUTFILE"

        echo "$OUTFILE" >> "$NEWLIST"

    done < pullf_files.dat

    echo "Running gmx wham using ${NS} ns/window..."

    gmx wham \
        -it tpr_files.dat \
        -if "$NEWLIST" \
        -o "$BLOCKDIR/PMF_${NS}ns.xvg" \
        -hist "$BLOCKDIR/hist_${NS}ns.xvg" \
        -unit kCal \
        -zprof0 "$ZPROF0"

    echo "Completed ${NS} ns/window."
    echo

done

# ------------------------------------------------------------
# Calculate PMF minima, maxima, and free-energy rise
# ------------------------------------------------------------

SUMMARY="$OUTDIR/block_convergence_summary.dat"

echo "# Accumulated umbrella-sampling convergence" > "$SUMMARY"
echo "# zprof0 = $ZPROF0 nm" >> "$SUMMARY"
echo "# Sampling_ns  PMF_min_kcalmol  PMF_max_kcalmol  Free_energy_rise_kcalmol" >> "$SUMMARY"

for TIME in "${TIMES[@]}"; do

    NS=$((TIME / 1000))
    PMF="$OUTDIR/${NS}ns/PMF_${NS}ns.xvg"

    MIN=$(awk '
        !/^[@#]/ && NF >= 2 {
            if (!seen || $2 < min) {
                min=$2
                seen=1
            }
        }
        END {print min}
    ' "$PMF")

    MAX=$(awk '
        !/^[@#]/ && NF >= 2 {
            if (!seen || $2 > max) {
                max=$2
                seen=1
            }
        }
        END {print max}
    ' "$PMF")

    RISE=$(awk -v min="$MIN" -v max="$MAX" \
        'BEGIN {printf "%.6f", max-min}')

    printf "%-12s %-18s %-18s %s\n" \
        "$NS" "$MIN" "$MAX" "$RISE" >> "$SUMMARY"

done

echo
echo "============================================================"
echo " Block-convergence analysis completed successfully"
echo "============================================================"
echo
echo "Replica-specific zprof0:"
echo "  $ZPROF0 nm"
echo
echo "PMFs:"
echo "  $OUTDIR/2ns/PMF_2ns.xvg"
echo "  $OUTDIR/4ns/PMF_4ns.xvg"
echo "  $OUTDIR/6ns/PMF_6ns.xvg"
echo "  $OUTDIR/8ns/PMF_8ns.xvg"
echo "  $OUTDIR/10ns/PMF_10ns.xvg"
echo
echo "Numerical summary:"
echo "  $SUMMARY"
echo
echo "Original simulation files were NOT modified."
echo
