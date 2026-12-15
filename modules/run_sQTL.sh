#!/bin/bash
#SBATCH --job-name=run_sQTL
#SBATCH --output=/home/zw529/donglab/data/target_ALS/QTL/run_sQTL_%j.out
#SBATCH --error=/home/zw529/donglab/data/target_ALS/QTL/run_sQTL_%j.err
#SBATCH --partition=week
#SBATCH --time=6-23:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G

set -euo pipefail
module load R

# ── Arguments ─────────────────────────────────────────────────────────
if [ $# -lt 1 ]; then
    echo "ERROR: Missing tissue argument."
    echo "Usage: EXPERIMENT=target_ALS|answer_ALS sbatch run_sQTL.sh \"Cerebellum\" [standard|interaction]"
    exit 1
fi

EXPERIMENT="${EXPERIMENT:-target_ALS}"
if [[ "$EXPERIMENT" != "target_ALS" && "$EXPERIMENT" != "answer_ALS" ]]; then
    echo "[ERROR] EXPERIMENT must be target_ALS or answer_ALS." >&2
    exit 1
fi

TISSUE="$1"
RUN_TYPE="${2:-standard}"
SUB_DIR="${SUB_DIR:-}"

if [[ "$RUN_TYPE" != "standard" && "$RUN_TYPE" != "interaction" ]]; then
    echo "ERROR: RUN_TYPE must be 'standard' or 'interaction'."
    exit 1
fi

TISSUE_DIR=$(echo "$TISSUE" | tr ' ' '_')

if [[ "$EXPERIMENT" == "answer_ALS" && "$TISSUE_DIR" != "iPSC_Motor_Neuron" ]]; then
    echo "[ERROR] AnswerALS runner currently supports iPSC_Motor_Neuron only." >&2
    exit 1
fi

echo "============================================"
echo "  Matrix sQTL run for tissue : $TISSUE"
echo "  Experiment                : $EXPERIMENT"
echo "  Mode                       : $RUN_TYPE"
echo "  $(date)"
echo "============================================"

# ── Paths ─────────────────────────────────────────────────────────────
BASE="/home/zw529/donglab/data/$EXPERIMENT"
PIPELINE="${QTL_PIPELINE:-/home/zw529/donglab/pipelines/scripts/QTL}"
PLINK="$BASE/QTL/plink"

INDIR="$BASE/$TISSUE_DIR/sQTL"
INTERACTION_VARIABLE="${INTERACTION_VARIABLE:-is_als}"
export INTERACTION_VARIABLE
if [[ "$INTERACTION_VARIABLE" == STMN2_z ]]; then
    [[ "$RUN_TYPE" == interaction && "$EXPERIMENT" == target_ALS ]] || { echo "ERROR: STMN2 requires Target ALS interaction mode" >&2; exit 1; }
    INDIR="$INDIR/STMN2_CE_results"
elif [[ "$INTERACTION_VARIABLE" != is_als ]]; then echo "ERROR: Unsupported interaction variable" >&2; exit 1; fi
COV_FILE="$INDIR/covariates_${TISSUE_DIR}_encoded.txt"

if [[ "$INTERACTION_VARIABLE" == STMN2_z ]]; then
    STMN2_ADJUST_DIAGNOSIS="${STMN2_ADJUST_DIAGNOSIS:-1}"
    [[ "$STMN2_ADJUST_DIAGNOSIS" == 0 || "$STMN2_ADJUST_DIAGNOSIS" == 1 ]] || { echo "ERROR: STMN2_ADJUST_DIAGNOSIS must be 0 or 1" >&2; exit 1; }
    export STMN2_ADJUST_DIAGNOSIS
    if [[ "$STMN2_ADJUST_DIAGNOSIS" == 1 ]]; then OUTDIR="$INDIR/interaction_results_filtered"; else OUTDIR="$INDIR/interaction_results_filtered_no_diagnosis"; fi
elif [ "$RUN_TYPE" == "interaction" ]; then
    OUTDIR="$INDIR/interaction_results"
else
    OUTDIR="$INDIR/results"
fi

mkdir -p "$OUTDIR"

# Input matrices
SNP_FILE="$INDIR/snp_${TISSUE_DIR}.txt"
SPLICING_FILE="$INDIR/splicing_${TISSUE_DIR}.txt"
SPLICING_LOC="$INDIR/splicing_location.txt"
SNP_LOC="$INDIR/snp_location.txt"
BIM="$PLINK/joint_all_chrs_filtered_bed.bim"

# Output files
OUTPUT_PREFIX="$OUTDIR/${TISSUE_DIR}_sQTL"
CIS_FILE="${OUTPUT_PREFIX}.cis.txt"

FDR_THRESH=0.05
TOP_N=1000000

# Render existing significant results first as a top-30 set, then as all pairs.
stmn2_render_plots() {
    export STMN2_RESULTS_FILE="${OUTPUT_PREFIX}.full_annotated.txt"
    [[ -s "$STMN2_RESULTS_FILE" && -s "${OUTPUT_PREFIX}.top_for_boxplot.txt" ]] || { echo "Missing existing STMN2 results or pair list" >&2; return 1; }
    for STMN2_PLOT_SET in top30 all; do
        export STMN2_PLOT_SET
        echo "[STMN2] Rendering $STMN2_PLOT_SET"
        Rscript "$PIPELINE/_sQTL_boxplot_LINEAR_CROSS.R" "${OUTPUT_PREFIX}.top_for_boxplot.txt" "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$SNP_LOC" "$OUTDIR" "$TISSUE_DIR"
    done
}
if [[ "${STMN2_PLOT_ONLY:-0}" == 1 ]]; then
    [[ "$INTERACTION_VARIABLE" == STMN2_z && "$RUN_TYPE" == interaction ]] || { echo "STMN2_PLOT_ONLY requires STMN2 interaction mode" >&2; exit 1; }
    stmn2_render_plots
    exit 0
fi

# ── Step 0: Pre-flight & Location Harmonization ───────────────────────
echo "[0] Verifying file existence and alignment..."

for f in "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$SPLICING_LOC" "$SNP_LOC" "$BIM"; do
    if [ ! -s "$f" ]; then
        echo "ERROR: File missing or empty: $f"
        exit 1
    fi
done

SPLICING_LOC_BAK="${SPLICING_LOC}.bak"
if [[ ! -f "$SPLICING_LOC_BAK" ]]; then
    cp "$SPLICING_LOC" "$SPLICING_LOC_BAK"
fi

if [[ "$EXPERIMENT" == "answer_ALS" ]]; then
    echo "[0.1] Matching splicing chromosome labels to SNP location labels..."

    SNP_CHR_STYLE=$(awk -F'\t' 'NR>1 && $2!="" {if ($2 ~ /^chr/) print "chr"; else print "plain"; exit}' "$SNP_LOC")
    if [[ -z "$SNP_CHR_STYLE" ]]; then
        echo "[ERROR] Could not determine chromosome naming from $SNP_LOC" >&2
        exit 1
    fi

    awk -F'\t' -v OFS='\t' -v style="$SNP_CHR_STYLE" '
        NR==1 { print; next }
        {
            sub(/^chr/, "", $2)
            if (style == "chr") $2 = "chr" $2
            print
        }
    ' "$SPLICING_LOC_BAK" > "${SPLICING_LOC}.tmp"
    mv "${SPLICING_LOC}.tmp" "$SPLICING_LOC"

    SHARED_CHR=$(comm -12 \
        <(awk -F'\t' 'NR>1 {print $2}' "$SNP_LOC" | sort -u) \
        <(awk -F'\t' 'NR>1 {print $2}' "$SPLICING_LOC" | sort -u) | wc -l)

    echo "      -> Shared chromosome labels: $SHARED_CHR"
    if [[ "$SHARED_CHR" -eq 0 ]]; then
        echo "[ERROR] SNP and splicing location files have no matching chromosome labels." >&2
        exit 1
    fi
else
    # Preserve the existing TargetALS location-label cleanup.
    echo "[0.1] Standardizing chromosome labels in splicing location file..."
    sed -E 's/\t(chr[0-9XY]+):([+-])\t/\t\1\t/g' \
        "$SPLICING_LOC_BAK" > "$SPLICING_LOC"
    echo "      -> Chromosome strings cleaned in $SPLICING_LOC"
fi

# Alignment guard
S_N=$(head -n 1 "$SNP_FILE" | awk -F'\t' '{print NF-1}')
SPL_N=$(head -n 1 "$SPLICING_FILE" | awk -F'\t' '{print NF-1}')
C_N=$(head -n 1 "$COV_FILE" | awk -F'\t' '{print NF-1}')

echo "Verification: SNPs($S_N), Splicing($SPL_N), Covs($C_N)"

if [[ "$S_N" -ne "$SPL_N" ]] || [[ "$S_N" -ne "$C_N" ]]; then
    echo "FATAL ERROR: Matrices are not aligned! SNP:$S_N, SPLICING:$SPL_N, COV:$C_N"
    exit 1
fi

python3 - "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" <<'PYALIGN'
import sys

headers = []
for path in sys.argv[1:]:
    with open(path) as f:
        headers.append(f.readline().rstrip("\n").split("\t")[1:])

if (
    not headers[0]
    or len(set(headers[0])) != len(headers[0])
    or not all(header == headers[0] for header in headers)
):
    raise SystemExit(
        "Donor IDs/order differ between genotype, splicing, and covariate matrices"
    )
PYALIGN

# ── Step 1: Run Matrix sQTL ───────────────────────────────────────────
echo "[1] Running Matrix sQTL..."

if [ "$RUN_TYPE" == "interaction" ]; then
    Rscript "$PIPELINE/_sQTL_LINEAR_CROSS.R" \
        "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$OUTPUT_PREFIX" "$SPLICING_LOC" "$SNP_LOC"
else
    Rscript "$PIPELINE/_sQTL.R" \
        "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$OUTPUT_PREFIX" "$SPLICING_LOC" "$SNP_LOC"
fi

# Strict FDR output for STMN2 interactions; keep raw Matrix eQTL FDR.
if [[ "$INTERACTION_VARIABLE" == STMN2_z ]]; then
    Rscript - "$CIS_FILE" "$OUTPUT_PREFIX" "$FDR_THRESH" <<'RSTMN2'
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); x <- fread(a[1]); prefix <- a[2]; threshold <- as.numeric(a[3])
if ("SNP" %in% names(x)) setnames(x,"SNP","snpid")
if ("gene" %in% names(x)) setnames(x,"gene","geneid")
if (!all(c("geneid","snpid","p-value","FDR") %in% names(x))) stop("Unexpected cis output columns")
y <- x[is.finite(FDR) & FDR < threshold][order(`p-value`)]
fwrite(x,paste0(prefix,".full_annotated.txt"),sep="\t")
fwrite(y,paste0(prefix,".FDR",threshold,".txt"),sep="\t")
fwrite(y[!duplicated(geneid)],paste0(prefix,".lead_snps.txt"),sep="\t")
fwrite(y[,.(geneid,snpid)],paste0(prefix,".top_for_boxplot.txt"),sep="\t")
message("STMN2 FDR-significant pairs: ",nrow(y))
RSTMN2
    stmn2_render_plots
    echo "STMN2 sQTL complete: $OUTDIR"
    exit 0
fi

# ── Step 2: Post-processing ───────────────────────────────────────────
echo "[2] Post-processing..."

if [ "$RUN_TYPE" == "interaction" ]; then
    Rscript "$PIPELINE/_sQTL_postprocess_LINEAR_CROSS.R" \
        "$CIS_FILE" "$SNP_LOC" "$SPLICING_LOC" "$OUTPUT_PREFIX" "$FDR_THRESH" "$TOP_N"
else
    Rscript "$PIPELINE/_sQTL_postprocess.R" \
        "$CIS_FILE" "$SNP_LOC" "$SPLICING_LOC" "$OUTPUT_PREFIX" "$FDR_THRESH" "$TOP_N"
fi

ANNOTATED_FILE="${OUTPUT_PREFIX}.full_annotated.txt"
LEAD_FILE="${OUTPUT_PREFIX}.lead_snps.txt"
TOP_PAIRS="${OUTPUT_PREFIX}.top_for_boxplot.txt"

# ── Step 3: Manhattan Plot ────────────────────────────────────────────
echo "[3] Generating Manhattan plot..."

if [ "$RUN_TYPE" == "interaction" ]; then
    STD_ANNOTATED="$INDIR/results/${TISSUE_DIR}_sQTL.full_annotated.txt"

    if [ ! -f "$STD_ANNOTATED" ]; then
        echo "FATAL ERROR: Interaction plotting requires baseline standard sQTL results."
        echo "Run standard mode first:"
        echo "sbatch $0 \"$TISSUE\" standard"
        exit 1
    fi

    Rscript "$PIPELINE/_sQTL_manhattan.R" \
        "$ANNOTATED_FILE" "$LEAD_FILE" "$OUTPUT_PREFIX" "$FDR_THRESH" "$RUN_TYPE" "$STD_ANNOTATED"
else
    Rscript "$PIPELINE/_sQTL_manhattan.R" \
        "$ANNOTATED_FILE" "$LEAD_FILE" "$OUTPUT_PREFIX" "$FDR_THRESH"
fi

# ── Step 3.5: Regional Locus Zoom ─────────────────────────────────────
if [ "$EXPERIMENT" = "answer_ALS" ]; then
    echo "[3.5] Generating AnswerALS regional locus zoom plots..."
    Rscript "$PIPELINE/_sQTL_regional_zoom.R" "$TISSUE_DIR" "$RUN_TYPE"
elif [ -n "$SUB_DIR" ]; then
    echo "[3.5] Skipping standard regional locus zoom for stratified subfolder runs."
else
    echo "[3.5] Generating regional locus zoom plots..."
    Rscript "$PIPELINE/_sQTL_regional_zoom.R" "$TISSUE_DIR" "$RUN_TYPE"
fi

# ── Step 4: Boxplots ──────────────────────────────────────────────────
echo "[4] Generating boxplots for all significant SNPs..."

if [ "$RUN_TYPE" == "interaction" ]; then
    Rscript "$PIPELINE/_sQTL_boxplot_LINEAR_CROSS.R" \
        "$TOP_PAIRS" "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$SNP_LOC" "$OUTDIR" "$TISSUE_DIR"
else
    Rscript "$PIPELINE/_sQTL_boxplot.R" \
        "$TOP_PAIRS" "$SNP_FILE" "$SPLICING_FILE" "$COV_FILE" "$SNP_LOC" "$OUTDIR" "$TISSUE_DIR"
fi

# ── Step 5: Cleanup Directory Sprawl ──────────────────────────────────
if [ -d "${OUTPUT_PREFIX}" ]; then
    echo "[5] Cleaning up redundant subdirectories..."
    mv "${OUTPUT_PREFIX}"/* "$OUTDIR/" 2>/dev/null || true
    rmdir "${OUTPUT_PREFIX}" 2>/dev/null || true
fi

# ── Final Summary ─────────────────────────────────────────────────────
echo "============================================"
echo "  Run complete for : $TISSUE (Mode: $RUN_TYPE)"
echo "  Experiment       : $EXPERIMENT"
echo "  All outputs saved to: $OUTDIR"
echo "  $(date)"
echo "============================================"
