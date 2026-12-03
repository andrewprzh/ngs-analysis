#!/bin/bash
# Run full 10x concatenated ONT simulation + barcode validation pipeline
# Override any variable via env: MODE=10x_v2 TEMPLATE_COUNT=100000 bash run_sim_10x_concat.sh
set -euo pipefail

# --- Parameters (all overridable via env) ---
MODE="${MODE:-10x}"            # 10x or 10x_v2
TEMPLATE_COUNT="${TEMPLATE_COUNT:-50000}"   # number of template FASTA entries
NANOSIM_READS="${NANOSIM_READS:-$TEMPLATE_COUNT}"  # number of ONT reads to simulate (default = TEMPLATE_COUNT)
TRANSCRIPTOME="${TRANSCRIPTOME:-/abga/work/andreyp/simulation/ref/GRCm38.transcriptome.fa}"
COUNTS="${COUNTS:-/abga/work/andreyp/simulation/ref/mouse_counts.tsv}"
BARCODES="${BARCODES:-/abga/work/andreyp/simulation/ref/3M-february-2018.txt}"
MODEL="${MODEL:-/abga/work/andreyp/simulation/models/ONT.Curio.4337_combined/training}"
NANOSIM="${NANOSIM:-/abga/work/andreyp/simulation/lrgasp-simulation/src/NanoSim/src/simulator.py}"
ISOQUANT_DIR="${ISOQUANT_DIR:-/home/andreyp/IsoQuant2}"
OUTDIR="${OUTDIR:-/abga/work/andreyp/simulation/data/10x_concat_${MODE}}"
NANOSIM_ENV="${NANOSIM_ENV:-nanosim}"
NANOSIM_THREADS="${NANOSIM_THREADS:-8}"

mkdir -p "$OUTDIR"
echo ">>> Output directory: $OUTDIR"

# --- Stage 1: Template creation ---
echo ">>> [1/4] Generating templates (mode=$MODE, count=$TEMPLATE_COUNT) ..."
python3 ~/ngs-analysis/barcode_detection/simulate_barcoded.py \
    --transcriptome "$TRANSCRIPTOME" \
    --counts        "$COUNTS" \
    --template_count "$TEMPLATE_COUNT" \
    --mode          "$MODE" \
    --barcodes      "$BARCODES" \
    --concatenate_templates \
    -o              "$OUTDIR/templates"
# Outputs: $OUTDIR/templates.templates.fasta
#          $OUTDIR/templates.template_counts.tsv

# --- Stage 2: ONT error simulation (NanoSim) ---
echo ">>> [2/4] Running NanoSim ..."
conda run -n "$NANOSIM_ENV" python "$NANOSIM" transcriptome \
    --ref_t        "$OUTDIR/templates.templates.fasta" \
    --exp          "$OUTDIR/templates.template_counts.tsv" \
    --model_prefix "$MODEL" \
    -n             "$NANOSIM_READS" \
    -b             guppy \
    -r             cDNA_1D \
    --no_model_ir \
    --aligned_only \
    --truncation_mode none \
    -t             "$NANOSIM_THREADS" \
    -o             "$OUTDIR/simulated"
# Output: $OUTDIR/simulated_aligned_reads.fasta

# --- Stage 3: Barcode detection with IsoQuant split mode ---
IQ_MODE="tenX_v3_split"
[[ "$MODE" == "10x_v2" ]] && IQ_MODE="tenX_v2_split"
echo ">>> [3/4] Running isoquant_detect_barcodes.py --mode $IQ_MODE ..."
python3 "$ISOQUANT_DIR/isoquant_detect_barcodes.py" \
    --input  "$OUTDIR/simulated_aligned_reads.fasta" \
    --mode   "$IQ_MODE" \
    --barcodes "$BARCODES" \
    -t 16 \
    -o       "$OUTDIR/detected"
# Outputs: $OUTDIR/detected.barcoded_reads.tsv
#          $OUTDIR/detected.split_reads.fasta  (auto-generated for split modes)

# --- Stage 4: Validation against ground truth ---
echo ">>> [4/4] Validating barcode recovery ..."
python3 "$ISOQUANT_DIR/misc/assess_barcode_quality.py" \
    --mode  "$IQ_MODE" \
    --input "$OUTDIR/detected.barcoded_reads.tsv"

echo ">>> Done. Results in $OUTDIR/"
