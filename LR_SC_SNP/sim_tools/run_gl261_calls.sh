#!/usr/bin/env bash
# Run after IsoQuant --large_output read_info umi_groups, using native BC1|BC2 barcodes.
# Usage: run_gl261_calls.sh DATASET ISOQUANT_SAMPLE_PREFIX ORIGINAL_BAM [THREADS]
set -euo pipefail
dataset=${1%/}
prefix=$dataset/$(basename "$dataset")
iq=$2
bam=$3
threads=${4:-16}
lr=$(cd "$(dirname "$0")"/.. && pwd)
spatial_python=${SPATIAL_PYTHON:-$HOME/miniconda3/envs/splisofind/bin/python}
ref=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["reference"])' "$prefix.config.json")
genome=$ref/GRCm39.primary_assembly.genome.fa
groups=("$iq".UMI_filtered.ED*.umi_groups.tsv.gz)
if [[ ${#groups[@]} -ne 1 || ! -s ${groups[0]} ]]; then
    echo "Expected one IsoQuant UMI groups file for $iq" >&2
    exit 1
fi
out=$dataset/lr_sc_snp
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMBA_CACHE_DIR=${NUMBA_CACHE_DIR:-"$out/numba"} MPLCONFIGDIR=${MPLCONFIGDIR:-"$out/mpl"}
calls=$out/calls
if [[ ! -f $calls.done ]]; then
    python3 "$lr/call_variants.py" --read_info "$iq.read_info.tsv.gz" --umi_groups "${groups[0]}" \
        --bam "$bam" --reference "$genome" -o "$calls" -t "$threads" 2> "$calls.log"
    touch "$calls.done"
fi
evidence=(--sites "$calls.sites.tsv" --barcode_counts "$calls.barcode_counts.tsv.gz")
python3 "$lr/eval_calls.py" --truth "$prefix.variants.vcf" --truth_cell_counts "$prefix.variant_barcode_counts.tsv.gz" \
    "${evidence[@]}" --reference "$genome" -o "$calls.eval" > "$calls.eval.summary.txt"
python3 "$lr/region_filter.py" "${evidence[@]}" --barcode_regions "$prefix.barcode_types.tsv.gz" \
    --region_column 2 --cell_types "$prefix.barcode_types.tsv.gz" -o "$calls" > "$calls.region.log"
mapping=(--barcode_to_cell "$prefix.barcode_to_cell.tsv.gz" --cell_coords "$prefix.cell_coords.tsv")
python3 "$lr/celltype_filter.py" "${evidence[@]}" "${mapping[@]}" --cell_types "$prefix.barcode_types.tsv.gz" \
    --unit_label cell -o "$calls" > "$calls.celltype.log"
PYTHONNOUSERSITE=1 "$spatial_python" "$lr/spatial_filter.py" "${evidence[@]}" "${mapping[@]}" \
    --check_perm "${PERMUTATIONS:-9999}" -t "$threads" -o "$calls" 2> "$calls.spatial.log"
python3 "$lr/eval_filters.py" --eval_sites "$calls.eval.sites.tsv" --truth "$prefix.variants.vcf" \
    --celltype_sites "$calls.celltype_sites.tsv" --spatial_sites "$calls.spatial_sites.tsv" \
    > "$calls.filters.summary.txt"
