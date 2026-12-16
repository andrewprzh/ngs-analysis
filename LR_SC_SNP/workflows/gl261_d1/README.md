# GL261 D1 spatial permutation analysis

This directory contains the section-wide spatial workflow used for the GL261 D1 mouse brain report. The runner reads the joint 8 µm molecule counts, applies the caller’s Moran screen on tissue, then tests the selected alleles by reallocating molecules among the observed bin depths. The two sequencing fractions came from one library.

## Run or resume on the analysis host

The installed scripts live under `/abga/work/andreyp/mouse_brain_tumor/snv_o/scripts`. Run these commands from any directory.

```bash
out=/abga/work/andreyp/mouse_brain_tumor/snv_o
py=/home/andreyp/miniconda3/envs/splisofind/bin/python
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMBA_CACHE_DIR="$out/cache/numba" MPLCONFIGDIR="$out/cache/matplotlib"
bash "$out/scripts/run_spatial.sh"
"$py" -B "$out/scripts/check_spatial_permutations.py"
"$py" -B "$out/scripts/verify_spatial_results.py"
"$py" -B "$out/scripts/web_report/build_html.py"
/usr/bin/python3 -B "$out/scripts/web_report/pack_page.py"
```

For a fresh deployment, copy this directory’s `scripts/` into the D1 analysis directory, keeping the subdirectories. The screen expects `inputs/bin8_coords.tsv.gz`, `inputs/bin8_to_unit.tsv.gz` and the read-only sibling `../snv_a/lr_sc_snp/calls.{sites.tsv,barcode_counts.tsv.gz}`. The D1 runner uses the caller installation at `/abga/work/andreyp/analysis/SNV_spatial/ngs-analysis/LR_SC_SNP`. Its spatial implementation and tests are included in this repository. Validation and report rendering also use the existing D1 regional results, target-cell counts, report tables and figures. The downloadable full-resolution report is self-contained.

The screen and SQLite checkpoint reside in `spatial/perm9999/`. Use the installed scripts when resuming a checkpoint because its fingerprint includes the input paths, timestamps and code identity. Each candidate’s seed uses its original index in the production site list. The budget is 9,999 draws. Each simulated map preserves total allele count, each bin’s depth and the directed ten-nearest-neighbor graph.

The section-wide BH correction includes every coverage-eligible allele. Once 25 simulated maps reach the observed statistic in this dataset, that allele cannot pass even if every remaining draw falls below it. A stopped allele enters BH with p = 1. The output records its completed draws, exceedances and best possible final permutation p-value. Finished tests use the plus-one Monte Carlo p-value. The finalizer also checks the discovery decisions under the most favorable p-values for all stopped alleles.

## Verified D1 results

Of 162,038 eligible alleles, 8,020 entered permutations and 5,049 passed section-wide BH q < 0.05. Of 1,492 tumor-specific RNA sites, 1,383 also passed the spatial test. See `spatial/perm9999/bin8.spatial_sites.tsv` for the complete table and `web_report/index.html` for the six featured allele maps. The report displays regional enrichment and section-wide clustering separately.
