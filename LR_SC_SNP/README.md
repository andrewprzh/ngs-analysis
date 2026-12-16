# LR_SC_SNP: somatic variants in long-read single-cell and spatial RNA

A proof-of-concept caller built on top of IsoQuant. It works in two phases:

1. **Raw calls** (`call_variants.py`): simple UMI-level counts with hard cut-offs, tuned for recall.
2. **Pattern filters**: does a variant follow a cell type (`celltype_filter.py`) or a spatial pattern (`spatial_filter.py`)?
   These remove most false raw calls.

The idea: bulk callers (Clair3-RNA, ClairS-TO) miss everything below about 5–10% pseudobulk VAF. In single-cell or spatial
data a rare variant becomes believable when separate cells carry it, and more so when the carriers form a pattern.
Calls are made on the whole-sample pseudobulk; per-group pseudobulks are not used, since spatial patterns need not
follow tissue regions.

Status (2026-10-31): benchmarked on simulated ONT data (10x, 10x with cell types, Visium HD); not yet run on real data.
Nothing is committed yet (IsoQuant branch `umi_groups_output`, these scripts).

## 0. IsoQuant
Run IsoQuant in single-cell or spatial mode with `--large_output read_info umi_groups`.
`umi_groups` lists the reads of every UMI deduplication group, and is available on the IsoQuant branch `umi_groups_output`.

Example for simulated ONT 10x data that is already aligned:
```
isoquant.py --reference genome.fa --genedb genes.db --complete_genedb --bam reads.bam --data_type nanopore \
    --mode tenX_v3 --split_molecules false --barcode_whitelist whitelist.tsv \
    --large_output read_info umi_groups -t 16 -o OUT --prefix SAMPLE
```
- **Outputs used:** `SAMPLE.read_info.tsv.gz`, `SAMPLE.UMI_filtered.ED3.umi_groups.tsv.gz`, and the input BAM.
- **Aligning in IsoQuant:** if IsoQuant aligns FASTQ itself, use its BAM in `OUT/SAMPLE/aux/`, not the `_dedup_` or `_tagged_` ones.
- **Spatial modes:** IsoQuant writes a dense RNA velocity loom for every barcode grouping. For Visium HD (11.2M barcodes)
  that is about 3.5 TB. It is being fixed in IsoQuant separately; use an IsoQuant version with the fix for spatial data.

## 1. Phase 1: `call_variants.py`
```
call_variants.py --read_info SAMPLE.read_info.tsv.gz --umi_groups SAMPLE.UMI_filtered.ED3.umi_groups.tsv.gz \
    --bam reads.bam --reference genome.fa -o PREFIX -t 16
```
- **Reads:**
  - Only reads assigned to a single gene are used (`--gene_assignment_types`).
  - The BAM must be the original one with all reads, not the deduplicated BAM. Several BAMs (e.g. two runs that
    IsoQuant processed as one experiment) can be given to `--bam`; they are read as one.
  - Only primary alignments are used. Exons reached only by supplementary alignments are not seen; see the open items.
- **Variants:**
  - SNVs, and indels up to `--max_indel_len` (10) bp.
  - Indels are left-aligned. Indels next to introns, clips or alignment ends are ignored.
- **One UMI is one piece of evidence.** A SNV molecule votes for the A, C, G or T present in strictly more than
  `--consensus` (default 0.5) of its covering reads. Every allele at the position uses the same denominator,
  including consensus bases below the discovery cutoff. Ties, ambiguous calls and deletions are excluded from SNV
  depth. Reads skipping the position in an intron supply no vote. For an indel, ALT requires the exact normalized
  event, REF requires continuous alignment across the allele, and both require observable A/C/G/T flanks outside
  all equivalent repeat placements. Substitutions can coexist with either indel state. A resolved overlapping
  indel (including one longer than the discovery limit) votes as competing. Unresolved observations within
  coverage count toward the consensus threshold. Indel VAF is ALT / (ALT + REF).
- **Reporting:** a variant is reported when all of these hold:
  - at least `--min_alt_umis` (10) alt molecules, from at least `--min_alt_barcodes` (10) barcodes;
  - VAF at least `--min_vaf` (0.005);
  - more alt molecules than sequencing errors explain: the binomial p-value of alt out of depth molecules, at the
    variant class's error rate, is at most `--max_error_pvalue` (1e-4).
- **Error classes:** SNVs by transcript-strand change; indels by type, length (1, 2, 3+) and homopolymer length (1–5, 6+).
  For a SNV, the binomial screen weights the source-to-alt class rates by the observed non-target consensus counts.
  An all-alt site uses the reference-to-alt rate. The `error_class` column identifies the reference-to-alt class
  and `error_rate` gives the effective rate used in the test.
- **Error rates** are estimated before calling, on random loci holding `--error_sample_fraction` (5%) of molecules:
  - only single-read molecules with an assigned transcript strand enter the error estimate;
  - each indel trial is one read at one normalized anchor for an insertion or deletion length class.
    The homopolymer class uses the full reference run containing the first base after the VCF anchor,
    including anchors inside runs. Insertions at a run start and inside a run use separate rates. A run-expanding
    single-base insertion normalizes to its run start. A deletion trial requires a possible left-normalized
    deletion of that class;
  - the calibration window extends from the left anchor through the right flank of every possible normalized
    motif in the length class. A read supplies either intact REF across the window or one same-class event with
    those outer flanks. This counts zero-error anchors and omits unresolved or competing read evidence.
    The 3+ class pools events of lengths 3 through `--max_indel_len` and counts each eligible read-anchor once.
    A particular allele can require less flanking sequence to genotype than its entire class requires to calibrate;
  - if any one indel allele reaches the likely-variant threshold, that entire anchor is removed once from
    its type and length class, including its ALT observations and intact REF trials;
  - alleles in at least 10% (and at least 3) of the reads at a position are left out as likely variants;
  - a class with fewer than 100 errors takes the rate of its closest pooled parent (e.g. `DEL:3+:hp6+` → `DEL:3+` → `DEL`);
  - for reruns, estimate a fresh table for each dataset and platform. Use `--error_rates` only with a compatible
    calibration method and maximum indel length;
  - the screen applies these single-read rates to molecule consensus counts. Errors shared by reads from one
    molecule can persist through consensus.
- **Why the error test:**
  - Without it, ONT errors (about 0.3–0.4% per specific substitution) give more than 10 alt UMIs from more than 10
    cells at any site deeper than about 3,000 UMIs. On the full 10x simulation that was 4.4M calls for about 6K true SNVs.
  - About 1M sites are tested per 20M-read dataset, so at p ≤ 1e-4 the error model alone predicts about 100 false calls.
  - The default was 1e-9 until 2026-10-31. It was relaxed because 1e-4 adds about 20% true calls on the cell-type
    simulation, and the cell-type filter removes nearly all the added false ones (see the benchmark).
- **Unreliable flags.** Nothing is removed; the column `unreliable` lists reasons to doubt a site, or `.`:
  - **`read_end`:** in at least `--end_fraction` (0.5) of the alt reads, the site is within `--end_distance` (20)
    aligned bases of an alignment end. Introns are skipped and soft clips don't count.
    - This catches adapter bases aligned past transcript ends: the TSO (ending in GGG) at the 5' end and the polyA at
      the 3' end. Nearly every full-length read then shows the "variant", so VAF approaches 100%.
  - **`editing`:** A>G (A-to-I) or C>T (C-to-U) on the transcript strand in at least half of the stranded alt
    molecules, i.e. genomic A>G or C>T in + strand molecules, T>C or G>A in − strand ones.
    - C>T was added on 2026-11-02, after recurring transcript C>T sites in 3′UTRs (Cpe, Pla2g7, Sparcl1) on
      Stereo-seq. C>T is also the most common somatic substitution, so this flag marks many real candidates too.
    - The strand is that of each molecule's assigned isoform (read_info), so overlapping genes on opposite strands
      are handled per molecule. The same rule sets `editing_like`.
  - **`homopolymer`:** an indel overlapping or next to (1 bp) a reference run of at least `--homopolymer_flag_len` (5)
    identical bases.
  - **Not included:** a "cluster" flag (other calls within 50 bp). It marked 60–90% of false calls in the simulation,
    but real somatic SNVs and editing sites can cluster.
- **Outputs:**
  - **`PREFIX.sites.tsv`:** one line per allele. Columns:
    - gene, alt genes, strand, transcript-strand change;
    - `editing_like`, `homopolymer_len` (the reference run at the site);
    - alt / depth / no-call UMIs, VAF, alt barcodes, covered barcodes;
    - error class, error rate and the error test's p-value;
    - `alt_end_fraction` (share of alt reads with the site within `--end_distance` of an alignment end);
    - `unreliable`;
    - genomic `A_umis`, `C_umis`, `G_umis`, `T_umis` (sum to SNV depth) and `deletion_umis` (the subset of SNV
      no-calls with a consensus deletion at that base). `ambiguous_umis` counts the remaining SNV no-calls,
      including ties and ambiguous query bases. On indel rows, `competing_umis` counts molecules voting for
      competing events, and `ambiguous_umis` counts unresolved molecules and ties. Together they sum to
      `no_call_umis`. The four base counts and `deletion_umis` apply only to SNVs.
  - **`PREFIX.barcode_counts.tsv.gz`:** variant, barcode, alt UMIs and depth UMIs, for every barcode with depth > 0.
  - **`PREFIX.error_rates.tsv`:** per class: errors, depth, excluded sites and rate, with pooled rates per type and length.
- **Algorithm.** Before forming loci, the caller scans each indexed BAM on chromosomes with retained molecules.
  It extends each gene's span from `read_info` to contain the primary alignments of all its retained UMI group
  members on the assigned chromosome, including members entirely outside their representative's span.
  Overlapping spans form one locus. All molecules covering a site are therefore considered together before
  applying any cutoff. The read-to-gene lookup for this scan is held one chromosome at a time.
  Each locus is then read up to three times:
  1. Count molecules with at least one alt read, an upper bound that selects the candidates.
  2. Compute the molecule consensus at the candidates: totals and alt molecules per barcode. Apply the cut-offs and the error test.
  3. Only for loci with reported sites: count depth per barcode, alt read positions and alt molecule strands at those sites.
  - Depth per barcode is left out of pass 2 on purpose. At deep loci, pass 1 keeps nearly every covered position
    (errors alone pass it), and almost every (candidate, barcode) pair is covered. Counting them all took most of the
    time and up to 50 GB per worker.
  - Before the alignment-boundary scan and multiallelic counting changes, the 20M-read 10x dataset took 35–50 min
    on 30 threads and the 50M-read Visium HD dataset about 2 h.

## 2. Phase 2 filters
- **All three filters take `--restrict_to SITES`:** only the variants also present in another call set are tested,
  and the correction runs over their tests only.
  - It is used for sites called on both PacBio and ONT of the same Stereo-seq slide, which sequenced the same cDNA
    (72% of S1 PacBio Cpe molecules have an exact barcode+UMI match in ONT).
  - Requiring both calls removes platform-specific sequencing errors and 25–45x of the ONT tests. On the first
    Stereo-seq run, this recovered 3–13 more region passers per ONT sample.
- **`celltype_filter.py`:** `--sites --barcode_counts --cell_types barcode_types.tsv -o PREFIX`.
  - The pooled discovery test compares alternate versus other callable UMIs in the type and all other typed
    units combined (one-sided Fisher). BH covers all eligible variant × type tests. `celltype_tests.tsv` and
    `celltype_sites.tsv` retain the test and best-type results. Sites with depth in only one type retain its counts.
  - Supply `--barcode_to_cell` to group constituent barcodes into cells or bins and define the analysis mask.
    Without a map, each barcode is a unit. Set `--unit_label` to describe the measurement (human Visium HD uses
    RCTD-labelled 8 µm bins). The sites table separates unmapped molecules from mapped, untyped molecules.
  - `PREFIX.celltype_evidence.tsv.gz` gives counts for every input variant and annotated type, including zero coverage,
    covered and alt-positive units, and the largest single unit's shares of alternate and total molecules.
    For the best type, `min_comparator_depth` includes zeros and `max_comparator_vaf` uses covered comparators.
    A pooled hit establishes enrichment versus pooled rest. For the report's descriptive restriction label, every
    other annotated type needs at least 20 callable molecules and at most 5% observed alternate fraction.
  - `PREFIX.celltype_models.tsv` describes each pooled BH hit. A per-unit beta-binomial mean/variance model estimates a
    common within-unit correlation by moments across the target and pooled rest. Units with higher depth receive
    less additional weight as the estimated correlation increases. The table gives both fitted fractions and their
    difference. Each group needs at least two covered units. If dispersion is unidentified, the table flags it.
  - Supply `--unit_blocks` (unit and block ID) or `--cell_coords` (unit, x, y). Coordinates split the tissue at the
    median of each axis, computed once across the coordinate table. The model is refit after omitting each occupied
    block. Output gives the number of estimable omissions, their minimum and maximum differences, and whether all
    blocks could be checked. These are descriptive sensitivity checks within a section. Only pooled BH sets `pass`.
- **`region_filter.py`:** `--sites --barcode_counts --barcode_regions TSV [--region_column N] [--cell_types TSV --types A,B] -o PREFIX`.
  - The same one-sided Fisher test as the cell-type filter, for pre-defined tissue regions: each region against all
    other regions. UMIs are pooled over the region, so it has more power than Moran's I.
  - The test is run once over all barcodes with a region, and once within each cell type: the type's barcodes in the
    region against the type's barcodes elsewhere. The within-type test keeps a region from standing out only because
    of its cell-type mix.
  - Each comparison needs at least `--min_depth` callable UMIs (default 1) on both sides within the same group.
    The input sites, optional overlap restriction, requested types and coverage define eligibility before testing.
  - BH runs separately across all eligible variant × region comparisons and all eligible variant × type × region
    comparisons. Within-type tests run regardless of the all-cell result. `family` identifies the adjustment in
    the detail table. A union of hits across families or separate full/overlap runs is exploratory.
  - Outputs: `PREFIX.region_tests.tsv`, `PREFIX.region_sites.tsv` (best region, significant regions) and
    `PREFIX.region_type_sites.tsv` (the same, written as `type:region`).
- **`spatial_filter.py`:** `--sites --barcode_counts --barcode_to_cell map.tsv (--cell_coords | --barcode_coords) -o PREFIX`.
  - The [GL261 D1 spatial workflow](workflows/gl261_d1/README.md) runs a resumable 9,999-draw test with early stopping and a full-family BH check.
  - Supply on-tissue coordinates. With cell coordinates, only barcodes mapped to those cells contribute. With
    barcode coordinates, only listed, mapped barcodes contribute. Counts are summed per cell before testing.
  - The testing family comprises all input variants (or the `--restrict_to` overlap) with callable depth in at
    least `--mincells` cells (default 50) and enough cells for `--k` distinct neighbours (default 10).
    There is no minimum number of high-alt cells. Uniform observed fractions still count in the family.
  - The fast screen uses one-sided analytic Moran's I on the covering cells' directed binary kNN graph.
    Analytic BH q below `--fdr` selects sites for the permutation test. Variable maps with undefined analytic
    variance go directly to that test. Uniform maps are screened out. The screen can miss focal signal.
  - Under the constant-fraction null, every callable UMI is equally likely to carry the variant. Each of the
    `--check_perm` draws (default one million) reallocates the observed total alternate UMIs without replacement
    among fixed per-cell depths. The tissue mask and graph stay fixed. Moran's I is recomputed for each draw
    (a uniform simulated map scores zero). The one-sided permutation p is (1 + draws at least as clustered as
    observed) / (1 + draws). Cell-type composition and extra variation between cells require separate assessment.
  - The final Benjamini–Hochberg correction uses permutation p for tested sites and 1 for every other eligible site.
    Only a tested site with `final_qvalue < --fdr` passes. The analytic `pvalue` and `qvalue` are screen diagnostics.
  - `PREFIX.spatial_sites.tsv` retains one row per input variant within the restriction. `status` is `tested`,
    `screened_out`, `ineligible` or `failed`. Only tested rows have a `perm_pvalue`. Ineligible sites have
    `NA` final q. Screened-out and failed sites have final q of 1. Failures are identified in the log.
    `edge_length_p95` and `edge_length_max` describe the graph distances in the supplied coordinate units,
    for auditing long links between covered locations. No distance cutoff is applied.
- **`make_bin_cells.py`:** groups grid barcodes into square bins as pseudo-cells, e.g. Visium HD 2 µm into 8 µm when
  there is no segmentation.
- **`make_cell_tables.py`:** the filter tables (`barcode2spot`, `barcode_types`, `barcode_to_cell`, `cell_coords`) for
  any platform, the general form of `make_stereo_cell_tables.py`.
  - Inputs: a cell annotation (CSV or TSV, columns named by options) and an optional barcode → cell map. Without the
    map a barcode is its own cell: single-cell, Visium spots, Visium HD 8 µm bins.
  - A cell is typed only if it is a singlet (`--singlet_column`), its type maps through `--type_map` and is in
    `--types`. Cells without a region (after `--region_map`, or in `--exclude_regions`) are dropped.
  - `--check_labeled_allinfo` fails the run when fewer than 99% of the reads of an earlier labelled allinfo
    (`TYPE_REGION`, barcode) get the same labels.
- **`visium_hd_spot_barcodes.py`:** replaces Visium HD `BC1|BC2` sequences in IsoQuant barcoded reads tables with 2, 8
  or 16 µm spot ids (spaceranger `barcode_seq_to_spots.tsv`). IsoQuant then deduplicates UMIs within spots of that
  size. `--check_allinfo` fails the run when fewer than 99% of the reads of an earlier allinfo get the same spot.

## 3. Running on real data (to be completed when the data is provided)
The first target is PacBio Kinnex long reads with Visium HD, from one mouse brain section (GRCm39, GENCODE vM36 basic).
The steps and inputs, as far as they are known now:
1. **IsoQuant:** branch `umi_groups_output` plus the loom fix, `--data_type pacbio_ccs --mode visium_hd`, the
   Visium HD barcode whitelists and `--large_output read_info umi_groups`.
   - Decide `--split_molecules`. Kinnex reads are already segmented by skera, and the simulations used `false`.
2. **Phase 1:** `call_variants.py` with defaults. The error rates are re-estimated from the data, since PacBio errors
   differ from ONT.
3. **Spatial filter** needs IsoQuant barcode → cell and cell → coordinates. For the existing real section:
   - IsoQuant reports Visium HD barcodes as `BC1|BC2` sequences. The spaceranger table
     `/abga/work/andreyp/data/visium/spaceranger/barcode_seq_to_2um.tsv` maps them to 2 µm bins (`s_002um_RRRRR_CCCCC`).
   - **Row and column are swapped in this table** (and in `barcode_seq_to_spots.tsv`) relative to the bin ids of the
     segmentation and the Zenodo labels. Use `visium_hd_spot_barcodes.py --transpose`.
     - Without the swap, 0.03% of V1_PB reads get the paper's spot, and marker genes are at background in every cell
       type.
     - With it, Plp1 reads are 78% in Oligo cells (19% of typed reads overall) and Slc17a7 reads 74% in ExciteNeuron
       (24%).
   - The segmentation `FromJustine/InDel_matrix_gen/Bin_to_Cell.csv`, in `/abga/work/andreyp/data/spatial_indel/`, maps
     2 µm bins (column `barcode`) to `cell_id`, with `in_nucleus` and `in_cell`. It has 77,759 cells.
   - `Cell_Labels.csv`, in the same folder, gives `cell_id → x, y, celltype`. About 47K cells are typed "other".
   - The two tables chain into `--barcode_to_cell` (IsoQuant barcode → cell_id) and `--cell_coords` (cell_id, x, y).
4. **Cell-type filter:** barcode → cell type, through the same chain.
5. **What to expect, and how to read the flags:**
   - RNA editing: A>G on the transcript strand, often clustered; flagged `editing`.
   - Adapter artifacts at transcript ends: `read_end`.
   - Homopolymer indels, which are PacBio's main error mode: `homopolymer`.
   - Germline differences from the reference: high VAF in all cells, so they should not pass the pattern filters.
   - Paralog mismapping: clusters of calls with identical alt counts. There is no flag for it yet.

### Runs (started 2026-11-02)
Each dataset has a driver, `snv/run_somatic.sh`, adapted from `/abga/work/andreyp/stereo/somatic/run_somatic.sh`,
with outputs and `REPORT.md` in the same `snv/` folder. The drivers reuse the old BAMs and barcode calls, and rerun
IsoQuant with the dataset's extended annotation.
- **Visium HD (Michielsen et al.)**, `/abga/work/andreyp/visium/isoquant/jan26/snv/`:
  - **Samples:** V1_PB, V1_ONT (the same section), V3_PB, V2_ONT. GTF: `Stereo.ALL.extended_annotation.gtf`.
  - **Labels** come from the Zenodo `visiumhd_data_analysis` folder.
    - V1 is segmented on 2 µm bins: `V1_barcode.CellID.tsv.gz` maps 3.5M bins to 77,759 cells. These are the same
      tables as Justine's `Bin_to_Cell.csv` and `Cell_Labels.csv` above.
    - V2 and V3 have no segmentation. Their `barcode.CellID` files only number the 8 µm bins, so the cells are 8 µm bins.
  - **UMIs are deduplicated as in the paper:** within 2 µm spots for V1 and within 8 µm bins for V2/V3. The raw
    `BC1|BC2` calls are converted with `visium_hd_spot_barcodes.py --transpose`.
  - **Types:** the paper's 4 types (Astro, ExciteNeuron, InhibNeuron, Oligo). The paper's labelled allinfo files
    put the other RCTD singlets (Dopaminergic, Vasc, Cholinergic, …) under "other".
  - **Filters:**
    - regions only for V2/V3 (V1 has none);
    - overlap (`--restrict_to`) only for V1_PB ↔ V1_ONT.
  - **Checks against the paper's files:** spot ids and labels agree for at least 99.99% of the checked reads.
- **Visium (Lebrigand et al.)**, `/abga/work/andreyp/analysis/spatial_lebrigand/snv/`:
  - **Samples:** CBS1 and CBS2, two sections of 55 µm spots. Mode `visium_5prime`; GTF:
    `Spatial.Lebrigand.extended_annotation.gtf`.
  - **Regions:** spot clusters are mapped to the 5 Stereo-seq regions (`cluster_to_region.tsv`, from
    `ct_files/CellTypes_All_All2`); "Outside" spots are dropped.
  - **Filters:** region and spatial (spot = cell). There is no cell-type filter, since a spot holds several cells.
- **10x single-nucleus human hippocampus (Joglekar et al.)**, `/abga/work/andreyp/analysis/sc_anoushka/partial_R1/snv/`:
  - **Samples:** f1–f3 and m1–m3, six donors. Mode `tenX_v3` on the old split-read BAMs; GRCh38; GTF:
    `SC.Joglekar.extended_annotation.gtf.gz`.
  - **Types:** the 16 clusters map to the 7 Zenodo types (`cluster_to_type.tsv`).
  - **Filters:** cell type only.

## 4. Benchmark on simulated data
- **Data:**
  - Datasets are in `/abga/work/andreyp/simulation/data/rna_variants`, made with
    `~/ngs-analysis/barcode_detection/simulate_barcoded_mutations.py` and NanoSim ONT R10 reads; see the README there.
  - The driver is `run_lr_sc_snp.sh DATASET [THREADS]` in that folder: IsoQuant, phase 1, evaluation, filters.
  - Outputs are in `DATASET/lr_sc_snp/`:
    - `calls.*`: the run at p ≤ 1e-9, before the flags existed;
    - `loose.*`: the 10x runs at p ≤ 1e-4 with flags, the current defaults (`sim_tools/run_loose_calls.sh`);
    - `loose.cutoffs.txt`: results per cut-off.
- **Results at the current defaults** (Visium HD was run at p ≤ 1e-9):

| dataset | SNV precision | SNV recall | indel precision / recall | phase 2 filter |
|---|---|---|---|---|
| 10x 5K, 20M reads, random carriers | 0.41 | 0.60 | no indels simulated | random cell-type labels: 0 pass |
| 10x HippSNf1, 20M reads, cell-type carriers | 0.24 | 0.28 | INS 0.35 / 0.26, DEL 0.09 / 0.27 | cell type: SNV precision 0.98, recall 0.26 |
| Visium HD, 50M reads, stripe carriers (p ≤ 1e-9) | 0.37 | 0.69 | no indels simulated | spatial: precision 0.996, 7,502 of 9,366 true calls pass; shuffled bins: 0 of 13,671 pass |

- **Recall by support:**
  - At p ≤ 1e-4, recall is at least 98.7% at ≥50 alt templates, 90–96% at 20–49 and 26–31% at 10–19 (10x and
    cell-type). Visium HD at p ≤ 1e-9: 98–99.7% at ≥50, 82% at 20–49.
  - Variants with fewer than 10 alt templates (62% of the cell-type truth, 32% of the 10x truth) are below the
    10-UMI cut-off by design.
  - About 37% of templates are never sequenced at the site (the simulator samples about one read per template), so a
    variant with 10–19 alt templates has only 6–11 alt molecules.
- **Error-test cut-off** (cell-type simulation; SNV recall in phase 1 and after the cell-type filter):

| p cut-off | SNV recall | after filter: recall / false SNVs | false DEL in phase 1 |
|---|---|---|---|
| 1e-9 | 0.225 | 0.219 / 70 | 1,903 |
| 1e-6 | 0.260 | 0.248 / 74 | 2,498 |
| 1e-4 | 0.279 | 0.263 / 75 | 3,631 |

- **False raw calls**, traced to their simulated templates through the read names (`sim_tools/screen_*.py`):
  - **Transcript ends:** about 45% of false SNVs. Adapter bases are aligned 1–15 bp past the transcript end (`read_end`).
  - **Paralogs:** about 43% of false SNVs and most false insertions. Reads from a paralog, e.g. in the Pcdha cluster,
    align inside an intron with about 12% mismatches (against about 3%) and give clusters of calls.
  - **Sequencing errors at deep sites:** mostly deletions at VAF around 1.5%, many in homopolymers (`homopolymer`).
  - **Templates match the genome** except for the adapters, so there is no reference-bias artifact.
  - **Flags at p ≤ 1e-4:** they mark 38% of false SNVs, 34% of false deletions and 19% of false insertions. Among true
    calls, 9% of SNVs are flagged (nearly all `editing`: random A>G is 1/12 of simulated SNVs), 5% of deletions, 3% of insertions.
- **Missed variants with ≥5 alt templates:**
  - Most fail the 10-UMI cut-off. The rest failed the old 1e-9 error test (VAF about 2% at depth 600–800) or the barcode cut-off.
  - About 2% of true variants have almost no reads: exons reached only by supplementary alignments in very long genes
    (Auts2, Cadm2, Nkain2), a paralog cluster at chr2:175 Mb, and the first or last 10 bp of transcripts.

## 5. Simulation tools (`sim_tools/`)
These are debugging and benchmark scripts for the simulated datasets, with hard-coded paths.
- **`screen_sites.py DATASET_DIR OUT_PREFIX [THREADS] [SITES_PER_GROUP]`** (1–2 h): traces the reads at sampled
  TP / FP / FN sites to their templates. It writes per-site and per-read features, the counts the caller would see,
  and the template funnel for true variants.
- **Summaries of the screen:**
  - `screen_summary.py PREFIX`: the recall funnel, the first failing cut-off and FP vs TP features;
  - `screen_mechanism.py PREFIX`: where false alt reads lie relative to their source transcript;
  - `screen_flags.py PREFIX`: shares of FP and TP calls marked by candidate flags.
- **`run_loose_calls.sh DATASET THREADS`:** reruns phase 1 and evaluation into `lr_sc_snp/loose.*`.
- **`eval_cutoffs.py DATASET_DIR CELL_TYPES`:** precision and recall per p cut-off, with and without flags and after
  the cell-type filter.
- **`hp_flag_check.py EVAL_SITES`:** homopolymer flag variants on labelled indel calls.
- **Negative control for the spatial filter:** `shuffle_coords.py` and `run_shuffled_spatial.sh` permute the 8 µm bin
  coordinates.

## 6. Open items
- **Supplementary alignments** are ignored, both here and in IsoQuant, which loses exons of very long genes.
- **Paralog mismapping** has no flag. Candidate signals from the simulation: alt reads noisier than ref reads, and
  low MAPQ.
- **Pass 1** could use a stricter bound. At deep loci nearly every covered position becomes a candidate.

## Environments
- **`call_variants.py`, `celltype_filter.py`, `eval_calls.py`:** pysam, numpy and scipy (`/usr/bin/python3` with the user site).
- **`spatial_filter.py`:** the conda env `splisofind` (`pip install SplIsoFind`; 0.1.8). Run it with `PYTHONNOUSERSITE=1`.
- **`sim_tools/screen_*.py`:** pandas in addition.
