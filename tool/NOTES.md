# ContigSieve 0.3.0

ContigSieve is a reference-free metagenomic contig binner. Everything is implemented
from scratch in one C++17 source file (`src/contigsieve.cpp`), including the
DEFLATE/BGZF decoder used to read BAM files. It uses no external libraries, no
pre-trained or externally fitted models, and no embedded data. Every statistical model
is fitted at run time, on the assembly, depth table and BAMs being binned.

## Algorithm

### Features
- **Composition.** Counts of the 136 canonical tetranucleotides (a k-mer and its
  reverse complement are merged; windows containing non-ACGT symbols are skipped).
  Frequencies use a pseudocount of 0.5 per tetramer. Each frequency is divided by the
  square root of the assembly-wide frequency of that tetramer. Squared Euclidean distance
  between the scaled vectors is then a chi-square-like divergence (`D_tnf`).
- **Discriminant composition projection.** Run-time Fisher/LDA-style analysis:
  1. PCA of the between-contig covariance of the scaled TNF vectors (contigs >= 5 kb,
     or >= 2 kb if there are fewer than 50; a deterministic stride subsample of at
     most 20,000 contigs) gives a 20-dimensional subspace.
  2. Inside that subspace, the within-genome covariance is estimated from differences
     between the two end fragments of the same long contig, for all fragment lengths.
     Each length is normalised by its median distance. The estimate is shrunk toward
     its diagonal with weight `min(1, 2*20/npairs)` and ridge-regularised.
  3. After whitening, the 5 directions with the largest between/within variance ratio
     are kept (cyclic Jacobi eigen-decomposition implemented in the source). `D_proj`
     is the squared distance in this 5-dimensional space.

  This concentrates the between-genome signal (GC and a few other axes) that the
  136-dimensional distance dilutes.
- **Coverage.** For each sample, `x = log(mean_depth + 1)`. The variance of `x` is
  `ell * max(var, mean) / ((mean + 1)^2 * length) + eta0^2`. This follows the
  Lander-Waterman reasoning that the sampling variance of a contig mean is per-base
  variance times correlation length over contig length. `ell` is estimated on each input,
  not fixed. Each long contig (>= 4 kb, up to 4000) is paired with its nearest
  neighbour by composition (TNF + projection). Only "confident" pairs are used: both
  statistics within their q90 same-genome nulls, if at least 30 such pairs exist,
  otherwise all pairs. The lower quartile of `(x_i - x_j)^2 / (a_i + a_j)` divided by
  the chi-square(1) lower quartile (0.1015) gives `ell`, clamped to [30, 50000]. This
  adapts to short-read (`ell` ~ fragment length) and long-read (`ell` ~ read length)
  coverage noise without being told the technology. The confident-pair filter matters
  when genomes have few contigs, where nearest neighbours often belong to other genomes.
  `eta0 = 0.02`. On the dev set the estimate was 248-290 with 4 samples (158-260 for
  single samples); a truth-based check gave about 250-300.
- **Read links (from the BAMs in the manifest).**
  - Pair links: primary, mapped, paired reads with MAPQ >= 10 whose mate is on another
    contig. Both the read and its mate must lie within `edge` of an end of their contig.
    `edge` = 3 x the median insert of the first 20,000 proper pairs, clamped to
    [300, 3000]; the default is 1000.
  - Split-read links: the `SA` tag of primary reads with MAPQ >= 10. Both alignments
    must lie within `max(1000, read length + 500)` of an end of their contig. These are
    the link source for unpaired long reads (HiFi).
  - Link weights are summed over all BAMs. Unreadable BAMs, or a manifest containing
    `-`, simply give no links.
  - Thresholds adapt to depth. Let `med` be the median link weight over linked contig
    pairs; most of these pairs are true adjacencies. Then
    `link_min = max(3, 0.1 * med)` and `link_strong = max(3, 0.25 * med)`. On the dev
    data (median 10.5 with 4 samples, about 3 per single sample) both equal 3.
  - At most 2 GiB of compressed data is read per BAM (`--bam-budget-gb`). Beyond that
    the links are partial, which is still valid evidence.

### Null models calibrated on the input
For fragment lengths w in {1, 1.5, 2, 3, 5, 8, 12, 20, 35, 60, 100, 170, 300} kb, the
first and last w bases of contigs with length >= 3w form same-genome pairs. Up to 4000
pairs per length are kept by reservoir sampling (Algorithm R) with a fixed-seed
xorshift generator, so the sample is uniform over all eligible contigs, independent of
FASTA order, and deterministic. A length is used only if it has >= 25 pairs, so the long lengths only take
effect for assemblies with many long contigs (e.g. HiFi). Their
`D_tnf` and `D_proj` give empirical quantiles (q50, q90, q95, q99) as a function of w.
These are interpolated log-log, made monotone non-increasing in w, extrapolated below
1 kb, and held flat above the largest calibrated length. Two objects of lengths La and
Lb are evaluated at the effective length `Leff = 2 / (1/La + 1/Lb)`. If fewer than two
lengths can be calibrated, the TNF null falls back to the multinomial expectation
`1.3 * 270 / Leff`. 270 is 136-1 degrees of freedom times 2/Leff, and 1.3 is an
overdispersion factor. Quantile multipliers 1.8/2.2/3.2 (q90/q95/q99 relative to q50)
match the dev-set empirical null. The projection is disabled if its null cannot be
calibrated. For speed the quantile functions are tabulated on a 4096-point grid of
log(Leff).

### Compatibility test (contig or cluster vs contig or cluster)
A pair is compatible if all of the following hold:
1. Coverage: `Z/S = mean_s (x_a - x_b)^2 / (var_a + var_b + eta_c^2) <= chi2_S(0.999)/S`,
   with `eta_c = 0.04`.
2. Projected composition: `D_proj <= 2 * q99_proj(Leff)`.
3. Full composition: `D_tnf <= q99_tnf(Leff)`.

The ordering score is `D_tnf/q50 + D_proj/q50 + Z/S`, which is about 3 for a typical
same-genome pair. A cluster is summarised by summed TNF counts, total length and an
inverse-variance weighted coverage mean, so the same test applies to clusters.

### Clustering
1. **Candidate graph.** Every contig >= 1500 bp with depth (the "core", capped at the
   50,000 longest) is compared with every other core contig. Each keeps its 15
   lowest-score compatible neighbours.
2. **Gated centroid agglomeration.** Edges are processed in increasing score order with
   a lazy priority queue. On pop, the score is recomputed between the current clusters;
   if it got worse, the edge is re-queued (at most 8 times). Clusters merge only if the
   cluster-level test passes. This is centroid linkage with a statistical stopping rule.
   Because cluster summaries get more precise as clusters grow, chaining through noisy
   short contigs cannot merge two large clusters.
3. **Leave-one-out purification.** Each member of a cluster with >= 3 contigs is
   re-tested against its cluster with itself removed. Members that fail are ejected
   (they become singletons). This undoes early merges made while the centroid was still
   imprecise.
4. **Coverage-unique rescue (only with >= 3 samples).** A cluster or contig B
   (>= 5 kb) is merged into cluster A if all of the following hold:
   - A is the only cluster at least as large as B whose coverage matches B
     (`Z/S <= chi2_S(0.99)/S`);
   - B is at most 10% of A's length;
   - relaxed composition gates pass (projection 4x, TNF 2x the normal thresholds).

   This recovers compositionally atypical genomic islands.
5. **Link merges.** From here on every contig >= 1000 bp with depth is a "unit"
   (clusters, or singletons). Unit pairs are processed in decreasing link weight, for up
   to 6 rounds. A pair merges when all of the following hold:
   - it has >= `link_min` links;
   - those links are >= 60% of the smaller unit's links;
   - coverage is compatible: either the standard test passes, or the smaller unit is
     <= 5% of the larger and its coverage is uniformly higher by a factor in (1, 4].
     This is the collapsed-repeat case; with >= 2 samples the coverage shift must be
     consistent across samples (chi-square on the residuals);
   - relaxed composition passes (TNF 2x, projection 3x). This gate is skipped when the
     small unit (<= 5% of the partner) has >= `link_strong` links of which >= 80% go
     to the partner (rRNA operons and similar pieces whose composition is atypical).
6. **Link relocation.** A member of a multi-contig unit moves to another unit when it
   is <= 5% of that unit's length, has >= `link_strong` links of which >= 80% go there,
   and passes the same coverage test.
7. **Recruitment.** Singletons (short, ejected or unclustered contigs) are tested
   against all multi-contig units at stricter levels (TNF/projection q95, coverage
   p = 0.99). A contig joins only if the best unit passes and the second-best score is
   at least 2 units worse. Recruitment is vetoed if the contig has >= `link_min` links
   to a different unit.
8. **Output.** All units are written. Every remaining contig >= 1000 bp is written as
   its own singleton bin. Under this metric a singleton can only add
   `(len/genome)^2 >= 0` and never adds contamination. Bins are named by decreasing size.

### Determinism
The only pseudo-random step is the reservoir sampling of fragment pairs, which uses a
fixed-seed xorshift generator in FASTA order. Parallel loops (std::thread, interleaved
static partition) write to disjoint per-item slots. BGZF blocks are decompressed in parallel but consumed in file
order. Link candidates are sorted by (weight, key), and all other sorts and queue ties
are broken by index. The output is byte-identical across thread counts (checked: 1, 4
and 8 threads give the same md5 with BAMs; 1, 3 and 8 without).

## Workflow

- **Inputs:** `run.sh <contigs.fna> <depth.tsv> <bams_manifest> <out.tsv> <threads>`.
  - `depth.tsv` uses the jgi-style layout (contigName, contigLen, totalAvgDepth, then a
    mean and variance per sample; any number of samples). A table without any `-var`
    column is read as means only. A table with only the first three columns uses
    totalAvgDepth as one sample. If the table cannot be read at all, every contig is
    written as its own bin rather than failing.
  - The manifest lists one BAM per line, relative to the manifest's directory (absolute
    paths also work), or contains `-`. Index files are not needed. Index entries
    (`.bai`/`.csi`, on their own lines or after the BAM on the same line) are ignored.
- **Stages** (all in `src/contigsieve.cpp`, functions in brackets):
  1. FASTA parsing with tetramer, GC and end-fragment counting (`read_fasta`,
     `count_tnf`, `count_gc`).
  2. Depth parsing (`read_depth`).
  3. BAM link extraction (`read_manifest_links`, `read_bam_links`, `bgzf_stream`,
     `Inflater`, `Huffman`).
  4. Global TNF scaling (`tnf_scaled`) and the TNF null (`calibrate_tnf`).
  5. Discriminant projection and its null (`build_projection`, `jacobi_eigen`,
     `calibrate_proj`).
  6. Coverage-noise scale (`estimate_ell`).
  7. Candidate kNN graph, then gated agglomeration (`Model::compare`, `Model::absorb`).
  8. Purification, coverage-unique rescue, link merges, link relocation, recruitment.
  9. Output.
- **Output:** a TSV with `contig<TAB>bin_NNNNN`, one row per contig >= 1000 bp
  (duplicate FASTA IDs: the first record is used).
- **Source files:**
  - `run.sh`: entry point; builds first if the binary is missing.
  - `build.sh`: C++17 at -O3, output in `build/`. Compilers are tried in this order:
    `$CXX`, `/opt/nbb-agent-env/bin/g++`, `g++`, `c++`, `clang++`. Each is tried
    first with static libstdc++/libgcc and then without. The first success is used.
  - `src/contigsieve.cpp`: all logic.
  - `tool.json`, `NOTES.md`.

  An optional GC-difference gate exists (`--gc-mult`) but is off by default (see
  Development results).
- **Complexity:**
  - Candidate stage: O(n_core^2) comparisons. Coverage and the 5-dimensional projection
    gate reject most pairs before the 136-dimensional distance.
  - Recruitment: O(n_singletons * n_units).
  - BAM reading: linear in compressed size (bounded by the per-BAM budget).
  - Memory: about 1.8 KB per contig >= 1 kb (tetramer counts stored as float), about
    2.3 KB per core contig for cluster summaries, plus about 100-200 MB of BAM
    decompression buffers.

## References

These works informed the general ideas. No code was copied, called or linked.
- Kang DD, Froula J, Egan R, Wang Z. MetaBAT, an efficient tool for accurately
  reconstructing single genomes from complex microbial communities. PeerJ 2015;3:e1165.
  Also Kang DD et al. MetaBAT 2. PeerJ 2019;7:e7359. Ideas used: TNF plus abundance
  distances, a jgi-style depth table, graph-based clustering. Here the TNF model is
  calibrated on the input rather than on reference genomes.
- Alneberg J, et al. Binning metagenomic contigs by coverage and composition (CONCOCT).
  Nature Methods 2014;11:1144-1146. Idea used: joint composition and coverage features.
- Teeling H, et al. TETRA: a web-service and a stand-alone program for the analysis and
  comparison of tetranucleotide usage patterns. BMC Bioinformatics 2004;5:163.
- Nissen JN, et al. Improved metagenome binning and assembly using deep variational
  autoencoders (VAMB). Nature Biotechnology 2021;39:555-560. Background only.
- Lu YY, et al. COCACOLA: binning metagenomic contigs using sequence COmposition, read
  CoverAge, CO-alignment and paired-end read LinkAge. Bioinformatics 2017;33:791-798.
  Paired-end linkage as binning evidence is a known idea; the implementation here is
  independent.
- Fisher RA. The use of multiple measurements in taxonomic problems. Annals of Eugenics
  1936;7:179-188. Basis of the discriminant projection.
- Ledoit O, Wolf M. A well-conditioned estimator for large-dimensional covariance
  matrices. J Multivariate Analysis 2004;88:365-411. Idea of shrinkage (simplified,
  fixed-weight version).
- Lander ES, Waterman MS. Genomic mapping by fingerprinting random clones: a
  mathematical analysis. Genomics 1988;2:231-239. Basis of the coverage noise model.
- Wilson EB, Hilferty MM. The distribution of chi-square. PNAS 1931;17:684-688.
  Chi-square quantile approximation.
- Golub GH, Van Loan CF. Matrix Computations (cyclic Jacobi eigenvalue method).
- Deutsch P. RFC 1951, DEFLATE Compressed Data Format Specification 1.3 (1996).
  RFC 1952, GZIP file format. The SAM/BAM format specification (hts-specs, SAMv1),
  for the BGZF block layout, BAM record layout and `SA` tag. The decoder was written
  from these specifications.

## Development results

All measurements use only the supplied development set `../dev/mini` (187 contigs,
9.7 Mb, 6 genomes, 4 Illumina-like samples, 150 bp paired reads, insert about 300 bp,
four BAMs of about 30 MB each). Scores come from the supplied `../score.py`
(`score_points` = 100 x normalized GradeBins quality).

Configurations, all subsets of the supplied data (nothing simulated):
- `full`: everything; manifest with all 4 BAMs.
- `S1`..`S4`: the depth table restricted to one sample and a manifest with only that
  sample's BAM. This is the single-library case.
- `short*`: only contigs < 30 kb (109 contigs), with all 4 samples (`short4`) or with
  sample 1 or 3 only (`short1`, `short3`, each with its own BAM). This mimics a more
  fragmented assembly; links to removed contigs are ignored.
- Panel 2, `L*`: only the four AT-rich genomes (two *Prochlorococcus marinus* strains,
  *M. jannaschii*, *H. pylori*; 108 contigs), with 4 samples (`L4`) or one
  (`L1`, `L2`, `L3`, `L4s`).

Commands (from `work/`; the helper scripts live outside the submitted directory):
```
tools/mk.sh                     # copy binner/ to scratch/fresh and run build.sh there
scratch/fresh/run.sh ../dev/mini/contigs.fna ../dev/mini/depth.tsv ../dev/mini/bams out.tsv 8
python3 tools/score_run.py ../dev/mini out.tsv ../dev/mini      # wraps score.score_run
tools/panel.sh <tag> [contigsieve options]                      # panel 1 (8 configs)
tools/panel2.sh <tag> [contigsieve options]                     # panel 2 (5 configs)
```

### Current defaults (v0.3.0, as submitted)

Panel 1:

| config | score | split loss | contamination loss | missing loss |
|---|---|---|---|---|
| full (4 samples) | 99.241 | 0.759 | 0.000 | 0.000 |
| S1 | 99.901 | 0.099 | 0.000 | 0.000 |
| S2 | 98.394 | 1.212 | 0.360 | 0.033 |
| S3 | 99.396 | 0.568 | 0.004 | 0.032 |
| S4 | 99.117 | 0.851 | 0.000 | 0.032 |
| short4 | 87.790 | 12.210 | 0.000 | 0.000 |
| short1 | 86.519 | 7.072 | 0.010 | 6.398 |
| short3 | 87.102 | 12.898 | 0.000 | 0.000 |
| **mean** | **94.682** | | | |

Panel 2:

| config | score | split loss | contamination loss |
|---|---|---|---|
| L4 (4 samples) | 99.635 | 0.365 | 0.000 |
| L1 | 98.726 | 0.664 | 0.513 |
| L2 | 99.545 | 0.455 | 0.000 |
| L3 | 99.280 | 0.672 | 0.000 |
| L4s | 99.474 | 0.478 | 0.000 |
| **mean** | **99.332** | | |

Without BAM links (`--use-bams 0`, equivalent to a `-` manifest) the panel means are
92.044 (panel 1) and 96.935 (panel 2). Example: full 98.173, S1 96.688, short1
83.340, L1 96.578.

For reference, `singleton_points` (every contig its own bin) is 13.3 on the full set
and 24.0 on the short subset. The remaining contamination comes from three small
contigs (1.6, 1.7 and 5.0 kb; GC 0.48-0.63 inside genomes of GC 0.31-0.37,
rRNA-operon-like). Their composition and coverage resemble another genome, and they
have few or no read links.

Link quality check (truth used only for this check): over all 4 BAMs, 347 linked contig
pairs; 343 join contigs of the same genome. The 4 cross-genome pairs all carry weight
<= 2, below the merge minimum of 3.

Coverage-model calibration check (truth used only for this check; contigs >= 5 kb, 4
samples, `ell` = 289.9 as estimated by the tool):
- For each contig and sample, take the squared deviation of `x` from its genome's
  weighted mean, divided by the modelled sampling variance (without `eta0`).
- The per-genome medians of this ratio were 0.34-0.57, against a calibrated value of
  0.455 (the chi-square(1) median).
- Genome median depths on the dev set are 5-32x per sample. At much higher depth the
  `eta0`/`eta_c` floors (2% / 4% in log space) dominate. Their adequacy there, for
  example under GC-biased coverage, was **not measured**.

### Development history (panel-1 mean / panel-2 mean)
- v1, composition (136-d) + coverage gates, agglomeration, recruitment: 83.22 / not run.
  Single-sample short subsets scored 45.5 and 46.6, with 14-16 contamination points:
  low-GC genomes with similar coverage merged.
- Hard GC-difference gate (null calibrated like TNF): 80.04. It split genomes with GC
  islands at cluster scale, and the fragments mis-merged. Off by default.
- Discriminant projection, first version (full 136x136 within-covariance, no
  shrinkage): 63-70. It overfitted the fragment pairs. It was replaced by PCA-20 +
  shrinkage + all fragment lengths.
- Projection dimension / gate multiplier sweep: dim 4 / x2: 91.38; dim 5 / x2: 91.28;
  dim 4 / x2.5: 90.60; dim 6 / x2: 89.67; dim 3 / x2: 83.91; dim 8 / x2: 83.03;
  dim 4 / x3: 83.90. With only 6 genomes, single merge decisions cause these jumps, so
  the central setting (dim 5, x2) was chosen rather than the peak.
- Coverage-unique rescue (S >= 3): 91.25 → 91.48 (full 97.35 → 98.34).
- Leave-one-out purification before the rescue: 92.16 / 96.94. Ejection strictness
  x0.7: 91.62 / 96.83; x1.5: 91.48 / 96.94; x1.0 kept.
- Read-pair links (merges with relaxed composition): 93.80 / 99.28. Note: these runs
  used per-sample manifests for the single-sample configurations.
- Strong-link composition override and link veto in recruitment: 93.83 / 99.32.
- Link relocation: **94.50 / 99.32**.
- Split-read (`SA`) links and their end filter: unchanged on these Illumina data
  (94.50 / 99.32). They exist for long-read inputs and were not measured there.
- Confident-pair `ell` estimation: 94.52 / 99.27 (S1 contamination 0.34 → 0, L1
  0.27 → 0.51). Kept, because it is more robust when nearest neighbours cross genomes.
- Strong-link threshold (fixed values): 6 → 94.52 / 99.27; 4 → 94.53 / 99.30;
  3 → 94.68 / 99.33. It was then made depth-adaptive (`max(3, 0.25 * median link
  weight)`; equal to 3 on dev). This guards against spurious links growing with depth:
  **94.68 / 99.33** (current).
- Covariance subsample cap (20,000 contigs): no change on dev (fewer contigs).
- Reservoir sampling of fragment pairs: identical output on dev (fewer than 4000
  eligible contigs). The replacement path was exercised with a temporary build capped
  at 30 pairs per length: deterministic over repeated runs, q50 at 1 kb 0.345
  (vs 0.334 with all pairs), full-set score 98.575.
- Null lengths 100/170/300 kb: no change on dev (no length beyond 20 kb has 25 pairs
  there).
- Analytic TNF fallback recalibrated (previous factor 3.0 → 1.3, spreads
  1.35/1.5/1.8 → 1.8/2.2/3.2). It is only exercised by an extreme subset (contigs
  < 5 kb, 50 contigs): 4 samples 54.9 → 45.5, 1 sample 17.6 → 22.2 (contamination
  14.2 → 2.8). Kept because its constants now match the measured null.
- Other thresholds, measured on v1 before the projection existed, changed the mean by
  < 0.6 points: TNF q95 83.14, q90 82.86; coverage p 0.99 82.69, p 0.9999 83.19; core
  minimum length 1000 82.66, 2500 83.55.

### Runtime and memory (dev set, `/usr/bin/time`, binary prebuilt)
- Final version, with the 4 BAMs (125.5 MB compressed): 1.92 s wall on 1 thread,
  0.58 s on 8. Peak RSS 180-196 MB, mostly BAM decompression buffers.
- Before the decoder output-path optimisation: 2.92 s (1 thread), 1.17 s (4),
  0.90-0.94 s (8).
- Without BAMs (manifest `-`): 0.12 s wall on 8 threads, 7.3 MB peak RSS.
- BAM decoding: about 65 MB/s of compressed BAM per thread (my DEFLATE
  implementation), whole pipeline included.
- Pairwise comparison cost, from a temporary in-process benchmark that repeated the
  candidate stage 300 times on the 168 dev core contigs (benchmark code not submitted):
  36-39 ns/pair on 1 thread and 12 ns/pair wall on 8 threads (54-62 ns/pair before the
  quantile tables).
- **Extrapolation, not measured:** a 50,000-contig core would need about 2.5e9
  comparisons, roughly 90 s on 1 thread or 15-30 s on 8 threads, plus recruitment. A
  2 GiB BAM (the per-file budget) would take about 30 s on 1 thread to decode. Large inputs were not
  available for measurement.
- Build (`build.sh`, fresh copy, prefix g++): 7.2-7.4 s.

### Determinism
Identical output md5 for 1, 4 and 8 threads (with BAMs) and for repeated runs.

### Input robustness checks (dev files and subsets of them)
Every case below exited 0 and wrote a valid TSV:
- **FASTA:** a single contig; all contigs < 1 kb; duplicate FASTA IDs (187 unique rows).
- **Depth table:**
  - half of the rows missing;
  - means only, without `-var` columns;
  - only the first three columns;
  - header only;
  - missing file.
- **Threads argument:** not a number.
- **Manifest:**
  - a `-` manifest;
  - index entries mixed into it;
  - five entries together: a truncated BAM (first 5 MB of S1), a 20 kB BAM fragment,
    a FASTA renamed `.bam`, an empty file, and S3.
  The unreadable file was skipped, the others gave the links they contain, and the
  output was identical for 1 and 8 threads (score 99.381).

## Limits

- No single-copy marker genes are used, so per-bin completeness and contamination are
  not estimated. Purity rests on the calibrated composition and coverage tests and on
  read links.
- With one sample and no links, genomes of similar composition and abundance cannot be
  told apart. Short multi-copy or atypical contigs without links can land in the wrong
  bin; this is the remaining contamination on the dev data.
- Link evidence assumes few chimeric or repeat-induced cross-genome links. The minimum
  weight (3), specificity (60%/80%) and end-position filters guard against them, but
  shared mobile elements in real communities were not tested.
- The candidate stage is quadratic in the number of core contigs (capped at the 50,000
  longest; the rest are only recruited). Runtime and memory on large assemblies
  (> 10^4 contigs) and on large BAMs were **not measured**: the only supplied
  development set is small, and generating synthetic inputs is not allowed.
- HiFi-like inputs were **not measured** (no HiFi development data were supplied).
  `ell` is estimated per input, the null models use the input's own long contigs, and
  split-read links are read from `SA` tags, but all of this is untested on long reads.
- BAMs larger than the 2 GiB per-file budget contribute links only from their first
  2 GiB (compressed). With a coordinate-sorted BAM that covers only the reads of the
  first references.
- Contigs shorter than 1000 bp are not output, unless no contig reaches 1000 bp; then
  all contigs are output as singletons. Contigs missing from the depth table are output
  as singletons.
- Degenerate depth tables are handled by fallbacks, which were tested on the dev
  contigs:
  - Only the first three columns present: totalAvgDepth is used as one sample.
    Measured score 65.845, against 98.4-99.9 with any single real sample; the summed
    depth hides per-sample differences.
  - Header only: all contigs become singletons (13.321).
  - Missing file: all contigs become singletons (13.321).
- The development data contain only 6 genomes. Parameter choices were checked against
  that set and its subsets only, so the generalisation to complex communities is
  unmeasured.
