# Mosaic MVP

Goal: show what building on Mosaic gives us by exploring whole-genome
bedMethyl data from many samples interactively, linking value views, a sample
selector and a genome view through one Mosaic selection.

bedMethyl only, for now: it's already a table (one row per CpG), so it maps
directly to Arrow/Parquet and DuckDB. Read-level data (modBAM, `read-view/`)
is paused.

## decisions

- **Main argument: linking in both directions.**
  - genome → value: brush a region, the value views describe only it
  - value → genome: brush a value (e.g. % modified 40–60%), see where it
    falls on the genome; existing tools can't do this interactively
  - both brushes are predicates in one Mosaic selection, so they combine and
    refine each other
- **Scale comes from many samples.** 14 runs, ~20 GB compressed, ~2 billion
  raw bedMethyl rows: the Gaia-scale case, with data people actually
  analyze. DuckDB on a local server; measure brush latency with
  and without pre-aggregation.
- **Ingest reshapes, it never filters or interprets.** It puts everything
  about one CpG in one run on one row and keeps the raw counts. Percentages,
  coverage thresholds and haplotype differences are computed at query time,
  so they're the user's choice, made with brushes and toggles.
- **Genome view stays minimal.** A genomic axis with a single continuous
  brush and a simple histogram of matching CpGs under it. Its real design (zoom over 3.1 Gb, small hits, layout) comes later.
- **Multiple disjoint region selections come after the MVP.** That's the main
  contribution; the MVP proves the plumbing it needs.

## data

### input

- how a bedMethyl file comes about:
  ```
  DNA → sequencing → basecalling with a modification model (dorado)
      → alignment to the reference → modBAM (every read, calls at CpGs)
      → modkit pileup (stack reads, count calls per position) → bedMethyl
  ```
  - unphased run: one file per sample
  - phased run: variants are called (Clair3), reads are sorted by chromosome
    copy (WhatsHap / LongPhase, `HP` tag), and `modkit pileup
    --partition-tag HP` writes three files: `1`, `2`, `ungrouped`; this is
    the `wf-human-variation` default
  - phasing works because the two copies differ at ~1 in 1,000–1,500 bases,
    and an ~18 kb read covers several such sites; reads covering none go to
    `ungrouped` (so do most chrX / chrY reads in males: one copy only)
  - `1` / `2` are not chromosomes 1 / 2 and not mother / father: each file
    covers the whole genome, and the labels can swap between phase blocks
- every read is in exactly one of the three groups, so the three files'
  counts add up to the unphased single file; the ingest takes either one
  file or three per run (haplotype columns empty for one)
- source: GIAB `giab_2025.01` in the public `ont-open-data` bucket,
  `analysis/wf-human-variation/sup/<sample>/<flowcell>/output/`
- 7 samples × 2 flowcells = 14 runs, same pipeline (ONT `wf-human-variation`)
  and reference (GRCh38)
  - HG001: female
  - HG002 / HG003 / HG004: Ashkenazi trio, son / father / mother
  - HG005 / HG006 / HG007: Han Chinese trio, son / father / mother
  - all are blood-derived cell lines: differences are mostly genetics, sex and
    imprinting, not tissue
  - each flowcell is a full dataset of its own, ~30× coverage
- per run three bedMethyl files from the same reads, split by haplotype (which
  of the two chromosome copies a read comes from):
  - `.1` / `.2` (~580 MB each): reads assigned to haplotype 1 / 2, ~14×
    coverage each, nearly every CpG in the genome (~28M)
  - `ungrouped` (~250 MB): reads that couldn't be assigned, fewer CpGs
    (11.6M in HG004)
  - gzipped, no tabix index: download whole files
- inside a file: tab-separated text, no header, 18 columns, one row per
  CpG × modification type (`m` 5mC, `h` 5hmC, rarely `a` 6mA), sorted by
  position, 0-based coordinates, strands combined; a CpG with no reads in
  that group has no row. Columns in [file formats](README.md#file-formats).
  - two rows per CpG is a format convention: each row has one
    `percent_modified`, so it can describe only one modification
  - the two rows always agree (checked on all 11.6M pairs in HG004
    ungrouped): same coverage, same unmodified count, 5mC on one row =
    "other mod" on the other; folding them into one row loses nothing
  - a row counts across reads (different molecules): one C on one molecule
    has one state, but the same CpG can be 5mC in some reads and 5hmC in
    others
- one CpG (HG004, chr1:1,001,042) across the three files:
  ```
  file       name  Nvalid_cov  %mod   Nmod  Ncanonical  Nother_mod  Nfail
  .1         m     11          36.36  4     7           0           2
  .1         h     11          0.00   0     7           4           2
  .2         m     2           0.00   0     2           0           0
  .2         h     2           0.00   0     2           0           0
  ungrouped  (no rows)
  ```
  - hap 1: 11 reads, 4 call 5mC, none 5hmC, 7 unmodified, 2 calls too
    uncertain to count
  - hap 2: only 2 reads, both unmodified; whether 0% from 2 reads is worth
    comparing with hap 1 is a judgment call, left to the user
  - the 5mC count appears twice: `Nmod` on the `m` row and `Nother_mod` on
    the `h` row
- raw size: ~138M rows per run, ~2B rows for all 14

### tables

- `samples.parquet`, one row per run: sample, flowcell, family, role, sex
- `cpgs.parquet`, one row per run × CpG (~28M per run, ~400M in total):
  ```
  sample  flowcell  chrom  pos      gpos  cov_1  m_1  h_1  cov_2  m_2  h_2  cov_u  m_u  h_u
  HG004   PAY87778  chr1   1001042  ...   11     4    0    2      0    0    0      0    0
  ```
  - `gpos`: genome-wide position, chromosome offset + pos
  - per group (`1`, `2`, `u` = ungrouped): `cov` valid coverage, `m` reads
    calling 5mC, `h` reads calling 5hmC; 0 where the file has no row
  - kept as counts, not percentages, so sums over groups, flowcells or bins
    stay correct
- why one wide row: comparing haplotypes needs both on the same row (no join
  per brush), and Mosaic filters per table, so one table means every brush
  filters every view
- left out at ingest: the BED display columns, `Ndelete`, `Ndiff`, `Nnocall`,
  `Nfail`, and 6mA (likely false calls in human data); easy to add as columns

### computed at query time

- % 5mC: `m_1 / cov_1` per haplotype, or summed over groups for the total
- haplotype difference: `m_1/cov_1 − m_2/cov_2`, signed or `abs()`
  - hap labels `1` / `2` are arbitrary per phase block (a stretch the phasing
    tool could link), so across the genome the sign carries no meaning; the
    absolute value asks "how different are the two copies?"
- coverage threshold: a brush on `least(cov_1, cov_2)`
- merging flowcells: `GROUP BY sample`

## data preparation

1. download: `aws s3 cp --no-sign-request` into
   `data/raw/<sample>/<flowcell>/` (three files per run)
2. ingest script (Python), per run:
   - oxbow reads each file with the BED9+9 schema from `load-bedmethyl.py`
     and hands it to DuckDB (`to_duckdb()`)
   - in SQL: drop `a` (6mA) rows, turn `m` / `h` rows into count columns,
     join `1` / `2` / `ungrouped` on position (missing → 0)
   - add `gpos` from chromosome offsets (GRCh38 lengths)
   - sort by `gpos`, so a genome brush skips row blocks outside its range
   - write `cpgs.parquet` and `samples.parquet`
3. load both into a DuckDB file (`data/methaic.duckdb`); native tables are
   faster than scanning Parquet, and Mosaic writes its pre-aggregation tables
   there, so it must be writable
4. serve it with Mosaic's Python `duckdb-server`; the browser connects with
   `socketConnector` (default `ws://localhost:3000/`)

- why oxbow: it knows the formats (BGZF, BED coordinates, typed columns), and
  the same ingest step later reads modBAM and annotation files (BED, GFF)
- cost: full reads are ~7× slower than a CSV reader (11 s vs. 1.5 s for 23.5M
  rows); fine for a one-time conversion
- frontend: a vgplot page (Vite + TypeScript, like `read-view/`) connected
  to the server; marimo stays for checking data during ingest

## views

- genome view: genomic axis over `gpos`, chromosome boundaries, interval
  brush; under it a histogram of CpGs per bin (e.g. 1 Mb), all in grey,
  matching the selection in color
- sample selector: one bar per run (CpG count), grouped by family, colored by
  sex; click to select runs
- value views (vgplot):
  1. % 5mC histogram (total)
  2. coverage vs. % 5mC, 2D histogram
  3. haplotype difference histogram: % 5mC on hap 1 vs. hap 2, with a
     signed / absolute toggle and a brushable coverage threshold
  4. % 5hmC histogram
- layout:
  ```
  ┌───────────────────────────────────────────────────────────────┐
  │ GENOME AXIS                                                   │
  │  chr1      | chr2     | chr3    | ...            | chrX       │
  │                 [=====brush=====]                             │
  │  ▂▃▂▂▃▂▁▂▃▃▂ ▂▂▃▂▂▁▂▂▃▂ ▂▂▂▃▂▁▂▂ ...  matching CpGs per bin     │
  └───────────────────────────────────────────────────────────────┘
  ┌───────────────┐ ┌──────────────────────┐ ┌──────────────────────┐
  │ SAMPLES       │ │ 1. CpGs by % 5mC     │ │ 3. hap 1 vs. hap 2   │
  │               │ │ █          █ x: %5mC │ │ █         x: diff    │
  │ HG001  ███  F │ │ █ ▂ ▁ ▁ ▂ ▃█ y: CpGs │ │ █▅▂▁ ▁ ▁▂ y: CpGs    │
  │ HG002  ███  M │ │ 0%      100%         │ │ 0%  [abs]  100%      │
  │ HG003  ███  M │ ├──────────────────────┤ ├──────────────────────┤
  │ HG004  ███  F │ │ 2. coverage × % 5mC  │ │ 4. CpGs by % 5hmC    │
  │ ...           │ │ 30 ▒░  ░▒▓ x: %5mC   │ │ █        x: % 5hmC   │
  │ (2 runs each) │ │ 10 █▒ ░ ▒█ y: cov    │ │ █▂▁▁     y: CpGs     │
  │               │ │  1 █      █ color: n │ │ 0%   100%            │
  └───────────────┘ └──────────────────────┘ └──────────────────────┘
  ```
  - genome axis on top, full width: shared context, filters everything
    below it
  - sample selector on the left: picks which runs every other view shows
  - histograms show the full distribution in grey and the selection in
    color, so every brush visibly changes the other views
  - 1: the standard first look, peaks at 0% and 100%
  - 2: shows that low-coverage CpGs make up the peaks; brush coverage ≥ 10
    to keep trustworthy sites
  - 3: most CpGs sit near 0; the tail holds CpGs methylated on one copy only
    - select females, brush the tail: chrX lights up (X inactivation)
    - select any sample, brush the tail: imprinted regions such as PEG3
      light up
    - both are value → genome demos checkable against known biology
  - 4: how much 5hmC there is; expected low in blood-derived cell lines
- why each plot type is used: [plots](plots.md)
- next, after the MVP: sample A vs. B scatter and replicate comparison (the
  two flowcells per sample show the noise floor), PCA across samples,
  parent-of-origin for the trio children (gives the haplotype sign a meaning)
- left out: read-level plots (paused), region aggregates (need
  annotations), integrative plots

## steps

1. Download the HG002–HG004 trio (6 runs, ~8 GB); ingest chr19 (has PEG3)
   into `samples.parquet` and `cpgs.parquet`.
2. vgplot page with the sample selector and value views, linked through
   Mosaic and served by `duckdb-server`.
3. Add the genome axis and its brush to the same selection.
4. Ingest all 14 runs, whole genome; measure brush latency on chr19 vs.
   whole genome, 1 run vs. 14.

## open questions

- none blocking step 1
- later: a latency target for "interactive" (measured once the MVP runs),
  and which demo becomes the paper's first use case
