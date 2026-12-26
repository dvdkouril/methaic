# Plot types for methylation data

Common plots for ONT methylation data (bedMethyl / modBAM).
Read-level and haplotype plots need modBAM; the rest work from bedMethyl
(see [file formats](README.md#file-formats)).
Each plot has a *why*: the question it answers. Examples are figures from
existing tools, in `img/`, shown below each section in the order they are
listed.

Tools: [methylartist](https://github.com/adamewing/methylartist),
[modbamtools](https://github.com/rrazaghi/modbamtools),
[NanoMethViz](https://github.com/shians/NanoMethViz),
[modkit](https://github.com/nanoporetech/modkit).

## QC and distributions

- **% modified histogram**: per CpG, peaks near 0% and 100%.
  - *why*: first sanity check; mammalian CpGs are mostly fully methylated or
    fully unmethylated, so a missing bimodal shape signals a problem
- **Coverage histogram**: reads per CpG.
  - *why*: to pick a minimum coverage; % modified from 1–2 reads is just
    0%, 50% or 100%
- **Coverage vs. % modified**: 2D histogram (heatmap), CpG count as color.
  - *why*: shows where the 0%/100% peaks come from; low-coverage rows can
    only land on a few values, so they pile up at the edges
  - no tool makes it as standard; coverage and % modified per CpG are
    common QC metrics ([BisQC](https://bmcgenomics.biomedcentral.com/articles/10.1186/1471-2164-15-290/figures/7)),
    and 2D binning after a coverage filter appears in lab scripts
    ([example](https://regmedsrv1.wustl.edu/Public_SPACE/eric/Public_html/Backup/Figure_1/Panel_C/NEW_density_plot.R))
- **Mod-type breakdown**: 5mC / 5hmC / unmodified / filtered counts.
  - *why*: how much of the signal is 5hmC, and how many calls were dropped
- **Modification probability histogram**: per read call (`modkit sample-probs`).
  Needs modBAM.
  - *why*: to pick the probability threshold that turns calls into
    modified / unmodified
  - methylartist: per-call LLR density with thresholds
- **Read mean methylation histogram**: one value per read. Needs modBAM.
  - *why*: the per-molecule version of the % modified histogram; shows
    whether 50% at a site means half-methylated reads or a mix of fully
    methylated and unmethylated ones (PEG3)
  - no tool in our list makes it; [Kerr et al. 2023](https://strathprints.strath.ac.uk/86997/1/Kerr_etal_PLOSG_2023_Genome_wide_single_molecule_analysis_of_long_read_DNA_methylation_reveals_heterogeneous_patterns_at_heterochromatin.pdf)
    analyze methylation per molecule and find bulk averages hide how
    molecules differ (exact plot not checked)
  - caveat: per-read nanopore calls are noisier than bisulfite
    ([source](https://www.biorxiv.org/content/10.1101/2021.02.22.431480.full.pdf)),
    so part of the spread is calling noise
- **Read length histogram**: reads by length. Needs modBAM.
  - *why*: standard sequencing QC; long reads are what make phasing and
    single-molecule patterns possible
  - NanoPlot reports show it plain and weighted by bases
    ([example](https://dag.compbio.dundee.ac.uk/daffodils/QC/25LAfort/NanoPlot-report.html))

<p>
  <img src="img/methylartist-scoredist.png" height="180" title="methylartist: per-call LLR density">
</p>

## Genome views

Locus scale:

- **Per-CpG track**: % modified as bars or points, with a coverage track.
  - *why*: the raw signal at a locus, with coverage to judge each value
  - modbamtools: dots + smoothed line, with gene and ChIP tracks
- **Smoothed track**: rolling mean or LOESS over a locus.
  - *why*: single CpGs are noisy; smoothing shows regional trends such as
    a hypomethylated promoter
  - NanoMethViz: smoothed per group, with read heatmap
- **Read-level plot**: one row per read, CpGs colored by modification
  (methylartist, modbamtools, IGV). Needs modBAM.
  - *why*: shows which calls sit on the same molecule; the only view that
    separates cell mixtures and alleles without phasing
  - methylartist: reads, CpG mapping, LLR, smoothed
- **Haplotype tracks**: HP1 vs. HP2. Needs phased data.
  - *why*: imprinting and X-inactivation methylate one allele only; the
    average hides it, splitting by haplotype shows it
  - methylartist: PEG3 by haplotype
  - modbamtools: reads split by haplotype (same figure as per-CpG track)

<p>
  <img src="img/modbamtools-haplotypes.png" height="180" title="modbamtools: per-CpG and haplotype tracks">
  <img src="img/nanomethviz-gene.png" height="180" title="NanoMethViz: smoothed track">
  <img src="img/methylartist-locus.png" height="180" title="methylartist: read-level plot">
  <img src="img/methylartist-phased.png" height="180" title="methylartist: PEG3 by haplotype">
</p>

Chromosome / genome scale:

- **Binned chromosome view**: ideogram heatmap or Manhattan-style.
  - *why*: large-scale structure: partially methylated domains (PMDs),
    centromeres, imprinted clusters
  - methylartist: whole chr22, smoothed, not an ideogram
- **Methylation vs. CpG density**: 2D density.
  - *why*: CpG-dense regions (islands) tend to stay unmethylated; checks
    that the data follows this

<p>
  <img src="img/methylartist-region-chr22.png" height="180" title="methylartist: whole chr22">
</p>

## Aggregates over regions

- **Metaplot**: mean methylation in bins around TSSs, scaled gene bodies,
  CpG islands with shores and shelves, repeats.
  - *why*: one locus is anecdotal; averaging over thousands of similar
    regions shows the typical pattern (e.g. the dip at TSSs)
  - NanoMethViz: scaled gene bodies ±2 kb
  - modkit: around CTCF sites
  - methylartist: across L1 elements, one line per element
- **Region × bin heatmap**: e.g. one row per promoter, sorted or clustered.
  - *why*: a metaplot without the averaging; shows whether all regions
    follow the pattern or only some of them
- **Violin / box per annotation class**: promoter, gene body, intergenic,
  LINE/SINE/Alu, CpG density.
  - *why*: compares methylation between kinds of regions in one picture
  - methylartist: violin per class
  - methylartist: strip per class

<p>
  <img src="img/nanomethviz-agg-genes.png" height="180" title="NanoMethViz: scaled gene bodies">
  <img src="img/modkit-localise-ctcf.png" height="180" title="modkit: around CTCF sites">
  <img src="img/methylartist-composite-l1.png" height="180" title="methylartist: L1 composite">
  <img src="img/methylartist-segplot-violin.png" height="180" title="methylartist: violin per class">
  <img src="img/methylartist-segplot-strip.png" height="180" title="methylartist: strip per class">
</p>

## Comparing samples

- **Sample A vs. B scatter**: per CpG or per region, as 2D density.
  - *why*: points off the diagonal are candidate differences
- **Volcano plot and DMR track**: DSS, `modkit dmr`.
  - *why*: ranks differences by size and significance, then shows where the
    differentially methylated regions (DMRs) are
  - modkit: RNA mod sites between two cell lines
- **PCA / MDS, correlation heatmap**: across samples.
  - *why*: do samples group by condition, or by batch?
  - NanoMethViz: MDS
- **Clustered heatmap**: most variable regions.
  - *why*: which regions drive the grouping of samples

<p>
  <img src="img/modkit-volcano.png" height="180" title="modkit: volcano">
  <img src="img/nanomethviz-mds.png" height="180" title="NanoMethViz: MDS">
</p>

## Integrative

- **Methylation vs. expression**: e.g. promoter methylation vs. RNA-seq.
  - *why*: tests whether methylation changes go with silenced genes
- **Methylation with SVs or allele-specific signal**: possible with long reads.
  - *why*: one long read carries both the variant and the methylation, so
    they can be linked directly
