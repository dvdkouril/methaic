# Methaic: paper

## Introduction

Biological motivation:
- not only about generating static plots, but interactive exploration during
  hypothesis generation
- methylation data has information per each base, making it really
  fine-grained, and difficult to explore at scale.
- a common bottleneck: defining regions on which the analysis should be done
- a universal tension in genomics visualization: linking genomic data values
  with their positions on the large data space of genomic coordinates

Our proposal is that we can leverage modern visualization infrastructure for
exploring methylation data. We're after both efficiency (more responsive
visualizations even on large data) and more expressive ways to link multiple
data views.

Leveraging modern visualization:
- multiscale genomics data visualization is not as "solved" as it might seem:
    - BAM data: only shown when you're zoomed in
    - automated aggregation mostly implemented for bigwig (continous genomic
      signals)
- genomics file formats used to store methylation data are in a dataframe
  shape, therefore we should be able to use recent advancements to our
  advantange
- Mosaic: architecture that coordinates interactions across multiple views as
  SQL queries and accelerates the data fetching from a database

The gap:
- other tools provide ways to visualize methylation data; few (if any) focus on
  exploration and interaction
- even if there's interaction, the tools provide only a single continous region
  selection

Contributions:
- Methaic: a tool for interactive exploratory visualization of nanopore
  methylation data

## Related Work

### Comparison with existing tools

- IGV
- methplotlib
- methylartist
- modbamtools
- NanoMethViz
- pycoMetch

Generally, the existing tools have some combination of the following limitations:
- showing multiple samples, but only a single locus
- based on dashboarding libraries (R-Shiny etc.), therefore lacking in
  performance
- 

## Method

Our work is based on several key insights:
- methylation data are most often stored in two formats, both fitting into the
  "dataframe" shape

### Types of queries
- coverage: how many rows of the bam file are overlapping for a genomic
  position

### How does Mosaic fit here?


## Usage scenarios

### Use case 1: TODO

### Use case 2: TODO
