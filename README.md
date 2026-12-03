# m5C meRIP-seq and Ribo-seq Analysis

This repository provides computational workflows for the analysis of 5-methylcytosine (m5C) RNA enrichment and translational regulation using methylated RNA immunoprecipitation sequencing (meRIP-seq) and ribosome profiling (Ribo-seq).

The workflows encompass:

- **meRIP-seq:** Read preprocessing, genome alignment, RNA methylation-associated peak calling and differential enrichment analysis.
- **Ribo-seq:** Read preprocessing, alignment, mapping quality filtering and region-specific ribosome occupancy quantification.
- **Translational efficiency:** Integration of matched RNA-seq and Ribo-seq data using DESeq2 and anota2seq to investigate differential translational efficiency and translational buffering.
