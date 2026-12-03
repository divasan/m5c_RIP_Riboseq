# m5C meRIP-seq and Ribo-seq Analysis

This repository provides computational workflows for the analysis of 5-methylcytosine (m5C) RNA enrichment and translational regulation using methylated RNA immunoprecipitation sequencing (meRIP-seq) and ribosome profiling (Ribo-seq).

The workflows encompass:

- **meRIP-seq:** Read preprocessing, genome alignment, RNA methylation-associated peak calling and differential enrichment analysis.
- **Ribo-seq:** Read preprocessing, alignment, mapping quality filtering and region-specific ribosome occupancy quantification.
- **Translational efficiency:** Integration of matched RNA-seq and Ribo-seq data using DESeq2 and anota2seq to investigate differential translational efficiency and translational buffering.

## 1. meRIP-seq Analysis

### Software and Versions

| Software | Version |
|----------|---------|
| [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | 0.12.1 |
| [Trim Galore](https://github.com/FelixKrueger/TrimGalore) | 2.2.0 |
| [STAR](https://doi.org/10.1093/bioinformatics/bts635) | 2.7.11b |
| [SAMtools](https://doi.org/10.1093/gigascience/giab008) | 1.17 |
| [R](https://www.r-project.org/) | 4.3.1 |
| [exomePeak2](https://bioconductor.org/packages/exomePeak2/) | 1.14.3 |
| [BiocParallel](https://bioconductor.org/packages/BiocParallel/) | 1.36.0 |
| [Subread (featureCounts)](https://doi.org/10.1093/bioinformatics/btt656) | 2.1.1 |

### Reference Annotation

- Organism: *Mus musculus*
- Reference genome: GRCm39 (mm39)
- Gene annotation: [GENCODE vM32](https://www.gencodegenes.org/mouse/release_M32.html)

### 01. Read Preprocessing and Alignment

**Script:** `RIP/01_FastQC_TrimGalore_STAR.sh`

- Raw read quality control using FastQC.
- Adapter and quality trimming using Trim Galore.
- Post-trimming quality control using FastQC.
- Genome alignment using STAR.
- BAM indexing using SAMtools.
- Aggregation of quality control and alignment reports using MultiQC.


**Input:** Paired-end FASTQ files, `samples.tsv` and STAR genome index.

**Submission:**

```bash
sbatch 01_FastQC_TrimGalore_STAR.sh \
    samples.tsv \
    reference/STAR_index \
    results
```

**Output:** Quality control reports, trimmed FASTQ files and indexed BAM files in `results/star/`.

The BAM files serve as inputs for exomePeak2 peak calling (02), differential enrichment (03) and featureCounts quantification (04).

### 02. RNA Methylation-Associated Peak Calling

**Scripts:** `RIP/02_exomePeak2.R`, `RIP/02_submit.sh`

Identifies m5C-associated enriched RNA regions by comparing each RIP library against its matched Input library using exomePeak2.

**Input:** Indexed BAM files from step 01, `samples.tsv` and GTF annotation.

**Submission:**

```bash
sbatch 02_submit.sh \
    samples.tsv \
    results/star \
    reference/annotation.gtf \
    results/exomePeak2
```

**Output:** Individual-sample peak calling results and R objects in `results/exomePeak2/`.

### 03. Differential Enrichment Analysis

**Scripts:** `RIP/03_exomePeak2_diff.R`, `RIP/03_submit.sh`

Identifies differentially enriched RNA regions between experimental conditions using biological replicates and matched RIP and Input libraries.

**Input:** Indexed BAM files from step 01, `samples.tsv` and GTF annotation.

**Submission:**

```bash
sbatch 03_submit.sh \
    samples.tsv \
    results/star \
    reference/annotation.gtf \
    results/exomePeak2_diff \
    WT KO
```

The final two arguments specify the control and comparison groups, respectively.

**Output:** Differential enrichment results for KO versus WT in `results/exomePeak2_diff/`.

### 04. Gene-Level Quantification

**Script:** `RIP/04_featureCounts.sh`

Quantifies gene-level fragments overlapping exons in RIP and Input libraries using featureCounts.

**Input:** Aligned BAM files from step 01 and GTF annotation.

**Submission:**

```bash
sbatch 04_featureCounts.sh \
    results/star \
    reference/annotation.gtf \
    results/featureCounts
```

**Output:**

- `gene_counts.txt`
- `gene_counts.txt.summary`

Steps 02, 03 and 04 independently use the BAM files generated in step 01.

## 2. Ribo-seq Analysis

### Software and Versions

| Software | Version |
|----------|---------|
| [fastp](https://doi.org/10.1093/bioinformatics/bty560) | 1.4.0 |
| [Bowtie2](https://doi.org/10.1038/nmeth.1923) | 2.5.4 |
| [SAMtools](https://doi.org/10.1093/gigascience/giab008) | 1.17 |
| [Subread (featureCounts)](https://doi.org/10.1093/bioinformatics/btt656) | 2.1.1 |
| [R](https://www.r-project.org/) | 4.3.1 |
| [DESeq2](https://doi.org/10.1186/s13059-014-0550-8) | 1.42.1 |
| [anota2seq](https://doi.org/10.1093/nar/gkz223) | 1.24.0 |

### Reference Annotation

- Organism: *Mus musculus*
- Reference genome: GRCm39 (mm39)
- Gene annotation: [GENCODE vM32](https://www.gencodegenes.org/mouse/release_M32.html)

### 01. Read Merging and Quality Control

**Script:** `Ribo/01_fastp_merge.sh`

- Read-length distribution analysis before merging.
- Adapter trimming and paired-end read merging using fastp.
- Read-length distribution analysis after merging.

**Input:** rRNA-depleted paired-end FASTQ files and `samples.tsv`.

**Submission:**

```bash
sbatch 01_fastp_merge.sh \
    samples.tsv \
    results/merged
```

**Output:** Merged FASTQ files, fastp HTML and JSON reports, and read-length summaries in `results/merged/`.

### 02. Alignment and BAM Filtering

**Script:** `Ribo/02_Bowtie2_SAMtools.sh`

- Genome and transcriptome index generation using Bowtie2.
- Genome alignment using `--very-sensitive-local` and `-k 20`.
- Transcriptome alignment using default Bowtie2 parameters.
- BAM sorting and indexing using SAMtools.
- Genome alignment filtering at MAPQ ≥ 10, excluding unmapped, secondary and supplementary alignments.

**Input:** Merged FASTQ files from step 01, `samples.tsv`, reference genome FASTA and transcriptome FASTA.

**Submission:**

```bash
sbatch 02_Bowtie2_SAMtools.sh \
    samples.tsv \
    results/merged \
    reference/genome.fa \
    reference/transcripts.fa \
    results/alignment
```

**Output:**

- `results/alignment/genome_bams/`
- `results/alignment/transcript_bams/`
- `results/alignment/filtered_bams_mapq10/`
- `results/alignment/mapping_summary.tsv`

### 03. Region-Specific Ribosome Occupancy Quantification

**Script:** `Ribo/03_featureCounts.sh`

Quantifies ribosome-associated reads overlapping CDS, exon and UTR regions using featureCounts, aggregated by gene ID.

**Input:** MAPQ-filtered genome BAM files from step 02 and GTF annotation.

**Submission:**

```bash
sbatch 03_featureCounts.sh \
    results/alignment/filtered_bams_mapq10 \
    reference/annotation.gtf \
    results/featureCounts
```

**Output:**

- `ribo_CDS_counts_mapq10.txt`
- `ribo_exon_counts_mapq10.txt`
- `ribo_UTR_counts_mapq10.txt`

### 03. Additional Region-Specific Quantification (Optional)

**Script:** `Ribo/03_featureCounts_SAF.sh`

Quantifies ribosome-associated reads across CDS, exon, 5′ UTR, 3′ UTR and combined UTR regions using gene-name-based SAF annotations.

**Input:** MAPQ-filtered genome BAM files from step 02 and pre-generated SAF annotation files.

**Submission:**

```bash
sbatch 03_featureCounts_SAF.sh \
    results/alignment/filtered_bams_mapq10 \
    reference/SAF \
    results/featureCounts_SAF
```

**Output:**

- `ribo_CDS_counts_mapq10_named.txt`
- `ribo_exon_counts_mapq10_named.txt`
- `ribo_5UTR_counts_mapq10_named.txt`
- `ribo_3UTR_counts_mapq10_named.txt`
- `ribo_UTR_counts_mapq10_named.txt`

## 3. Differential Translational Efficiency Analysis

### Method 1. DESeq2

**Script:** `Ribo/DESeq2/01_DESeq2_TE.R`

Identifies differential RNA abundance, ribosome occupancy and translational efficiency between experimental conditions using a group-by-assay interaction model in DESeq2.

**Statistical model:**

```r
~ group + assay + group:assay
```

The interaction term identifies changes in ribosome occupancy relative to changes in RNA abundance.

**Input:** Matched RNA-seq and Ribo-seq count matrices and sample metadata generated in step 04.

**Submission:**

```bash
Rscript DESeq2/01_DESeq2_TE.R \
    results/TE/ribo_featurecounts_clean.tsv \
    results/TE/rna_salmon_input_clean.tsv \
    results/TE/sample_metadata.tsv \
    results/DESeq2 \
    WT KO
```

The final two arguments specify the control and comparison groups, respectively.

**Output:**

- `RNA_KO_vs_WT.tsv`
- `Ribo_KO_vs_WT.tsv`
- `TE_KO_vs_WT.tsv`
- `DESeq2_summary_KO_vs_WT.tsv`

**Differential TE thresholds:**

| Category | Criteria |
|----------|----------|
| High confidence | FDR < 0.05 and absolute log2FC ≥ 1 |
| Medium confidence | FDR < 0.25 and absolute log2FC ≥ 1 |
| Exploratory | Absolute log2FC ≥ 1.5 |

### Method 2. anota2seq

**Script:** `Ribo/anota2seq/01_anota2seq.R`

Uses analysis of partial variance (APV) to distinguish translational regulation, changes in mRNA abundance and translational buffering between experimental conditions.

**Input:** Matched RNA-seq and Ribo-seq count matrices and sample metadata generated in step 04.

**Submission:**

```bash
Rscript anota2seq/01_anota2seq.R \
    results/TE/ribo_featurecounts_clean.tsv \
    results/TE/rna_salmon_input_clean.tsv \
    results/TE/sample_metadata.tsv \
    results/anota2seq \
    WT KO
```

The final two arguments specify the control and comparison groups, respectively.

**Output:** Results in `results/anota2seq/KO_vs_WT/`.

- `anota2seq_pre_run.rds`
- `anota2seq_post_run.rds`
- `tables/` — Exported analysis results.


