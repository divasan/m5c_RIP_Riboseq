# m5C meRIP-seq and Ribo-seq Analysis

This repository contains computational workflows for analyzing m5C RNA-associated enrichment using methylated RNA immunoprecipitation sequencing (meRIP-seq) and translational regulation using ribosome profiling (Ribo-seq).

The meRIP-seq workflow identifies enriched RNA regions and differential enrichment between experimental conditions. The Ribo-seq workflow quantifies ribosome occupancy and integrates matched RNA-seq counts to investigate differential translational efficiency and translational buffering using DESeq2 and anota2seq.

All scripts use configurable input and output paths and are independent of institution-specific computing environments.

## Requirements

### Command-line tools

- FastQC
- MultiQC
- Trim Galore
- Cutadapt
- STAR
- fastp
- Bowtie2
- SAMtools
- Subread (featureCounts)
- Python 3

### R packages

- exomePeak2
- BiocParallel
- DESeq2
- anota2seq

### Reference files

- Reference genome FASTA
- Transcriptome FASTA
- STAR genome index
- GTF gene annotation
- SAF region annotations (optional)

All reference sequences and annotations must correspond to the same genome assembly.

Bash scripts support SLURM submission using `sbatch` or direct execution using `bash`. Resource allocations can be adjusted according to dataset size and computational requirements.

## 1. meRIP-seq Analysis

Navigate to the `RIP/` directory.

### Workflow

```text
Paired-end FASTQ files
        |
FastQC / MultiQC
        |
Trim Galore
        |
STAR alignment and BAM indexing
        |
        |-- exomePeak2 peak calling
        |-- exomePeak2 differential enrichment
        |-- featureCounts gene quantification
```

### Sample metadata

`samples.tsv` defines sample identifiers, experimental groups, assay types (RIP or Input), biological replicates and paired-end FASTQ paths.

Replace the example entries with the corresponding experimental metadata and file paths.

### 01 — Preprocessing and alignment

**Script:** `01_FastQC_TrimGalore_STAR.sh`

Performs raw and trimmed read quality control, adapter trimming, STAR alignment, BAM sorting and indexing. MultiQC reports summarize sequencing and alignment quality.

```bash
sbatch 01_FastQC_TrimGalore_STAR.sh \
    samples.tsv \
    reference/STAR_index \
    results
```

Output: `results/star/`, containing coordinate-sorted BAM files and indices.

### 02 — RNA methylation-associated peak calling

**Scripts:** `02_exomePeak2.R`, `02_submit.sh`

Identifies enriched RNA regions by comparing each RIP library against its matched Input library using exomePeak2.

```bash
sbatch 02_submit.sh \
    samples.tsv \
    results/star \
    reference/annotation.gtf \
    results/exomePeak2
```

Output: Individual-sample peak calling results and R objects.

### 03 — Differential enrichment

**Scripts:** `03_exomePeak2_diff.R`, `03_submit.sh`

Identifies differential RIP enrichment between experimental conditions using biological replicates and matched Input libraries.

```bash
sbatch 03_submit.sh \
    samples.tsv \
    results/star \
    reference/annotation.gtf \
    results/exomePeak2_diff \
    WT KO
```

The final two arguments specify the control and comparison groups, respectively.

Output: Differential enrichment results for KO versus WT.

### 04 — Gene-level quantification

**Script:** `04_featureCounts.sh`

Quantifies gene-level fragments from aligned RIP and Input libraries using featureCounts.

```bash
sbatch 04_featureCounts.sh \
    results/star \
    reference/annotation.gtf \
    results/featureCounts
```

Output: Gene-level count matrix and assignment summary.

Steps 02, 03 and 04 independently use the BAM files generated in step 01.

## 2. Ribo-seq Analysis

Navigate to the `Ribo/` directory.

### Workflow

```text
rRNA-depleted paired-end FASTQ files
        |
fastp merging and read-length QC
        |
Bowtie2 alignment
        |
        |-- Transcriptome BAMs
        |
Genome BAMs
        |
SAMtools MAPQ filtering
        |
featureCounts (CDS, exon, UTR)
        |
        |       Matched RNA-seq counts
        |                |
        +----------------+
                 |
       Count matrix preparation
                 |
       Sample-level log2 TE
                 |
        +--------+--------+
        |                 |
      DESeq2          anota2seq
```

### Sample metadata

`samples.tsv` defines sample identifiers, experimental groups, biological replicates and paths to rRNA-depleted paired-end FASTQ files.

### 01 — Read merging and length distribution

**Script:** `01_fastp_merge.sh`

Performs adapter trimming, paired-end read merging and read-length distribution analysis before and after merging.

```bash
sbatch 01_fastp_merge.sh \
    samples.tsv \
    results/merged
```

Output: Merged FASTQ files, fastp reports and read-length summaries.

The workflow starts with previously rRNA-depleted reads and retains successfully merged reads.

### 02 — Alignment and BAM filtering

**Script:** `02_Bowtie2_SAMtools.sh`

Builds genome and transcriptome Bowtie2 indices, aligns merged reads, sorts and indexes BAM files, and filters genome alignments using MAPQ ≥ 10 while excluding unmapped, secondary and supplementary alignments.

```bash
sbatch 02_Bowtie2_SAMtools.sh \
    samples.tsv \
    results/merged \
    reference/genome.fa \
    reference/transcripts.fa \
    results/alignment
```

Genome alignment uses local alignment with the `--very-sensitive-local` preset and up to 20 reported alignments per read.

Output:

- Genome BAM files
- Transcriptome BAM files
- MAPQ-filtered genome BAM files
- Alignment quality summary

The filtered genome BAM files are used for subsequent featureCounts quantification.

### 03 — Ribosome occupancy quantification

**Script:** `03_featureCounts.sh`

Quantifies ribosome-associated reads overlapping CDS, exon and UTR features using gene identifiers.

```bash
sbatch 03_featureCounts.sh \
    results/alignment/filtered_bams_mapq10 \
    reference/annotation.gtf \
    results/featureCounts
```

Output: Region-specific gene count matrices. The CDS count matrix is used for translational efficiency analysis.

### 03 — Additional region-specific quantification (optional)

**Script:** `03_featureCounts_SAF.sh`

Quantifies reads across CDS, exon, 5′ UTR, 3′ UTR and combined UTR regions using gene-name-based SAF annotations.

```bash
sbatch 03_featureCounts_SAF.sh \
    results/alignment/filtered_bams_mapq10 \
    reference/SAF \
    results/featureCounts_SAF
```

This step requires pre-generated SAF annotation files and is independent of translational efficiency analysis.

### 04 — Count matrix preparation

**Script:** `04_prepare_counts.R`

Processes CDS-level Ribo-seq counts and matched Salmon RNA-seq Input counts, harmonizes gene identifiers and sample ordering, and calculates sample-level translational efficiency.

```bash
Rscript 04_prepare_counts.R \
    results/featureCounts/ribo_CDS_counts_mapq10.txt \
    RNA_counts.tsv \
    samples.tsv \
    results/TE
```

Sample-level translational efficiency is calculated as:

`log2(Ribo CPM + 1) - log2(RNA CPM + 1)`

Output:

- `ribo_featurecounts_clean.tsv`
- `rna_salmon_input_clean.tsv`
- `sample_metadata.tsv`
- `sample_level_TE_log2CPM.tsv`
- `sample_level_TE_summary.tsv`

The cleaned count matrices serve as inputs for both DESeq2 and anota2seq.

## 3. Differential Translational Efficiency

Two alternative statistical approaches are implemented using matched Ribo-seq and RNA-seq count matrices.

### Method 1 — DESeq2

**Script:** `DESeq2/01_DESeq2_TE.R`

Uses a group-by-assay interaction model to identify differential RNA abundance, ribosome occupancy and translational efficiency between experimental conditions.

Model:

```r
~ group + assay + group:assay
```

From the `Ribo/` directory:

```bash
Rscript DESeq2/01_DESeq2_TE.R \
    results/TE/ribo_featurecounts_clean.tsv \
    results/TE/rna_salmon_input_clean.tsv \
    results/TE/sample_metadata.tsv \
    results/DESeq2 \
    WT KO
```

Output: Differential RNA expression, ribosome occupancy and translational efficiency results, including log2 fold changes, P-values and adjusted P-values.

### Method 2 — anota2seq

**Script:** `anota2seq/01_anota2seq.R`

Distinguishes changes in translational regulation, mRNA abundance and translational buffering using matched Ribo-seq and RNA-seq count matrices.

From the `Ribo/` directory:

```bash
Rscript anota2seq/01_anota2seq.R \
    results/TE/ribo_featurecounts_clean.tsv \
    results/TE/rna_salmon_input_clean.tsv \
    results/TE/sample_metadata.tsv \
    results/anota2seq \
    WT KO
```

Output: anota2seq analysis objects and exported result tables.

DESeq2 and anota2seq can be run independently using the outputs of `04_prepare_counts.R`.

## Notes

- Example sample sheets should be modified to reflect the experimental design and input file locations.
- rRNA depletion, Salmon RNA-seq quantification and SAF annotation generation are external prerequisites and are not implemented in this repository.
- RNA-seq count columns supplied to the count preparation script must use the `_input` suffix.
- The scripts were adapted from research analysis workflows for portability. The refactored workflows have not yet been independently validated end to end.
