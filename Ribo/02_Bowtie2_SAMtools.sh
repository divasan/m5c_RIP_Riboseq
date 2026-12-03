#!/bin/bash
#SBATCH --job-name=Ribo_alignment
#SBATCH --time=48:00:00
#SBATCH --mem=500G
#SBATCH --cpus-per-task=16
#SBATCH --output=Ribo_alignment_%j.out
#SBATCH --error=Ribo_alignment_%j.err

set -euo pipefail

# Ribo-seq genome and transcriptome alignment
# Required software: Bowtie2, SAMtools

# Input arguments
if [[ $# -ne 5 ]]; then
    echo "Usage: $0 <samples.tsv> <merged_dir> <genome.fa> <transcripts.fa> <output_dir>"
    exit 1
fi

SAMPLESHEET="$1"
INDIR="$2"
GENOME_FASTA="$3"
TRANSCRIPT_FASTA="$4"
OUTDIR="$5"

THREADS="${SLURM_CPUS_PER_TASK:-16}"

# Validate inputs
[[ -s "$SAMPLESHEET" ]] || { echo "Missing sample sheet"; exit 1; }
[[ -d "$INDIR" ]] || { echo "Missing input directory"; exit 1; }
[[ -s "$GENOME_FASTA" ]] || { echo "Missing genome FASTA"; exit 1; }
[[ -s "$TRANSCRIPT_FASTA" ]] || { echo "Missing transcriptome FASTA"; exit 1; }

# Check software availability
for tool in bowtie2 bowtie2-build bowtie2-inspect samtools; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: $tool is not available in PATH"
        exit 1
    }
done

# Output directories
INDEX_DIR="${OUTDIR}/indices"
GENOME_DIR="${OUTDIR}/genome_bams"
TRANSCRIPT_DIR="${OUTDIR}/transcript_bams"
FILTER_DIR="${OUTDIR}/filtered_bams_mapq10"

mkdir -p "$INDEX_DIR" "$GENOME_DIR" \
         "$TRANSCRIPT_DIR" "$FILTER_DIR"

GENOME_INDEX="${INDEX_DIR}/genome"
TRANSCRIPT_INDEX="${INDEX_DIR}/transcripts"

# 1. Build Bowtie2 genome index
if ! bowtie2-inspect -s "$GENOME_INDEX" >/dev/null 2>&1; then

    echo "Building genome index"

    bowtie2-build \
        --threads "$THREADS" \
        "$GENOME_FASTA" \
        "$GENOME_INDEX"
fi

# 2. Build Bowtie2 transcriptome index
if ! bowtie2-inspect -s "$TRANSCRIPT_INDEX" >/dev/null 2>&1; then

    echo "Building transcriptome index"

    bowtie2-build \
        --threads "$THREADS" \
        "$TRANSCRIPT_FASTA" \
        "$TRANSCRIPT_INDEX"
fi

# Initialize MAPQ summary
printf "sample\ttotal_alignments\tprimary_mapped\tMAPQ10\tMAPQ20\n" \
    > "${OUTDIR}/mapping_summary.tsv"

# Process each sample
while IFS=$'\t' read -r SAMPLE GROUP REP R1 R2; do

    [[ -z "$SAMPLE" ]] && continue

    FQ="${INDIR}/${SAMPLE}/${SAMPLE}.merged.fastq.gz"

    [[ -s "$FQ" ]] || {
        echo "ERROR: Missing merged FASTQ: $FQ"
        exit 1
    }

    echo "Processing $SAMPLE: $(date)"

    GENOME_BAM="${GENOME_DIR}/${SAMPLE}.sorted.bam"
    TRANSCRIPT_BAM="${TRANSCRIPT_DIR}/${SAMPLE}.bam"
    FILTERED_BAM="${FILTER_DIR}/${SAMPLE}.mapq10.bam"

    # 3. Genome alignment
    bowtie2 \
        -x "$GENOME_INDEX" \
        -U "$FQ" \
        --local \
        --very-sensitive-local \
        -k 20 \
        -p "$THREADS" \
        2> "${GENOME_DIR}/${SAMPLE}.bowtie2.log" \
    | samtools sort \
        -o "$GENOME_BAM" -

    samtools index "$GENOME_BAM"

    # 4. Mapping quality summary
    TOTAL=$(samtools view -c "$GENOME_BAM")

    PRIMARY=$(samtools view \
        -c -F 0x904 "$GENOME_BAM")

    MAPQ10=$(samtools view \
        -c -q 10 -F 0x904 "$GENOME_BAM")

    MAPQ20=$(samtools view \
        -c -q 20 -F 0x904 "$GENOME_BAM")

    printf "%s\t%s\t%s\t%s\t%s\n" \
        "$SAMPLE" "$TOTAL" "$PRIMARY" "$MAPQ10" "$MAPQ20" \
        >> "${OUTDIR}/mapping_summary.tsv"

    # 5. Filter genome alignments at MAPQ >= 10
    samtools view \
        -@ "$THREADS" \
        -b \
        -q 10 \
        -F 0x904 \
        -o "$FILTERED_BAM" \
        "$GENOME_BAM"

    samtools index "$FILTERED_BAM"

    # 6. Transcriptome alignment for riboWaltz
    bowtie2 \
        -x "$TRANSCRIPT_INDEX" \
        -U "$FQ" \
        -p "$THREADS" \
        2> "${TRANSCRIPT_DIR}/${SAMPLE}.bowtie2.log" \
    | samtools sort \
        -o "$TRANSCRIPT_BAM" -

    samtools index "$TRANSCRIPT_BAM"

    echo "Completed $SAMPLE: $(date)"

done < <(tail -n +2 "$SAMPLESHEET")

echo "Workflow completed: $(date)"

