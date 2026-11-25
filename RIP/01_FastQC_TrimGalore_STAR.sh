#!/bin/bash
#SBATCH --job-name=RIPseq_alignment
#SBATCH --time=96:00:00
#SBATCH --mem=100G
#SBATCH --cpus-per-task=8
#SBATCH --output=RIPseq_alignment_%j.out
#SBATCH --error=RIPseq_alignment_%j.err

set -euo pipefail

# Required software:
# FastQC, MultiQC, Trim Galore, Cutadapt, STAR, SAMtools

# Input arguments
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <samples.tsv> <STAR_index> <output_dir>"
    exit 1
fi

SAMPLESHEET="$1"
GENOME_DIR="$2"
OUTDIR="$3"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Check inputs
[[ -s "$SAMPLESHEET" ]] || { echo "Missing sample sheet"; exit 1; }
[[ -d "$GENOME_DIR" ]] || { echo "Missing STAR index"; exit 1; }

# Check software availability
for tool in fastqc multiqc trim_galore cutadapt STAR samtools; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: $tool is not available in PATH"
        exit 1
    }
done

# Output directories
RAW_QC="${OUTDIR}/fastqc_raw"
TRIM_DIR="${OUTDIR}/trimmed_fastq"
TRIM_QC="${OUTDIR}/fastqc_trimmed"
STAR_DIR="${OUTDIR}/star"
MULTIQC_DIR="${OUTDIR}/multiqc"

mkdir -p "$RAW_QC" "$TRIM_DIR" "$TRIM_QC" \
         "$STAR_DIR" "$MULTIQC_DIR"

# Process each sample
while IFS=$'\t' read -r SAMPLE GROUP ASSAY REP R1 R2; do

    [[ -z "$SAMPLE" ]] && continue
    R2="${R2%$'\r'}"

    echo "Processing $SAMPLE: $(date)"

    # Check FASTQ files
    [[ -s "$R1" && -s "$R2" ]] || {
        echo "ERROR: Missing FASTQ files for $SAMPLE"
        exit 1
    }

    # 1. Raw read quality control
    fastqc \
        --threads "$THREADS" \
        --outdir "$RAW_QC" \
        "$R1" "$R2"

    # 2. Adapter and quality trimming
    trim_galore \
        --paired \
        --cores "$THREADS" \
        --basename "$SAMPLE" \
        --output_dir "$TRIM_DIR" \
        "$R1" "$R2"

    R1_TRIMMED="${TRIM_DIR}/${SAMPLE}_val_1.fq.gz"
    R2_TRIMMED="${TRIM_DIR}/${SAMPLE}_val_2.fq.gz"

    # 3. Trimmed read quality control
    fastqc \
        --threads "$THREADS" \
        --outdir "$TRIM_QC" \
        "$R1_TRIMMED" "$R2_TRIMMED"

    # 4. STAR alignment
    STAR \
        --genomeDir "$GENOME_DIR" \
        --readFilesIn "$R1_TRIMMED" "$R2_TRIMMED" \
        --readFilesCommand zcat \
        --runThreadN "$THREADS" \
        --outFileNamePrefix "${STAR_DIR}/${SAMPLE}." \
        --outSAMtype BAM SortedByCoordinate \
        --outFilterMultimapNmax 20 \
        --alignSJDBoverhangMin 1 \
        --outFilterMismatchNoverLmax 0.04 \
        --twopassMode Basic

    # 5. BAM indexing
    samtools index \
        "${STAR_DIR}/${SAMPLE}.Aligned.sortedByCoord.out.bam"

    echo "Completed $SAMPLE: $(date)"

done < <(tail -n +2 "$SAMPLESHEET")

# 6. Aggregate quality control reports
multiqc "$RAW_QC" \
    --outdir "$MULTIQC_DIR" \
    --filename multiqc_raw.html

multiqc "$TRIM_DIR" "$TRIM_QC" \
    --outdir "$MULTIQC_DIR" \
    --filename multiqc_trimmed.html

multiqc "$STAR_DIR" \
    --outdir "$MULTIQC_DIR" \
    --filename multiqc_alignment.html

echo "Workflow completed: $(date)"

