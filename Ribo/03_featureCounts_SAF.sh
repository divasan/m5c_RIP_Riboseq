#!/bin/bash
#SBATCH --job-name=Ribo_featureCounts_SAF
#SBATCH --time=24:00:00
#SBATCH --mem=200G
#SBATCH --cpus-per-task=8
#SBATCH --output=Ribo_featureCounts_SAF_%j.out
#SBATCH --error=Ribo_featureCounts_SAF_%j.err

set -euo pipefail

# Input arguments
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <bam_dir> <saf_dir> <output_dir>"
    exit 1
fi

BAM_DIR="$1"
SAF_DIR="$2"
OUTDIR="$3"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTDIR"

# Collect filtered BAM files
shopt -s nullglob
BAMS=("$BAM_DIR"/*.mapq10.bam)

[[ ${#BAMS[@]} -gt 0 ]] || {
    echo "ERROR: No BAM files found"
    exit 1
}

# Quantify individual transcript regions
for REGION in CDS exon 5UTR 3UTR UTR; do

    SAF="${SAF_DIR}/gencode_vM32_${REGION}_geneName.saf"

    [[ -s "$SAF" ]] || {
        echo "ERROR: Missing SAF file: $SAF"
        exit 1
    }

    echo "Running featureCounts for $REGION"

    featureCounts \
        -T "$THREADS" \
        -F SAF \
        -a "$SAF" \
        -o "$OUTDIR/ribo_${REGION}_counts_mapq10_named.txt" \
        -g GeneID \
        "${BAMS[@]}"

done

echo "Completed: $(date)"
