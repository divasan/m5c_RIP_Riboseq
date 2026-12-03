#!/bin/bash
#SBATCH --job-name=Ribo_featureCounts
#SBATCH --time=24:00:00
#SBATCH --mem=200G
#SBATCH --cpus-per-task=8
#SBATCH --output=Ribo_featureCounts_%j.out
#SBATCH --error=Ribo_featureCounts_%j.err

set -euo pipefail

# Input arguments
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <bam_dir> <gtf> <output_dir>"
    exit 1
fi

BAM_DIR="$1"
GTF="$2"
OUTDIR="$3"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Check inputs
[[ -d "$BAM_DIR" ]] || { echo "Missing BAM directory"; exit 1; }
[[ -s "$GTF" ]] || { echo "Missing GTF file"; exit 1; }

mkdir -p "$OUTDIR"

# Collect filtered BAM files
shopt -s nullglob
BAMS=("$BAM_DIR"/*.mapq10.bam)

if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "ERROR: No MAPQ-filtered BAM files found"
    exit 1
fi

# Quantify CDS, exon and UTR regions
for FEATURE in CDS exon UTR; do

    echo "Running featureCounts for $FEATURE"

    featureCounts \
        -T "$THREADS" \
        -a "$GTF" \
        -o "$OUTDIR/ribo_${FEATURE}_counts_mapq10.txt" \
        -t "$FEATURE" \
        -g gene_id \
        "${BAMS[@]}"

done

echo "Completed: $(date)"
