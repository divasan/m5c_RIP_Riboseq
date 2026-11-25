#!/bin/bash
#SBATCH --job-name=RIP_featureCounts
#SBATCH --time=24:00:00
#SBATCH --mem=200G
#SBATCH --cpus-per-task=12
#SBATCH --output=featureCounts_%j.out
#SBATCH --error=featureCounts_%j.err

set -euo pipefail

# Gene-level quantification of RIP and Input libraries
# Required software: Subread (featureCounts)

# Input arguments
if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <bam_dir> <gtf> <output_dir>"
    exit 1
fi

BAM_DIR="$1"
GTF="$2"
OUTDIR="$3"
THREADS="${SLURM_CPUS_PER_TASK:-12}"

# Validate inputs
[[ -d "$BAM_DIR" ]] || {
    echo "ERROR: BAM directory not found: $BAM_DIR"
    exit 1
}

[[ -f "$GTF" ]] || {
    echo "ERROR: GTF annotation not found: $GTF"
    exit 1
}

command -v featureCounts >/dev/null 2>&1 || {
    echo "ERROR: featureCounts is not available in PATH"
    exit 1
}

mkdir -p "$OUTDIR"

# Identify aligned BAM files
shopt -s nullglob

BAMS=("$BAM_DIR"/*.Aligned.sortedByCoord.out.bam)

if [[ ${#BAMS[@]} -eq 0 ]]; then
    echo "ERROR: No BAM files found in $BAM_DIR"
    exit 1
fi

echo "Starting featureCounts: $(date)"
echo "Number of BAM files: ${#BAMS[@]}"

# Gene-level fragment quantification
featureCounts \
    -T "$THREADS" \
    -p \
    --countReadPairs \
    -s 0 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$OUTDIR/gene_counts.txt" \
    "${BAMS[@]}"

echo "Completed featureCounts: $(date)"
echo "Results: $OUTDIR"

