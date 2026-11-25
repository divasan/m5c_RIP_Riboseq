#!/bin/bash
#SBATCH --job-name=exomePeak2_diff
#SBATCH --time=96:00:00
#SBATCH --mem=500G
#SBATCH --cpus-per-task=8
#SBATCH --output=exomePeak2_diff_%j.out
#SBATCH --error=exomePeak2_diff_%j.err

set -euo pipefail

# R, exomePeak2 and BiocParallel must be installed.

if [[ $# -ne 6 ]]; then
    echo "Usage: $0 <samples.tsv> <bam_dir> <gtf> <output_dir> <control_group> <treated_group>"
    exit 1
fi

SAMPLESHEET="$1"
BAM_DIR="$2"
GTF="$3"
OUTDIR="$4"
CONTROL="$5"
TREATED="$6"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

mkdir -p "$OUTDIR"

echo "Starting differential enrichment: $(date)"
echo "Comparison: ${TREATED}_vs_${CONTROL}"

Rscript 03_exomePeak2_diff.R \
    "$SAMPLESHEET" \
    "$BAM_DIR" \
    "$GTF" \
    "$OUTDIR" \
    "$CONTROL" \
    "$TREATED" \
    "$THREADS"

echo "Completed: $(date)"

