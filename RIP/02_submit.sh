#!/bin/bash
#SBATCH --job-name=exomePeak2
#SBATCH --time=96:00:00
#SBATCH --mem=100G
#SBATCH --cpus-per-task=1
#SBATCH --output=exomePeak2_%j.out
#SBATCH --error=exomePeak2_%j.err

set -euo pipefail

# R and exomePeak2 must be available in the environment.

if [[ $# -ne 4 ]]; then
    echo "Usage: $0 <samples.tsv> <bam_dir> <gtf> <output_dir>"
    exit 1
fi

SAMPLESHEET="$1"
BAM_DIR="$2"
GTF="$3"
OUTDIR="$4"

mkdir -p "$OUTDIR"

echo "Starting exomePeak2: $(date)"

Rscript 02_exomePeak2.R \
    "$SAMPLESHEET" \
    "$BAM_DIR" \
    "$GTF" \
    "$OUTDIR"

echo "Completed exomePeak2: $(date)"

