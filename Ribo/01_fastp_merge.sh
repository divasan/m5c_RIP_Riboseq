#!/bin/bash
#SBATCH --job-name=Ribo_fastp
#SBATCH --time=24:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=8
#SBATCH --output=Ribo_fastp_%j.out
#SBATCH --error=Ribo_fastp_%j.err

set -euo pipefail

# Ribo-seq paired-end read merging and read-length QC
# Required software: fastp, Python 3
# Input: rRNA-depleted paired-end FASTQ files

# Input arguments
if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <samples.tsv> <output_dir>"
    exit 1
fi

SAMPLESHEET="$1"
OUTDIR="$2"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Validate inputs and software
[[ -s "$SAMPLESHEET" ]] || {
    echo "ERROR: Missing sample sheet"
    exit 1
}

for tool in fastp python3; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "ERROR: $tool is not available in PATH"
        exit 1
    }
done

mkdir -p "$OUTDIR"

# Function for read-length quality control
length_summary() {

    python3 - "$1" "$2" <<'PY'
import gzip
import sys
from collections import Counter

fastq = sys.argv[1]
outfile = sys.argv[2]

lengths = Counter()

with gzip.open(fastq, "rt") as f:
    while True:
        header = f.readline()

        if not header:
            break

        seq = f.readline().strip()
        separator = f.readline()
        quality = f.readline()

        if not separator or not quality:
            raise ValueError(f"Incomplete FASTQ record: {fastq}")

        lengths[len(seq)] += 1

n = sum(lengths.values())
mean = sum(k * v for k, v in lengths.items()) / n if n else 0

with open(outfile, "w") as out:
    out.write(f"file={fastq}\n")
    out.write(f"reads={n}\n")
    out.write(f"min={min(lengths) if n else 0}\n")
    out.write(f"mean={mean:.2f}\n")
    out.write(f"max={max(lengths) if n else 0}\n\n")

    out.write("length_nt\tread_count\n")

    for length in sorted(lengths):
        out.write(f"{length}\t{lengths[length]}\n")

print(f"{fastq}: reads={n}, mean_length={mean:.2f}")

PY
}

# Process each sample
while IFS=$'\t' read -r SAMPLE GROUP REP R1 R2; do

    [[ -z "$SAMPLE" ]] && continue
    R2="${R2%$'\r'}"

    echo "Processing $SAMPLE: $(date)"

    # Check input FASTQ files
    [[ -s "$R1" && -s "$R2" ]] || {
        echo "ERROR: Missing FASTQ files for $SAMPLE"
        exit 1
    }

    SAMPLE_OUT="${OUTDIR}/${SAMPLE}"
    mkdir -p "$SAMPLE_OUT"

    MERGED="${SAMPLE_OUT}/${SAMPLE}.merged.fastq.gz"

    # 1. Read-length QC before merging
    length_summary \
        "$R1" \
        "${SAMPLE_OUT}/${SAMPLE}.R1.length_summary.txt"

    length_summary \
        "$R2" \
        "${SAMPLE_OUT}/${SAMPLE}.R2.length_summary.txt"

    # 2. Adapter trimming and paired-end merging
    fastp \
        --in1 "$R1" \
        --in2 "$R2" \
        --merged_out "$MERGED" \
        --merge \
        --detect_adapter_for_pe \
        --thread "$THREADS" \
        --json "${SAMPLE_OUT}/${SAMPLE}.fastp.json" \
        --html "${SAMPLE_OUT}/${SAMPLE}.fastp.html"

    # 3. Read-length QC after merging
    length_summary \
        "$MERGED" \
        "${SAMPLE_OUT}/${SAMPLE}.merged.length_summary.txt"

    echo "Completed $SAMPLE: $(date)"

done < <(tail -n +2 "$SAMPLESHEET")

echo "Workflow completed: $(date)"

