#!/usr/bin/env Rscript

# Individual-sample meRIP-seq peak calling using exomePeak2

suppressPackageStartupMessages({
    library(exomePeak2)
})

# Input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
    stop("Usage: Rscript 02_exomePeak2.R <samples.tsv> <bam_dir> <gtf> <output_dir>")
}

samplesheet <- args[1]
bam_dir     <- args[2]
gtf         <- args[3]
outdir      <- args[4]

# Validate inputs
stopifnot(
    file.exists(samplesheet),
    dir.exists(bam_dir),
    file.exists(gtf)
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read sample metadata
samples <- read.delim(samplesheet, stringsAsFactors = FALSE)

# Peak calling parameters
strandness      <- "unstrand"
fragment_length <- 150
bin_size        <- 25
step_size       <- 25

# Identify RIP and Input libraries
rip_samples   <- subset(samples, assay == "RIP")
input_samples <- subset(samples, assay == "Input")

# Construct matched RIP-Input pairs
pairs <- merge(
    rip_samples,
    input_samples,
    by = c("group", "replicate"),
    suffixes = c("_RIP", "_Input")
)

# Validate sample pairing
stopifnot(
    nrow(pairs) > 0,
    nrow(pairs) == nrow(rip_samples),
    nrow(pairs) == nrow(input_samples),
    !anyDuplicated(pairs$sample_RIP),
    !anyDuplicated(pairs$sample_Input)
)

cat("exomePeak2 version:", 
    as.character(packageVersion("exomePeak2")), "\n")

cat("Matched RIP-Input pairs:", nrow(pairs), "\n")

# Run peak calling for each biological replicate
for (i in seq_len(nrow(pairs))) {

    rip_bam <- file.path(
        bam_dir,
        paste0(
            pairs$sample_RIP[i],
            ".Aligned.sortedByCoord.out.bam"
        )
    )

    input_bam <- file.path(
        bam_dir,
        paste0(
            pairs$sample_Input[i],
            ".Aligned.sortedByCoord.out.bam"
        )
    )

    # Check BAM files and indices
    for (bam in c(rip_bam, input_bam)) {

        if (!file.exists(bam)) {
            stop("Missing BAM: ", bam)
        }

        if (!file.exists(paste0(bam, ".bai"))) {
            stop("Missing BAM index: ", bam)
        }
    }

    experiment_name <- paste0(
        pairs$sample_RIP[i],
        "_vs_Input"
    )

    save_dir <- file.path(outdir, experiment_name)

    dir.create(
        save_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    cat("\nRunning:", experiment_name, "\n")

    # RIP versus matched Input peak calling
    res <- exomePeak2(
        bam_ip = rip_bam,
        bam_input = input_bam,
        gff = gtf,
        genome = NULL,
        strandness = strandness,
        fragment_length = fragment_length,
        bin_size = bin_size,
        step_size = step_size,
        save_dir = save_dir,
        experiment_name = experiment_name
    )

    # Save R object
    saveRDS(
        res,
        file.path(
            save_dir,
            paste0(experiment_name, ".rds")
        )
    )

    cat("Completed:", experiment_name, "\n")
}

cat("\nAll peak calling analyses completed.\n")


