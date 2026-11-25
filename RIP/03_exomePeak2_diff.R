#!/usr/bin/env Rscript

# Differential meRIP-seq enrichment analysis using exomePeak2

suppressPackageStartupMessages({
    library(BiocParallel)
    library(exomePeak2)
})

# Input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 7) {
    stop(paste(
        "Usage: Rscript 03_exomePeak2_diff.R",
        "<samples.tsv> <bam_dir> <gtf> <output_dir>",
        "<control_group> <treated_group> <threads>"
    ))
}

samplesheet   <- args[1]
bam_dir       <- args[2]
gtf           <- args[3]
outdir        <- args[4]
control_group <- args[5]
treated_group <- args[6]
parallel_n    <- as.integer(args[7])

# Validate inputs
stopifnot(
    file.exists(samplesheet),
    dir.exists(bam_dir),
    file.exists(gtf),
    control_group != treated_group,
    !is.na(parallel_n),
    parallel_n >= 1
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read sample metadata
samples <- read.delim(samplesheet, stringsAsFactors = FALSE)

# exomePeak2 parameters
strandness      <- "unstrand"
fragment_length <- 150
bin_size        <- 25
step_size       <- 25

# Construct matched RIP and Input BAMs for each group
make_group <- function(group_name) {

    group_samples <- subset(samples, group == group_name)

    rip_samples <- subset(group_samples, assay == "RIP")
    input_samples <- subset(group_samples, assay == "Input")

    pairs <- merge(
        rip_samples,
        input_samples,
        by = c("group", "replicate"),
        suffixes = c("_RIP", "_Input")
    )

    # Validate replicate pairing
    stopifnot(
        nrow(pairs) >= 2,
        nrow(pairs) == nrow(rip_samples),
        nrow(pairs) == nrow(input_samples),
        !anyDuplicated(pairs$sample_RIP),
        !anyDuplicated(pairs$sample_Input)
    )

    ip_bams <- file.path(
        bam_dir,
        paste0(
            pairs$sample_RIP,
            ".Aligned.sortedByCoord.out.bam"
        )
    )

    input_bams <- file.path(
        bam_dir,
        paste0(
            pairs$sample_Input,
            ".Aligned.sortedByCoord.out.bam"
        )
    )

    # Check BAM files and indices
    for (bam in c(ip_bams, input_bams)) {

        if (!file.exists(bam)) {
            stop("Missing BAM: ", bam)
        }

        if (!file.exists(paste0(bam, ".bai"))) {
            stop("Missing BAM index: ", bam)
        }
    }

    cat("Group:", group_name, "\n")
    cat("Biological replicates:", nrow(pairs), "\n")

    list(
        ip = ip_bams,
        input = input_bams
    )
}

# Prepare experimental groups
control <- make_group(control_group)
treated <- make_group(treated_group)

# Define comparison
experiment_name <- paste0(
    treated_group,
    "_vs_",
    control_group
)

save_dir <- file.path(outdir, experiment_name)

dir.create(
    save_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

cat("exomePeak2 version:",
    as.character(packageVersion("exomePeak2")), "\n")

cat("Comparison:", experiment_name, "\n")
cat("Control:", control_group, "\n")
cat("Treated:", treated_group, "\n")
cat("Threads:", parallel_n, "\n")
cat("Started:", format(Sys.time()), "\n")

# Differential enrichment analysis
res <- exomePeak2(
    bam_ip = control$ip,
    bam_input = control$input,
    bam_ip_treated = treated$ip,
    bam_input_treated = treated$input,
    gff = gtf,
    genome = NULL,
    strandness = strandness,
    fragment_length = fragment_length,
    bin_size = bin_size,
    step_size = step_size,
    parallel = parallel_n,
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
cat("Results:", save_dir, "\n")
cat("Finished:", format(Sys.time()), "\n")

