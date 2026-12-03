#!/usr/bin/env Rscript

# Prepare matched Ribo-seq and RNA-seq count matrices

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
    stop("Usage: Rscript 04_prepare_counts.R <ribo_counts> <rna_counts> <samples.tsv> <output_dir>")
}

ribo_file   <- args[1]
rna_file    <- args[2]
samplesheet <- args[3]
outdir      <- args[4]

stopifnot(
    file.exists(ribo_file),
    file.exists(rna_file),
    file.exists(samplesheet)
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read sample metadata
meta <- read.delim(samplesheet, stringsAsFactors = FALSE)
samples <- meta$sample

stopifnot(!anyDuplicated(samples))

# Read Ribo-seq featureCounts matrix
ribo <- read.delim(
    ribo_file,
    comment.char = "#",
    check.names = FALSE
)

anno_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
ribo_cols <- setdiff(colnames(ribo), anno_cols)

ribo <- ribo[, c("Geneid", ribo_cols), drop = FALSE]

ribo_names <- basename(ribo_cols)
ribo_names <- sub("\\.mapq10\\.bam$", "", ribo_names)
ribo_names <- sub("_Ribo$", "", ribo_names)

colnames(ribo) <- c("gene_id", ribo_names)

# Read RNA-seq Salmon counts
rna <- read.delim(
    rna_file,
    check.names = FALSE
)

input_cols <- grep("_input$", colnames(rna), value = TRUE)

if (length(input_cols) == 0) {
    stop("No RNA input columns found")
}

rna <- rna[, c("gene_id", input_cols), drop = FALSE]
colnames(rna) <- c("gene_id", sub("_input$", "", input_cols))

# Clean count matrices
clean_counts <- function(df) {

    stopifnot(!anyDuplicated(colnames(df)))

    for (j in seq_len(ncol(df))[-1]) {
        df[[j]] <- as.numeric(df[[j]])
    }

    df[is.na(df)] <- 0

    df <- aggregate(. ~ gene_id, data = df, FUN = sum)

    rownames(df) <- df$gene_id
    df$gene_id <- NULL

    mat <- round(as.matrix(df))
    storage.mode(mat) <- "integer"

    stopifnot(all(mat >= 0))

    mat
}

ribo <- clean_counts(ribo)
rna  <- clean_counts(rna)

# Match genes and samples
common_genes <- intersect(rownames(ribo), rownames(rna))

stopifnot(
    length(common_genes) > 0,
    all(samples %in% colnames(ribo)),
    all(samples %in% colnames(rna))
)

ribo <- ribo[common_genes, samples, drop = FALSE]
rna  <- rna[common_genes, samples, drop = FALSE]

stopifnot(
    identical(rownames(ribo), rownames(rna)),
    identical(colnames(ribo), colnames(rna))
)

# Save count matrices
write_matrix <- function(mat, filename) {

    write.table(
        data.frame(
            gene_id = rownames(mat),
            mat,
            check.names = FALSE
        ),
        file = file.path(outdir, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write_matrix(ribo, "ribo_featurecounts_clean.tsv")
write_matrix(rna, "rna_salmon_input_clean.tsv")

# Save sample metadata
write.table(
    meta[, c("sample", "group", "replicate")],
    file.path(outdir, "sample_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Calculate sample-level translational efficiency
ribo_libsize <- colSums(ribo)
rna_libsize  <- colSums(rna)

stopifnot(
    all(ribo_libsize > 0),
    all(rna_libsize > 0)
)

ribo_cpm <- sweep(ribo, 2, ribo_libsize, "/") * 1e6
rna_cpm  <- sweep(rna, 2, rna_libsize, "/") * 1e6

te_mat <- log2(ribo_cpm + 1) - log2(rna_cpm + 1)

write_matrix(te_mat, "sample_level_TE_log2CPM.tsv")

# Save TE summary
te_summary <- data.frame(
    sample = samples,
    group = meta$group,
    Ribo_library_size = ribo_libsize,
    RNA_library_size = rna_libsize,
    Median_sample_TE = apply(te_mat, 2, median),
    Mean_sample_TE = colMeans(te_mat)
)

write.table(
    te_summary,
    file.path(outdir, "sample_level_TE_summary.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("Genes retained:", nrow(ribo), "\n")
cat("Samples retained:", ncol(ribo), "\n")
cat("Completed: ", format(Sys.time()), "\n")
