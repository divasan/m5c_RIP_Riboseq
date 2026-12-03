#!/usr/bin/env Rscript

# Differential translational efficiency using DESeq2

suppressPackageStartupMessages({
    library(DESeq2)
})

# Input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 6) {
    stop(paste(
        "Usage: Rscript 01_DESeq2_TE.R",
        "<ribo_counts> <rna_counts> <metadata> <output_dir>",
        "<control_group> <treated_group>"
    ))
}

ribo_file     <- args[1]
rna_file      <- args[2]
metadata_file <- args[3]
outdir        <- args[4]
control       <- args[5]
treated       <- args[6]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Read count matrices
read_counts <- function(filename) {

    df <- read.delim(filename, check.names = FALSE)

    stopifnot(
        "gene_id" %in% colnames(df),
        !anyDuplicated(df$gene_id)
    )

    rownames(df) <- df$gene_id
    df$gene_id <- NULL

    mat <- as.matrix(df)

    stopifnot(
        all(is.finite(mat)),
        all(mat >= 0)
    )

    round(mat)
}

ribo <- read_counts(ribo_file)
rna  <- read_counts(rna_file)

meta <- read.delim(metadata_file, stringsAsFactors = FALSE)

# Validate genes and samples
stopifnot(
    setequal(rownames(ribo), rownames(rna)),
    !anyDuplicated(meta$sample),
    all(meta$sample %in% colnames(ribo)),
    all(meta$sample %in% colnames(rna)),
    control != treated,
    all(c(control, treated) %in% meta$group)
)

# Match gene and sample order
samples <- meta$sample

rna  <- rna[rownames(ribo), samples, drop = FALSE]
ribo <- ribo[, samples, drop = FALSE]

# Combine RNA and Ribo counts
colnames(rna)  <- paste0(samples, "_RNA")
colnames(ribo) <- paste0(samples, "_Ribo")

combined_counts <- cbind(rna, ribo)

# Sample metadata
coldata <- data.frame(
    sample = rep(samples, 2),

    assay = factor(
        rep(c("RNA", "Ribo"), each = length(samples)),
        levels = c("RNA", "Ribo")
    ),

    group = relevel(
        factor(rep(meta$group, 2)),
        ref = control
    ),

    row.names = colnames(combined_counts)
)

# DESeq2 interaction model
dds <- DESeqDataSetFromMatrix(
    countData = combined_counts,
    colData = coldata,
    design = ~ group + assay + group:assay
)

# Remove low-count genes
dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds)

coef_names <- resultsNames(dds)
print(coef_names)

# Identify coefficients
rna_coef <- paste0(
    "group_", treated, "_vs_", control
)

te_coef <- paste0(
    "group", treated, ".assayRibo"
)

stopifnot(
    rna_coef %in% coef_names,
    te_coef %in% coef_names
)

# RNA differential expression
rna_res <- results(
    dds,
    name = rna_coef
)

# Differential translational efficiency
te_res <- results(
    dds,
    name = te_coef
)

# Differential ribosome occupancy
ribo_res <- results(
    dds,
    contrast = list(c(rna_coef, te_coef))
)

# Save results
comparison <- paste0(treated, "_vs_", control)

write_results <- function(res, prefix) {

    df <- as.data.frame(res)
    df$gene_id <- rownames(df)

    df <- df[, c(
        "gene_id",
        setdiff(colnames(df), "gene_id")
    )]

    df <- df[order(df$padj, na.last = TRUE), ]

    write.table(
        df,
        file.path(outdir, paste0(prefix, "_", comparison, ".tsv")),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write_results(rna_res, "RNA")
write_results(ribo_res, "Ribo")
write_results(te_res, "TE")

# Summarize significant genes
count_sig <- function(res, fdr = 0.05, lfc = 1) {

    sum(
        !is.na(res$padj) &
        res$padj < fdr &
        abs(res$log2FoldChange) >= lfc
    )
}

summary_table <- data.frame(
    comparison = comparison,
    n_genes = nrow(te_res),
    RNA_sig_n = count_sig(rna_res),
    Ribo_sig_n = count_sig(ribo_res),
    TE_high_conf = count_sig(te_res, 0.05, 1),
    TE_medium = count_sig(te_res, 0.25, 1),
    TE_exploratory = sum(
        abs(te_res$log2FoldChange) >= 1.5,
        na.rm = TRUE
    )
)

write.table(
    summary_table,
    file.path(outdir, paste0("DESeq2_summary_", comparison, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

print(summary_table)

cat("Completed:", comparison, "\n")
