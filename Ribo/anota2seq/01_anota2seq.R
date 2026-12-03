#!/usr/bin/env Rscript

# Translational regulation and buffering using anota2seq

suppressPackageStartupMessages({
    library(anota2seq)
})

# Input arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 6) {
    stop(paste(
        "Usage: Rscript 01_anota2seq.R",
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

comparison <- paste0(treated, "_vs_", control)
outdir <- file.path(outdir, comparison)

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

# Select experimental groups
meta <- meta[meta$group %in% c(control, treated), ]

stopifnot(
    sum(meta$group == control) >= 3,
    sum(meta$group == treated) >= 3
)

samples <- meta$sample

ribo <- ribo[, samples, drop = FALSE]
rna  <- rna[rownames(ribo), samples, drop = FALSE]

pheno <- factor(
    meta$group,
    levels = c(control, treated)
)

# Define contrast
contrast_mat <- matrix(
    c(-1, 1),
    nrow = 2,
    dimnames = list(
        c(control, treated),
        comparison
    )
)

# Create anota2seq dataset
a2 <- anota2seqDataSetFromMatrix(
    dataP = ribo,
    dataT = rna,
    phenoVec = pheno,
    dataType = "RNAseq",
    normalize = TRUE
)

saveRDS(
    a2,
    file.path(outdir, "anota2seq_pre_run.rds")
)

# Run anota2seq
a2 <- anota2seqRun(
    a2,
    contrasts = contrast_mat,
    performQC = TRUE,
    onlyGroup = FALSE,
    performROT = TRUE,
    analyzemRNA = TRUE,
    analyzeBuffering = TRUE,
    useRVM = TRUE,
    correctionMethod = "BH",
    useProgBar = TRUE
)

# Save results
saveRDS(
    a2,
    file.path(outdir, "anota2seq_post_run.rds")
)

# Export result tables
tables_dir <- file.path(outdir, "tables")
dir.create(tables_dir, showWarnings = FALSE)

export_tables <- function(obj, label = "results", depth = 0) {

    if (is.null(obj) || depth > 5) {
        return(invisible(NULL))
    }

    if (is.data.frame(obj) ||
        is.matrix(obj) ||
        methods::is(obj, "DataFrame")) {

        df <- as.data.frame(obj)

        if (!"gene_id" %in% colnames(df)) {
            df <- cbind(gene_id = rownames(df), df)
        }

        write.table(
            df,
            file.path(tables_dir, paste0(label, ".tsv")),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE
        )

    } else if (isS4(obj)) {

        for (s in slotNames(obj)) {
            export_tables(
                methods::slot(obj, s),
                paste0(label, "_", s),
                depth + 1
            )
        }

    } else if (is.list(obj)) {

        nms <- names(obj)

        if (is.null(nms)) {
            nms <- paste0("item", seq_along(obj))
        }

        for (i in seq_along(obj)) {

            name <- gsub("[^A-Za-z0-9._-]", "_", nms[i])

            export_tables(
                obj[[i]],
                paste0(label, "_", name),
                depth + 1
            )
        }
    }

    invisible(NULL)
}

export_tables(a2)

cat("Completed:", comparison, "\n")
