#!/usr/bin/env Rscript

# PCA of DESeq2 normalized counts or VST values, with samples annotated from a
# design CSV (e.g. samples_2D.csv with columns 'sample,condition').
#
# Example:
#   Rscript pca.R --data normalized_counts.csv --design samples_2D.csv --out 02.plots/PCA_norm
#   Rscript pca.R --data vst_normalized_counts.csv --design samples_2D.csv --mode vst --out 02.plots/PCA_vst
#
# Outputs: <out>.png (or the exact --out name if it ends in .png/.pdf),
#          <out>_coords.csv (PC1-5 per sample with the design columns) and
#          <out>_variance.txt (% variance explained per PC).

suppressPackageStartupMessages({
    library(optparse)
    library(ggplot2)
})
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--data",
        type = "character",
        help = "Counts CSV: genes in rows (first column = gene IDs), one column per sample"
    ),
    make_option("--design",
        type = "character",
        help = paste(
            "Design CSV with a 'sample' column (matching --data column names) plus annotation",
            "columns such as 'condition'. Only these samples are used"
        )
    ),
    make_option("--out",
        type = "character",
        help = "Output plot path. Ends in .png or .pdf, or is a prefix that gets .png added"
    ),
    make_option("--mode",
        type = "character", default = "norm",
        help = paste(
            "norm = DESeq2 normalized counts: keep genes > 10 in >= 3 samples, log2(x + 10),",
            "PCA on scaled genes. vst = VST values: keep the --ntop most variable genes, no",
            "log, no scaling (as DESeq2::plotPCA) [default %default]"
        )
    ),
    make_option("--ntop",
        type = "integer", default = 500L,
        help = "vst mode: number of most variable genes used [default %default]"
    ),
    make_option("--color_by",
        type = "character", default = "condition",
        help = "Design column used for color and ellipses [default %default]"
    ),
    make_option("--shape_by",
        type = "character", default = NULL,
        help = "Design column used for point shape [default: same as --color_by]"
    ),
    make_option("--label",
        type = "character", default = "sample",
        help = "Design column used to label points, or 'none' [default %default]"
    ),
    make_option("--title",
        type = "character", default = NULL,
        help = "Plot title [default: 'PCA (<mode>)']"
    )
)))

for (o in c("data", "design", "out")) {
    if (is.null(opt[[o]])) stop("--", o, " is required")
}
for (f in c(opt$data, opt$design)) if (!file.exists(f)) stop("File not found: ", f)
if (!opt$mode %in% c("norm", "vst")) stop("--mode must be 'norm' or 'vst'")
shape_by <- if (is.null(opt$shape_by)) opt$color_by else opt$shape_by

# ---- Read data and design ------------------------------------------------------------
df <- read.csv(opt$data, check.names = FALSE, stringsAsFactors = FALSE)
rownames(df) <- make.unique(as.character(df[[1]]))
df <- df[, -1, drop = FALSE]
# keep sample columns only (drops e.g. a 'gene' symbol column next to the IDs)
df <- df[, vapply(df, is.numeric, logical(1)), drop = FALSE]

design <- read.csv(opt$design, check.names = FALSE, stringsAsFactors = FALSE)
names(design) <- trimws(names(design))
if (!"sample" %in% names(design)) stop("The design file needs a 'sample' column")
# trim stray whitespace (e.g. "NIKS_pLXSB " from Excel)
design[] <- lapply(design, function(x) if (is.character(x)) trimws(x) else x)
needed <- unique(c(opt$color_by, shape_by, if (opt$label != "none") opt$label))
missing_cols <- setdiff(needed, names(design))
if (length(missing_cols)) stop("Columns not in the design file: ", paste(missing_cols, collapse = ", "))

missing_samples <- setdiff(design$sample, colnames(df))
if (length(missing_samples)) {
    stop("Design samples not found in --data: ", paste(missing_samples, collapse = ", "))
}
expression_matrix <- as.matrix(df[, design$sample, drop = FALSE])
n_ignored <- length(setdiff(colnames(df), design$sample))
if (n_ignored) message(sprintf("Using %d design samples; %d other columns in --data ignored", nrow(design), n_ignored))

# ---- Transform / select genes ---------------------------------------------------------
if (opt$mode == "norm") {
    # remove rows that have fewer than 3 samples with expression > 10
    expression_matrix <- expression_matrix[rowSums(expression_matrix > 10) >= 3, , drop = FALSE]
    # log2-transform the expression matrix (log2(x + 10))
    expression_matrix <- log2(expression_matrix + 10)
    scale_genes <- TRUE
} else {
    # keep the ntop most variable genes
    gene_vars <- apply(expression_matrix, 1, var)
    top_genes <- order(gene_vars, decreasing = TRUE)[seq_len(min(opt$ntop, length(gene_vars)))]
    expression_matrix <- expression_matrix[top_genes, , drop = FALSE]
    scale_genes <- FALSE
}
# genes constant across the chosen samples have no variance and break scaling
expression_matrix <- expression_matrix[apply(expression_matrix, 1, var) > 0, , drop = FALSE]
cat(sprintf("Mode: %s, %d genes x %d samples\n", opt$mode, nrow(expression_matrix), ncol(expression_matrix)))

# ---- PCA --------------------------------------------------------------------------------
pca <- prcomp(t(expression_matrix), scale. = scale_genes)
pct_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

n_pc <- min(5, ncol(pca$x))
pca_data <- cbind(design, as.data.frame(pca$x[design$sample, 1:n_pc, drop = FALSE]))
for (col in unique(c(opt$color_by, shape_by))) {
    pca_data[[col]] <- factor(pca_data[[col]], levels = unique(pca_data[[col]]))
}

# ---- Output files ---------------------------------------------------------------------------
if (grepl("\\.(png|pdf)$", opt$out, ignore.case = TRUE)) {
    plot_file <- opt$out
    stem <- sub("\\.(png|pdf)$", "", opt$out, ignore.case = TRUE)
} else {
    plot_file <- paste0(opt$out, ".png")
    stem <- opt$out
}
dir.create(dirname(plot_file), showWarnings = FALSE, recursive = TRUE)
write_parameters(opt, paste0(stem, "_parameters.csv"))
write.csv(pca_data, paste0(stem, "_coords.csv"), row.names = FALSE)
writeLines(paste0("PC", 1:n_pc, ": ", pct_var[1:n_pc], "%"), paste0(stem, "_variance.txt"))

# ---- Plot ------------------------------------------------------------------------------------
# ellipses need >= 4 samples per group; ggplot runs out of shapes after 6 groups
ell_groups <- names(which(table(pca_data[[opt$color_by]]) >= 4))
use_shape <- nlevels(pca_data[[shape_by]]) <= 6
if (!use_shape) message(sprintf("'%s' has more than 6 groups; points will not use shapes", shape_by))

pt_aes <- if (use_shape) {
    aes(color = .data[[opt$color_by]], shape = .data[[shape_by]])
} else {
    aes(color = .data[[opt$color_by]])
}
pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2)) +
    stat_ellipse(
        data = pca_data[pca_data[[opt$color_by]] %in% ell_groups, , drop = FALSE],
        aes(fill = .data[[opt$color_by]], color = .data[[opt$color_by]]),
        geom = "polygon", alpha = 0.2, level = 0.6, show.legend = FALSE
    ) +
    geom_point(pt_aes, size = 2.5) +
    labs(
        title = if (is.null(opt$title)) paste0("PCA (", opt$mode, ")") else opt$title,
        x = paste0("PC1 (", pct_var[1], "%)"), y = paste0("PC2 (", pct_var[2], "%)")
    ) +
    theme_classic()
if (opt$label != "none") {
    pca_plot <- pca_plot +
        geom_text(aes(label = .data[[opt$label]], color = .data[[opt$color_by]]),
            vjust = -1, size = 3, show.legend = FALSE
        )
}

ggsave(plot_file, plot = pca_plot, width = 8, height = 6, dpi = 300)
cat("PCA plot saved to", plot_file, "\n")
cat("PC coordinates saved to", paste0(stem, "_coords.csv"), "\n")

write_session_info(paste0(stem, "_sessionInfo.txt"))
