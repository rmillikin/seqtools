#!/usr/bin/env Rscript

# Gene Set Variation Analysis (GSVA / ssGSEA) on a normalized count matrix.
#
# Scores every gene set in every sample, then (with --design and --contrasts)
# tests each contrast's scores with limma and draws heatmaps.
#
# Input matrix: a CSV with a 'gene' column plus one column per sample (e.g.
# DESeq2 normalized_counts.csv). DESeq2 statistic columns (baseMean,
# log2FoldChange, ...) are ignored. Ensembl IDs are converted to gene symbols
# with org.Hs.eg.db so they match symbol GMTs.
#
# Outputs (prefix --out):
#   <out>_gsva_scores.csv                     gene set x sample scores
#   <out>_gsva_<treatment>_vs_<control>.csv   limma results per contrast
#   <out>_gsva_sample_heatmap.pdf             per-sample scores
#   <out>_gsva_condition_heatmap.pdf          mean score per condition
#   <out>_gsva_contrast_heatmap.pdf           limma logFC per contrast (* padj < 0.05, ** < 0.01)

suppressPackageStartupMessages({
    library(optparse)
    library(GSVA)
    library(limma)
    library(ComplexHeatmap)
    library(circlize)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--data",
        type = "character",
        help = "Normalized count matrix CSV with a 'gene' column and one column per sample"
    ),
    make_option("--gene_set",
        type = "character",
        help = "A .gmt file, or a CSV listing GMT files (one per row, header 'gmt')"
    ),
    make_option("--out", type = "character", help = "Output prefix (a trailing .csv/.png is ignored)"),
    make_option("--design",
        type = "character", default = NULL,
        help = "CSV with columns 'sample,condition'. Only these samples are used, in this order [default: all samples]"
    ),
    make_option("--contrasts",
        type = "character", default = NULL,
        help = "CSV with columns 'treatment,control' (conditions from --design) tested with limma [default: none]"
    ),
    make_option("--method",
        type = "character", default = "gsva",
        help = "gsva or ssgsea [default %default]"
    ),
    make_option("--min_size", type = "integer", default = 10L, help = "Minimum gene set size [default %default]"),
    make_option("--max_size",
        type = "integer", default = 500L,
        help = "Maximum gene set size; raise for large custom signatures [default %default]"
    ),
    make_option("--min_count",
        type = "double", default = 10,
        help = "Keep genes with count > min_count in at least --min_samples samples [default %default]"
    ),
    make_option("--min_samples", type = "integer", default = 3L, help = "See --min_count [default %default]"),
    make_option("--filter",
        type = "character", default = NULL,
        help = "Comma-separated gene set names to show in the heatmaps [default: top --top gene sets]"
    ),
    make_option("--top",
        type = "integer", default = 50L,
        help = "Without --filter, heatmaps show this many gene sets: lowest limma padj across contrasts, or most variable without contrasts [default %default]"
    ),
    make_option("--min", type = "double", default = -1, help = "Heatmap color scale minimum [default %default]"),
    make_option("--mid", type = "double", default = 0, help = "Heatmap color scale middle [default %default]"),
    make_option("--max", type = "double", default = 1, help = "Heatmap color scale maximum [default %default]")
)))

for (arg in c("data", "gene_set", "out")) {
    if (is.null(opt[[arg]])) stop(sprintf("--%s is required", arg))
}
if (!opt$method %in% c("gsva", "ssgsea")) stop("--method must be 'gsva' or 'ssgsea'")
stem <- paste0(sub("\\.(csv|png)$", "", opt$out), "_", opt$method)
dir.create(dirname(stem), showWarnings = FALSE, recursive = TRUE)
write_parameters(opt, paste0(stem, "_parameters.csv"))

# ---- Gene sets ------------------------------------------------------------------
read_gmt <- function(f) {
    lines <- strsplit(readLines(f), "\t")
    setNames(lapply(lines, function(x) unique(x[-(1:2)])), vapply(lines, `[`, "", 1))
}
gmt_files <- if (grepl("\\.gmt$", opt$gene_set)) {
    opt$gene_set
} else {
    tab <- read.csv(opt$gene_set, stringsAsFactors = FALSE)
    if ("gmt" %in% names(tab)) tab$gmt else tab[[1]]
}
missing_gmt <- gmt_files[!file.exists(gmt_files)]
if (length(missing_gmt)) stop("GMT file(s) not found: ", paste(missing_gmt, collapse = ", "))
gene_sets <- do.call(c, lapply(gmt_files, read_gmt))
gene_sets <- gene_sets[!duplicated(names(gene_sets))]
message(sprintf("[gsva] loaded %d gene sets from %d GMT file(s)", length(gene_sets), length(gmt_files)))

# ---- Expression matrix ------------------------------------------------------------
df <- read.csv(opt$data, check.names = FALSE)
if (!"gene" %in% names(df)) stop("The 'gene' column was not found in ", opt$data)
deseq_cols <- c("gene", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
sample_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], deseq_cols)

# Restrict to (and order by) the samples in --design
design <- NULL
if (!is.null(opt$design)) {
    design <- read.csv(opt$design, stringsAsFactors = FALSE)
    stopifnot(all(c("sample", "condition") %in% names(design)))
    # trim stray whitespace (e.g. "NIKS_pLXSB " from Excel) so names match the contrasts
    design$sample <- trimws(design$sample)
    design$condition <- trimws(design$condition)
    missing_samples <- setdiff(design$sample, sample_cols)
    if (length(missing_samples)) stop("Design samples not in --data: ", paste(missing_samples, collapse = ", "))
    sample_cols <- design$sample
}
expr <- as.matrix(df[, sample_cols, drop = FALSE])

# Gene IDs -> symbols: Ensembl IDs via org.Hs.eg.db, anything else kept as is.
ids <- sub("\\.[0-9]+$", "", as.character(df$gene))
symbols <- ids
is_ens <- grepl("^ENSG[0-9]{11}$", ids)
if (any(is_ens)) {
    symbols[is_ens] <- AnnotationDbi::mapIds(org.Hs.eg.db,
        keys = ids[is_ens], column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
    )
    message(sprintf(
        "[gsva] %d of %d Ensembl IDs mapped to symbols (unmapped dropped)",
        sum(!is.na(symbols[is_ens])), sum(is_ens)
    ))
}
keep <- !is.na(symbols) & symbols != ""
expr <- expr[keep, , drop = FALSE]
symbols <- symbols[keep]

# Low-expression filter, then collapse duplicate symbols to the most expressed row
expressed <- rowSums(expr > opt$min_count) >= opt$min_samples
expr <- expr[expressed, , drop = FALSE]
symbols <- symbols[expressed]
ord <- order(rowMeans(expr), decreasing = TRUE)
expr <- expr[ord, , drop = FALSE]
symbols <- symbols[ord]
expr <- expr[!duplicated(symbols), , drop = FALSE]
rownames(expr) <- symbols[!duplicated(symbols)]
message(sprintf(
    "[gsva] %d genes x %d samples after filtering (count > %g in >= %d samples)",
    nrow(expr), ncol(expr), opt$min_count, opt$min_samples
))

# ---- GSVA / ssGSEA ----------------------------------------------------------------
if (opt$method == "gsva") {
    # Normalized counts are not integers; round for the Poisson kernel.
    param <- gsvaParam(round(expr), gene_sets,
        minSize = opt$min_size, maxSize = opt$max_size, kcdf = "Poisson", tau = 1
    )
} else {
    # log2 and centre each gene across samples, as in the original script
    lexpr <- log2(expr + 1)
    param <- ssgseaParam(lexpr - rowMeans(lexpr), gene_sets,
        minSize = opt$min_size, maxSize = opt$max_size, alpha = 0.25
    )
}
scores <- gsva(param, verbose = FALSE)
message(sprintf("[gsva] scored %d gene sets", nrow(scores)))
if (nrow(scores) == 0) stop("No gene sets between --min_size and --max_size genes after filtering")

scores_out <- paste0(stem, "_scores.csv")
write.csv(data.frame(gene_set = rownames(scores), scores, check.names = FALSE),
    scores_out,
    row.names = FALSE
)
message(sprintf("[gsva] wrote %s", scores_out))

# ---- limma per contrast -------------------------------------------------------------
contrast_res <- list()
if (!is.null(opt$contrasts)) {
    if (is.null(design)) stop("--contrasts needs --design")
    contrasts <- read.csv(opt$contrasts, stringsAsFactors = FALSE)
    stopifnot(all(c("treatment", "control") %in% names(contrasts)))
    contrasts$treatment <- trimws(contrasts$treatment)
    contrasts$control <- trimws(contrasts$control)
    for (i in seq_len(nrow(contrasts))) {
        trt <- contrasts$treatment[i]
        ctl <- contrasts$control[i]
        name <- paste0(trt, "_vs_", ctl)
        trt_s <- design$sample[design$condition == trt]
        ctl_s <- design$sample[design$condition == ctl]
        if (length(trt_s) < 2 || length(ctl_s) < 2) {
            message(sprintf("[gsva] skipping %s: needs >= 2 samples per group", name))
            next
        }
        group <- factor(c(rep("control", length(ctl_s)), rep("treatment", length(trt_s))),
            levels = c("control", "treatment")
        )
        fit <- eBayes(lmFit(scores[, c(ctl_s, trt_s)], model.matrix(~group)))
        tt <- topTable(fit, coef = 2, adjust.method = "fdr", number = Inf) # logFC = treatment - control
        contrast_res[[name]] <- tt
        f <- paste0(stem, "_", name, ".csv")
        write.csv(data.frame(gene_set = rownames(tt), tt), f, row.names = FALSE)
        message(sprintf(
            "[gsva] %s: %d gene sets with adj.P.Val < 0.05 -> %s",
            name, sum(tt$adj.P.Val < 0.05), f
        ))
    }
}

# ---- Gene sets to plot ----------------------------------------------------------------
if (!is.null(opt$filter)) {
    show <- intersect(trimws(strsplit(opt$filter, ",")[[1]]), rownames(scores))
    if (!length(show)) stop("None of the --filter gene sets were scored")
} else if (length(contrast_res)) {
    p_mat <- sapply(contrast_res, function(tt) tt[rownames(scores), "adj.P.Val"])
    best_p <- setNames(apply(matrix(p_mat, nrow = nrow(scores)), 1, min, na.rm = TRUE), rownames(scores))
    show <- names(sort(best_p))[seq_len(min(opt$top, length(best_p)))]
} else {
    v <- apply(scores, 1, var)
    show <- names(sort(v, decreasing = TRUE))[seq_len(min(opt$top, length(v)))]
}
labels <- strtrim(gsub("_", " ", show), 70)
message(sprintf("[gsva] plotting %d gene sets", length(show)))

col_fun <- colorRamp2(c(opt$min, opt$mid, opt$max), c("blue", "white", "red"), space = "LUV")
cluster_rows <- length(show) > 1
save_heatmap <- function(ht, file, n_col, title = NULL) {
    # extra height for long (rotated) column names such as contrast names
    pdf(file, height = max(4, 0.16 * length(show) + 5), width = max(8, 0.3 * n_col + 8))
    draw(ht,
        column_title = title, heatmap_legend_side = "right", annotation_legend_side = "right",
        padding = unit(c(8, 4, 4, 4), "mm")
    )
    dev.off()
    message(sprintf("[gsva] wrote %s", file))
}
heatmap_args <- list(
    cluster_rows = cluster_rows, cluster_columns = FALSE,
    row_labels = labels, row_names_gp = gpar(fontsize = 7),
    column_names_gp = gpar(fontsize = 8), row_names_max_width = unit(12, "cm")
)

# Per-sample heatmap, annotated by condition
top_anno <- NULL
if (!is.null(design)) {
    conds <- unique(design$condition)
    pal <- setNames(hcl.colors(length(conds), "Dark 3"), conds)
    top_anno <- HeatmapAnnotation(condition = design$condition, col = list(condition = pal))
}
save_heatmap(
    do.call(Heatmap, c(
        list(scores[show, , drop = FALSE], name = "Score", col = col_fun, top_annotation = top_anno),
        heatmap_args
    )),
    paste0(stem, "_sample_heatmap.pdf"), ncol(scores)
)

# Mean score per condition
if (!is.null(design)) {
    avg <- sapply(unique(design$condition), function(cond) {
        rowMeans(scores[show, design$sample[design$condition == cond], drop = FALSE])
    })
    avg <- matrix(avg, nrow = length(show), dimnames = list(show, unique(design$condition)))
    save_heatmap(
        do.call(Heatmap, c(list(avg, name = "Mean score", col = col_fun), heatmap_args)),
        paste0(stem, "_condition_heatmap.pdf"), ncol(avg)
    )
}

# limma logFC per contrast, starred by adjusted p-value
if (length(contrast_res)) {
    lfc <- sapply(contrast_res, function(tt) tt[show, "logFC"])
    padj <- sapply(contrast_res, function(tt) tt[show, "adj.P.Val"])
    lfc <- matrix(lfc, nrow = length(show), dimnames = list(show, names(contrast_res)))
    padj <- matrix(padj, nrow = length(show), dimnames = dimnames(lfc))
    lim <- max(abs(lfc), na.rm = TRUE)
    stars <- function(j, i, x, y, width, height, fill) {
        p <- padj[i, j]
        s <- if (is.na(p)) "" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
        if (nzchar(s)) grid.text(s, x, y, gp = gpar(fontsize = 9))
    }
    save_heatmap(
        do.call(Heatmap, c(
            list(lfc,
                name = "logFC",
                col = colorRamp2(c(-lim, 0, lim), c("blue", "white", "red"), space = "LUV"),
                cell_fun = stars
            ),
            heatmap_args
        )),
        paste0(stem, "_contrast_heatmap.pdf"), ncol(lfc),
        title = "limma logFC of GSVA scores (* padj < 0.05, ** padj < 0.01)"
    )
}

write_session_info(paste0(stem, "_sessionInfo.txt"))
