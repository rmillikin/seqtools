suppressPackageStartupMessages(library("optparse"))
suppressPackageStartupMessages(library("ggplot2"))
suppressPackageStartupMessages(library(ggrepel))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

# Define command-line options
option_list <- list(
    make_option(c("--data"),
        type = "character", default = NULL,
        help = "Path to the data CSV file", metavar = "character"
    ),
    make_option(c("--output"),
        type = "character", default = "volcano_plot.png",
        help = "Output file name for the plot", metavar = "character"
    ),
    make_option(c("--padj_cutoff"),
        type = "numeric", default = 0.05,
        help = "padj cutoff for significance", metavar = "numeric"
    ),
    make_option(c("--l2fc_cutoff"),
        type = "numeric", default = 1.5,
        help = "Log2 fold change cutoff for significance", metavar = "numeric"
    ),
    make_option(c("--title"),
        type = "character", default = "Volcano Plot",
        help = "Title for the plot", metavar = "character"
    ),
    make_option(c("--n_labels"),
        type = "integer", default = 10L,
        help = paste(
            "Number of significant genes to label on EACH side (up and down);",
            "0 = no labels, -1 = label all significant genes [default %default]"
        ),
        metavar = "integer"
    ),
    make_option(c("--label_by"),
        type = "character", default = "padj",
        help = paste(
            "How to pick the genes to label: padj (lowest padj, ties broken by |log2FC|)",
            "or lfc (largest |log2FC|) [default %default]"
        ),
        metavar = "character"
    )
)

# Parse command-line options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Check that required arguments are provided
if (is.null(opt$data)) {
    stop("The data file must be provided using the --data flag")
}
run_prefix <- sub("\\.png$", "", opt$output)
write_parameters(opt, paste0(run_prefix, "_parameters.csv"))

# Load data
data <- read.csv(opt$data, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
# Check for required columns
if (!all(c("padj", "log2FoldChange") %in% colnames(data))) {
    stop("The input data must contain columns named 'padj' and 'log2FoldChange'")
}

# Gene names: symbol column (gene_symbol / gene.x / gene), falling back to the
# gene ID (Row.names / gene_id) for genes without a symbol
name_col <- intersect(c("gene_symbol", "gene.x", "gene"), colnames(data))[1]
id_col <- intersect(c("gene_id", "Row.names"), colnames(data))[1]
if (is.na(name_col) && is.na(id_col)) stop("No gene name column (gene_symbol, gene.x, gene, gene_id or Row.names) found")
gene_name <- if (!is.na(name_col)) trimws(as.character(data[[name_col]])) else rep(NA_character_, nrow(data))
if (!is.na(id_col)) {
    no_name <- is.na(gene_name) | gene_name == ""
    gene_name[no_name] <- as.character(data[[id_col]])[no_name]
}
data$gene_name <- gene_name

# Drop rows that cannot be plotted or named, then duplicate gene names
# (keep the most significant row, i.e. lowest padj)
n_in <- nrow(data)
data <- data[!is.na(data$padj) & !is.na(data$log2FoldChange) & !is.na(data$gene_name) & data$gene_name != "", ]
n_plottable <- nrow(data)
data <- data[order(data$padj), ]
data <- data[!duplicated(data$gene_name), ]
message(sprintf(
    "%d rows read; %d without padj/log2FoldChange/name dropped; %d duplicate gene names dropped; %d genes plotted",
    n_in, n_in - n_plottable, n_plottable - nrow(data), nrow(data)
))
rownames(data) <- data$gene_name
print(head(data))

# check that at least 1 data point is present
if (nrow(data) == 0) {
    stop("Cannot create volcano plot; the input data file is empty. (data path: ", opt$data, ")")
}

# Calculate axis limits
x_min <- min(-5, min(data$log2FoldChange, na.rm = TRUE))
x_max <- max(5, max(data$log2FoldChange, na.rm = TRUE))
# padj can underflow to 0 (-log10 = Inf); plot those at the smallest non-zero padj
n_zero <- sum(data$padj == 0)
if (n_zero > 0) {
    floor_padj <- if (any(data$padj > 0)) min(data$padj[data$padj > 0]) else 1e-300
    message(sprintf("%d genes with padj = 0 plotted at padj = %.3g", n_zero, floor_padj))
}
data$neg_log10_padj <- -log10(pmax(data$padj, if (n_zero > 0) floor_padj else 0))
y_max <- max(35, max(data$neg_log10_padj, na.rm = TRUE))

# add a 'significant' column to the data frame
data$significant <- (abs(data$log2FoldChange) >= opt$l2fc_cutoff) & (data$padj <= opt$padj_cutoff)

# get sig genes
# label the top --n_labels significant genes per direction
if (!opt$label_by %in% c("padj", "lfc")) stop("--label_by must be 'padj' or 'lfc'")
pick_labels <- function(idx) {
    if (opt$n_labels < 0 || length(idx) <= opt$n_labels) return(idx)
    ord <- if (opt$label_by == "padj") {
        order(data$padj[idx], -abs(data$log2FoldChange[idx]))
    } else {
        order(-abs(data$log2FoldChange[idx]), data$padj[idx])
    }
    idx[ord[seq_len(opt$n_labels)]]
}
sig_up <- which(data$significant & data$log2FoldChange > 0)
sig_down <- which(data$significant & data$log2FoldChange < 0)
label_idx <- if (opt$n_labels == 0) integer(0) else c(pick_labels(sig_up), pick_labels(sig_down))
data$lab <- NA_character_
data$lab[label_idx] <- data$gene_name[label_idx]
message(sprintf(
    "%d up / %d down significant genes; labelling %d", length(sig_up), length(sig_down), length(label_idx)
))

# Create a color palette. if the data is significant, use red, otherwise use gray
color_palette <- ifelse(data$significant, "#c41f1f", "gray")

# Create volcano plot
volcano_plot <- ggplot(data, aes(x = log2FoldChange, y = neg_log10_padj)) +
    geom_point(aes(color = significant), alpha = 0.6, size = 2) +
    scale_color_manual(values = c("TRUE" = "#c41f1f", "FALSE" = "gray")) +
    geom_text_repel(aes(label = lab),
        colour = "darkred", size = 2.5, na.rm = TRUE,
        max.overlaps = Inf, min.segment.length = 0, box.padding = 0.4, seed = 1
    ) +
    geom_hline(yintercept = -log10(opt$padj_cutoff), linetype = "dashed", color = "#185295") +
    geom_vline(xintercept = c(-opt$l2fc_cutoff, opt$l2fc_cutoff), linetype = "dashed", color = "#185295") +
    scale_x_continuous(limits = c(x_min, x_max)) +
    scale_y_continuous(limits = c(0, y_max)) +
    labs(
        title = opt$title,
        x = "Log2 Fold Change",
        y = "-Log10 Adj. P-value",
        color = "Significance"
    ) +
    theme_minimal() +
    theme(
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA)
    )

# save as .png
png_filename <- ifelse(grepl(".png$", opt$output), opt$output, paste0(opt$output, ".png"))
ggsave(filename = png_filename, plot = volcano_plot, width = 10, height = 8, dpi = 300)

write_session_info(paste0(run_prefix, "_sessionInfo.txt"))
