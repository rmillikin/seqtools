#!/usr/bin/env Rscript

# Split a DESeq2 results CSV into up- and down-regulated genes, written in the
# format gsea.R expects ('gene', 'gene_symbol', 'direction' + DESeq2 columns).
#
# Outputs (prefix defaults to the input file name without .csv, next to the input):
#   <prefix>_up.csv         log2FoldChange >= --lfc  and p < --pval
#   <prefix>_down.csv       log2FoldChange <= ---lfc and p < --pval
#   <prefix>_de_genes.csv   up + down together -> gsea.R --deseq (ORA gene list)
#   <prefix>_universe.csv   all genes          -> gsea.R --universe (ORA background, GSEA ranks)
#
# Example:
#   Rscript get_de_genes.R --deseq MS_1_vs_NIKS_pLXSB.csv --lfc 1 --pval 0.05
#   Rscript gsea.R --deseq MS_1_vs_NIKS_pLXSB_de_genes.csv \
#       --universe MS_1_vs_NIKS_pLXSB_universe.csv --gene_sets gene_sets.csv --out out.csv

suppressPackageStartupMessages(library(optparse))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--deseq",
        type = "character",
        help = "DESeq2 results CSV (needs log2FoldChange and the --p_column column)"
    ),
    make_option("--lfc",
        type = "double", default = 1,
        help = "log2 fold-change cutoff: up >= lfc, down <= -lfc [default %default]"
    ),
    make_option("--pval",
        type = "double", default = 0.05,
        help = "Keep genes with --p_column below this [default %default]"
    ),
    make_option("--p_column",
        type = "character", default = "padj",
        help = "Column the --pval cutoff is applied to: padj or pvalue [default %default]"
    ),
    make_option("--out",
        type = "character", default = NULL,
        help = "Output prefix [default: the input path without .csv]"
    )
)))

if (is.null(opt$deseq)) stop("--deseq is required")
if (!file.exists(opt$deseq)) stop("File not found: ", opt$deseq)
if (opt$lfc < 0) stop("--lfc must be >= 0 (down-regulated genes use -lfc)")
prefix <- if (is.null(opt$out)) sub("\\.csv$", "", opt$deseq) else sub("\\.csv$", "", opt$out)
write_parameters(opt, paste0(prefix, "_parameters.csv"))

df <- read.csv(opt$deseq, check.names = FALSE, stringsAsFactors = FALSE)
for (col in c("log2FoldChange", opt$p_column)) {
    if (!col %in% names(df)) stop(sprintf("Column '%s' not found in %s", col, opt$deseq))
}

# ---- gene / gene_symbol columns ------------------------------------------------------
# The DESeq2 output here has symbols in 'gene.x' and Ensembl IDs in 'Row.names'
# (merge() leftovers); other files may already have 'gene_symbol' or 'gene'.
first_col <- function(cands) {
    hit <- intersect(cands, names(df))
    if (length(hit)) hit[1] else NULL
}
sym_col <- first_col(c("gene_symbol", "gene.x", "gene", "symbol", "SYMBOL"))
id_col <- first_col(c("Row.names", "gene_id", "ensembl", "gene.y"))
if (is.null(sym_col) && is.null(id_col)) stop("No gene symbol or gene ID column found in ", opt$deseq)

symbol <- if (!is.null(sym_col)) trimws(as.character(df[[sym_col]])) else rep(NA_character_, nrow(df))
symbol[symbol == "" | grepl("^ENSG[0-9]{11}", symbol)] <- NA
gene_id <- if (!is.null(id_col)) as.character(df[[id_col]]) else symbol
# 'gene' is the symbol when there is one, else the gene ID (gsea.R drops ENSG IDs)
gene <- ifelse(is.na(symbol), gene_id, symbol)

drop <- c("gene", "gene_symbol", "gene_id", "direction", "gene.y", sym_col, id_col)
out <- data.frame(gene = gene, gene_symbol = symbol, gene_id = gene_id, direction = NA_character_,
    df[, setdiff(names(df), drop), drop = FALSE],
    check.names = FALSE, stringsAsFactors = FALSE
)

# ---- up / down ------------------------------------------------------------------------
p <- out[[opt$p_column]]
lfc <- out$log2FoldChange
sig <- !is.na(p) & !is.na(lfc) & p < opt$pval
out$direction[sig & lfc >= opt$lfc] <- "up"
out$direction[sig & lfc <= -opt$lfc] <- "down"

up <- out[which(out$direction == "up"), ]
up <- up[order(up$log2FoldChange, decreasing = TRUE), ]
down <- out[which(out$direction == "down"), ]
down <- down[order(down$log2FoldChange), ]

files <- c(
    up = paste0(prefix, "_up.csv"),
    down = paste0(prefix, "_down.csv"),
    de = paste0(prefix, "_de_genes.csv"),
    universe = paste0(prefix, "_universe.csv")
)
write.csv(up, files[["up"]], row.names = FALSE)
write.csv(down, files[["down"]], row.names = FALSE)
write.csv(rbind(up, down), files[["de"]], row.names = FALSE)
write.csv(out, files[["universe"]], row.names = FALSE)

message(sprintf(
    "[de] cutoffs: |log2FoldChange| >= %g, %s < %g (%d genes tested)",
    opt$lfc, opt$p_column, opt$pval, sum(!is.na(p))
))
message(sprintf(
    "[de] up: %d (%d with symbols)   down: %d (%d with symbols)",
    nrow(up), sum(!is.na(up$gene_symbol)), nrow(down), sum(!is.na(down$gene_symbol))
))
for (f in files) message("[de] wrote ", f)
write_session_info(paste0(prefix, "_sessionInfo.txt"))
