#!/usr/bin/env Rscript

# Transcription factor (or any gene set) activity from DESeq2 contrasts with decoupleR.
#
# For each contrast and each network source (a TF, or a custom regulon), a univariate linear model
# (decoupleR ULM) is fit across all genes:
#     gene statistic ~ weight of the gene in the source's target set
# where weight is +1 / -1 for activated / repressed targets and 0 for all other genes. The activity
# score is the t-value of the slope: positive = the source's targets shift in the direction the
# network predicts (activated targets up, repressed targets down) in treatment vs control.
# P-values are BH-adjusted within each network and contrast. The network is not re-estimated.
#
# Input: DESeq2 contrast CSVs (deseq2.r output): a gene symbol column ('gene', 'gene.x' or
# 'gene_symbol') and the statistic column (--stat, default 'stat' = Wald statistic, which combines
# fold change and its uncertainty). Rows with no statistic are dropped; duplicated symbols keep the
# row with the largest |statistic|.
#
# Networks (--networks, comma-separated):
#   collectri          CollecTRI signed TF-target network (Mueller-Dott et al. 2023), downloaded
#                      with OmnipathR, or straight from the OmniPath web API if that fails (needs
#                      internet). The table used is saved as <out>_collectri_network.tsv, which can
#                      be passed back in --networks to rerun on the same version offline
#   <file.tsv/.csv>    any network with columns source, target, weight (e.g. SCENIC regulons with
#                      weight 1); its label is the file name
#
# Outputs (prefix --out), per network <net>:
#   <out>_<net>_activities.csv     source, contrast, score, p_value, padj, n_targets
#   <out>_<net>_heatmap.pdf        scores, sources x contrasts (* padj < 0.05, ** < 0.01, *** < 0.001)
#   <out>_<net>_barplots.pdf       top sources per contrast
#   <out>_collectri_network.tsv    the CollecTRI network used (with --networks collectri)
#   <out>_parameters.csv, <out>_sessionInfo.txt

suppressPackageStartupMessages({
    library(optparse)
    library(decoupleR)
    library(dplyr)
    library(tidyr)
    library(readr)
    library(ggplot2)
    library(ComplexHeatmap)
    library(circlize)
})
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--deseq",
        type = "character",
        help = "DESeq2 contrast CSV(s), comma-separated, or a folder (all files matching --pattern)"
    ),
    make_option("--pattern",
        type = "character", default = "_vs_.*\\.csv$",
        help = "With a folder in --deseq: regex for the contrast files [default %default]"
    ),
    make_option("--networks",
        type = "character", default = "collectri",
        help = "Comma-separated: 'collectri' and/or network files with columns source,target,weight [default %default]"
    ),
    make_option("--out", type = "character", help = "Output prefix, e.g. results/04.tf_activity/decoupler"),
    make_option("--stat",
        type = "character", default = "stat",
        help = "Column used as the gene-level statistic [default %default]"
    ),
    make_option("--minsize",
        type = "integer", default = 5L,
        help = "Minimum targets of a source present in the data [default %default]"
    ),
    make_option("--top",
        type = "integer", default = 25L,
        help = "Sources shown in heatmaps (by largest |score| over contrasts) and per side in bar plots; 0 = all [default %default]"
    ),
    make_option("--padj", type = "double", default = 0.05, help = "Significance threshold for plots [default %default]"),
    make_option("--strip",
        type = "character", default = "",
        help = "Regex removed from contrast names (file names without .csv) for shorter labels, e.g. '_sandwich' [default none]"
    )
)))
for (o in c("deseq", "out")) if (is.null(opt[[o]])) stop("--", o, " is required")
dir.create(dirname(opt$out), showWarnings = FALSE, recursive = TRUE)
write_parameters(opt, paste0(opt$out, "_parameters.csv"))

# ----------------------------------------------------------------------------- inputs
files <- strsplit(opt$deseq, ",")[[1]]
if (length(files) == 1 && dir.exists(files)) {
    files <- list.files(files, pattern = opt$pattern, full.names = TRUE)
}
stopifnot("no contrast files found" = length(files) > 0)
names(files) <- sub("\\.csv$", "", basename(files))
if (nzchar(opt$strip)) names(files) <- gsub(opt$strip, "", names(files))
if (anyDuplicated(names(files))) stop("contrast names are not unique after --strip: ", paste(names(files), collapse = ", "))

read_contrast <- function(f) {
    d <- read_csv(f, show_col_types = FALSE)
    gcol <- intersect(c("gene", "gene.x", "gene_symbol"), names(d))[1]
    if (is.na(gcol)) stop(f, ": no gene symbol column (gene, gene.x or gene_symbol)")
    if (!opt$stat %in% names(d)) stop(f, ": no column '", opt$stat, "'")
    d |>
        transmute(gene = .data[[gcol]], value = .data[[opt$stat]]) |>
        filter(!is.na(gene), gene != "", !is.na(value)) |>
        group_by(gene) |>
        slice_max(abs(value), n = 1, with_ties = FALSE) |>
        ungroup()
}
stats <- lapply(files, read_contrast)
genes <- Reduce(union, lapply(stats, `[[`, "gene"))
mat <- sapply(stats, function(d) d$value[match(genes, d$gene)])
rownames(mat) <- genes
message(sprintf("%d contrasts, %d genes with a '%s' value", ncol(mat), nrow(mat), opt$stat))

# CollecTRI straight from the OmniPath web API, processed as decoupleR::get_collectri does
# (split_complexes = FALSE: AP-1 and NF-kB complexes become 'AP1' and 'NFKB'; sign from
# is_stimulation). Used when get_collectri fails, e.g. OmnipathR 3.14 (Bioconductor 3.20) breaks
# while parsing the Ensembl species page before it downloads anything.
collectri_rest <- function() {
    base <- "https://omnipathdb.org/interactions?genesymbols=yes"
    rd <- function(q) read_tsv(paste0(base, q), show_col_types = FALSE, col_types = cols(.default = "c"))
    ct <- bind_rows(
        rd("&datasets=collectri&loops=yes&organisms=9606"),
        tryCatch(rd("&datasets=tf_mirna&resources=CollecTRI"), error = function(e) NULL)
    )
    if (!all(c("source", "source_genesymbol", "target_genesymbol", "is_stimulation") %in% names(ct))) {
        stop("unexpected reply from OmniPath: ", paste(head(names(ct)), collapse = ", "))
    }
    cx <- grepl("COMPLEX", ct$source)
    ct$source_genesymbol[cx] <- case_when(
        grepl("JUN|FOS", ct$source_genesymbol[cx]) ~ "AP1",
        grepl("REL|NFKB", ct$source_genesymbol[cx]) ~ "NFKB"
    )
    bind_rows(ct[!cx, ], ct[cx, ]) |>
        distinct(source_genesymbol, target_genesymbol, .keep_all = TRUE) |>
        transmute(source = source_genesymbol, target = target_genesymbol,
                  weight = ifelse(is_stimulation %in% c("True", "1", "TRUE"), 1, -1))
}

load_network <- function(n) {
    if (tolower(n) == "collectri") {
        net <- tryCatch(
            get_collectri(organism = "human", split_complexes = FALSE) |> select(source, target, weight = mor),
            error = function(e) {
                message("decoupleR::get_collectri failed (", conditionMessage(e),
                        "); downloading CollecTRI from the OmniPath web API instead")
                collectri_rest()
            }
        )
        net <- net |> filter(!is.na(source), !is.na(target))
        f <- paste0(opt$out, "_collectri_network.tsv")
        write_tsv(net, f)
        message("CollecTRI: ", n_distinct(net$source), " TFs, ", nrow(net), " edges (saved to ", f, ")")
        return(list(label = "collectri", net = net))
    }
    sep <- if (grepl("\\.tsv$|\\.txt$", n)) "\t" else ","
    net <- read_delim(n, delim = sep, show_col_types = FALSE)
    if (!all(c("source", "target") %in% names(net))) stop(n, ": needs columns source, target[, weight]")
    if (!"weight" %in% names(net)) net$weight <- 1
    list(label = sub("\\.(tsv|csv|txt)$", "", basename(n)), net = net |> select(source, target, weight))
}

# ----------------------------------------------------------------------------- plots
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < opt$padj, "*", "")))

plot_heatmap <- function(acts, label, file) {
    sc <- acts |> select(source, contrast, score) |> pivot_wider(names_from = contrast, values_from = score)
    pa <- acts |> select(source, contrast, padj) |> pivot_wider(names_from = contrast, values_from = padj)
    m <- as.matrix(sc[, -1]); rownames(m) <- sc$source
    p <- as.matrix(pa[, -1])[, colnames(m), drop = FALSE]; rownames(p) <- pa$source
    keep <- order(-apply(abs(m), 1, max, na.rm = TRUE))
    if (opt$top > 0) keep <- head(keep, opt$top)
    m <- m[keep, , drop = FALSE]; p <- p[rownames(m), , drop = FALSE]
    lim <- max(abs(m), na.rm = TRUE)
    ht <- Heatmap(m,
        name = "ULM score", col = colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B")),
        cluster_columns = FALSE, cluster_rows = nrow(m) > 1, row_names_gp = gpar(fontsize = 9),
        column_names_gp = gpar(fontsize = 9), column_names_rot = 45,
        cell_fun = function(j, i, x, y, w, h, fill) grid.text(stars(p[i, j]), x, y, gp = gpar(fontsize = 9)),
        column_title = sprintf("%s: activity per contrast (* padj < %g, ** < 0.01, *** < 0.001)", label, opt$padj),
        column_title_gp = gpar(fontsize = 10)
    )
    # room for the 45-degree column labels (~0.075 in per character at 9 pt) and the title
    lab <- 0.075 * max(nchar(colnames(m))) * sin(pi / 4)
    title_w <- 0.07 * nchar(sprintf("%s: activity per contrast (* padj < %g, ** < 0.01, *** < 0.001)", label, opt$padj))
    pdf(file,
        width = max(3 + 0.9 * ncol(m) + lab + 0.075 * max(nchar(rownames(m))), title_w + 1.5),
        height = 2.5 + 0.22 * nrow(m) + lab
    )
    draw(ht)
    invisible(dev.off())
}

plot_bars <- function(acts, label, file) {
    pdf(file, width = 7, height = 6)
    for (ct in unique(acts$contrast)) {
        d <- acts |> filter(contrast == ct)
        if (opt$top > 0) {
            d <- bind_rows(d |> filter(score > 0) |> slice_max(score, n = opt$top),
                           d |> filter(score < 0) |> slice_min(score, n = opt$top))
        }
        d <- d |> mutate(source = reorder(source, score), sig = padj < opt$padj)
        print(ggplot(d, aes(score, source, fill = score > 0, alpha = sig)) +
            geom_col() +
            scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
            scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), name = sprintf("padj < %g", opt$padj)) +
            labs(title = ct, subtitle = sprintf("%s, ULM on '%s'", label, opt$stat), x = "activity score", y = NULL) +
            theme_bw(base_size = 10))
    }
    invisible(dev.off())
}

# ----------------------------------------------------------------------------- run
for (n in strsplit(opt$networks, ",")[[1]]) {
    nw <- load_network(trimws(n))
    net <- nw$net |> filter(target %in% rownames(mat)) |> distinct(source, target, .keep_all = TRUE)
    sizes <- net |> count(source, name = "n_targets")
    message(sprintf("%s: %d sources with >= %d targets in the data (of %d)",
                    nw$label, sum(sizes$n_targets >= opt$minsize), opt$minsize, n_distinct(nw$net$source)))
    res <- run_ulm(mat, net, .source = "source", .target = "target", .mor = "weight", minsize = opt$minsize)
    acts <- res |>
        transmute(source, contrast = condition, score, p_value) |>
        group_by(contrast) |>
        mutate(padj = p.adjust(p_value, method = "BH")) |>
        ungroup() |>
        left_join(sizes, by = "source") |>
        arrange(contrast, p_value)
    stem <- paste0(opt$out, "_", nw$label)
    write_csv(acts, paste0(stem, "_activities.csv"))
    plot_heatmap(acts, nw$label, paste0(stem, "_heatmap.pdf"))
    plot_bars(acts, nw$label, paste0(stem, "_barplots.pdf"))
    message(sprintf("  %d source x contrast scores at padj < %g -> %s_*", sum(acts$padj < opt$padj), opt$padj, stem))
}
write_session_info(paste0(opt$out, "_sessionInfo.txt"))
