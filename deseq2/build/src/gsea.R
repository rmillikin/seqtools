#!/usr/bin/env Rscript

# Gene Set Enrichment Analysis (GSEA) for a single contrast using fgsea.
# Genes are ranked by a DESeq2 statistic (the Wald statistic by default) and the
# provided gene sets (plus Reactome) are tested for enrichment among the
# up/down-regulated genes.
#
# Two modes:
#   --deseq FULL.csv                       GSEA on the full DE results.
#   --deseq LIST.csv --universe FULL.csv   GSEA on FULL.csv, plus over-representation
#                                          (fgsea::fora) of the LIST.csv genes (all/up/down)
#                                          against the genes tested in FULL.csv.
#   --deseq LIST.csv --universe FULL.csv --ora_only
#                                          ORA only (gene sets + Reactome), no GSEA.

suppressPackageStartupMessages({
    library(optparse)
    library(fgsea)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(reactome.db)
    library(ggplot2)
})
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

opt <- parse_args(OptionParser(option_list = list(
    make_option("--deseq",
        type = "character",
        help = paste(
            "DESeq2-style CSV with a 'gene_symbol' (or 'gene') column and the --rank_by column.",
            "Without --universe this is the full results file used for GSEA; with --universe",
            "it is the gene list (e.g. an overlap) used for ORA"
        )
    ),
    make_option("--gene_sets", type = "character", help = "CSV listing GMT files (one per row)"),
    make_option("--out",
        type = "character",
        help = paste(
            "Output prefix (a trailing .csv is ignored), e.g. the contrast name. Gene set",
            "results go to <out>_<label>_gsea*/_ora* (label from --gene_set_label) and",
            "Reactome results to <out>_reactome_gsea*/_ora*"
        )
    ),
    make_option("--gene_set_label",
        type = "character", default = "auto",
        help = paste(
            "Label added to the gene set output names. auto = from the GMT file names",
            "(c5.go.* -> GO, *kegg* -> KEGG, *reactome* -> Reactome, h.all/hallmark ->",
            "Hallmark; several -> e.g. GO_KEGG); none = no label; anything else is used",
            "as is. If --out already ends in _<label> it is not added twice, and it is",
            "left out of the Reactome names [default %default]"
        )
    ),
    make_option("--n_perm_simple",
        type = "integer", default = 100000L,
        help = "fgsea nPermSimple; raise if pathways get NA p-values [default %default]"
    ),
    make_option("--collapse_padj",
        type = "double", default = 0.01,
        help = "padj cutoff for pathways passed to collapsePathways [default %default]"
    ),
    make_option("--plot_padj",
        type = "double", default = 0.05,
        help = "padj cutoff for pathways shown in the plots [default %default]"
    ),
    make_option("--plot_top",
        type = "integer", default = 20L,
        help = "Max pathways per direction (up/down) shown in the plots [default %default]"
    ),
    make_option("--universe",
        type = "character", default = NULL,
        help = paste(
            "Full DESeq2 results CSV (e.g. the sandwich file). If given, GSEA runs on this",
            "file, and ORA (fgsea::fora) tests the --deseq genes (all/up/down) against its",
            "genes with non-NA padj as background, written to <out>_ora.csv [default: none]"
        )
    ),
    make_option("--ora_only",
        action = "store_true", default = FALSE,
        help = paste(
            "Run only ORA of the --deseq genes against --universe (gene sets and Reactome);",
            "skip GSEA. Requires --universe. Up/down split by the sign of --rank_by"
        )
    ),
    make_option("--seed",
        type = "integer", default = 42L,
        help = "Random seed; fgsea and collapsePathways use permutations [default %default]"
    ),
    make_option("--title",
        type = "character", default = NULL,
        help = "Plot title [default: output file name]"
    ),
    make_option("--reactome_out",
        type = "character", default = NULL,
        help = "Output prefix for Reactome results [default: <out>_reactome, without the gene set label]"
    ),
    make_option("--rank_by",
        type = "character", default = "stat",
        help = "DESeq2 column to rank genes by [default %default]"
    ),
    make_option("--min_size",
        type = "integer", default = 15L,
        help = "Minimum gene set size to test [default %default]"
    ),
    make_option("--max_size",
        type = "integer", default = 500L,
        help = "Maximum gene set size to test [default %default]"
    )
)))

if (opt$ora_only && is.null(opt$universe)) stop("--ora_only needs --universe (the ORA background)")
dir.create(dirname(opt$out), showWarnings = FALSE, recursive = TRUE)

# ---- Read GMT files and merge into one named list of gene sets ----------------
gmt_table <- read.csv(opt$gene_sets, stringsAsFactors = FALSE)
gmt_files <- if ("gmt" %in% names(gmt_table)) gmt_table$gmt else gmt_table[[1]]
stopifnot(length(gmt_files) > 0)
missing_gmt <- gmt_files[!file.exists(gmt_files)]
if (length(missing_gmt)) {
    stop("GMT file(s) not found: ", paste(missing_gmt, collapse = ", "))
}

gene_sets <- list()
for (f in gmt_files) {
    sets <- fgsea::gmtPathways(f)
    dup <- intersect(names(sets), names(gene_sets))
    if (length(dup)) {
        message(sprintf(
            "[gsea] %d duplicate gene set name(s) in %s ignored (kept first)",
            length(dup), basename(f)
        ))
        sets <- sets[!names(sets) %in% names(gene_sets)]
    }
    gene_sets <- c(gene_sets, sets)
}
message(sprintf(
    "[gsea] loaded %d gene sets from %d GMT file(s)",
    length(gene_sets), length(gmt_files)
))

# ---- Output names ---------------------------------------------------------------
# Gene set results: <base>_<label>_*, Reactome results: <base>_reactome_*
gmt_label <- function(f) {
    b <- tolower(basename(f))
    if (grepl("(^|[._])go([._]|$)|gene_?ontology", b)) return("GO")
    if (grepl("kegg", b)) return("KEGG")
    if (grepl("reactome", b)) return("Reactome")
    if (grepl("hallmark|^h\\.all", b)) return("Hallmark")
    if (grepl("wikipathways|wp_", b)) return("WikiPathways")
    NA_character_
}
gs_label <- if (tolower(opt$gene_set_label) == "auto") {
    labs <- vapply(gmt_files, gmt_label, character(1))
    if (any(is.na(labs))) "genesets" else paste(unique(labs), collapse = "_")
} else if (tolower(opt$gene_set_label) == "none") {
    ""
} else {
    opt$gene_set_label
}
out_base <- sub("(\\.csv)?$", "", opt$out)
if (nzchar(gs_label)) {
    # --out may already end in the label (e.g. MS_1_vs_NHDF_pLXSB_GO): don't add it twice
    suffix <- paste0("_", gs_label)
    if (tolower(substring(out_base, nchar(out_base) - nchar(suffix) + 1)) == tolower(suffix)) {
        out_base <- substring(out_base, 1, nchar(out_base) - nchar(suffix))
    }
    gene_set_out <- paste0(out_base, suffix)
} else {
    gene_set_out <- out_base
}
gene_set_name <- if (nzchar(gs_label)) gs_label else "gene sets"
message(sprintf(
    "[gsea] outputs: %s_* (%s), %s_reactome_* (Reactome)",
    basename(gene_set_out), gene_set_name, basename(out_base)
))
write_parameters(opt, paste0(gene_set_out, "_parameters.csv"))

# ---- Build ranked gene lists ---------------------------------------------------
# Named vector of --rank_by values from a DESeq2-style CSV, keyed by gene symbol
# ('gene_symbol' column, else 'gene'). Unmapped Ensembl IDs are dropped (they
# cannot be in a symbol gene set); duplicate symbols keep their most extreme
# value; sorted descending as fgsea expects.
read_ranks <- function(file) {
    df <- read.csv(file, check.names = FALSE)
    sym_col <- if ("gene_symbol" %in% names(df)) "gene_symbol" else "gene"
    if (!sym_col %in% names(df)) stop(sprintf("%s needs a 'gene_symbol' or 'gene' column", file))
    if (!opt$rank_by %in% names(df)) {
        stop(sprintf("rank_by column '%s' not found in %s", opt$rank_by, file))
    }
    r <- df[[opt$rank_by]]
    names(r) <- as.character(df[[sym_col]])
    r <- r[!is.na(r) & !is.na(names(r)) & !grepl("^ENSG[0-9]{11}", names(r))]
    r <- r[order(abs(r), decreasing = TRUE)]
    r <- r[!duplicated(names(r))]
    sort(r, decreasing = TRUE)
}

# Map a symbol-keyed vector to Entrez IDs (for Reactome). Returns the
# Entrez-keyed vector and an Entrez -> symbol lookup.
to_entrez <- function(r) {
    entrez <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
        keys = names(r), column = "ENTREZID",
        keytype = "SYMBOL", multiVals = "first"
    )
    mapped <- !is.na(entrez)
    re <- r[mapped]
    names(re) <- entrez[mapped]
    id2sym <- setNames(names(r)[mapped], entrez[mapped])
    # Two symbols can share an Entrez ID: keep the most extreme value, re-sort.
    re <- re[order(abs(re), decreasing = TRUE)]
    re <- re[!duplicated(names(re))]
    list(ranks = sort(re, decreasing = TRUE), id2sym = id2sym)
}

# --deseq is the gene list. With --universe, GSEA runs on the whole universe
# file (the full DE results) and ORA tests the --deseq genes against it;
# without --universe, GSEA runs on --deseq and no ORA is done.
input_ranks <- read_ranks(opt$deseq)
message(sprintf("[input] %d unique gene symbols in %s", length(input_ranks), opt$deseq))

if (opt$ora_only && length(input_ranks) == 0) {
    message(sprintf("[ora] no genes in %s; nothing to test", opt$deseq))
    write_session_info(paste0(gene_set_out, "_sessionInfo.txt"))
    quit(save = "no", status = 0)
}

if (!opt$ora_only) {
    gsea_file <- if (!is.null(opt$universe)) opt$universe else opt$deseq
    ranks <- if (!is.null(opt$universe)) read_ranks(opt$universe) else input_ranks
    message(sprintf(
        "[gsea] ranked %d unique gene symbols by '%s' from %s",
        length(ranks), opt$rank_by, gsea_file
    ))
}

# Sort by padj and flatten leadingEdge (a list column) to a '/'-joined string so
# it fits a CSV. id2sym optionally maps leading-edge IDs (e.g. Entrez) to symbols.
format_fgsea <- function(res, id2sym = NULL) {
    res <- as.data.frame(res[order(res$padj), ])
    res$leadingEdge <- vapply(res$leadingEdge, function(x) {
        if (!is.null(id2sym)) x <- unname(id2sym[x])
        paste(x, collapse = "/")
    }, character(1))
    res
}

# Collapse redundant significant pathways with fgsea::collapsePathways(): a
# pathway is folded into a more significant "main" pathway when its enrichment
# is no longer significant after conditioning on that main pathway's genes.
# Returns only the main pathways, with the pathways folded into each one.
collapse_fgsea <- function(res, pathways, stats, padj_cut) {
    sig <- res[!is.na(res$padj) & res$padj < padj_cut, ]
    sig <- sig[order(sig$pval), ]
    if (nrow(sig) == 0) {
        return(cbind(res[0, ], n_collapsed = integer(0), collapsed_pathways = character(0)))
    }
    collapsed <- collapsePathways(sig, pathways, stats)
    parents <- collapsed$parentPathways
    parents <- parents[!is.na(parents)]
    children <- split(names(parents), parents)

    main <- sig[sig$pathway %in% collapsed$mainPathways, ]
    main$n_collapsed <- vapply(main$pathway, function(p) length(children[[p]]), integer(1))
    main$collapsed_pathways <- vapply(
        main$pathway,
        function(p) paste(children[[p]], collapse = ";"), character(1)
    )
    main[order(-main$NES), ]
}

# Top --plot_top up and down pathways with padj < --plot_padj. Direction comes
# from the NES sign (GSEA) or the 'direction' column (ORA: "up" / "down").
top_pathways <- function(res, padj_cut = opt$plot_padj) {
    d <- as.data.frame(res)
    d$sgn <- if ("NES" %in% names(d)) sign(d$NES) else ifelse(d$direction == "up", 1, -1)
    d <- d[!is.na(d$padj) & d$padj < padj_cut, ]
    d <- d[order(d$padj), ]
    rbind(head(d[d$sgn > 0, ], opt$plot_top), head(d[d$sgn < 0, ], opt$plot_top))
}

# Diverging bar plot like gprofiler.r: -log10(padj), signed so pathways enriched
# in up-regulated genes point right (red) and down-regulated left (blue).
plot_gsea_bar <- function(res, pdf_file, title,
                          ylab = "-log10(padj), signed by NES (up > 0, down < 0)") {
    d <- top_pathways(res)
    subtitle <- NULL
    if (nrow(d) == 0) {
        # Nothing significant: still plot the top pathways so the run can be
        # inspected, but say clearly that none pass the cutoff.
        d <- top_pathways(res, padj_cut = Inf)
        if (nrow(d) == 0) {
            message(sprintf("[gsea] no pathways tested; skipped %s", pdf_file))
            return(invisible(NULL))
        }
        subtitle <- sprintf("None with padj < %g - top pathways shown, NOT significant", opt$plot_padj)
    }
    d$score <- d$sgn * -log10(d$padj)
    d$direction <- ifelse(d$sgn > 0, "Up", "Down")
    lbl <- strtrim(gsub("_", " ", d$pathway), 80)
    # a pathway can appear in both the up and down results (ORA): tag those
    dup <- duplicated(lbl) | duplicated(lbl, fromLast = TRUE)
    lbl[dup] <- paste0(lbl[dup], ifelse(d$sgn[dup] > 0, " (up)", " (down)"))
    d$label <- make.unique(lbl)
    d$label <- factor(d$label, levels = d$label[order(d$score)])

    p <- ggplot(d, aes(x = label, y = score, fill = direction)) +
        geom_col() +
        # dashed lines mark the padj cutoff on each side
        geom_hline(
            yintercept = c(-1, 1) * -log10(opt$plot_padj),
            linetype = "dashed", colour = "grey40"
        ) +
        coord_flip() +
        scale_fill_manual(values = c(Up = "red", Down = "blue")) +
        theme_minimal() +
        labs(title = title, subtitle = subtitle, x = NULL, fill = NULL, y = ylab)
    pdf(pdf_file, height = max(4, 0.22 * nrow(d) + 2), width = 10)
    print(p)
    dev.off()
    message(sprintf(
        "[gsea] wrote %s (%d pathways%s)", pdf_file, nrow(d),
        if (is.null(subtitle)) "" else ", none significant"
    ))
}

# fgsea::plotGseaTable of the collapsed main pathways, ordered by NES (tutorial style).
plot_gsea_table <- function(res, main, pathways, stats, pdf_file) {
    sel <- top_pathways(main)
    if (nrow(sel) == 0) {
        message(sprintf("[gsea] no main pathways with padj < %g; skipped %s", opt$plot_padj, pdf_file))
        return(invisible(NULL))
    }
    sel <- sel$pathway[order(-sel$NES)]
    # Shorten labels so long GO/Reactome names are not clipped; rename the
    # pathways and results consistently so plotGseaTable can still match them.
    short <- make.unique(strtrim(gsub("_", " ", sel), 60))
    res_plot <- data.table::copy(res[res$pathway %in% sel, ])
    res_plot$pathway <- short[match(res_plot$pathway, sel)]
    p <- plotGseaTable(setNames(pathways[sel], short), stats, res_plot,
        gseaParam = 0.5, colwidths = c(8, 3, 0.8, 1.2, 1.2)
    )
    pdf(pdf_file, height = max(3, 0.35 * length(sel) + 1.5), width = 14)
    print(p)
    dev.off()
    message(sprintf("[gsea] wrote %s (%d pathways)", pdf_file, length(sel)))
}

# Run fgsea, write the full results to `out` and the collapsed main pathways
# to <out>_collapsed.csv, plus bar plots of both and a GSEA table of the main pathways.
run_gsea <- function(pathways, stats, out, label, id2sym = NULL) {
    set.seed(opt$seed)
    res <- fgsea(
        pathways = pathways, stats = stats,
        minSize = opt$min_size, maxSize = opt$max_size,
        nPermSimple = opt$n_perm_simple
    )
    # all GSEA outputs are <out stem>_gsea*, matching the <out stem>_ora* ORA outputs
    stem <- paste0(sub("(\\.csv)?$", "", out), "_gsea")
    gsea_out <- paste0(stem, ".csv")
    write.csv(format_fgsea(res, id2sym), gsea_out, row.names = FALSE)
    message(sprintf("[gsea] wrote %s (%d %s tested)", gsea_out, nrow(res), label))

    n_sig <- sum(res$padj < opt$collapse_padj, na.rm = TRUE)
    message(sprintf(
        "[gsea] collapsing %d %s with padj < %g ...",
        n_sig, label, opt$collapse_padj
    ))
    main <- collapse_fgsea(res, pathways, stats, opt$collapse_padj)
    collapsed_out <- paste0(stem, "_collapsed.csv")
    # format_fgsea() re-sorts by padj; keep NES order (up first) like the tutorial
    main_csv <- format_fgsea(main, id2sym)
    main_csv <- main_csv[order(-main_csv$NES), ]
    write.csv(main_csv, collapsed_out, row.names = FALSE)
    message(sprintf(
        "[gsea] wrote %s (%d main pathways from %d significant)",
        collapsed_out, nrow(main), n_sig
    ))

    # ---- plots ----
    title <- if (!is.null(opt$title)) paste(opt$title, "-", label, "GSEA") else basename(stem)
    plot_gsea_bar(res, paste0(stem, "_barplot.pdf"), title)
    plot_gsea_bar(main, paste0(stem, "_collapsed_barplot.pdf"), paste(title, "(collapsed)"))
    plot_gsea_table(res, main, pathways, stats, paste0(stem, "_collapsed_table.pdf"))
}

# Over-representation analysis (fgsea::fora, hypergeometric test) of the input
# genes against --universe. Run separately for all genes, the up genes
# (rank value > 0) and the down genes (< 0); written to <out>_ora.csv with a
# 'direction' column, plus a diverging bar plot of the up and down results.
run_ora <- function(pathways, stats, universe, out, label, id2sym = NULL) {
    gene_lists <- list(
        all = names(stats),
        up = names(stats)[stats > 0],
        down = names(stats)[stats < 0]
    )
    res <- data.table::rbindlist(lapply(names(gene_lists), function(d) {
        if (length(gene_lists[[d]]) == 0) {
            return(NULL)
        }
        r <- fora(pathways, gene_lists[[d]], universe,
            minSize = opt$min_size, maxSize = opt$max_size
        )
        if (nrow(r)) r$direction <- d
        r
    }), fill = TRUE)

    stem <- sub("(\\.csv)?$", "", out)
    ora_out <- paste0(stem, "_ora.csv")
    if (nrow(res) == 0) {
        message(sprintf("[ora] no %s tested; skipped %s", label, ora_out))
        return(invisible(NULL))
    }
    res <- as.data.frame(res[order(match(res$direction, names(gene_lists)), res$padj), ])
    res$overlapGenes <- vapply(res$overlapGenes, function(x) {
        if (!is.null(id2sym)) x <- unname(id2sym[x])
        paste(x, collapse = "/")
    }, character(1))
    res <- res[, c("direction", setdiff(names(res), "direction"))]
    write.csv(res, ora_out, row.names = FALSE)
    for (d in names(gene_lists)) {
        message(sprintf(
            "[ora] %s %s: %d genes, %d tested, %d with padj < %g",
            label, d, length(gene_lists[[d]]), sum(res$direction == d),
            sum(res$direction == d & res$padj < opt$plot_padj), opt$plot_padj
        ))
    }
    message(sprintf("[ora] wrote %s", ora_out))

    # Collapse redundant significant pathways, separately for each direction
    collapsed <- do.call(rbind, lapply(names(gene_lists), function(d) {
        collapse_ora(res[res$direction == d, ], pathways, gene_lists[[d]], universe, opt$collapse_padj)
    }))
    collapsed_out <- paste0(stem, "_ora_collapsed.csv")
    write.csv(collapsed, collapsed_out, row.names = FALSE)
    for (d in names(gene_lists)) {
        message(sprintf(
            "[ora] %s %s: %d main pathways from %d with padj < %g",
            label, d, sum(collapsed$direction == d),
            sum(res$direction == d & res$padj < opt$collapse_padj), opt$collapse_padj
        ))
    }
    message(sprintf("[ora] wrote %s", collapsed_out))

    title <- if (!is.null(opt$title)) paste(opt$title, "-", label, "ORA") else basename(paste0(stem, "_ora"))
    ylab <- "-log10(padj): up genes > 0, down genes < 0"
    plot_gsea_bar(res[res$direction != "all", ], paste0(stem, "_ora_barplot.pdf"), title, ylab = ylab)
    if (nrow(collapsed)) {
        plot_gsea_bar(collapsed[collapsed$direction != "all", ],
            paste0(stem, "_ora_collapsed_barplot.pdf"), paste(title, "(collapsed)"),
            ylab = ylab
        )
    }
}

# ORA analogue of fgsea::collapsePathways(). Significant pathways (padj <
# padj_cut) are visited from most to least significant; each remaining less
# significant pathway q is folded into the current main pathway p if q is no
# longer enriched (p > 0.05) both (1) outside p - genes and universe with p's
# genes removed - and (2) inside p - universe restricted to p's genes. This is
# the same two conditional tests collapsePathways() uses for GSEA.
collapse_ora <- function(res, pathways, genes, universe, padj_cut, pval_threshold = 0.05) {
    sig <- res[!is.na(res$padj) & res$padj < padj_cut, ]
    sig <- sig[order(sig$pval), ]
    if (nrow(sig) == 0) {
        return(cbind(res[0, ], n_collapsed = integer(0), collapsed_pathways = character(0)))
    }
    pw <- lapply(pathways[sig$pathway], intersect, universe)
    parent <- setNames(rep(NA_character_, nrow(sig)), sig$pathway)

    # min p-value of each pathway in qs when tested within universe u
    cond_pval <- function(qs, u) {
        p <- setNames(rep(1, length(qs)), qs)
        g <- intersect(genes, u)
        if (length(g) == 0 || length(u) < 2) {
            return(p)
        }
        r <- fora(pathways[qs], g, u, minSize = 1, maxSize = length(u) - 1)
        p[r$pathway] <- r$pval
        p
    }

    for (i in seq_len(nrow(sig))) {
        p <- sig$pathway[i]
        if (!is.na(parent[p])) next
        later <- sig$pathway[seq_len(nrow(sig)) > i]
        qs <- later[is.na(parent[later])]
        if (length(qs) == 0) break
        min_p <- pmin(
            cond_pval(qs, setdiff(universe, pw[[p]])), # outside p
            cond_pval(qs, pw[[p]]) # inside p
        )
        parent[names(min_p)[min_p > pval_threshold]] <- p
    }

    children <- split(names(parent)[!is.na(parent)], parent[!is.na(parent)])
    main <- sig[is.na(parent[sig$pathway]), ]
    main$n_collapsed <- vapply(main$pathway, function(p) length(children[[p]]), integer(1))
    main$collapsed_pathways <- vapply(
        main$pathway,
        function(p) paste(children[[p]], collapse = ";"), character(1)
    )
    main
}

# ---- ORA universe (background genes) ---------------------------------------------
universe <- NULL
if (!is.null(opt$universe)) {
    u <- read.csv(opt$universe, check.names = FALSE)
    ucol <- if ("gene_symbol" %in% names(u)) "gene_symbol" else "gene"
    # Genes DESeq2 actually tested (padj not NA) are the natural background
    if ("padj" %in% names(u)) u <- u[!is.na(u$padj), ]
    # Drop unmapped Ensembl IDs: they can never be in a symbol gene set and
    # would only inflate the background size.
    ugenes <- as.character(u[[ucol]])
    ugenes <- ugenes[!is.na(ugenes) & ugenes != "" & !grepl("^ENSG[0-9]{11}", ugenes)]
    universe <- unique(c(ugenes, names(input_ranks)))
    message(sprintf("[ora] universe: %d genes from %s", length(universe), opt$universe))
}

# ---- GMT gene sets ----------------------------------------------------------------
if (!opt$ora_only) run_gsea(gene_sets, ranks, gene_set_out, gene_set_name)
if (!is.null(universe)) run_ora(gene_sets, input_ranks, universe, gene_set_out, gene_set_name)

# ---- Reactome pathways (keyed by Entrez ID) ---------------------------------------
reactome_out <- if (!is.null(opt$reactome_out)) {
    opt$reactome_out
} else {
    paste0(out_base, "_reactome.csv")
}

if (!opt$ora_only) {
    gsea_entrez <- to_entrez(ranks)
    message(sprintf(
        "[gsea] Reactome: %d of %d symbols mapped to Entrez IDs",
        length(gsea_entrez$ranks), length(ranks)
    ))
    run_gsea(reactomePathways(names(gsea_entrez$ranks)), gsea_entrez$ranks,
        reactome_out, "Reactome pathways",
        id2sym = gsea_entrez$id2sym
    )
}

if (!is.null(universe)) {
    input_entrez <- to_entrez(input_ranks)
    # reactomePathways() restricts each pathway to the genes it is given, so build
    # the ORA pathways from the whole universe to keep pathway sizes correct.
    universe_entrez <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
        keys = universe, column = "ENTREZID",
        keytype = "SYMBOL", multiVals = "first"
    )
    universe_entrez <- unique(c(
        unname(universe_entrez[!is.na(universe_entrez)]),
        names(input_entrez$ranks)
    ))
    run_ora(reactomePathways(universe_entrez), input_entrez$ranks, universe_entrez,
        reactome_out, "Reactome pathways",
        id2sym = input_entrez$id2sym
    )
}

write_session_info(paste0(gene_set_out, "_sessionInfo.txt"))
