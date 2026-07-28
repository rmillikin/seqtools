suppressPackageStartupMessages(library("gprofiler2"))
suppressPackageStartupMessages(library("optparse"))
library(dplyr)
library("ggplot2")
library(reshape2)
library(devEMF)
library(ggrepel)
library(tidyr)
library(rrvgo)
library(GO.db)
library(jsonlite)
library(tibble)
# Deliberately not library(org.Dr.eg.db)/library(org.Hs.eg.db) here:
# calculateSimMatrix()/reduceSimMatrix() take the OrgDb package name as a
# string and load it internally, so no explicit library() call is needed --
# and hardcoding just these two would defeat the point of the orgdb lookup
# below, which supports any organism listed in organism_orgdb_map.txt.

# Define the command-line options
option_list <- list(
  make_option(c("--genes"),
    type = "character", default = NULL,
    help = "Path to the gene list file", metavar = "character"
  ),
  make_option(c("--organism"),
    type = "character", default = NULL,
    help = "Organism to use for enrichment analysis, hsapiens,
                or gmt_ids: GO_BP: gp__httq_So1p_ckU, KEGG legacy: gp__KbhP_AZWh_sxU,
                KEGG medicus: gp__hHRY_iYNB_uoQ, zebrafish: gp__HunH_2Tcy_ESg, gp__ClfJ_YDuX_eRo, drerio",
    metavar = "character"
  ),
  make_option(c("--genes_only"),
    type = "character", default = FALSE,
    help = "Input is only genes: T/F", metavar = "character"
  ),
  make_option(c("--mthreshold"),
    type = "numeric", default = 500,
    help = "Max members per term", metavar = "numeric"
  ),
  make_option(c("--padj"),
    type = "numeric", default = NULL,
    help = "Minimum adj p-value for genes to use", metavar = "numeric"
  ),
  make_option(c("--lfc"),
    type = "numeric", default = NULL,
    help = "Minimum log2 fold change value for genes to use", metavar = "numeric"
  ),
  make_option(c("--output_dir"),
    type = "character", default = "./",
    help = "Path to the output directory", metavar = "character"
  ),
  make_option(c("--output_name"),
    type = "character", default = "_GO_enrich",
    help = "name appended to end of output file", metavar = "character"
  ),
  make_option(c("--title"),
    type = "character", default = "GO enrichment",
    help = "Title of GO term plot", metavar = "character"
  ),
  make_option(c("--lower"),
    type = "character", default = FALSE,
    help = "convert gene names to lower case: T/F",
    metavar = "character"
  ),
  make_option(c("--file2"),
    type = "character", default = NULL,
    help = "Path to a second gene list file. If given, it is run through the same
                enrichment pipeline and its terms are added to the bar plots on the
                negative side (log p.adj instead of -log p.adj), opposite file1's terms.",
    metavar = "character"
  ),
  make_option(c("--color1"),
    type = "character", default = "blue",
    help = "Unused now that bar color encodes -log10(p.adj) significance instead of
                file1/file2 identity; kept for backwards-compatible option parsing.",
    metavar = "character"
  ),
  make_option(c("--label1"),
    type = "character", default = "R",
    help = "Legend label for file1 in the bar plots (file2, when given, is always labeled NR).",
    metavar = "character"
  ),
  make_option(c("--ontologies"),
    type = "character", default = "BP",
    help = "Comma-separated GO ontologies to run rrvgo reduction over: BP, MF, CC,
                or any combination (e.g. 'BP,MF,CC'). Default 'BP'. Semantic similarity
                (and so rrvgo clustering) is only meaningful within one ontology at a
                time, so each requested ontology is reduced separately.",
    metavar = "character"
  )
)

# Parse the command-line options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Every run writes into its own output_gprofiler_<timestamp> subdirectory
# under --output_dir, rather than --output_dir directly -- otherwise a
# rerun silently overwrites the previous run's files under the same names.
# Reassigning opt$output_dir itself (rather than introducing a separate
# variable) means every existing opt$output_dir reference below --
# including the final sessionInfo.txt/_options.txt writes -- picks up the
# timestamped path automatically, with nothing else to change.
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
opt$output_dir <- file.path(opt$output_dir, paste0("output_gprofiler_", timestamp))
dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
cat("Output directory:", opt$output_dir, "\n")

# Look up the Bioconductor OrgDb package matching --organism (a gProfiler
# species code or custom GMT token) from a shared mapping file, instead of
# hardcoding one. This used to hardcode orgdb = "org.Dr.eg.db" in the
# calculateSimMatrix/reduceSimMatrix calls below regardless of --organism,
# so e.g. running with --organism hsapiens would still (incorrectly) use
# zebrafish annotations for the rrvgo similarity/reduction step. Same
# design as scRNAseq_downstream's data/organism_orgdb_map.txt; add a row
# here (and install the matching Bioconductor package) for a new organism.
#
# Resolved relative to this script's own location (not getwd()), since
# this script has no "always run from repo root" convention -- it's
# invoked via --flags from wherever, including as a Docker ENTRYPOINT.
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 1) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  getwd()
}
organism_map_file <- file.path(get_script_dir(), "organism_orgdb_map.txt")
organism_map <- read.table(organism_map_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
orgdb_match <- organism_map$orgdb[organism_map$organism == opt$organism]
if (length(orgdb_match) == 0) {
  stop(paste0(
    "No orgdb mapping found for organism '", opt$organism, "' in ", organism_map_file, ".\n",
    "Add a row mapping this organism/gmt-id to its Bioconductor OrgDb package name ",
    "(e.g. 'org.Hs.eg.db') before running rrvgo term reduction."
  ))
}
orgdb <- orgdb_match[1]
cat("Using orgdb:", orgdb, "for organism:", opt$organism, "\n")

# Which GO ontologies to run rrvgo reduction over (see --ontologies help above).
ontologies_raw <- opt$ontologies
if (is.null(ontologies_raw) || !nzchar(ontologies_raw)) {
  ontologies <- "BP"
} else {
  ontologies <- toupper(trimws(strsplit(ontologies_raw, ",")[[1]]))
}
invalid_ontologies <- setdiff(ontologies, c("BP", "MF", "CC"))
if (length(invalid_ontologies) > 0) {
  stop(paste0(
    "Invalid value(s) in --ontologies: ", paste(invalid_ontologies, collapse = ", "),
    ". Must be one or more of BP, MF, CC (comma-separated)."
  ))
}
cat("Reducing GO terms for ontologies:", paste(ontologies, collapse = ", "), "\n")

# run gProfiler enrichment + rrvgo term reduction for one gene-list file.
# returns list(bar_data, reduced) with un-signed (positive) scores;
# sign for the diverging plot is applied later, when combining file1/file2.
# Also writes, per file: raw + reduced CSVs (as before), plus
# _reduced_grouping.csv, _reduced_hierarchy.json, _reduced_excluded.csv, and
# one _reduced_treemap_<ontology>.pdf per ontology with data.
run_gprofiler_analysis <- function(gene_file, output_file_name) {
  # read the gene list (header col = 'genes')
  # --genes_only/--lower are declared type="character" (optparse), so a raw
  # opt$x == TRUE comparison only matches the exact string "TRUE" -- "true",
  # "T", "1" etc. silently evaluate to FALSE with no warning. as.logical()
  # parses all of R's usual truthy spellings correctly; isTRUE() gives a
  # safe FALSE default if the value is unparseable (NA) rather than erroring.
  if (isTRUE(as.logical(opt$genes_only))) {
    data <- read.table(gene_file, header = FALSE, stringsAsFactors = FALSE)
    colnames(data) <- "gene"
  } else {
    data <- read.table(gene_file, header = TRUE, stringsAsFactors = FALSE)
    data <- tibble::rownames_to_column(data, "gene")
  }
  print(colnames(data))
  # convert to lower
  if (isTRUE(as.logical(opt$lower))) {
    data$gene <- tolower(data$gene)
  }
  # filter
  # Three-way branch, not just is.null(lfc)-vs-not: sign(NULL) errors with
  # "non-numeric argument to mathematical function", so --padj given without
  # --lfc (a legitimate combination -- filter by significance only, no fold-
  # change threshold) crashed the script before this filtered-by-padj-only
  # branch existed. Matches scRNAseq_downstream's gprofiler.r.
  if (is.null(opt$lfc) && is.null(opt$padj)) {
    print("using all genes")
  } else if (!is.null(opt$lfc)) {
    if (sign(opt$lfc) == 1) {
      data <- subset(data, log2FoldChange >= opt$lfc & padj < opt$padj)
    } else if (sign(opt$lfc) == -1) {
      data <- subset(data, log2FoldChange <= opt$lfc & padj < opt$padj)
    }
  } else {
    data <- subset(data, padj < opt$padj)
  }

  # check for empty dataframe
  if (dim(data)[1] == 0) {
    stop("No DE genes to analyze in ", gene_file)
  }

  ############### enrichment analysis via gProfiler ################
  gostres <- gost(
    data$gene,
    organism = opt$organism,
    measure_underrepresentation = FALSE,
    significant = TRUE
  )

  if (is.null(gostres) || is.null(gostres$result) || nrow(gostres$result) == 0) {
    stop("No significant GO terms found for ", gene_file)
  }

  # Flatten list columns in the results
  flattened_results <- gostres$result
  list_columns <- sapply(flattened_results, is.list)

  # Convert list columns to strings (comma-separated)
  flattened_results[list_columns] <- lapply(flattened_results[list_columns], function(column) {
    sapply(column, function(entry) {
      if (is.null(entry)) {
        return(NA) # Handle NULL entries
      }
      paste(entry, collapse = ", ") # Concatenate list elements into a single string
    })
  })

  # Sort the results by p_value (descending order)
  flattened_results <- flattened_results[order(flattened_results$p_value, decreasing = FALSE), ]

  # get adjusted p
  flattened_results$p.adj <- p.adjust(flattened_results$p_value, method = "fdr", n = length(flattened_results$p_value))

  # remove any terms with term_size >= mthreshold
  flattened_results <- flattened_results[flattened_results$term_size < opt$mthreshold, ]

  print(flattened_results)
  if (nrow(flattened_results) == 0) {
    stop("No significant terms found for ", gene_file)
  }

  # if any term_name contains 'https://', swap the term_id and term_name columns.
  # this isn't really a 'bug' in gProfiler per se, but it uses the second column
  # of a .gmt file (the description) as the term_name. but the first column (the term ID)
  # is probably more representative of the term name.
  first_term_name <- flattened_results$term_name[1]
  if (grepl("https://", first_term_name)) {
    temp <- flattened_results$term_name
    flattened_results$term_name <- flattened_results$term_id
    flattened_results$term_id <- temp
  }

  # Write the results to the output file
  write.csv(flattened_results, file.path(
    opt$output_dir,
    paste0(output_file_name, ".csv")
  ), row.names = FALSE)

  ############### bar plot data ################
  bar_data <- flattened_results[, c("term_id", "term_name", "p.adj")]
  # add neg.log.adj.p
  # log10, not natural log: the combined plots below label this axis
  # "log10(p.adj) NR / -log10(p.adj) R", and the rrvgo score further down
  # is also -log10(p.adj) -- using natural log here (the previous behavior)
  # made the same term's bar height inconsistent between the raw and
  # rrvgo-reduced plots (e.g. ~15 vs ~6.5 for the same p-value) even though
  # both claim to be on a log10 scale.
  bar_data$neg.log.adj.pvalue <- -log10(bar_data$p.adj)
  # subset significant ones (p.adj <= ~0.05, since -log10(0.05) = 1.301)
  bar_data <- subset(bar_data, neg.log.adj.pvalue >= 1.3)

  # Shortening to the last 3 underscore-separated words only makes sense for
  # MSigDB-style GOBP_-prefixed names (e.g. GOBP_POSITIVE_REGULATION_OF_
  # APOPTOTIC_PROCESS is long enough that the full name doesn't fit as an
  # axis label). Other sources -- including custom GMTs whose term names
  # happen to use underscores but were never GOBP_-prefixed -- get mangled
  # by the same truncation (e.g. positive_regulation_of_apoptotic_process
  # becomes the unreadable fragment of_apoptotic_process), so only terms
  # that actually had the prefix get shortened; everything else keeps its
  # full name.
  bardata1 <- bar_data
  is_msigdb_style <- grepl("^GOBP_", as.character(bardata1$term_name))
  stripped_term_name <- gsub("^GOBP_", "", as.character(bardata1$term_name))
  truncated_term_name <- sapply(strsplit(stripped_term_name, "_"), function(x) {
    last_parts <- tail(x, 3)
    paste(last_parts, collapse = "_")
  })
  bardata1$term_name <- ifelse(is_msigdb_style, truncated_term_name, stripped_term_name)

  # Keep only the term with lowest p-value (highest neg.log.adj.pvalue) for duplicates
  bardata1 <- bardata1 %>%
    dplyr::group_by(term_name) %>%
    dplyr::slice(which.max(neg.log.adj.pvalue)) %>%
    dplyr::ungroup()

  # raw (unreduced) bar plot for this file alone -- every significant term,
  # one bar each. A per-file complement to the combined/diverging plot
  # further down, which only ever shows file1 (and file2, if given)
  # together, never a single file on its own.
  p1 <- ggplot(bardata1, aes(x = reorder(term_name, neg.log.adj.pvalue), y = neg.log.adj.pvalue)) +
    geom_col(aes(fill = neg.log.adj.pvalue), position = "identity") +
    theme_minimal() +
    scale_fill_gradientn(colours = colorRampPalette(c("blue", "red"))(100)) +
    labs(title = opt$title, x = "Term", y = "-log10(adjusted P-value)") +
    coord_flip()

  nd1 <- file.path(opt$output_dir, paste0(output_file_name, "_barplot.pdf"))
  pdf(file = nd1, height = 11, width = 8.5)
  print(p1)
  dev.off()

  ############### reduce similar GO terms via rrvgo (multi-ontology) ################
  # bar_data already has term_id, term_name, p.adj, and is already filtered to
  # significant terms -- reuse it directly instead of re-deriving a parallel
  # frame.
  rrvgo_input <- bar_data

  # Every term dropped from rrvgo reduction, and why, accumulates here and
  # gets written to _reduced_excluded.csv -- so "why is term X in the raw
  # CSV but missing from the reduced ones" is answered by a file in the
  # output directory, not just a console message.
  excluded_terms <- data.frame(
    term_id = character(0), term_name = character(0),
    p.adj = numeric(0), ontology = character(0), reason = character(0),
    stringsAsFactors = FALSE
  )
  reduced <- data.frame(
    go = character(0), term = character(0), parentTerm = character(0),
    score = numeric(0), ontology = character(0), stringsAsFactors = FALSE
  )

  if (nrow(rrvgo_input) == 0) {
    cat("No terms pass the rrvgo significance threshold for:", gene_file, "\n")
  } else {
    # Semantic similarity (and so rrvgo clustering) is only meaningful
    # within a single GO ontology, so classify each term and restrict to
    # the ontologies requested via --ontologies (default "BP"). Terms
    # whose ontology can't be resolved at all (obsolete/merged/too-new GO
    # IDs not yet in the installed GO.db) can't be reduced regardless of
    # config -- they remain visible in the raw, unreduced output.
    rrvgo_input$ontology <- AnnotationDbi::Ontology(rrvgo_input$term_id)

    unclassified <- rrvgo_input[is.na(rrvgo_input$ontology), c("term_id", "term_name", "p.adj", "ontology")]
    if (nrow(unclassified) > 0) {
      unclassified$reason <- "no resolvable GO ontology (obsolete/merged/too-new GO ID not in installed GO.db)"
      excluded_terms <- bind_rows(excluded_terms, unclassified)
      message(
        nrow(unclassified), " term(s) have no resolvable GO ontology (obsolete/",
        "merged ID?) and are excluded from rrvgo reduction for ", gene_file
      )
    }

    not_requested <- rrvgo_input[
      !is.na(rrvgo_input$ontology) & !(rrvgo_input$ontology %in% ontologies),
      c("term_id", "term_name", "p.adj", "ontology")
    ]
    if (nrow(not_requested) > 0) {
      not_requested$reason <- paste0(
        "ontology '", not_requested$ontology, "' not in configured ontologies (",
        paste(ontologies, collapse = ", "), ")"
      )
      excluded_terms <- bind_rows(excluded_terms, not_requested)
    }

    rrvgo_input <- rrvgo_input[rrvgo_input$ontology %in% ontologies, ]

    if (nrow(rrvgo_input) == 0) {
      cat(
        "No terms in the configured ontologies (", paste(ontologies, collapse = ", "),
        ") for:", gene_file, "\n"
      )
    } else {
      # run calculateSimMatrix/reduceSimMatrix separately per ontology,
      # then stack the results together with an `ontology` column.
      reduced_by_ontology <- lapply(intersect(ontologies, unique(rrvgo_input$ontology)), function(ont_i) {
        sub <- rrvgo_input[rrvgo_input$ontology == ont_i, ]
        candidate_ids <- unique(sub$term_id)

        sim_matrix <- calculateSimMatrix(
          sub$term_id,
          orgdb  = orgdb,
          ont    = ont_i,
          method = "Rel" # Relevance similarity -- generally recommended
        )
        scores <- setNames(-log10(sub$p.adj), sub$term_id)

        # reduceSimMatrix clusters terms via hclust, which needs >= 2 terms.
        # With too few significant terms in this ontology (or terms
        # calculateSimMatrix couldn't map in orgdb), there's nothing to
        # cluster -- pass what's mappable through unreduced instead.
        #
        # calculateSimMatrix's last internal step is `m[!out, !out]`: when
        # exactly one term survives its internal orgdb/ancestor filtering,
        # that's a 1x1 matrix subset, and R's default drop=TRUE indexing
        # silently collapses it to a bare scalar -- losing the dimnames
        # that would normally identify which term it was. A scalar NA
        # means truly zero terms mapped; a non-NA scalar means exactly one
        # term mapped. With a single candidate term there's no ambiguity
        # about which one; with several, re-check each individually
        # (cheap: GOSemSim caches the IC data) to find which one(s)
        # actually mapped.
        has_matrix <- !is.null(dim(sim_matrix))
        if (has_matrix) {
          n_mapped_terms <- nrow(sim_matrix)
          mapped_ids <- rownames(sim_matrix)
        } else if (is.na(sim_matrix)) {
          n_mapped_terms <- 0
          mapped_ids <- character(0)
        } else {
          if (length(candidate_ids) == 1) {
            mapped_ids <- candidate_ids
          } else {
            mapped_ids <- Filter(function(id) {
              !is.na(suppressWarnings(calculateSimMatrix(
                id,
                orgdb = orgdb, ont = ont_i, method = "Rel"
              )))
            }, candidate_ids)
          }
          n_mapped_terms <- length(mapped_ids)
        }

        if (n_mapped_terms < 2) {
          message(
            "Only ", n_mapped_terms, " ", ont_i, " term(s) available for rrvgo ",
            "reduction -- skipping clustering for ", gene_file
          )
          mapped_ids <- as.character(mapped_ids)

          # reduceSimMatrix() names clusters from GO.db's space-separated
          # term description (e.g. "positive regulation of apoptotic
          # process"); look terms up the same way here so this skip-
          # clustering fallback doesn't leak the source's underscored
          # formatting (e.g. "heterotrimeric_G-protein_complex") into an
          # otherwise consistently-formatted plot/table.
          mapped_names <- AnnotationDbi::Term(mapped_ids)
          missing_term <- is.na(mapped_names)
          if (any(missing_term)) {
            raw_names <- sub$term_name[match(mapped_ids, sub$term_id)]
            mapped_names[missing_term] <- gsub("_", " ", raw_names[missing_term])
          }
          reduced_i <- data.frame(
            go = mapped_ids,
            term = mapped_names,
            parentTerm = mapped_names,
            score = scores[mapped_ids],
            stringsAsFactors = FALSE
          )
        } else {
          reduced_i <- reduceSimMatrix(
            sim_matrix,
            scores,
            threshold = 0.7, # similarity cutoff; 0.7 = moderately aggressive collapsing
            orgdb     = orgdb
          )
        }
        # rep(), not a bare scalar: reduced_i can have 0 rows (e.g. the
        # ontology's only term(s) weren't found in orgdb at all), and
        # data.frame's `$<-` refuses to recycle a length-1 value onto a
        # 0-row data.frame.
        reduced_i$ontology <- rep(ont_i, nrow(reduced_i))

        # candidate_ids minus mapped_ids: terms with a valid, configured
        # ontology that calculateSimMatrix still couldn't map in orgdb.
        not_found_ids <- setdiff(candidate_ids, mapped_ids)
        excluded_i <- if (length(not_found_ids) > 0) {
          data.frame(
            term_id = not_found_ids,
            term_name = sub$term_name[match(not_found_ids, sub$term_id)],
            p.adj = sub$p.adj[match(not_found_ids, sub$term_id)],
            ontology = ont_i,
            reason = paste0("not found in orgdb (", orgdb, ") for ontology ", ont_i),
            stringsAsFactors = FALSE
          )
        } else {
          data.frame(
            term_id = character(0), term_name = character(0),
            p.adj = numeric(0), ontology = character(0), reason = character(0),
            stringsAsFactors = FALSE
          )
        }

        list(reduced = reduced_i, excluded = excluded_i)
      })
      # bind_rows, not rbind: the <2-mapped-terms passthrough branch above
      # produces fewer columns (go/term/parentTerm/score/ontology) than a
      # real reduceSimMatrix() result (which also has cluster/parent/size/
      # termUniqueness/etc), so different ontologies in this list can have
      # different column sets. bind_rows aligns by name and fills the rest
      # with NA; base rbind would error on the column mismatch.
      reduced <- bind_rows(lapply(reduced_by_ontology, `[[`, "reduced"))
      reduced <- as.data.frame(reduced)
      rownames(reduced) <- NULL
      excluded_terms <- bind_rows(excluded_terms, lapply(reduced_by_ontology, `[[`, "excluded"))
    }
  }

  print(head(reduced[, c("ontology", "go", "term", "parentTerm", "score")]))

  # full per-term detail (every significant term, its ontology, its
  # cluster's parent, and its own individual, untouched score) -- this is
  # also the file to consult if you want to see exactly which terms were
  # grouped under a given parent, row by row.
  write.csv(reduced, file.path(
    opt$output_dir,
    paste0(output_file_name, "_reduced.csv")
  ), row.names = FALSE)

  if (nrow(reduced) > 0) {
    # one row per (ontology, parent cluster), listing its member (child)
    # terms -- a more direct answer to "what got grouped under this
    # parent" than scanning the full _reduced.csv for matching rows.
    grouping_summary <- reduced %>%
      dplyr::group_by(ontology, parentTerm) %>%
      dplyr::summarise(
        score = max(score),
        n_terms = dplyr::n(),
        member_terms = paste(term, collapse = "; "),
        .groups = "drop"
      ) %>%
      dplyr::arrange(ontology, dplyr::desc(score))
    write.csv(grouping_summary, file.path(
      opt$output_dir,
      paste0(output_file_name, "_reduced_grouping.csv")
    ), row.names = FALSE)

    # hierarchical JSON view of the same data as _reduced.csv: ontology ->
    # parent cluster -> member terms, nested so a JSON viewer/editor's
    # fold/outline view shows parent-child structure directly, without
    # needing to filter or sort a spreadsheet (or squint at a busy
    # treemap) to see what's grouped under what.
    hierarchy <- lapply(split(reduced, reduced$ontology), function(ont_df) {
      clusters <- lapply(split(ont_df, ont_df$parentTerm), function(cluster_df) {
        cluster_df <- cluster_df[order(-cluster_df$score), ]
        is_parent_row <- cluster_df$term == cluster_df$parentTerm
        parent_go <- if (any(is_parent_row)) cluster_df$go[which(is_parent_row)[1]] else NA
        list(
          parentTerm = cluster_df$parentTerm[1],
          parent_go = parent_go,
          score = max(cluster_df$score),
          n_terms = nrow(cluster_df),
          terms = lapply(seq_len(nrow(cluster_df)), function(i) {
            list(
              go = cluster_df$go[i],
              term = cluster_df$term[i],
              score = cluster_df$score[i],
              is_parent = isTRUE(cluster_df$term[i] == cluster_df$parentTerm[i])
            )
          })
        )
      })
      # most significant cluster first, within each ontology
      clusters[order(-vapply(clusters, function(c) c$score, numeric(1)))]
    })
    write(
      jsonlite::toJSON(hierarchy, pretty = TRUE, auto_unbox = TRUE, na = "null"),
      file.path(opt$output_dir, paste0(output_file_name, "_reduced_hierarchy.json"))
    )

    # treemap: rrvgo's own visualization for how terms were grouped -- each
    # parent cluster is a labeled region, subdivided into its member
    # (child) terms, sized by score. A visual complement to
    # _reduced_grouping.csv above. One per ontology, since treemapPlot
    # doesn't facet.
    for (ont_i in unique(reduced$ontology)) {
      nd3 <- file.path(opt$output_dir, paste0(output_file_name, "_reduced_treemap_", ont_i, ".pdf"))
      pdf(file = nd3, height = 8.5, width = 11)
      treemapPlot(reduced[reduced$ontology == ont_i, ], title = paste0(opt$title, " (", ont_i, ")"))
      dev.off()
    }
  }

  # answers "why is term X in the raw CSV but missing from the reduced
  # ones" without needing to have captured this run's console output.
  if (nrow(excluded_terms) > 0) {
    write.csv(excluded_terms, file.path(
      opt$output_dir,
      paste0(output_file_name, "_reduced_excluded.csv")
    ), row.names = FALSE)
    cat(nrow(excluded_terms), "term(s) excluded from rrvgo reduction; see",
        paste0(output_file_name, "_reduced_excluded.csv\n"))
  }

  # Keep only the highest-scoring row per (ontology, parent cluster) for
  # the combined diverging plot -- a term absorbed into a more significant
  # parent no longer gets its own bar there.
  reduced_for_plot <- if (nrow(reduced) > 0) {
    reduced %>%
      dplyr::group_by(ontology, parentTerm) %>%
      dplyr::slice(which.max(score)) %>%
      dplyr::ungroup()
  } else {
    reduced
  }

  # rrvgo-reduced bar plot for this file alone, one panel per ontology --
  # the per-file complement to p1 above, same relationship as the raw vs.
  # reduced combined/diverging plots further down.
  if (nrow(reduced_for_plot) > 0) {
    p2 <- ggplot(reduced_for_plot, aes(x = reorder(parentTerm, score), y = score)) +
      geom_col(aes(fill = score), position = "identity") +
      theme_minimal() +
      scale_fill_gradientn(colours = colorRampPalette(c("blue", "red"))(100)) +
      labs(title = opt$title, x = "Term (parent)", y = "-log10(adjusted P-value)") +
      coord_flip() +
      facet_wrap(~ontology, scales = "free_y", ncol = 1)

    nd2 <- file.path(opt$output_dir, paste0(output_file_name, "_reduced_barplot.pdf"))
    pdf(file = nd2, height = 11, width = 8.5)
    print(p2)
    dev.off()
  }

  list(bar_data = as.data.frame(bardata1), reduced = as.data.frame(reduced_for_plot))
}

# apply a sign to a file's scores, keeping only the columns needed for
# plotting. `score` gets the sign (for bar position/direction: file1 right,
# file2 left); `significance` stays unsigned (for bar fill color) so the
# same blue->red gradient represents "how significant" on both sides of
# the diverging plot, while position alone -- not color -- shows which
# file a term came from.
signed_bar_data <- function(bar_data, sign) {
  data.frame(
    term_name = bar_data$term_name,
    score = sign * bar_data$neg.log.adj.pvalue,
    significance = bar_data$neg.log.adj.pvalue
  )
}
signed_reduced <- function(reduced, sign) {
  data.frame(
    term = reduced$term,
    parentTerm = reduced$parentTerm,
    ontology = reduced$ontology,
    score = sign * reduced$score,
    significance = reduced$score
  )
}

# order term_col's factor levels by file1's score first, then by file2's score
# for any terms not already placed by file1
order_terms_by_file <- function(df, term_col) {
  is_file1 <- df$file == "file1"
  order1 <- df[[term_col]][is_file1][order(df$score[is_file1])]

  is_file2 <- df$file == "file2"
  order2 <- df[[term_col]][is_file2][order(df$score[is_file2])]
  order2 <- order2[!(order2 %in% order1)]

  # coord_flip() puts the first factor level at the bottom of the plot and the
  # last level at the top, so file2 goes first here to land file1 on top.
  df[[term_col]] <- factor(df[[term_col]], levels = c(order2, order1))
  df
}

# run the enrichment + reduction pipeline for file1 (required) and file2 (optional)
output_file_name <- paste0(tools::file_path_sans_ext(basename(opt$genes)), opt$output_name)
results1 <- run_gprofiler_analysis(opt$genes, output_file_name)

results2 <- NULL
if (!is.null(opt$file2)) {
  output_file_name2 <- paste0(tools::file_path_sans_ext(basename(opt$file2)), opt$output_name)
  results2 <- run_gprofiler_analysis(opt$file2, output_file_name2)
}

# The combined/diverging outputs below represent both files at once (that's
# the point of the diverging plot), so when file2 is given their filename
# includes both dataset names rather than just file1's -- otherwise it
# looks like file2's half of the comparison never got written, when really
# it's already in this one plot. "_AND_", not "_vs_": --genes' own name can
# itself already be a "vs" contrast (e.g. photoreceptor_vs_other), and this
# combined output isn't a further comparison against it -- it's --genes and
# --file2's results shown together -- so "_vs_" here would read as a
# confusing nested three-way comparison.
combined_output_file_name <- if (!is.null(opt$file2)) {
  paste0(
    tools::file_path_sans_ext(basename(opt$genes)), "_AND_",
    tools::file_path_sans_ext(basename(opt$file2)), opt$output_name
  )
} else {
  output_file_name
}

# combine scores for plotting: file1 stays positive (-log p.adj), file2 is
# negated (log p.adj), so it lands on the opposite side of the bar plot.
combined_bar <- signed_bar_data(results1$bar_data, 1)
combined_bar$file <- rep("file1", nrow(combined_bar))
combined_reduced <- signed_reduced(results1$reduced, 1)
combined_reduced$file <- rep("file1", nrow(combined_reduced))

if (!is.null(results2)) {
  bar2 <- signed_bar_data(results2$bar_data, -1)
  bar2$file <- rep("file2", nrow(bar2))
  combined_bar <- bind_rows(combined_bar, bar2)

  reduced2 <- signed_reduced(results2$reduced, -1)
  reduced2$file <- rep("file2", nrow(reduced2))
  combined_reduced <- bind_rows(combined_reduced, reduced2)
}

# order file1/file2 rows together now that both are present, so file1 lands on top
combined_bar <- order_terms_by_file(combined_bar, "term_name")
combined_reduced <- order_terms_by_file(combined_reduced, "parentTerm")

print(combined_reduced)
# plot: full GO term bar plot. Position (left/right of zero) shows which
# file a term came from (the axis label spells this out); fill color is a
# continuous -log10(p.adj) gradient showing significance on both sides --
# not a file1/file2 identity color, since position already carries that.
p1 <- ggplot(combined_bar, aes(x = term_name, y = score, fill = significance)) +
  geom_col(position = "identity") +
  theme_minimal() +
  scale_fill_gradientn(colours = colorRampPalette(c("blue", "red"))(100)) +
  labs(
    title = opt$title, x = "Term",
    y = "log10(p.adj) NR / -log10(p.adj) R", fill = "-log10(p.adj)"
  ) +
  coord_flip()

# make pdf
nd <- file.path(opt$output_dir, paste0(combined_output_file_name, "_combined_barplot.pdf"))
pdf(file = nd, height = 11, width = 8.5)
print(p1)
dev.off()

# plot: rrvgo-reduced GO term bar plot, one panel per ontology (BP/MF/CC,
# per --ontologies). Same position/color scheme as p1 above.
p2 <- ggplot(combined_reduced, aes(x = parentTerm, y = score, fill = significance)) +
  geom_col(position = "identity") +
  theme_minimal() +
  scale_fill_gradientn(colours = colorRampPalette(c("blue", "red"))(100)) +
  labs(
    title = opt$title, x = "Term (parent)",
    y = "log10(p.adj) NR / -log10(p.adj) R", fill = "-log10(p.adj)"
  ) +
  coord_flip() +
  facet_wrap(~ontology, scales = "free_y", ncol = 1)

# make pdf
nd <- file.path(opt$output_dir, paste0(combined_output_file_name, "_combined_barplot_reduced.pdf"))
pdf(file = nd, height = 11, width = 8.5)
print(p2)
dev.off()

# write out options to output, so the run can be repeated
opt_log_file <- file.path(opt$output_dir, paste0(output_file_name, "_options.txt"))
opt_lines <- sapply(names(opt), function(n) {
  if (n == "help") {
    return(NULL)
  }
  paste0("--", n, " ", opt[[n]])
})
opt_lines <- unlist(opt_lines)
writeLines(
  c(paste("# gprofiler.r options used on", Sys.time()), opt_lines),
  opt_log_file
)

# write packages
writeLines(capture.output(sessionInfo()), file.path(opt$output_dir, "sessionInfo.txt"))
