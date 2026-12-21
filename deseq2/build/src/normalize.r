suppressPackageStartupMessages(library("DESeq2"))
suppressPackageStartupMessages(library("AnnotationDbi"))
suppressPackageStartupMessages(library("org.Hs.eg.db"))
suppressPackageStartupMessages(library("optparse"))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))

# Define the command-line options
option_list <- list(
    make_option(c("--counts"),
        type = "character", default = NULL,
        help = "Name of the counts CSV file inside --data_dir", metavar = "character"
    ),
    make_option(c("--data_dir"),
        type = "character", default = NULL,
        help = "Directory containing the input files; outputs are also written here", metavar = "character"
    ),
    make_option(c("--design"),
        type = "character", default = "~1",
        help = "DESeq2 design formula, e.g. \"~ format + celltype + format:celltype\" [default %default]",
        metavar = "character"
    ),
    make_option(c("--metadata"),
        type = "character", default = NULL,
        help = "Name of a sample metadata CSV inside --data_dir, with a 'sample' column (matching counts column names) plus one column per design variable. Required when --design is not ~1",
        metavar = "character"
    )
)

# Parse the command-line options
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# Check that required arguments are provided
if (is.null(opt$counts)) {
    stop("The counts file must be provided using the --counts flag")
}

if (is.null(opt$data_dir)) {
    stop("The data directory must be provided using the --data_dir flag")
}
# remove trailing slash from data_dir if it exists
opt$data_dir <- gsub("/$", "", opt$data_dir)
if (!dir.exists(opt$data_dir)) {
    stop("The data directory does not exist: ", opt$data_dir)
}
write_parameters(opt, file.path(opt$data_dir, "parameters.csv"))

# input files are located inside data_dir
counts_path <- file.path(opt$data_dir, opt$counts)

# Function to check if a file exists and has the .csv extension
check_csv_file <- function(file_path, file_type) {
    if (!file.exists(file_path)) {
        stop(paste("The", file_type, "file does not exist:", file_path))
    }
    if (tools::file_ext(file_path) != "csv") {
        stop(paste("The", file_type, "file must have a .csv extension:", file_path))
    }
}

# Check that the counts and design files exist and are CSV files
check_csv_file(counts_path, "counts")

# read the counts data
df <- read.csv2(counts_path, header = TRUE, row.names = 1, sep = ",")

# Check and clean rownames (gene names)
message("Original rownames (first 5): ", paste(head(rownames(df)), collapse = ", "))
rownames(df) <- trimws(rownames(df)) # Remove leading/trailing whitespace
rownames(df) <- gsub("['\"]", "", rownames(df)) # Remove quotes
message("Cleaned rownames (first 5): ", paste(head(rownames(df)), collapse = ", "))

# convert to numeric while preserving row names
df2 <- df
df2[] <- lapply(df, function(x) as.numeric(as.character(x))) # Using df2[] preserves row names

# round the count data to integers
countData <- round(df2)

# get sample names
sample_names <- colnames(countData)

# parse the design formula
design_formula <- tryCatch(
    as.formula(opt$design),
    error = function(e) stop("Could not parse --design as a formula: ", opt$design, "\n", conditionMessage(e))
)
design_vars <- all.vars(design_formula)
message("Design: ", paste(deparse(design_formula), collapse = ""))

# build colData
if (length(design_vars) == 0) {
    col_data <- data.frame(sample = sample_names, row.names = sample_names)
} else {
    if (is.null(opt$metadata)) {
        stop("--metadata must be provided when --design uses variables: ", paste(design_vars, collapse = ", "))
    }
    metadata_path <- file.path(opt$data_dir, opt$metadata)
    check_csv_file(metadata_path, "metadata")
    col_data <- read.csv(metadata_path, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"sample" %in% colnames(col_data)) {
        stop("The metadata file must have a 'sample' column")
    }
    col_data$sample <- trimws(gsub("['\"]", "", col_data$sample))
    missing_vars <- setdiff(design_vars, colnames(col_data))
    if (length(missing_vars) > 0) {
        stop("Design variables not found in metadata: ", paste(missing_vars, collapse = ", "))
    }
    missing_samples <- setdiff(sample_names, col_data$sample)
    if (length(missing_samples) > 0) {
        stop("Samples in counts but not in metadata: ", paste(missing_samples, collapse = ", "))
    }
    # reorder metadata to match counts columns
    col_data <- col_data[match(sample_names, col_data$sample), , drop = FALSE]
    rownames(col_data) <- col_data$sample
    # treat character design variables as factors
    for (v in design_vars) {
        if (is.character(col_data[[v]])) col_data[[v]] <- factor(col_data[[v]])
    }
}

# make deseq2 object
dds <- DESeqDataSetFromMatrix(countData = countData, colData = col_data, design = design_formula)

# run DESeq2
dds <- DESeq(dds)

# get normalized counts
norm_counts <- counts(dds, normalized = TRUE)

# save normalized counts
write.csv(norm_counts, file.path(opt$data_dir, "normalized_counts.csv"), row.names = TRUE)

# get vst normalized
vsd <- vst(dds, blind = FALSE) # use blind = FALSE when you've already specified a design
mat <- assay(vsd) # genes x samples matrix of transformed values
write.csv(mat, file.path(opt$data_dir, "vst_normalized_counts.csv"), row.names = TRUE)

# write packages
write_session_info(file.path(opt$data_dir, "sessionInfo.txt"))
