# Shared helpers to record how a script was run. Each script sources this file:
#   source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "run_info.R"))
#
# write_parameters(opt, file): CSV (parameter,value) with the script name, run time,
#   working directory and every parsed command-line option. Options with a NULL
#   default that were not given do not appear (optparse drops them).
# write_session_info(file): sessionInfo() output (R and package versions).

.run_script_path <- function() {
    f <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(f)) normalizePath(sub("^--file=", "", f[1]), mustWork = FALSE) else NA_character_
}

write_parameters <- function(opt, file) {
    opt$help <- NULL
    values <- vapply(opt, function(v) {
        if (is.null(v)) "" else paste(as.character(v), collapse = ",")
    }, character(1))
    params <- data.frame(
        parameter = c("script", "run_time", "working_dir", names(values)),
        value = c(
            .run_script_path(), format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
            getwd(), unname(values)
        ),
        stringsAsFactors = FALSE
    )
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    write.csv(params, file, row.names = FALSE)
    message("Parameters written to: ", file)
    invisible(file)
}

write_session_info <- function(file) {
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    writeLines(capture.output(sessionInfo()), file)
    message("Session info written to: ", file)
    invisible(file)
}
