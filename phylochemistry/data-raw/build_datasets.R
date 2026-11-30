## Rebuild the package's shipped datasets (data/*.rda) from the course website's sample_data/ CSVs.
##
## The CSVs are the source of truth: they sit at public URLs that old scripts and the book read
## directly. Each dataset the catalogue in R/getDataset.R marks as type "data" ships in data/ as an
## .rda made from its CSV, so this script is how a CSV edit reaches the package.
##
## Usage, from the package folder (the one holding DESCRIPTION):
##     Rscript data-raw/build_datasets.R [--check] [SOURCE]
##   SOURCE   a local folder holding the CSVs, or a URL ending in "/". Defaults to
##            $PHYLOCHEM_SAMPLE_DATA_DIR, then to the published sample_data/ URL.
##   --check  report which datasets differ from their CSVs and exit 1 if any do; write nothing.
## Without --check, only datasets whose content differs are rewritten (xz-compressed, as before),
## so an unchanged dataset never churns its file. Needs readr and tibble.
##
## Kept in step by tests/testthat/test-datasets-match-csv.R, which runs the same comparison
## whenever the CSV folder is available locally.

.default_sample_data <- "https://thebustalab.github.io/phylochemistry/sample_data/"

## The type-"data" rows of .dataset_catalogue, read from R/getDataset.R without loading the package.
shipped_catalogue <- function(pkg_dir = ".") {
    env <- new.env()
    for (e in parse(file.path(pkg_dir, "R", "getDataset.R"))) {
        if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(".dataset_catalogue"))) {
            eval(e, env)
        }
    }
    if (is.null(env$.dataset_catalogue)) stop("no .dataset_catalogue found in R/getDataset.R")
    cat_ <- env$.dataset_catalogue
    cat_[cat_$type == "data", c("name", "file")]
}

## A CSV read exactly as the shipped datasets were made: readr, then a plain tibble with no spec.
read_sample_csv <- function(path) {
    x <- suppressMessages(readr::read_csv(path, show_col_types = FALSE, progress = FALSE))
    attr(x, "spec") <- NULL
    attr(x, "problems") <- NULL
    tibble::as_tibble(x)
}

source_path <- function(source, file) {
    if (grepl("^https?://", source)) paste0(sub("/?$", "/", source), file) else file.path(source, file)
}

## One row per shipped dataset: name, file, and status "same", "differs" or "new".
compare_datasets <- function(source, pkg_dir = ".") {
    cat_ <- shipped_catalogue(pkg_dir)
    cat_$status <- vapply(seq_len(nrow(cat_)), function(i) {
        rda <- file.path(pkg_dir, "data", paste0(cat_$name[i], ".rda"))
        if (!file.exists(rda)) return("new")
        e <- new.env()
        load(rda, envir = e)
        if (identical(e[[cat_$name[i]]], read_sample_csv(source_path(source, cat_$file[i])))) "same" else "differs"
    }, character(1))
    cat_
}

write_dataset <- function(name, file, source, pkg_dir = ".") {
    e <- new.env()
    assign(name, read_sample_csv(source_path(source, file)), envir = e)
    save(list = name, envir = e, file = file.path(pkg_dir, "data", paste0(name, ".rda")), compress = "xz")
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
    if (!file.exists("DESCRIPTION") || !dir.exists("data")) {
        stop("run this from the package folder (the one holding DESCRIPTION and data/)")
    }
    check <- "--check" %in% args
    args <- setdiff(args, "--check")
    source <- if (length(args)) args[1] else Sys.getenv("PHYLOCHEM_SAMPLE_DATA_DIR", .default_sample_data)
    res <- compare_datasets(source)
    stale <- res[res$status != "same", ]
    cat(sprintf("%d shipped datasets checked against %s\n", nrow(res), source))
    if (!nrow(stale)) {
        cat("all identical to their CSVs; nothing to do\n")
        return(invisible(0L))
    }
    for (i in seq_len(nrow(stale))) {
        cat(sprintf("  %-32s %s (%s)\n", stale$name[i], stale$status[i], stale$file[i]))
    }
    if (check) {
        cat("run without --check to rebuild them; also check their @format lines in R/data.R\n")
        quit(status = 1)
    }
    for (i in seq_len(nrow(stale))) write_dataset(stale$name[i], stale$file[i], source)
    cat(sprintf("rebuilt %d; check their @format lines in R/data.R, then commit data/ (the pre-commit hook bumps the version)\n",
                nrow(stale)))
    invisible(0L)
}

if (sys.nframe() == 0L) main()
