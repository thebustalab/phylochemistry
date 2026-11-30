## The shipped datasets (data/*.rda) must equal the website CSVs they are built from
## (data-raw/build_datasets.R). Runs only where both the rebuild script and a local copy of the
## CSV folder exist: a source checkout beside the course website, or PHYLOCHEM_SAMPLE_DATA_DIR set.
## Elsewhere (an installed package, r-universe) it skips.

pkg_dir <- normalizePath(test_path("..", ".."), mustWork = FALSE)
builder <- file.path(pkg_dir, "data-raw", "build_datasets.R")
sample_dir <- Sys.getenv("PHYLOCHEM_SAMPLE_DATA_DIR",
                         file.path(pkg_dir, "..", "..", "..", "websites", "thebustalab.github.io",
                                   "phylochemistry", "sample_data"))

test_that("every shipped dataset is identical to its sample_data CSV", {
    skip_if_not(file.exists(builder), "data-raw/build_datasets.R not available (installed package)")
    skip_if_not(dir.exists(sample_dir), "no local sample_data folder")
    env <- new.env()
    sys.source(builder, envir = env)
    res <- env$compare_datasets(sample_dir, pkg_dir)
    expect_gt(nrow(res), 0)
    stale <- res$name[res$status != "same"]
    expect(length(stale) == 0,
           paste0("data/ is out of step with sample_data/ for: ", paste(stale, collapse = ", "),
                  ". Rebuild with: Rscript data-raw/build_datasets.R <sample_data folder>"))
})
