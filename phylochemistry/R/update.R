## Tell students when a newer phylochemistry (or bustalab) is on r-universe.
##
## The compatibility loader only installs a MISSING package, so without this an installed copy goes
## stale for the whole term with no sign. On attach, in an interactive session only, at most once a
## day, a short-timeout lookup of the r-universe index prints one line naming updatePhylochemistry().
## Silent when offline or on any error; never prompts (a question inside library() can stall a
## script). It only fires when Version rises: githooks/pre-commit bumps the patch version whenever
## package code is committed.

.pc_universe <- "https://thebustalab.r-universe.dev"

## Should this attach check for updates at all?
.pc_should_check <- function() {
    if (!interactive()) return(FALSE)                               # Rscript, R CMD check, tests
    if (isTRUE(getOption("knitr.in.progress"))) return(FALSE)       # rendering a document
    if (identical(R.version$os, "emscripten")) return(FALSE)        # WebR
    if (!isTRUE(getOption("phylochemistry.check_updates", TRUE))) return(FALSE)
    if (nzchar(Sys.getenv("CI")) || nzchar(Sys.getenv("PHYLOCHEMISTRY_NO_UPDATE_CHECK"))) return(FALSE)
    TRUE
}

## TRUE (and records today) if no check has run today.
.pc_due_today <- function(dir = tools::R_user_dir("phylochemistry", "cache")) {
    stamp <- file.path(dir, "last_update_check")
    today <- format(Sys.Date())
    last <- if (file.exists(stamp)) tryCatch(readLines(stamp, n = 1, warn = FALSE), error = function(e) "") else ""
    if (length(last) && identical(last[1], today)) return(FALSE)
    tryCatch({
        dir.create(dir, recursive = TRUE, showWarnings = FALSE)
        writeLines(today, stamp)
    }, error = function(e) NULL)
    TRUE
}

## Latest versions on r-universe as a named character vector, or NULL if unreachable.
.pc_latest_versions <- function(timeout = 3, url = paste0(.pc_universe, "/api/packages?fields=Version")) {
    op <- options(timeout = timeout)
    on.exit(options(op), add = TRUE)
    txt <- tryCatch({
        con <- url(url)
        on.exit(close(con), add = TRUE)
        suppressWarnings(paste(readLines(con, warn = FALSE), collapse = ""))
    }, error = function(e) NULL)
    if (is.null(txt)) return(NULL)
    d <- tryCatch(jsonlite::fromJSON(txt, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.data.frame(d) || !all(c("Package", "Version") %in% names(d))) return(NULL)
    stats::setNames(as.character(d$Version), as.character(d$Package))
}

## The one-line notice, or NULL if everything installed is current. Pure: no network, no I/O.
.pc_update_notice <- function(latest, installed, writable = TRUE) {
    if (is.null(latest)) return(NULL)
    stale <- character(0)
    for (p in names(installed)) {
        if (!p %in% names(latest)) next
        newer <- tryCatch(package_version(latest[[p]]) > package_version(installed[[p]]),
                          error = function(e) FALSE)
        if (isTRUE(newer)) stale <- c(stale, paste0(p, " ", latest[[p]], " (you have ", installed[[p]], ")"))
    }
    if (!length(stale)) return(NULL)
    paste0("A newer version is available: ", paste(stale, collapse = ", "), ". ",
           if (writable) "To update, run: updatePhylochemistry()"
           else "This R uses a shared installation; ask your instructor to update it.")
}

.pc_installed_versions <- function() {
    pkgs <- c("phylochemistry", "bustalab")
    v <- vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                           error = function(e) NA_character_), character(1))
    v[!is.na(v)]
}

.onAttach <- function(libname, pkgname) {
    tryCatch({
        if (!.pc_should_check() || !.pc_due_today()) return(invisible())
        msg <- .pc_update_notice(.pc_latest_versions(), .pc_installed_versions(),
                                 writable = file.access(libname, 2) == 0)
        if (!is.null(msg)) packageStartupMessage(msg)
    }, error = function(e) NULL)
    invisible()
}

#' Update phylochemistry (and bustalab, if installed) from r-universe
#'
#' Installs the newest phylochemistry from \url{https://thebustalab.r-universe.dev}, plus the lab
#' package bustalab if you have it, along with any dependencies they need from CRAN and
#' Bioconductor. Afterwards, restart R and run \code{library(phylochemistry)} again: a package that
#' is already loaded cannot be swapped for the new one mid-session.
#'
#' @return Invisibly, the names of the packages installed.
#' @examples
#' \dontrun{
#' updatePhylochemistry()
#' }
#' @export
updatePhylochemistry <- function() {
    pkgs <- c("phylochemistry", if (requireNamespace("bustalab", quietly = TRUE)) "bustalab")
    cran <- unname(getOption("repos")["CRAN"])
    if (!length(cran) || is.na(cran) || identical(cran, "@CRAN@")) cran <- "https://cloud.r-project.org"
    if (.Platform$OS.type == "windows" && "phylochemistry" %in% loadedNamespaces()) {
        message("On Windows a loaded package can't be replaced. If the install fails, restart R ",
                "(Session > Restart R) and run phylochemistry::updatePhylochemistry() before library(phylochemistry).")
    }
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
        utils::install.packages("BiocManager", repos = cran)
    }
    bioc <- tryCatch({
        op <- options(repos = c(CRAN = cran))
        on.exit(options(op), add = TRUE)
        b <- suppressMessages(BiocManager::repositories())
        b[names(b) != "CRAN"]
    }, error = function(e) c(BioCsoft = "https://bioc.r-universe.dev"))
    message("Installing ", paste(pkgs, collapse = " and "), " from r-universe...")
    utils::install.packages(pkgs, repos = c(thebustalab = .pc_universe, bioc, CRAN = cran))
    message("\nDone. Now restart R (in RStudio: Session > Restart R), then run library(phylochemistry) again.")
    invisible(pkgs)
}
