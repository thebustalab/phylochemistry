## The attach-time update notice (R/update.R). No network: the r-universe lookup is fed a local file.

test_that("notice names the stale package and the command", {
    msg <- .pc_update_notice(c(phylochemistry = "1.0.3", bustalab = "0.1.0"),
                             c(phylochemistry = "1.0.0", bustalab = "0.1.0"))
    expect_match(msg, "phylochemistry 1.0.3 \\(you have 1.0.0\\)")
    expect_false(grepl("bustalab", msg))
    expect_match(msg, "updatePhylochemistry()", fixed = TRUE)
})

test_that("no notice when current, ahead, offline or not on r-universe", {
    expect_null(.pc_update_notice(c(phylochemistry = "1.0.0"), c(phylochemistry = "1.0.0")))
    expect_null(.pc_update_notice(c(phylochemistry = "1.0.0"), c(phylochemistry = "1.0.10")))
    expect_null(.pc_update_notice(NULL, c(phylochemistry = "1.0.0")))
    expect_null(.pc_update_notice(c(other = "9.9.9"), c(phylochemistry = "1.0.0")))
})

test_that("1.0.10 counts as newer than 1.0.9 (versions, not strings)", {
    expect_false(is.null(.pc_update_notice(c(phylochemistry = "1.0.10"), c(phylochemistry = "1.0.9"))))
})

test_that("a shared, unwritable library gets no command", {
    msg <- .pc_update_notice(c(phylochemistry = "1.1.0"), c(phylochemistry = "1.0.0"), writable = FALSE)
    expect_match(msg, "instructor")
    expect_false(grepl("updatePhylochemistry", msg, fixed = TRUE))
})

test_that("the r-universe index is parsed, and an unreachable one gives NULL", {
    f <- tempfile(fileext = ".json")
    writeLines(c('[{"Package": "bustalab", "Version": "0.1.2", "_user": "thebustalab"},',
                 ' {"Package": "phylochemistry", "Version": "1.0.4", "_binaries": []}]'), f)
    v <- .pc_latest_versions(url = paste0("file://", f))
    expect_equal(v[["phylochemistry"]], "1.0.4")
    expect_equal(v[["bustalab"]], "0.1.2")
    expect_null(.pc_latest_versions(url = paste0("file://", tempfile())))
})

test_that("checks at most once a day", {
    d <- tempfile()
    expect_true(.pc_due_today(d))
    expect_false(.pc_due_today(d))
})

test_that("never checks outside an interactive session", {
    # testthat runs non-interactively, which is the Rscript / knit / R CMD check case
    expect_false(.pc_should_check())
})
