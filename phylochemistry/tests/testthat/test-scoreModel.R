## scoreModel(): the confusion-matrix counts, accuracy, precision and recall the classification chapter (12d)
## teaches, from predictWithModel()'s output. Counts are checked against a hand count, the default cut-off against
## predicted_class, and the cut-off trade-off the chapter states (lower cut-off: recall up, precision down).

preds <- data.frame(
    elliptical = c("yes", "yes", "yes", "yes", "no", "no", "no", "no", "no", "no"),
    probability_yes = c(0.9, 0.7, 0.45, 0.2, 0.6, 0.4, 0.3, 0.1, 0.05, 0.5)
)
preds$predicted_class <- ifelse(preds$probability_yes >= 0.5, "yes", "no")

test_that("scoreModel() counts the four cells by hand and works out the three summaries", {
    s <- scoreModel(preds, response = "elliptical")
    expect_equal(nrow(s), 1)
    expect_equal(c(s$caught, s$missed, s$false_alarms, s$correct_no), c(2, 2, 2, 4))   # 0.5 counts as yes
    expect_equal(s$accuracy, 6 / 10)
    expect_equal(s$precision, 2 / 4)
    expect_equal(s$recall, 2 / 4)
    expect_equal(colnames(s), c("cutoff", "caught", "missed", "false_alarms", "correct_no", "accuracy", "precision", "recall"))
})

test_that("at the default cut-off scoreModel() agrees with predicted_class", {
    s <- scoreModel(preds, response = "elliptical")
    expect_equal(s$caught, sum(preds$elliptical == "yes" & preds$predicted_class == "yes"))
    expect_equal(s$false_alarms, sum(preds$elliptical == "no" & preds$predicted_class == "yes"))
})

test_that("several cut-offs give one row each, and a lower cut-off raises recall and lowers precision", {
    s <- scoreModel(preds, response = "elliptical", cutoff = c(0.3, 0.5, 0.7))
    expect_equal(s$cutoff, c(0.3, 0.5, 0.7))
    expect_true(all(diff(s$recall) <= 0))
    expect_true(s$precision[1] < s$precision[3])
    expect_true(all(s$caught + s$missed == 4))
})

test_that("nothing called yes gives a recall of 0 and no precision (NaN), as the chapter says", {
    s <- scoreModel(preds, response = "elliptical", cutoff = 1)
    expect_equal(s$recall, 0)
    expect_true(is.nan(s$precision))
})

test_that("a response that is not yes/no uses its probability_<class> column", {
    p2 <- data.frame(shape = ifelse(preds$elliptical == "yes", "elliptical", "spiral"),
                     probability_elliptical = preds$probability_yes)
    expect_equal(scoreModel(p2, response = "shape"), scoreModel(preds, response = "elliptical"))
})

test_that("scoreModel() stops with a plain message on the usual mistakes", {
    expect_error(scoreModel(preds), "response =")
    expect_error(scoreModel(preds, response = "spiral"), "no column called spiral")
    expect_error(scoreModel(preds, response = "elliptical", cutoff = 50), "between 0 and 1")
    expect_error(scoreModel(preds[, c("elliptical", "predicted_class")], response = "elliptical"), "predictWithModel")
})
