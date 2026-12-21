library(testthat)
library(JaBbA)

context("check_epgap")

.jab_with_epgap <- function(epgap) {
    gr <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = seq_along(epgap), width = 1),
        epgap = epgap
    )
    list(nodes = list(gr = gr))
}

test_that("check_epgap compares the max node epgap to the epgap argument", {
    ## regression for issue #107: the convergence check used `opt$epgap`, a
    ## variable that only exists in the jba CLI script's global environment,
    ## so a successful JaBbA() run called from R errored at the very end
    jab <- .jab_with_epgap(c(1e-6, 5e-5, 2e-4))
    expect_message(
        res <- JaBbA:::check_epgap(jab, epgap = 1e-4),
        "did not converge"
    )
    expect_equal(res, 2e-4)
    expect_silent(JaBbA:::check_epgap(jab, epgap = 1e-3))
    expect_equal(JaBbA:::check_epgap(jab, epgap = 1e-3), 2e-4)
})

test_that("check_epgap handles per-node epgap values that are not identical", {
    ## issue #107 symptom: `the condition has length > 1` when per-node epgap
    ## values differed in the last decimal places
    jab <- .jab_with_epgap(c(1e-6, 5e-5, 2e-4))
    expect_message(JaBbA:::check_epgap(jab, epgap = 1e-4), "did not converge")
})

test_that("check_epgap ignores NA node epgap values", {
    jab <- .jab_with_epgap(c(NA_real_, 1e-5))
    expect_silent(JaBbA:::check_epgap(jab, epgap = 1e-4))
})

test_that("JaBbA passes its epgap argument to check_epgap", {
    body_txt <- paste(deparse(body(JaBbA::JaBbA)), collapse = "\n")
    expect_false(grepl("opt$epgap", body_txt, fixed = TRUE))
    expect_true(grepl("check_epgap(jab, epgap)", body_txt, fixed = TRUE))
})
