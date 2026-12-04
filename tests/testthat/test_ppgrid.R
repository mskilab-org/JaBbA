library(JaBbA)
library(gUtils)
library(testthat)

context('ppgrid')

## small segment set from the bundled example (no hets needed for non-allelic ppgrid),
## same construction as the ppgrid test in test_JaBbA.R
cov.fn = system.file("extdata", "coverage.txt", package = 'JaBbA')
segs.fn = system.file("extdata", "segs.rds", package = 'JaBbA')
cov.gr = dt2gr(fread(cov.fn))
segs.gr = readRDS(segs.fn) %$% cov.gr[, 'ratio']
segs.gr$mean = segs.gr$ratio
segs.gr$sd = 1

pp.default = JaBbA:::ppgrid(segs.gr, verbose = FALSE)

test_that('pp.guess maps an empty purity / ploidy guess to NA', {
    expect_equal(JaBbA:::pp.guess(NULL), NA_real_)
    expect_equal(JaBbA:::pp.guess(numeric()), NA_real_)
    expect_equal(JaBbA:::pp.guess(0.6), 0.6)
    expect_equal(JaBbA:::pp.guess(c(0.5, 0.7)), c(0.5, 0.7))
    ## the jaBbA guard is an if() over is.na() of both guesses: length 0 would be an error
    purity = JaBbA:::pp.guess(0.5)
    ploidy = JaBbA:::pp.guess(NULL)
    expect_false(!is.na(purity) & !is.na(ploidy) & length(purity)==1 & length(ploidy)==1)
})

test_that('ppgrid treats a missing (NA / empty) bound as its default instead of erroring', {
    expect_true(nrow(pp.default) > 0)

    ## zero length bounds, eg from an unspecified --ploidy "" on the jba command line
    pp.empty = JaBbA:::ppgrid(segs.gr,
                              purity.min = NULL, purity.max = numeric(),
                              ploidy.min = NULL, ploidy.max = numeric(),
                              verbose = FALSE)
    expect_equal(pp.empty, pp.default)

    pp.na = JaBbA:::ppgrid(segs.gr,
                           purity.min = NA, purity.max = NA,
                           ploidy.min = NA, ploidy.max = NA,
                           verbose = FALSE)
    expect_equal(pp.na, pp.default)
})

test_that('ppgrid keeps a fixed purity fixed', {
    pp.fixed = JaBbA:::ppgrid(segs.gr, purity.min = 0.5, purity.max = 0.5, verbose = FALSE)
    expect_true(nrow(pp.fixed) > 0)
    expect_true(all(pp.fixed$purity == 0.5))
    ## and the fitted ploidy follows: beta = (ploidy + gamma) / m0 with gamma = 2 / purity - 2
    expect_equal(unique(pp.fixed$gamma), 2 / 0.5 - 2)
})
