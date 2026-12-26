library(testthat)
library(JaBbA)

context("ab.edge.cn")

.jab_adj <- function() {
    adj <- Matrix::Matrix(0, nrow = 4, ncol = 4, sparse = TRUE)
    adj[1, 2] <- 3
    adj[2, 1] <- 1
    adj[3, 4] <- 2
    adj[4, 3] <- 4
    adj
}

test_that("ab.edge.cn maps aberrant edge endpoints to adjacency copy numbers", {
    adj <- .jab_adj()
    ab.edges <- array(NA, dim = c(2, 3, 2),
                      dimnames = list(NULL, c("from", "to", "edge.ix"), c("+", "-")))
    ab.edges[1, , 1] <- c(1, 2, 1)
    ab.edges[2, , 1] <- c(3, 4, 2)
    ab.edges[1, , 2] <- c(2, 1, 1)
    ab.edges[2, , 2] <- c(4, 3, 2)
    expect_equal(JaBbA:::ab.edge.cn(adj, ab.edges), c(3, 2))
    expect_equal(JaBbA:::ab.edge.cn(adj, ab.edges, orient = 2), c(1, 4))
})

test_that("ab.edge.cn gives 0 for aberrant edges with NA endpoints (issue #112)", {
    ## a junction whose breakpoint did not map to a tile node in karyograph keeps
    ## its row in ab.edges with NA from/to; indexing the sparse adjacency matrix
    ## with those NA indices errors ("'NA' indices are not (yet?) supported for
    ## sparse Matrices")
    adj <- .jab_adj()
    ab.edges <- array(NA, dim = c(3, 3, 2),
                      dimnames = list(NULL, c("from", "to", "edge.ix"), c("+", "-")))
    ab.edges[1, , 1] <- c(1, 2, 1)
    ab.edges[2, , 1] <- c(NA, 2, NA)
    ab.edges[3, , 1] <- c(1, NA, NA)
    ab.edges[1, , 2] <- c(NA, 1, NA)
    expect_equal(JaBbA:::ab.edge.cn(adj, ab.edges), c(3, 0, 0))
    expect_equal(JaBbA:::ab.edge.cn(adj, ab.edges, orient = 2), c(0, 0, 0))
})

test_that("ab.edge.cn handles one-row and empty ab.edges", {
    adj <- .jab_adj()
    one <- array(NA, dim = c(1, 3, 2),
                 dimnames = list(NULL, c("from", "to", "edge.ix"), c("+", "-")))
    one[1, , 1] <- c(1, 2, 1)
    expect_equal(JaBbA:::ab.edge.cn(adj, one), 3)
    empty <- array(NA, dim = c(0, 3, 2),
                   dimnames = list(NULL, c("from", "to", "edge.ix"), c("+", "-")))
    expect_equal(JaBbA:::ab.edge.cn(adj, empty), numeric(0))
    expect_equal(JaBbA:::ab.edge.cn(adj, NULL), numeric(0))
})
