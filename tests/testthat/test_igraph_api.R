library(testthat)

context('igraph API')

## JaBbA used igraph functions deprecated in igraph 2.0 (issue #104:
## graph.adjacency, clusters, graph, induced.subgraph -- plus graph.edgelist and
## get.shortest.paths, which sit on the same hot path). These tests pin the
## behaviour of the replacements JaBbA now calls, guard the sources against the
## deprecated names creeping back in, and run the two functions that actually
## called them with lifecycle deprecations promoted to errors.

toy_adj = function()
{
    A = matrix(0, 8, 8)
    A[cbind(1:7, 2:8)] = 1
    A[8, 1] = 1   ## cycle 1-8
    A[2, 5] = 1
    A
}

## lifecycle caches "once per session / per 8 hours" notices, so counting
## warnings is not reproducible. Promoting deprecations to errors is: with
## options(lifecycle_verbosity = 'error') every deprecated igraph call raises.
with_lifecycle_errors = function(code)
{
    old = options(lifecycle_verbosity = 'error')
    on.exit(options(old))
    force(code)
}

test_that("components() reproduces the clustering JaBbA relied on", {
    A = toy_adj()
    cl = igraph::components(igraph::graph_from_adjacency_matrix(A), 'weak')
    ## one connected component spanning all vertices, so membership is constant
    expect_equal(length(unique(cl$membership)), 1)
    expect_equal(cl$csize, 8)

    ## a graph with two disconnected pieces gives two components
    A2 = matrix(0, 8, 8)
    A2[cbind(1:3, 2:4)] = 1   ## 1-4
    A2[cbind(5:7, 6:8)] = 1   ## 5-8
    cl2 = igraph::components(igraph::graph_from_adjacency_matrix(A2), 'weak')
    expect_equal(cl2$no, 2)
})

test_that("graph_from_adjacency_matrix() keeps the edge weights and the edge.ix attribute", {
    A = toy_adj()
    W = A
    W[W != 0] = seq_len(sum(W != 0))
    G = igraph::graph_from_adjacency_matrix(W, weighted = 'edge.ix')
    expect_equal(igraph::vcount(G), 8)
    expect_equal(igraph::ecount(G), sum(A != 0))
    ## weighted = <name> stores the matrix entries as an edge attribute of that name
    expect_equal(sort(as.numeric(unlist(igraph::edge_attr(G, 'edge.ix')))), sort(as.numeric(W[W != 0])))
    ## sparse Matrix input behaves like a base matrix
    Gs = igraph::graph_from_adjacency_matrix(Matrix::Matrix(W, sparse = TRUE), weighted = 'edge.ix')
    expect_equal(sort(as.numeric(unlist(igraph::edge_attr(Gs, 'edge.ix')))),
                 sort(as.numeric(unlist(igraph::edge_attr(G, 'edge.ix')))))
    ## the default mode is directed, as it was for graph.adjacency()
    expect_true(igraph::is_directed(G))
})

test_that("make_graph() builds the same graph as the deprecated graph() constructor", {
    A = toy_adj()
    e = as.numeric(t(Matrix::which(A != 0, arr.ind = TRUE)))
    G = igraph::make_graph(e, n = 8, directed = TRUE)
    expect_equal(igraph::vcount(G), 8)
    expect_equal(igraph::ecount(G), sum(A != 0))
    expect_true(igraph::is_directed(G))
    ## empty edge set is tolerated (JaBbA builds single vertex graphs)
    expect_equal(igraph::vcount(igraph::make_graph(numeric(0), n = 3, directed = TRUE)), 3)
})

test_that("induced_subgraph() works on a JaBbA style graph", {
    A = toy_adj()
    e = as.numeric(t(Matrix::which(A != 0, arr.ind = TRUE)))
    G = igraph::make_graph(e, n = 8, directed = TRUE)
    igraph::V(G)$name = as.numeric(igraph::V(G))
    Gs = igraph::induced_subgraph(G, 1:4)
    expect_equal(igraph::vcount(Gs), 4)
    expect_equal(igraph::ecount(Gs), 3)
})

test_that("graph_from_edgelist() + shortest_paths() replace the deprecated pair", {
    ## the shape all.paths() and .sid() pass in: a 2-column integer matrix
    G = igraph::graph_from_edgelist(cbind(1:2, 2:3))
    expect_equal(igraph::vcount(G), 3)
    expect_equal(igraph::ecount(G), 2)
    ## unlist(c(p.fwd, p.bwd)) in all.paths() must see the same structure
    a = suppressWarnings(igraph::shortest_paths(G, 1, 3))
    expect_true(all(c('vpath', 'epath', 'predecessors') %in% names(a)))
    expect_equal(as.integer(unlist(a$vpath[[1]])), c(1L, 2L, 3L))
})

test_that("NAMESPACE imports the igraph 2.0 names and not the deprecated ones", {
    ns.file = c(file.path('..', '..', 'NAMESPACE'), file.path('..', 'NAMESPACE'))
    ns.file = ns.file[file.exists(ns.file)][1]
    skip_if(is.na(ns.file), 'NAMESPACE not available')
    ns = readLines(ns.file)
    new = c('components', 'make_graph', 'graph_from_adjacency_matrix', 'induced_subgraph')
    old = c('clusters', 'graph', 'graph.adjacency', 'induced.subgraph')
    expect_true(all(paste0('importFrom(igraph,', new, ')') %in% ns))
    expect_false(any(paste0('importFrom(igraph,', old, ')') %in% ns))
})

test_that("JaBbA sources do not call igraph functions deprecated in igraph 2.0", {
    cands = c('R', file.path('..', '..', 'R'), file.path('..', 'R'))
    rdir = cands[dir.exists(cands)][1]
    skip_if(!dir.exists(rdir), 'JaBbA R sources not available')
    ## keep only code, not comments: prose in comments mentions graph(...) and friends
    src = unlist(lapply(list.files(rdir, pattern = '[.]R$', full.names = TRUE), function(f) {
        x = sub('#.*$', '', readLines(f, warn = FALSE))
        paste0(basename(f), ':', seq_along(x), ':', x)
    }))
    deprecated = c('graph.adjacency', 'clusters', 'graph', 'induced.subgraph',
                   'graph.edgelist', 'get.shortest.paths', 'graph.adjacency.dense')
    hits = lapply(deprecated, function(f) {
        ix = grep(paste0('(?<![A-Za-z._])', gsub('[.]', '[.]', f), '\\s*\\('), src, perl = TRUE)
        src[ix]
    })
    names(hits) = deprecated
    hits = hits[lengths(hits) > 0]
    expect_equal(length(hits), 0,
                 info = paste('deprecated igraph calls:', paste(names(hits), sapply(hits, function(h) h[1]), sep = ' -> ', collapse = '; ')))
})

test_that("all.paths() runs with deprecations promoted to errors", {
    ## all.paths() called graph.edgelist() and get.shortest.paths(), both
    ## deprecated in igraph 2.0. Under lifecycle_verbosity = 'error' the old code
    ## failed with "`graph.edgelist()` was deprecated in igraph 2.0.0".
    A = matrix(0, 6, 6)
    A[cbind(1:2, 2:3)] = 1
    A[3, 1] = 1          ## cycle 1 -> 2 -> 3 -> 1
    A[4, 5] = 1
    A[5, 6] = 1          ## path 4 -> 5 -> 6

    res = with_lifecycle_errors(JaBbA:::all.paths(A, all = TRUE, verbose = FALSE))
    expect_equal(length(res$cycles), 1)
    expect_equal(sort(res$cycles[[1]]), c(1, 2, 3))
    expect_equal(length(res$paths), 1)
    expect_equal(res$paths[[1]], c(4, 5, 6))
})

test_that(".sid() runs with deprecations promoted to errors", {
    ## .sid() (called from jbaMIP) labels reverse complement pairs with
    ## graph.edgelist(); it must work on the shipped karyograph fixture.
    kag.file = system.file('extdata', 'fix.thres.kag.rds', package = 'JaBbA')
    skip_if(kag.file == '', 'karyograph fixture not available')
    kag = readRDS(kag.file)
    sid = with_lifecycle_errors(JaBbA:::.sid(kag$gr))
    expect_equal(length(sid), length(kag$gr))
    expect_true(all(sid != 0))
    ## deterministic
    expect_equal(with_lifecycle_errors(JaBbA:::.sid(kag$gr)), sid)
})
