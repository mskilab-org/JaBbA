## ncn (germline copy number, from the normal segmentation) should survive into the
## collapsed segstats and the allelic asegstats so downstream consumers see it (issue #62)
test_that("JaBbA.digest keeps ncn on collapsed segstats", {
    d = system.file("extdata", package = "JaBbA")
    kag = readRDS(file.path(d, "karyograph.rds"))
    jab = readRDS(file.path(d, "jabba.raw.rds"))

    out = JaBbA.digest(jab, kag, verbose = FALSE)
    expect_true("ncn" %in% names(values(out$segstats)))
    expect_equal(length(out$segstats$ncn), length(out$segstats))
    expect_true(all(out$segstats$ncn == 2))
    ## width-weighted over collapsed sets: germline copy is conserved
    expect_equal(sum(as.numeric(width(out$segstats)) * out$segstats$ncn),
                 sum(as.numeric(width(jab$segstats)) * jab$segstats$ncn))

    ## a non-uniform ncn is averaged (width-weighted), not taken from an arbitrary segment
    jab2 = jab
    jab2$segstats$ncn = ifelse(as.character(seqnames(jab2$segstats)) == "1", 1, 4)
    jab2$segstats$ncn[seq_along(jab2$segstats) %% 2 == 1] = 3
    out2 = JaBbA.digest(jab2, kag, verbose = FALSE)
    expect_true(all(out2$segstats$ncn >= 1 & out2$segstats$ncn <= 4))
    expect_equal(sum(as.numeric(width(out2$segstats)) * out2$segstats$ncn),
                 sum(as.numeric(width(jab2$segstats)) * jab2$segstats$ncn))
    expect_false(isTRUE(all.equal(out2$segstats$ncn, out$segstats$ncn)))
})

test_that("jabba.alleles puts ncn on allelic asegstats", {
    d = system.file("extdata", package = "JaBbA")
    kag = readRDS(file.path(d, "karyograph.rds"))
    jab = readRDS(file.path(d, "jabba.raw.rds"))
    out = JaBbA.digest(jab, kag, verbose = FALSE)
    out$purity = 0.6
    out$ploidy = 2
    hets = gUtils::dt2gr(data.table::fread(file.path(d, "hets.txt")))
    res = jabba.alleles(out, hets, verbose = FALSE, uncoupled = TRUE)

    expect_true("ncn" %in% names(values(res$asegstats)))
    expect_equal(res$asegstats$ncn, out$segstats$ncn[res$asegstats$parent])
    expect_equal(res$asegstats$ncn[res$asegstats$type == 'high'], res$segstats$ncn)
})
