test_that("signed TSS distance, minus-strand sameStrand=TRUE, and ignoreUpstream/ignoreDownstream are biologically exact", {
    ## Feature on '-' strand: gene body [5000, 6000], TSS = 6000
    feat_neg <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(5000L, 6000L), strand = "-",
        gene_id = "G_NEG", tx_id = 1L
    )
    ## Peak [6200, 6300] on '-' is 200 bp upstream of TSS=6000 -> -200
    ## Peak [4700, 4800] on '-' is 1200 bp downstream of TSS=6000 -> +1200
    ## Peak [5950, 6050] on '-' straddles TSS=6000 -> 0
    pk_neg <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(c(6200L, 4700L, 5950L), c(6300L, 4800L, 6050L)),
        strand = "-"
    )
    nd_neg <- epiSeeker:::getNearestFeatureIndicesAndDistances(pk_neg, feat_neg, sameStrand = TRUE)
    expect_equal(nd_neg$distance, c(-200, 1200, 0))

    ## overlap = "all" must still report 0 for TSS-straddling peaks
    nd_all <- epiSeeker:::getNearestFeatureIndicesAndDistances(pk_neg, feat_neg, sameStrand = TRUE, overlap = "all")
    expect_equal(nd_all$distance, c(-200, 1200, 0))

    ## Biological ignoreUpstream / ignoreDownstream filtering
    nd_no_up <- epiSeeker:::getNearestFeatureIndicesAndDistances(
        pk_neg, feat_neg, sameStrand = TRUE, ignoreUpstream = TRUE, ignoreOverlap = TRUE
    )
    expect_true(all(nd_no_up$distance >= 0))

    nd_no_dn <- epiSeeker:::getNearestFeatureIndicesAndDistances(
        pk_neg, feat_neg, sameStrand = TRUE, ignoreDownstream = TRUE, ignoreOverlap = TRUE
    )
    expect_true(all(nd_no_dn$distance <= 0))
})

test_that("getAllFlankingGene avoids cross-peak zero-distance contamination and clamps start at 1", {
    feat <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(1000L, 2000L), strand = "+",
        gene_id = "ENSG_PLUS", tx_id = 1L, tx_name = "ENST0001"
    )
    ## Peak 1 [500, 600] is 400 bp upstream (-400); Peak 2 [1200, 1300] overlaps (0)
    pk <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(c(500L, 1200L), c(600L, 1300L))
    )
    flank_gene <- epiSeeker:::getAllFlankingGene(pk, feat, level = "gene", distance = 2000L)
    expect_equal(flank_gene$peakIdx, c(1L, 2L))
    expect_equal(flank_gene$flank_gene_distances, c("-400", "0"))

    ## Empty / non-matching peak set returns 0-row data.frame cleanly
    pk_far <- GenomicRanges::GRanges("chr1", IRanges::IRanges(50000L, 50100L))
    flank_empty <- epiSeeker:::getAllFlankingGene(pk_far, feat, level = "gene", distance = 2000L)
    expect_equal(nrow(flank_empty), 0L)

    ## Peak near chromosome start does not produce negative IRanges start
    pk_start <- GenomicRanges::GRanges("chr1", IRanges::IRanges(5L, 50L))
    expect_no_error(epiSeeker:::getAllFlankingGene(pk_start, feat, level = "gene", distance = 5000L))
})

test_that(".finalize_genic_anno handles all-intergenic peaksets properly", {
    anno <- epiSeeker:::.init_anno(3L)
    res <- epiSeeker:::.finalize_genic_anno(anno)
    expect_equal(res$detailGenomicAnnotation$Intergenic, c(TRUE, TRUE, TRUE))
    expect_equal(res$detailGenomicAnnotation$genic, c(FALSE, FALSE, FALSE))
})

test_that("makeBmDataFromData aligns uneven 1-value and 2-value CpG sites accurately", {
    s1 <- data.frame(chr = c("chr1", "chr1", "chr2"), pos = c(10L, 30L, 5L), meth = c(0.1, 0.9, 0.4))
    s2 <- data.frame(chr = c("chr1", "chr1"), pos = c(20L, 30L), meth = c(0.5, 0.8))
    bm1 <- makeBmDataFromData(list(s1, s2), sampleNames = c("S1", "S2"))
    expect_equal(nrow(bm1), 4L)
    v1 <- SummarizedExperiment::assay(bm1, "meth")
    expect_equal(as.numeric(v1[1, ]), c(0.1, 0.0))
    expect_equal(as.numeric(v1[2, ]), c(0.0, 0.5))
    expect_equal(as.numeric(v1[3, ]), c(0.9, 0.8))
    expect_equal(as.numeric(v1[4, ]), c(0.4, 0.0))

    c1 <- data.frame(chr = c("chr1", "chr1"), pos = c(100L, 200L), cov = c(10, 20), meth = c(2, 18))
    c2 <- data.frame(chr = c("chr1", "chr2"), pos = c(200L, 50L), cov = c(30, 15), meth = c(15, 5))
    bm2 <- makeBmDataFromData(list(c1, c2), sampleNames = c("A", "B"))
    expect_equal(nrow(bm2), 3L)
    cov_mat <- SummarizedExperiment::assay(bm2, "cov")
    expect_equal(as.numeric(cov_mat[2, ]), c(20, 30))
})

test_that("plotPeakHeatmap_sub.internal handles all-zero rows and 1-row matrices without NaN or errors", {
    data("tagMatrix", package = "epiSeeker")
    tm_zero <- rbind(matrix(0, nrow = 4, ncol = ncol(tagMatrix)), tagMatrix[1:10, ])
    attr(tm_zero, "type") <- attr(tagMatrix, "type")
    attr(tm_zero, "by") <- attr(tagMatrix, "by")
    attr(tm_zero, "label") <- attr(tagMatrix, "label")
    attr(tm_zero, "label_position") <- attr(tagMatrix, "label_position")

    p_zero <- epiSeeker:::plotPeakHeatmap_sub.internal(tm_zero)
    expect_equal(sum(is.na(p_zero$data$values)), 0L)

    tm_one <- tagMatrix[1, , drop = FALSE]
    attr(tm_one, "type") <- attr(tagMatrix, "type")
    attr(tm_one, "by") <- attr(tagMatrix, "by")
    attr(tm_one, "label") <- attr(tagMatrix, "label")
    attr(tm_one, "label_position") <- attr(tagMatrix, "label_position")

    expect_no_error(p_one <- epiSeeker:::plotPeakHeatmap_sub.internal(tm_one))
    expect_equal(sum(is.na(p_one$data$values)), 0L)
})

test_that("annoPie restores par() and layout() state cleanly", {
    df <- data.frame(
        Feature = c("Promoter", "Exon", "Intron", "Distal Intergenic"),
        Frequency = c(30, 15, 25, 30)
    )
    f <- tempfile(fileext = ".pdf")
    grDevices::pdf(f)
    on.exit({
        if (grDevices::dev.cur() > 1L) grDevices::dev.off()
        unlink(f)
    }, add = TRUE)

    before_mai <- graphics::par("mai")
    epiSeeker:::annoPie(df, ndigit = 1, cex = 0.8, col = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a"),
                        legend.position = "rightside", radius = 0.8)
    expect_equal(graphics::par("mai"), before_mai)
    graphics::plot(1:5, 1:5)
    expect_equal(graphics::par("mfg"), c(1L, 1L, 1L, 1L))
})

test_that(".align_annotation_feature matches multi-locus features on the peak chromosome", {
    feats <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr2"),
        ranges = IRanges::IRanges(c(1000L, 5000L), c(2000L, 6000L)),
        strand = c("+", "-"),
        gene_id = c("ENSG_PAR", "ENSG_PAR")
    )
    pk <- GenomicRanges::GRanges("chr2", IRanges::IRanges(5950L, 6050L))
    res <- epiSeeker:::.align_annotation_feature(
        pk, feats, index = 1L, distance = -4000,
        annotationFeatureId = "ENSG_PAR", idColumn = "gene_id"
    )
    expect_equal(res$index, 2L)
    expect_equal(res$distance, 0)
})
