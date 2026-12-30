#' @import IRanges
#' @importFrom dplyr mutate
#' @importFrom dplyr group_by
#' @importFrom BiocGenerics unstrand
#' @importFrom S4Vectors queryHits
#' @importFrom S4Vectors subjectHits
getAllFlankingGene <- function(peak.gr, features, level = "transcript", distance = 5000) {
    empty_res <- if (level == "transcript") {
        data.frame(
            peakIdx = integer(0),
            flank_txIds = character(0),
            flank_geneIds = character(0),
            flank_gene_distances = character(0),
            stringsAsFactors = FALSE
        )
    } else {
        data.frame(
            peakIdx = integer(0),
            flank_geneIds = character(0),
            flank_gene_distances = character(0),
            stringsAsFactors = FALSE
        )
    }
    if (length(peak.gr) == 0L || length(features) == 0L) {
        return(empty_res)
    }

    peak.gr2 <- peak.gr
    search_gr <- peak.gr
    start(ranges(search_gr)) <- pmax(1L, start(ranges(search_gr)) - distance)
    end(ranges(search_gr)) <- end(ranges(search_gr)) + distance
    hit <- findOverlaps(search_gr, BiocGenerics::unstrand(features))
    if (length(hit) == 0L) {
        return(empty_res)
    }

    qh <- queryHits(hit)
    sh <- subjectHits(hit)
    featureHit <- features[sh]
    names(featureHit) <- NULL

    if (level == "transcript") {
        gene_ids <- as.character(TXID2EG(featureHit$tx_id, geneIdOnly = TRUE))
        tx_ids <- as.character(featureHit$tx_name)
    } else {
        gene_ids <- as.character(mcols(featureHit)[["gene_id"]])
        tx_ids <- NULL
    }

    ## Compute pairwise overlap & signed distance strictly for each (qh, sh) pair
    ## so an unrelated peak overlapping the same feature never contaminates
    ## another peak's flanking distance to 0.
    p_start <- start(peak.gr2)[qh]
    p_end <- end(peak.gr2)[qh]
    f_start <- start(featureHit)
    f_end <- end(featureHit)
    f_strand <- as.character(strand(featureHit))

    overlaps_pair <- p_start <= f_end & p_end >= f_start
    psD <- ifelse(f_strand == "+", p_start - f_start, f_end - p_end)
    peD <- ifelse(f_strand == "+", p_end - f_start, f_end - p_start)
    dd <- ifelse(abs(psD) <= abs(peD), psD, peD)
    dd[overlaps_pair] <- 0
    dist_chr <- as.character(dd)

    grp_idx <- split(seq_along(qh), qh)
    peak_idx_out <- as.integer(names(grp_idx))
    flank_gene_out <- vapply(grp_idx, function(ii) paste(gene_ids[ii], collapse = ";"), character(1))
    flank_dist_out <- vapply(grp_idx, function(ii) paste(dist_chr[ii], collapse = ";"), character(1))

    if (level == "transcript") {
        flank_tx_out <- vapply(grp_idx, function(ii) paste(tx_ids[ii], collapse = ";"), character(1))
        res <- data.frame(
            peakIdx = peak_idx_out,
            flank_txIds = flank_tx_out,
            flank_geneIds = flank_gene_out,
            flank_gene_distances = flank_dist_out,
            stringsAsFactors = FALSE
        )
    } else {
        res <- data.frame(
            peakIdx = peak_idx_out,
            flank_geneIds = flank_gene_out,
            flank_gene_distances = flank_dist_out,
            stringsAsFactors = FALSE
        )
    }

    rownames(res) <- NULL
    return(res)
}
