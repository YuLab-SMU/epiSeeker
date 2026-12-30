#' Get index of features that closest to peak and calculate distance
#'
#' @title getNearestFeatureIndicesAndDistances
#' @param peaks peak in GRanges
#' @param features features in GRanges
#' @param sameStrand logical, whether find nearest gene in the same strand,
#'   both when finding the nearest feature and when detecting overlaps with it.
#'   Peaks with ambiguous strand ('*') are compatible with features on any strand
#' @param ignoreOverlap logical, whether ignore overlap of TSS with peak
#' @param ignoreUpstream logical, if True only annotate gene at the 3' of the peak.
#' @param ignoreDownstream logical, if True only annotate gene at the 5' of the peak.
#' @param overlap one of "TSS" or "all"
#' @return list
#' @import IRanges GenomicRanges
#' @importFrom BiocGenerics unstrand
#' @importFrom S4Vectors queryHits
#' @importFrom S4Vectors subjectHits
#' @author G Yu
.signed_peak_to_tss_distance <- function(peak_start, peak_end, tss_pos, feat_strand) {
    straddles <- peak_start <= tss_pos & peak_end >= tss_pos
    sgn <- ifelse(feat_strand == "+", 1, -1)
    d_start <- sgn * (peak_start - tss_pos)
    d_end <- sgn * (peak_end - tss_pos)
    dist <- ifelse(abs(d_start) <= abs(d_end), d_start, d_end)
    dist[straddles] <- 0
    dist
}

getNearestFeatureIndicesAndDistances <- function(peaks, features,
                                                 sameStrand = FALSE,
                                                 ignoreOverlap = FALSE,
                                                 ignoreUpstream = FALSE,
                                                 ignoreDownstream = FALSE,
                                                 overlap = "TSS") {
    overlap <- match.arg(overlap, c("TSS", "all"))
    if (length(peaks) == 0L || length(features) == 0L) {
        return(list(
            index = integer(0),
            distance = numeric(0),
            peak = peaks[integer(0)]
        ))
    }

    if (!ignoreOverlap && overlap == "all") {
        overlap_hit <- findOverlaps(peaks, overlapFeature(features, sameStrand))
    }

    ## only keep TSS position based on strand
    features <- resize(features, width = 1)

    ## add dummy NA feature for peaks before the first or after the last feature
    features.bak <- features
    seqlevels(features) <- c(seqlevels(features), "chrNA")
    dummy <- GRanges("chrNA", IRanges(1, 1))

    cns <- names(mcols(features))
    for (cn in cns) {
        if (grepl("id", cn)) {
            mcols(dummy)[[cn]] <- -1
        } else {
            mcols(dummy)[[cn]] <- NA
        }
    }

    features <- append(features, dummy)
    dummyID <- length(features)

    if (sameStrand) {
        ## nearest from peak start (genomically left) and peak end (genomically right)
        ps.idx <- follow(peaks, features)
        pe.idx <- precede(peaks, features)
        ## For minus-strand peaks, genomic "follow" searches rightward (larger
        ## coords), so the peak boundary facing that TSS is end(peaks), not
        ## start(peaks), and vice versa for "precede".
        is_neg_peak <- as.character(strand(peaks)) == "-"
        if (any(is_neg_peak)) {
            ps_anchor_all <- ifelse(is_neg_peak, end(peaks), start(peaks))
            pe_anchor_all <- ifelse(is_neg_peak, start(peaks), end(peaks))
        } else {
            ps_anchor_all <- start(peaks)
            pe_anchor_all <- end(peaks)
        }
    } else {
        uf <- BiocGenerics::unstrand(features)
        ps.idx <- follow(peaks, uf)
        pe.idx <- precede(peaks, uf)
        ps_anchor_all <- start(peaks)
        pe_anchor_all <- end(peaks)
    }

    na.idx <- is.na(ps.idx) & is.na(pe.idx)
    if (any(na.idx)) {
        ps.idx <- ps.idx[!na.idx]
        pe.idx <- pe.idx[!na.idx]
    }
    ps_anchor <- ps_anchor_all[!na.idx]
    pe_anchor <- pe_anchor_all[!na.idx]

    # set NA values to dummy value if only one entry is affected
    ps.idx[is.na(ps.idx)] <- dummyID
    pe.idx[is.na(pe.idx)] <- dummyID

    ## features from nearest peak start/end
    psF <- features[ps.idx]
    psD <- ifelse(strand(psF) == "+", 1, -1) * (ps_anchor - start(psF))
    psD[ps.idx == dummyID] <- Inf

    peF <- features[pe.idx]
    peD <- ifelse(strand(peF) == "+", 1, -1) * (pe_anchor - start(peF))
    peD[pe.idx == dummyID] <- Inf

    ## restore the original feature object
    features <- features.bak

    ## Vectorized selection honoring biological upstream/downstream direction:
    ## positive signed distance = peak is downstream of the feature TSS;
    ## negative signed distance = peak is upstream of the feature TSS.
    if (ignoreUpstream) {
        ps_valid <- is.finite(psD) & psD >= 0
        pe_valid <- is.finite(peD) & peD >= 0
        ps_cmp <- ifelse(ps_valid, abs(psD), Inf)
        pe_cmp <- ifelse(pe_valid, abs(peD), Inf)
        use_pe <- pe_cmp < ps_cmp | (!ps_valid & pe_valid)
        idx <- ifelse(use_pe, pe.idx, ps.idx)
        dd <- ifelse(use_pe, peD, psD)
        drop_both <- !ps_valid & !pe_valid
        idx[drop_both] <- NA_integer_
        dd[drop_both] <- NA_real_
    } else if (ignoreDownstream) {
        ps_valid <- is.finite(psD) & psD <= 0
        pe_valid <- is.finite(peD) & peD <= 0
        ps_cmp <- ifelse(ps_valid, abs(psD), Inf)
        pe_cmp <- ifelse(pe_valid, abs(peD), Inf)
        use_pe <- pe_cmp < ps_cmp | (!ps_valid & pe_valid)
        idx <- ifelse(use_pe, pe.idx, ps.idx)
        dd <- ifelse(use_pe, peD, psD)
        drop_both <- !ps_valid & !pe_valid
        idx[drop_both] <- NA_integer_
        dd[drop_both] <- NA_real_
    } else {
        use_pe <- abs(peD) < abs(psD)
        idx <- ifelse(use_pe, pe.idx, ps.idx)
        dd <- ifelse(use_pe, peD, psD)
    }

    index <- rep(NA_integer_, length(peaks))
    distanceToTSS <- rep(NA_real_, length(peaks))
    distanceToTSS[!na.idx] <- dd
    index[!na.idx] <- idx

    if (!ignoreOverlap) {
        if (overlap == "all") {
            hit <- overlap_hit
            if (length(hit) != 0L) {
                qh <- queryHits(hit)
                hit.idx <- getFirstHitIndex(qh)
                hit <- hit[hit.idx]
                peakIdx <- queryHits(hit)
                featureIdx <- subjectHits(hit)

                index[peakIdx] <- featureIdx
                distanceToTSS[peakIdx] <- .signed_peak_to_tss_distance(
                    start(peaks[peakIdx]),
                    end(peaks[peakIdx]),
                    start(features[featureIdx]),
                    as.character(strand(features[featureIdx]))
                )
            }
        } else {
            ## overlap == "TSS": find overlaps with TSS points (width 1)
            hit <- findOverlaps(peaks, overlapFeature(features, sameStrand))
            if (length(hit) != 0L) {
                qh <- queryHits(hit)
                hit.idx <- getFirstHitIndex(qh)
                hit <- hit[hit.idx]
                peakIdx <- queryHits(hit)
                featureIdx <- subjectHits(hit)

                index[peakIdx] <- featureIdx
                distanceToTSS[peakIdx] <- 0
            }
        }
    }

    j <- is.na(distanceToTSS) | is.na(index) | index == dummyID

    res <- list(
        index = index[!j],
        distance = distanceToTSS[!j],
        peak = peaks[!j]
    )

    return(res)
}

#' feature set used for overlap detection
#'
#' When `sameStrand = TRUE`, features keep their strand information so that a
#' peak with an unambiguous strand (+ or -) is only matched to features on the
#' same strand. Peaks with ambiguous strand ('*') are still compatible with
#' features on any strand, which is the expected behaviour for peaks reported by
#' unstranded peak callers.
#'
#' @param features GRanges object of features
#' @param sameStrand logical
#' @return GRanges object, stranded or unstranded depending on `sameStrand`
#' @noRd
#' @author G Yu
overlapFeature <- function(features, sameStrand) {
    if (sameStrand) {
        return(features)
    }
    return(BiocGenerics::unstrand(features))
}


isPeakFeatureOverlap <- function(peak, feature) {
    peakRange <- ranges(peak)
    featureRange <- ranges(feature)
    x <- intersect(peakRange, featureRange)
    return(length(x) != 0)
}
