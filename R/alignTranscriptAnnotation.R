##' Align the reported feature with the feature that supplied the annotation
##'
##' `annotationFeatureId` holds the id (transcript or gene, depending on
##' `idColumn`) of the region that produced the exon/intron/UTR annotation, see
##' `getGenomicAnnotation.internal()`. The index and the distance of those
##' entries are moved to that feature and the distance to its TSS is
##' recalculated, so that annotation and the reported feature columns describe
##' the same feature (issue #252).
##'
##' @param peak.gr GRanges of the annotated peaks
##' @param features GRanges of the features reported by annotateSeq()
##' @param index integer vector of nearest feature indices
##' @param distance numeric vector of distances to the nearest TSS
##' @param annotationFeatureId character vector of feature ids, `NA` where the
##'   annotation does not come from an exon/intron/UTR hit
##' @param idColumn character, name of the mcols column of `features` holding
##'   the feature ids (`"tx_id"` or `"gene_id"`)
##' @return list with the aligned `index` and `distance`
##' @noRd
##' @author G Yu
.align_annotation_feature <- function(peak.gr, features, index, distance,
                                      annotationFeatureId, idColumn) {
    if (is.null(annotationFeatureId) ||
        !idColumn %in% colnames(mcols(features))) {
        return(list(index = index, distance = distance))
    }

    feat_ids <- as.character(mcols(features)[[idColumn]])
    feat_chr <- as.character(seqnames(features))
    req_ids <- as.character(annotationFeatureId)
    req_chr <- as.character(seqnames(peak.gr))

    ## Match by (id, chromosome) first so multi-locus genes map to the locus on
    ## the peak's own chromosome rather than the first arbitrary entry.
    featureIdx <- match(
        paste(req_ids, req_chr, sep = "\r"),
        paste(feat_ids, feat_chr, sep = "\r")
    )
    fallback_idx <- which(is.na(featureIdx) & !is.na(req_ids))
    if (length(fallback_idx) > 0L) {
        featureIdx[fallback_idx] <- match(req_ids[fallback_idx], feat_ids)
    }

    align_idx <- which(!is.na(featureIdx))
    if (length(align_idx) == 0L) {
        return(list(index = index, distance = distance))
    }

    index[align_idx] <- featureIdx[align_idx]

    selected <- features[featureIdx[align_idx]]
    selected_tss <- resize(selected, width = 1)
    selected_peaks <- peak.gr[align_idx]
    distance[align_idx] <- .signed_peak_to_tss_distance(
        start(selected_peaks),
        end(selected_peaks),
        start(selected_tss),
        as.character(strand(selected))
    )

    list(index = index, distance = distance)
}

##' Align the reported transcript with the annotated transcript
##'
##' Transcript level wrapper of [`.align_annotation_feature()`] (`idColumn =
##' "tx_id"`).
##'
##' @inheritParams .align_annotation_feature
##' @return list with the aligned `index` and `distance`
##' @noRd
##' @author G Yu
.align_transcript_annotation <- function(peak.gr, features, index, distance,
                                          annotationFeatureId) {
    .align_annotation_feature(peak.gr, features, index, distance,
                              annotationFeatureId, idColumn = "tx_id")
}
