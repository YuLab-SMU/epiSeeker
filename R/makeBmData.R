#' makeBmDataFromData method for `CompressedGRangesList` objects
#'
#' @name makeBmDataFromData
#' @docType methods
#' @rdname makeBmDataFromData-methods
#' @aliases makeBmDataFromData,CompressedGRangesList-method
#' @param data lists object
#' @param sampleNames the name of each samples
#' @importFrom methods setMethod
#' @importFrom GenomicRanges seqnames
#' @importFrom GenomicRanges start
#' @exportMethod makeBmDataFromData
setMethod(
    "makeBmDataFromData", signature(data = "CompressedGRangesList"),
    function(data,
             sampleNames = NULL) {
        data_list <- lapply(data, function(x) {
            chr <- as.character(seqnames(x))
            pos <- start(x)
            valueNames <- names(mcols(x))

            df <- data.frame(chr = chr, pos = pos)

            mcol <- as.data.frame(mcols(x))
            df <- data.frame(df, mcol)

            colnames(df) <- c("chr", "pos", valueNames)

            return(df)
        })

        makeBmDataFromData.internal(data = data_list, sampleNames = sampleNames)
    }
)


#' makeBmDataFromData method for `GRanges` objects
#'
#' @name makeBmDataFromData
#' @docType methods
#' @rdname makeBmDataFromData-methods
#' @aliases makeBmDataFromData,GRanges-method
#' @param data lists object
#' @param sampleNames the name of each samples
#' @importFrom methods setMethod
#' @importFrom GenomicRanges seqnames
#' @importFrom GenomicRanges start
#' @exportMethod makeBmDataFromData
setMethod(
    "makeBmDataFromData", signature(data = "GRanges"),
    function(data,
             sampleNames = NULL) {
        chr <- as.character(seqnames(data))
        pos <- start(data)
        valueNames <- names(mcols(data))

        df <- data.frame(chr = chr, pos = pos)

        mcol <- as.data.frame(mcols(data))
        df <- data.frame(df, mcol)

        colnames(df) <- c("chr", "pos", valueNames)

        data_list <- list(df)

        makeBmDataFromData.internal(data = data_list, sampleNames = sampleNames)
    }
)

#' makeBmDataFromData method for `list` objects
#'
#' @name makeBmDataFromData
#' @docType methods
#' @rdname makeBmDataFromData-methods
#' @aliases makeBmDataFromData,list-method
#' @param data lists object
#' @param sampleNames the name of each samples
#' @details The objects in `data` must have specific forms. Colunms should be
#'    features, which should be organized in the order of "chr", "pos", "value1",
#'    "value2(optional)". chr stands for chromosome. pos stands for position on
#'    chromosome, also known as coordinates. value1/2 stands for the value on each base.
#'    The colnames can be any character but must be in the order. Rows stands for each
#'    observation.
#' @importFrom methods setMethod
#' @exportMethod makeBmDataFromData
setMethod(
    "makeBmDataFromData", signature(data = "list"),
    function(data,
             sampleNames = NULL) {
        if (any(unlist(lapply(data, function(x) is.null(colnames(x)))))) {
            stop("pls input colnames to each objects...")
        }

        makeBmDataFromData.internal(data = data, sampleNames = sampleNames)
    }
)


#' makeBmDataFromData method for \code{data.frame} objects
#'
#' @name makeBmDataFromData
#' @docType methods
#' @rdname makeBmDataFromData-methods
#' @aliases makeBmDataFromData,data.frame-method
#' @param data lists object
#' @param sampleNames the name of each samples
#' @details The objects in \code{data} must have specific forms. Colunms should be
#'    features, which should be organized in the order of "chr", "pos", "value1",
#'    "value2(optional)". chr stands for chromosome. pos stands for position on
#'    chromosome, also known as coordinates. value1/2 stands for the value on each base.
#'    The colnames can be any character but must be in the order. Rows stands for each
#'    observation.
#' @importFrom methods setMethod
#' @exportMethod makeBmDataFromData
setMethod(
    "makeBmDataFromData", signature(data = "data.frame"),
    function(data,
             sampleNames = NULL) {
        if (is.null(colnames(data))) {
            n0 <- ncol(data) - 2
            colnames(data) <- paste0("value", seq_len(n0))
        }

        data_list <- list(data)

        makeBmDataFromData.internal(
            data = data_list,
            sampleNames = sampleNames
        )
    }
)


#' make dmData object from data
#'
#' @title makeBmDataFromData.internal
#' @rdname makeBmDataFromData
#' @param data lists object
#' @param sampleNames the name of each samples
#' @details This internal function was inspired by DSS::makeBSseqData.
#'
#'    The objects in \code{data} must have specific forms. Colunms should be
#'    features, which should be organized in the order of "chr", "pos", "value1",
#'    "value2(optional)". chr stands for chromosome. pos stands for position on
#'    chromosome, also known as coordinates. value1/2 stands for the value on each base.
#'    The colnames can be any character but must be in the order. Rows stands for each
#'    observation.
#' @return dmData object
makeBmDataFromData.internal <- function(data,
                                        sampleNames = NULL) {
    n0 <- length(colnames(data[[1]])) - 2

    ## check the sampleNames
    sampleNames <- .check_and_make_sampleNames(data = data, sampleNames = sampleNames)

    ## check variables names in data
    if (!.check_variables_names(data)) {
        stop("pls input the same column names in each object in data...")
    }


    if (n0 == 1) {
        bmData <- make_bmData_from_value1(data = data, sampleNames = sampleNames)
    } else {
        bmData <- make_bmData_from_value1_and_value2(data = data, sampleNames = sampleNames)
    }

    return(bmData)
}


.build_bm_key_union_matrices <- function(data, sampleNames, value_cols) {
    n_samp <- length(data)
    chrs_list <- lapply(data, function(df) as.character(df[[1]]))
    pos_list <- lapply(data, function(df) as.integer(df[[2]]))
    keys_list <- Map(function(ch, po) paste(ch, po, sep = "\r"), chrs_list, pos_list)

    all_keys <- unique(unlist(keys_list, use.names = FALSE))
    if (length(all_keys) == 0L) {
        empty_mat <- matrix(0, nrow = 0L, ncol = n_samp, dimnames = list(NULL, sampleNames))
        mats <- lapply(value_cols, function(col_idx) empty_mat)
        return(list(chr = character(0), pos = integer(0), mats = mats))
    }

    first_idx <- match(all_keys, unlist(keys_list, use.names = FALSE))
    all_chr <- unlist(chrs_list, use.names = FALSE)[first_idx]
    all_pos <- unlist(pos_list, use.names = FALSE)[first_idx]
    ord <- order(all_chr, all_pos)
    all_chr <- all_chr[ord]
    all_pos <- all_pos[ord]
    all_keys <- all_keys[ord]
    n_sites <- length(all_keys)

    mats <- lapply(value_cols, function(col_idx) {
        mat <- matrix(0, nrow = n_sites, ncol = n_samp)
        colnames(mat) <- sampleNames
        for (i in seq_len(n_samp)) {
            row_map <- match(keys_list[[i]], all_keys)
            vals <- as.numeric(data[[i]][[col_idx]])
            vals[is.na(vals)] <- 0
            mat[row_map, i] <- vals
        }
        mat
    })

    list(chr = all_chr, pos = all_pos, mats = mats)
}

#' @importFrom dplyr arrange
make_bmData_from_value1 <- function(data, sampleNames) {
    valueNames <- colnames(data[[1]])[3]
    built <- .build_bm_key_union_matrices(data, sampleNames, value_cols = 3L)

    bmData(
        chr = built$chr,
        pos = built$pos,
        value1 = built$mats[[1]],
        sampleNames = sampleNames,
        valueNames = valueNames
    )
}

#' @importFrom dplyr arrange
make_bmData_from_value1_and_value2 <- function(data, sampleNames) {
    value1_name <- colnames(data[[1]])[3]
    value2_name <- colnames(data[[1]])[4]
    built <- .build_bm_key_union_matrices(data, sampleNames, value_cols = c(3L, 4L))

    bmData(
        chr = built$chr,
        pos = built$pos,
        value1 = built$mats[[1]],
        value2 = built$mats[[2]],
        sampleNames = sampleNames,
        valueNames = c(value1_name, value2_name)
    )
}


#' make bmData from files
#'
#' This function makes bmData object from files. Users can input
#' the name of a file or a file folder.
#'
#' @name makeBmDataFromFiles
#' @param name the name of files or file folder
#' @param sampleNames the name for each file
#' @param variablesNames the names of the first two columns will be assigned c("chr","pos"),
#'     the names of the following columns will be assigned by variablesNames
#' @importFrom utils file_test
#' @details bed files and txt files are supported. Bed files can
#'    only contain no more than two metadata, as it stands for value1/2. Txt files
#'    should organize the columns as chr, pos, value1, value2(optional).
#' @return bmData
#' @examples
#' demo_bisseq_file <- system.file("extdata", "demo_bisseq.txt", package = "epiSeeker")
#' data <- makeBmDataFromFiles(demo_bisseq_file,
#'     sampleNames = "acinar_methyl",
#'     variablesNames = c("Cov", "Methylation")
#' )
#' @export
makeBmDataFromFiles <- function(name,
                                sampleNames = NULL,
                                variablesNames = NULL) {
    ## check the name of file
    if (!is.character(name)) stop("pls input character as file name...")

    if (file_test("-d", name)) {
        ## deal with file folder
        data <- makeBmDataFromFiles.folder(name = name, variablesNames = variablesNames)
    } else {
        ## deal with file
        data <- makeBmDataFromFiles.file(name = name, variablesNames = variablesNames)
    }

    result <- makeBmDataFromData(
        data = data,
        sampleNames = sampleNames
    )
}


#' @importFrom GenomicRanges mcols
#' @importFrom GenomicRanges GRangesList
makeBmDataFromFiles.folder <- function(name, variablesNames) {
    ## check the file type
    file_type <- gsub(".*\\.", "", list.files(name))

    file_type <- file_type[!duplicated(file_type)]

    if (length(file_type) != 1) {
        stop("pls input files with the same type in the folder...")
    }

    if (is.null(variablesNames)) {
        cat(
            ">> no variable name is assigned,default names will be assigned",
            format(Sys.time(), "%Y-%m-%d %X"), "\n"
        )
    }

    bed_flag <- all(unlist(lapply(list.files(name), isBedFile)))

    if (bed_flag) {
        data <- lapply(list.files(name), function(x) {
            cat(">> reading", x, format(Sys.time(), "%Y-%m-%d %X"), "\n")

            tmp <- readPeakFile(file.path(name, x))

            if (is.null(variablesNames)) {
                n0 <- length(names(mcols(tmp)))
                variablesNames <- paste0("value", seq_len(n0))
            }

            names(mcols(tmp)) <- variablesNames

            return(tmp)
        })

        data_list <- GRangesList(data)

        return(data_list)
    }

    data_list <- lapply(list.files(name), function(x) {
        cat(">> reading", x, format(Sys.time(), "%Y-%m-%d %X"), "\n")

        rlang::check_installed("data.table", reason = "For reading data.")

        if (requireNamespace("data.table", quietly = TRUE)) {
            tmp <- data.table::fread(file.path(name, x))
        }


        if (is.null(variablesNames)) {
            n0 <- ncol(tmp) - 2
            variablesNames <- paste0("value", seq_len(n0))
        }

        colnames(tmp) <- c("chr", "pos", variablesNames)
        return(tmp)
    })

    return(data_list)
}


#' @importFrom GenomicRanges mcols
makeBmDataFromFiles.file <- function(name, variablesNames) {
    if (is.null(variablesNames)) {
        cat(
            ">> no variable name is assigned,default names will be assigned",
            format(Sys.time(), "%Y-%m-%d %X"), "\n"
        )
    }

    if (isBedFile(name)) {
        cat(">> reading", name, format(Sys.time(), "%Y-%m-%d %X"), "\n")

        data <- readPeakFile(name)

        if (is.null(variablesNames)) {
            n0 <- length(names(mcols(data)))
            variablesNames <- paste0("value", seq_len(n0))
        }

        names(mcols(data)) <- variablesNames

        return(data)
    }

    cat(">> reading", name, format(Sys.time(), "%Y-%m-%d %X"), "\n")

    rlang::check_installed("data.table", reason = "For reading data.")

    if (requireNamespace("data.table", quietly = TRUE)) {
        data <- data.table::fread(name)
    }

    if (is.null(variablesNames)) {
        n0 <- ncol(data) - 2
        variablesNames <- paste0("value", seq_len(n0))
    }

    colnames(data) <- c("chr", "pos", variablesNames)
    return(data)
}
