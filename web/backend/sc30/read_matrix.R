# HiMOHub study-local expression. Extract the ZIP, set the working directory
# to its top-level subdirectory, then source("read_matrix.R").
# x <- read_himohub_unit("U0001")
# s <- himohub_seurat(x)   # Requires SeuratObject 5. Expression is normalized.
# Use separate objects for large units. A unit may contain many samples.
read_himohub_unit <- function(unit = "U0001", folder = ".") {
    stopifnot(length(unit) == 1L, grepl("^U[0-9]{4}$", unit))
    read_array <- function(name, dtype) {
        f <- file.path(folder, unit, paste0(name, ".npy"))
        con <- file(f, "rb")
        on.exit(close(con))
        magic <- readBin(con, "raw", 8L)
        stopifnot(identical(magic[1:6], c(as.raw(147), charToRaw("NUMPY"))),
                  as.integer(magic[7]) == 1L)
        h <- readBin(con, "integer", 1L, size = 2L, endian = "little", signed = FALSE)
        desc <- rawToChar(readBin(con, "raw", h))
        stopifnot(grepl(paste0("'<", dtype, "'"), desc, fixed = TRUE))
        n <- (file.size(f) - 10 - h) / 4
        stopifnot(n >= 0, n <= .Machine$integer.max, n == floor(n))
        z <- readBin(con, if (dtype == "i4") "integer" else "numeric",
                     n, size = 4L, endian = "little")
        stopifnot(length(z) == n)
        z
    }
    symbols <- readLines(file.path(folder, "genes.tsv"))[-1]
    meta <- read.delim(file.path(folder, "cells.tsv"), quote = "",
                       check.names = FALSE, stringsAsFactors = FALSE)
    meta <- meta[meta$unit == unit, , drop = FALSE]
    stopifnot(nrow(meta) > 0, !anyDuplicated(meta$cell))
    rownames(meta) <- meta$cell
    src <- readLines(file.path(folder, "n_source_features.tsv"))
    src <- src[startsWith(src, paste0(unit, "\t"))]
    stopifnot(length(src) == 1L)
    count <- as.integer(strsplit(src, "\t", fixed = TRUE)[[1]][-1])
    stopifnot(length(count) == length(symbols))
    m <- Matrix::sparseMatrix(i = read_array("row", "i4"),
            p = read_array("ptr", "i4"), x = read_array("value", "f4"),
            dims = c(nrow(meta), length(symbols)),
            dimnames = list(meta$cell, symbols), index1 = FALSE)
    # Exclude unassayed columns, preserving measured zeros.
    keep <- count > 0
    list(expression = Matrix::t(m[, keep, drop = FALSE]), metadata = meta,
         features = data.frame(symbol = symbols[keep], n_source_features = count[keep]))
}

himohub_seurat <- function(x) {
    stopifnot(packageVersion("SeuratObject") >= "5.0.0")
    m <- x$expression
    # Seurat reserves '_' and '|'. Keep a reversible symbol map in feature metadata.
    keys <- make.unique(gsub("[_|]", "-", rownames(m)))
    rownames(m) <- rownames(x$features) <- keys
    assay <- SeuratObject::CreateAssay5Object(data = m)
    assay <- SeuratObject::AddMetaData(assay, x$features)
    old <- options(Seurat.object.assay.calcn = FALSE)
    on.exit(options(old), add = TRUE)
    obj <- SeuratObject::CreateSeuratObject(counts = assay,
                    meta.data = x$metadata, project = "HiMOHub")
    xy <- as.matrix(x$metadata[, c("umap_1", "umap_2")])
    colnames(xy) <- c("UMAP_1", "UMAP_2")
    obj[["umap"]] <- SeuratObject::CreateDimReducObject(
        embeddings = xy, key = "UMAP_", assay = "RNA")
    obj
}
