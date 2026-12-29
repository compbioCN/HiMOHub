# A contiguous subset of source matrices is kept together in one native Seurat object.
suppressPackageStartupMessages({
    library(Matrix)
    library(SeuratObject)
    library(data.table)
})
setDTthreads(1L)
source("../read_matrix.R")
dyn.load("reader.so")
options(warn = 1L)
logit <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
convert <- function(dir) {
    logit("start", dir)
    info <- readLines(file.path(dir, "meta.txt"))
    blocks <- fread(file.path(dir, "blocks.tsv"), data.table = FALSE, sep = "\t")
    meta <- fread(file.path(dir, "cells.tsv"), data.table = FALSE, quote = "",
                  sep = "\t", na.strings = "NA", check.names = FALSE)
    n <- blocks$n
    nz <- blocks$nz
    nr <- sum(n)
    total <- sum(nz)
    stopifnot(nrow(meta) == nr, !anyDuplicated(meta$cell), total < 1e9,
              is.integer(n), is.integer(nz),
              identical(rep(blocks$unit, n), meta$unit))
    rownames(meta) <- meta$cell
    meta$umap_landmark <- as.logical(meta$umap_landmark)
    syms <- readLines("../../../cellular_landscape/perstudy/genes.txt")
    con <- file(file.path(dir, "features.bin"), "rb")
    measured <- matrix(readBin(con, "integer", length(syms) * nrow(blocks),
                     size = 2L, signed = FALSE, endian = "little"),
                     nrow = length(syms), dimnames = list(syms, blocks$unit))
    close(con)
    stopifnot(is.matrix(measured))
    ns <- if (nrow(blocks) == 1L) measured[,1] else apply(measured, 1L, max)
    keep <- ns > 0
    # Retain all assayed symbols. Unit-specific measurement masks are stored in misc.
    genes <- as.integer(ifelse(keep, cumsum(keep) - 1L, -1L))
    syms <- syms[keep]
    measured <- measured[keep,,drop = FALSE]
    feats <- data.frame(symbol = syms, max_source_features = as.integer(ns[keep]),
                        measured_profiles = as.integer((measured > 0L) %*% n))
    slots <- list(integer(nr + 1L), integer(total), numeric(total))
    .Call("pack_rds", blocks$folder, n, nz, genes, slots, FALSE)
    m <- new("dgCMatrix", p = slots[[1]], i = slots[[2]], x = slots[[3]],
             Dim = c(length(syms), nr), Dimnames = list(syms, meta$cell))
    rm(slots)
    logit("generated", nr, total)
    s <- himohub_seurat(list(expression = m, metadata = meta, features = feats))
    rownames(measured) <- rownames(s)
    s@misc$HiMOHub <- list(project = info[1], part = info[2], unit_n_source_features = measured,
                   scale = "Sum by symbol of log1p(10000 * source feature / source total)",
                   measurement = "Rows are Seurat feature keys. Columns are unit codes. A zero in unit_n_source_features indicates a missing measurement for the whole unit.",
                   identity = "Study-local clusters and UMAP. Lineage and subtype are harmonized labels. Donor and sample identifiers only link profiles in this project.")
    Idents(s) <- "local"
    rm(m)
    invisible(gc())
    f <- file.path(dir, "part.rds")
    logit("saving")
    .Call("rds_write", s, f)
    logit("written", file.size(f))
    rm(s)
    invisible(gc())
    s <- readRDS(f)
    stopifnot(is(s, "Seurat"), validObject(s), ncol(s) == nr,
              identical(Cells(s), meta$cell), identical(Layers(s[["RNA"]]), "data"),
              identical(s@misc$HiMOHub$unit_n_source_features, measured),
              identical(rownames(s), rownames(measured)), identical(s[["RNA"]][[]]$symbol, syms),
              identical(unname(Embeddings(s, "umap")), unname(as.matrix(meta[, c("umap_1", "umap_2")]))),
              all(vapply(names(meta), function(k) identical(s[[]][[k]], meta[[k]]), logical(1L))))
    x <- LayerData(s[["RNA"]], layer = "data", fast = TRUE)
    stopifnot(is(x, "dgCMatrix"), validObject(x), length(x@x) == total)
    .Call("pack_rds", blocks$folder, n, nz, genes, list(x@p, x@i, x@x), TRUE)
    logit("verified", file.size(f), file.size(f) / total)
}
for (dir in commandArgs(TRUE)) convert(dir)
