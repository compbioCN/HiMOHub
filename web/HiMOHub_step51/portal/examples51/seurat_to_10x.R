#!/usr/bin/env Rscript
# Run locally on your own trusted Seurat object, never on an untrusted RDS.
# Rscript seurat_to_10x.R input.rds output.zip
# Requires SeuratObject (v4 or v5), Matrix and zip. Use human gene symbols.
# Only RNA counts, feature names and sequential cell aliases are exported.
# Aliases follow the columns of the joined RNA counts matrix. No key is written.
# Optional --keep-cell-ids preserves already de-identified barcodes.
main <- function(args) {
  keep <- length(args) == 3L && identical(args[3], "--keep-cell-ids")
  if (!(length(args) == 2L || keep)) {
    stop("Usage: Rscript seurat_to_10x.R input.rds output.zip [--keep-cell-ids]")
  }
  if (!grepl("[.]zip$", args[2], ignore.case = TRUE) || file.exists(args[2])) {
    stop("Choose a new .zip output path.")
  }
  for (pkg in c("SeuratObject", "Matrix", "zip")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install the R package ", pkg, " first.")
  }
  obj <- readRDS(args[1])
  if (!inherits(obj, "Seurat") || !"RNA" %in% names(obj@assays)) {
    stop("Select a Seurat object containing an RNA assay.")
  }
  assay <- obj[["RNA"]]
  if (inherits(assay, "Assay5")) {
    layers <- SeuratObject::Layers(assay, search = "^counts($|[.])")
    if (!length(layers)) stop("Supply original RNA counts.")
    if (length(layers) > 1L) {
      assay <- SeuratObject::JoinLayers(assay, layers = "counts", new = "counts")
      layers <- "counts"
    }
    counts <- SeuratObject::LayerData(assay, layer = layers[[1]])
  } else if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    counts <- SeuratObject::LayerData(assay, layer = "counts")
  } else {
    counts <- SeuratObject::GetAssayData(assay, slot = "counts")
  }
  if (length(dim(counts)) != 2L || any(dim(counts) == 0) ||
      nrow(counts) > 80000L || ncol(counts) > 20000L) {
    stop("Select 1–80,000 RNA features and 1–20,000 cells.")
  }
  x <- Matrix::drop0(methods::as(counts, "dgCMatrix"))
  if (!length(x@x) || length(x@x) > 30000000L ||
      any(!is.finite(x@x)) || any(x@x < 0 | x@x != floor(x@x)) || any(x@x > 2^24)) {
    stop("Supply positive integer RNA counts with at most 30 million stored entries.")
  }
  genes <- rownames(x)
  ids <- if (keep) colnames(x) else sprintf("Cell%05d", seq_len(ncol(x)))
  if (is.null(genes) || is.null(ids) || anyDuplicated(ids) ||
      anyNA(c(genes, ids)) || any(!nzchar(trimws(c(genes, ids)))) ||
      any(nchar(c(genes, ids), type = "bytes") > 256L) ||
      any(grepl("[[:cntrl:]]", c(genes, ids)))) {
    stop("Check unique cell names and printable human gene symbols.")
  }
  staging <- tempfile("himohub_")
  dir.create(staging, mode = "0700")
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  files <- file.path(staging, c("features.tsv", "barcodes.tsv", "matrix.mtx"))
  writeLines(paste(genes, genes, "Gene Expression", sep = "\t"), files[1], useBytes = TRUE)
  writeLines(ids, files[2], useBytes = TRUE)
  Matrix::writeMM(x, files[3])
  if (file.size(files[3]) > 512 * 1024^2) stop("Subset cells to keep the matrix below 512 MiB.")
  zip::zipr(args[2], files = files, compression_level = 6)
  message(ncol(x), " cells and ", nrow(x), " features exported.")
  if (file.size(args[2]) > 128 * 1024^2) {
    warning("The ZIP exceeds 128 MiB. Subset cells and convert again before upload.")
  }
  if (keep) message("Check that the retained cell IDs contain no identifying information.")
}
main(commandArgs(trailingOnly = TRUE))
