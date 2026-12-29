# Check an R environment without modifying it unless --install is requested.
cran <- list(
  atlas = c("Matrix", "data.table", "RcppHNSW", "igraph", "uwot"),
  mapping = c("Matrix", "SeuratObject", "zip"),
  models = c("Matrix", "data.table", "matrixStats", "DBI", "RSQLite", "digest",
             "FNN", "Rcpp", "readxl"),
  plots = c("data.table", "ggplot2", "ggrepel", "patchwork", "scales", "ragg"),
  tracks = c("data.table", "Rcpp")
)
bioc <- list(
  models = c("edgeR", "limma"),
  tracks = c("Biostrings", "EnsDb.Hsapiens.v86", "rtracklayer")
)

args <- commandArgs(trailingOnly = TRUE)
groups <- setdiff(args, "--install")
if (!length(groups) || any(!groups %in% c(names(cran), "all"))) {
  stop("Usage: Rscript requirements/r-packages.R atlas|mapping|models|plots|tracks|all [--install]",
       call. = FALSE)
}
if ("all" %in% groups) groups <- names(cran)
select_packages <- function(repo) unique(unlist(repo[intersect(names(repo), groups)], use.names = FALSE))
from_cran <- select_packages(cran)
from_bioc <- select_packages(bioc)

if ("--install" %in% args) {
  if (length(from_bioc)) from_cran <- c(from_cran, "BiocManager")
  missing <- setdiff(from_cran, rownames(installed.packages()))
  if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
  missing <- setdiff(from_bioc, rownames(installed.packages()))
  if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
}

packages <- unique(c(from_cran, from_bioc))
ok <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
cat(R.version.string, "\n")
for (name in packages[ok]) cat(name, as.character(packageVersion(name)), "\n")
if (any(!ok)) {
  stop("Could not load ", paste(packages[!ok], collapse = ", "), call. = FALSE)
}
