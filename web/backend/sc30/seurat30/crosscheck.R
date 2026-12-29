# Read the user-facing RDS file and probe expression for independent AnnData comparison.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
args <- commandArgs(TRUE)
s <- readRDS(args[1])
wd <- args[2]
sel <- args[-(1:2)]
stopifnot(validObject(s), is(s, "Seurat"))
f <- s[["RNA"]][[]]
m <- LayerData(s, assay = "RNA", layer = "data")
sel <- intersect(sel, f$symbol)
stopifnot(length(sel) >= 5L)
idx <- match(sel,f$symbol)
e <- as.matrix(m[idx,,drop = FALSE])
writeLines(sel, file.path(wd, "genes.txt"))
writeBin(as.numeric(e), file.path(wd, "expr.bin"), size = 4L, endian = "little")
writeBin(as.numeric(Embeddings(s, "umap")), file.path(wd,"xy.bin"), size = 4L, endian = "little")
md <- s[[]]
fwrite(md[,c("cell","unit","lineage","subtype","local","modality")], file.path(wd,"obs.tsv"), sep="\t", quote=FALSE)
units <- s@misc$HiMOHub$unit_n_source_features
writeLines(colnames(units), file.path(wd,"units.txt"))
writeBin(as.integer(units[idx,,drop=FALSE]), file.path(wd,"features.bin"), size=4L, endian="little")
