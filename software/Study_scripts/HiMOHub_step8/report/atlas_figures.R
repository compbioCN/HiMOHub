#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
self <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if(!is.na(self))setwd(dirname(normalizePath(self)))
source("atlas_render.R")
if(!length(args)||"--global"%in%args){
  d <- read_grid("global.tsv.gz")
  plot_global(d)
  gs <- Sys.which("gs")
  if(nzchar(gs)) for(stem in c("Atlas_global","Atlas_global_main")) {
    rc <- system2(gs,c("-q","-dSAFER","-dBATCH","-dNOPAUSE","-dTextAlphaBits=4",
                       "-dGraphicsAlphaBits=4","-sDEVICE=png16m","-r300",
                       "-o",paste0(stem,".png"),paste0(stem,".pdf")))
    if(rc!=0)stop("Failed to render the PNG")
  }
  rm(d)
  invisible(gc())
}
if(!length(args)||"--within"%in%args){
  d <- read_grid("within.tsv.gz",TRUE)
  plot_sub(d,named,"Atlas_subtypes_named")
  # Existing local paths point to the same selected version.
  for (suffix in c(".pdf","_key.tsv")) stopifnot(file.copy(
    paste0("Atlas_subtypes_named",suffix),paste0("Atlas_subtypes",suffix),overwrite=TRUE))
}
