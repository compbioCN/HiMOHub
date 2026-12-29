#!/usr/bin/env Rscript
# Compare all figure inputs and outputs to the independent, full archive counts.
suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
self <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
if(!is.na(self)) setwd(dirname(normalizePath(self)))
b <- fread("../clusters/cluster_summary.tsv")[,lineage:=sub("[.][0-9]+$","",cluster)][lineage!="Other"]
g <- fread("global.tsv.gz")
w <- fread("within.tsv.gz")
p <- fread("Atlas_global_panels.tsv")
l <- fread("Atlas_global_lineages.tsv")
cs <- fread("../release/clusters.tsv")
named <- b[cluster %chin% cs[kind=="named_cluster" & confidence %chin% c("moderate","high"),cluster]]
a <- named[,.(n=sum(n),cell=sum(cell),nucleus=sum(nucleus),case=sum(case),control=sum(control)),by=lineage]
stopifnot(nrow(a)==33L,nrow(named)==258L,sum(a$n)==23031807)
bad <- "unassigned|unresolved|unknown|undetermined|unclassified"
stopifnot(setequal(a$lineage,fread("../names/major.tsv")$lineage),
          setequal(g$lineage,a$lineage),!anyDuplicated(l$lineage),
          setequal(l$lineage,a$lineage),identical(p$panel,LETTERS[1:5]),
          !any(grepl(bad,l$label,ignore.case=TRUE)),
          all(l$profiles==a$n[match(l$lineage,a$lineage)]))
total <- function(x) colSums(x[,.(n,cell,nucleus,case,control)])
check_grid <- function(d, key, ref){
  out <- d[,.(n=sum(n),cell=sum(n[mode=="cell"]),nucleus=sum(n[mode=="nucleus"]),
              case=sum(n[arm=="case"]),control=sum(n[arm=="control"])),by=key]
  stopifnot(setequal(out[[key]],ref[[key]]))
  mapped <- ref[match(out[[key]],ref[[key]])]
  for(field in c("n","cell","nucleus","case","control"))
    stopifnot(all(out[[field]]==mapped[[field]]))
}
check_grid(g,"lineage",a)
stopifnot(all(p$profiles==total(a)))
check_grid(w,"cluster",named)
stopifnot(all(w$lineage==named$lineage[match(w$cluster,named$cluster)]))
check_key <- function(stem,ref) {
  key <- fread(paste0(stem,"_key.tsv"))
  orig <- cs[match(key$cluster,cs$cluster)]
  stopifnot(setequal(key$cluster,ref$cluster),!anyDuplicated(key$cluster),
            setequal(key$lineage,a$lineage),!any(endsWith(key$cluster,".00")),
            all(key$count==ref$n[match(key$cluster,ref$cluster)]),
            all(key$name==orig$name),all(key$lineage==orig$lineage),all(key$confidence==orig$confidence),
            all(nzchar(trimws(key$printed_name))), !any(grepl(bad,key$printed_name,ignore.case=TRUE)),
            all(key$panel %chin% LETTERS),all(key$type_pt>=9),all(key$rank>=1))
  cat(stem,":",nrow(key),"clusters,",sum(key$count),"profiles,",uniqueN(key$sheet),"pages\n")
  key
}
h <- check_key("Atlas_subtypes_named",named)
stopifnot(identical(h,fread("Atlas_subtypes_key.tsv")),
          identical(unname(tools::md5sum("Atlas_subtypes.pdf")),unname(tools::md5sum("Atlas_subtypes_named.pdf"))))
stats <- rbindlist(lapply(list(global=a,named=named),
                            function(z)as.data.table(as.list(total(z)))),idcol="view")
fwrite(stats,"Atlas_inclusion.tsv",sep="\t")
print(stats)
cat("Global and local grids match the same 258 named clusters and 33 lineages.\n")
cat("Lineage, cluster, assay and comparison group counts agree with archive strata.\n")
