# Run from study_models/omics. Only autosomal, same-width GRCh38 peaks are scanned.
suppressPackageStartupMessages({library(Rcpp);library(Matrix);library(rtracklayer);library(Biostrings)})
data(human_pwms_v2,package="chromVARmotifs")
pwms=human_pwms_v2@listData
# Use the registered scanner directly. This avoids loading the optional TFBSTools alignment packages.
dll=dyn.load(system.file("libs","motifmatchr.so",package="motifmatchr"))
scan=getDLLRegisteredRoutines(dll)$.Call[["_motifmatchr_get_motif_ix"]]
mats=lapply(pwms,function(x)x@profileMatrix)
stopifnot(length(pwms)==870,all(vapply(pwms,function(x)all(x@bg==.25),TRUE)),
          all(vapply(mats,function(m)max(abs(colSums(exp(m)*.25)-1))<1e-5,TRUE)))
tf=vapply(pwms,function(x)x@name,"")
ref=TwoBitFile(system.file("extdata/single_sequences.2bit",package="BSgenome.Hsapiens.UCSC.hg38"))
argv=commandArgs(TRUE)
if (length(argv)==0) {
  p=read.delim("../../assay_comparisons/extended/tables/synovium_peaks.tsv.gz")
  d=data.frame(do.call(rbind,strsplit(p$peak,"[:-]")))
  out="cache/synovium"
} else {
  d=read.delim(argv[1],header=FALSE)
  out=argv[2]
}
ix=which(d[[1]]%in%paste0("chr",1:22))
regions=GRanges(d[[1]][ix],IRanges(as.integer(d[[2]][ix])+1L,as.integer(d[[3]][ix])))
stopifnot(all(width(regions)==200))
seqs=getSeq(ref,regions)
gc=letterFrequency(seqs,letters="GC")[,1]
keep=letterFrequency(seqs,letters="ACGT")[,1]==200
write.table(data.frame(i=ix[keep]-1,gc=gc[keep]),paste0(out,"-peaks.tsv"),sep="\t",quote=F,row.names=F)
write.table(data.frame(tf=tf,motif=names(tf)),paste0(out,"-tf.tsv"),sep="\t",quote=F,row.names=F)
seqs=as.character(seqs[keep])
message("Scanning ",length(seqs)," peaks with ",length(mats)," PWMs")
chunks=split(seq_along(seqs),ceiling(seq_along(seqs)/25000))
res=parallel::mclapply(chunks,function(i){
 m=.Call(scan,mats,seqs[i],rep(.25,4),5e-5,7L)
 stopifnot(nrow(m)==length(i),ncol(m)==length(mats))
 message("Matched ",length(m@i)," motif-peak pairs.")
 m
},mc.cores=3)
outm=do.call(rbind,unname(res))
stopifnot(nrow(outm)==length(seqs),ncol(outm)==length(mats))
writeMM(outm,paste0(out,"-matches.mtx"))
