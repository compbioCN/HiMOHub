src='../../program_transfer/skin'
f=readLines(file.path(src,'expr.R'))
f=f[1:(grep('^info=list',f)-1)]
f=sub("readtab\\('inputs.tsv'\\)","readtab(file.path(src,'inputs.tsv'))",f)
f=sub("file.path\\(dk,paste0\\(k,'.gz'\\)\\)","paths[[k]]",f)
eval(parse(text=f))
paths=setNames(readtab('../../bulk_contrasts/atlas/staged.tsv')[match(inputs$file_id,file_id),source],inputs$gse)
s=readtab(file.path(src,'samples.tsv'))
genes=readLines(file.path(src,'background.txt'))
for(k in c('201827','268958','178228')){
 x=getexpr(k)
 a=s[source==k]
 stopifnot(all(a$column %in% colnames(x)))
 b=x[intersect(genes,rownames(x)),a$column,drop=FALSE];colnames(b)=a$sample
 cat(k,dim(b),range(b),median(b),'\n')
 ranks=(colRanks(b,ties.method='average',preserveShape=TRUE)-.5)*100/nrow(b)
 stopifnot(max(abs(colMeans(ranks)-50))<1e-4)
 write0=function(y,key){
  q=data.table(gene=rownames(b),y);setnames(q,c('gene',a$sample));fwrite(q,paste0('data/',k,'_',key,'.tsv.gz'),sep='\t',quote=FALSE)
 }
 write0(ranks,'rank')
 if(k=='201827')write0(b,'intensities')
}
