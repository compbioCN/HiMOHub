suppressPackageStartupMessages({library(data.table);library(limma)})
s=fread('ko_samples.tsv')
a=fread('work/ko_matrix.tsv')
b=as.matrix(a[,-1]);rownames(b)=a$feature
stopifnot(all(colnames(b)==s$sample_id),all(is.finite(b)),!anyDuplicated(as.data.frame(t(b))),all(colSums(b)>0))
b=b[rowSums(b>0)>=6,,drop=FALSE]
stopifnot(nrow(b)==5818)
X=cbind(1,as.numeric(s$arm=='case'),s$age-mean(s$age))
for(pseudo in c(.5,.1)){
 x=b
 mn=apply(x,1,function(z)min(z[z>0]))
 x[x==0]=(pseudo*mn+0*x)[x==0]
 l=log2(x)
 y=sweep(l,2,colMeans(l),'-')
 fit=eBayes(lmFit(y,X),trend=TRUE,robust=TRUE)
 cf=fit$coefficients[,2];ses=fit$stdev.unscaled[,2]*sqrt(fit$s2.post);df=fit$df.total
 p=fit$p.value[,2];delta=ses*qt(.975,df)
 stopifnot(all(is.finite(p)),all(is.finite(delta)),all(is.finite(cf)))
 de=data.table(contrast=if(pseudo==.5)'PMC8418087__KO' else 'PMC8418087__KO_p01',feature=rownames(y),symbol='',effect=cf,se=ses,lo=cf-delta,hi=cf+delta,p=p,fdr=p.adjust(p,"BH"),avg_expr=fit$Amean)
 print(c(pseudo,nrow(de),sum(de$p<.05),sum(de$fdr<.05)))
 fwrite(de,paste0('work/',de$contrast[1],'.de.tsv.gz'),sep='\t',quote=FALSE)
}
