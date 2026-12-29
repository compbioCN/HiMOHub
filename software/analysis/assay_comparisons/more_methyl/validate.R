suppressPackageStartupMessages(library(data.table));setDTthreads(1)
s=fread('summary.tsv',sep='\t',colClasses=c(disease_id='character'));d=fread('design.tsv',sep='\t',colClasses=c(disease_id='character'))
getM=function(n)fread(file.path('models',paste0(n,'.tsv.gz')),sep='\t',showProgress=FALSE)
check=function(i){
 row=s[i];id=row$contrast;x=getM(id)
 a=fread(file.path('models',paste0(id,'.check')),sep='\t')
 z=d[contrast==id]
 stopifnot(nrow(x)==row$tested,all(is.finite(x$effect)),all(is.finite(x$se)),all(x$se>0),!anyDuplicated(x$probe),all(x$p>=0 & x$p<=1),max(abs(x$fdr-p.adjust(x$p,'BH')))<1e-9,sum(x$fdr<.05)==row$q05)
 stopifnot(sum(z$arm)==row$n1,sum(1-z$arm)==row$n0,!anyDuplicated(z$sample),a$max_hat<1,a$max_error<1e-7)
 if(row$adjust=='pair')stopifnot(all(table(z$pair,z$arm)==1))
 if(row$scale=='beta')stopifnot(a$min>=0,a$max<=1)
 a[,':='(fraction_BH=row$q05/row$tested, q05_beta05=if(row$scale=='beta')sum(abs(x$effect)>=.05 & x$fdr<.05)else NA,q05_beta10=if(row$scale=='beta')sum(abs(x$effect)>=.1 & x$fdr<.05)else NA,median_abs_effect=median(abs(x$effect)),lambda=median(qchisq(x$p,1,lower.tail=FALSE))/qchisq(.5,1))]
 a
}
out=parallel::mclapply(seq_len(nrow(s)),check,mc.cores=4)
stopifnot(all(vapply(out,is.data.table,logical(1))))
fwrite(rbindlist(out),'check.tsv',sep='\t',na='')
pair=function(i,j){
 a=getM(i);b=getM(j)
 z=merge(a,b,by='probe')
 d=z$effect.x*z$effect.y>0
 both=z$fdr.x<.05 & z$fdr.y<.05
 keep=z[both]
 keep[,agreement:=sign(effect.x*effect.y)]
 ref=fread('../methyl/autosome.tsv',sep='\t',quote='')
 keep=merge(keep,ref,by='probe',all.x=TRUE)
 fwrite(keep,paste0('dual_BH_',i,'__',j,'.tsv.gz'),sep='\t',quote=FALSE)
 data.table(first=i,second=j,shared=nrow(z),r=cor(z$effect.x,z$effect.y),same=sum(d),both_BH=sum(both),same_both_BH=sum(d&both),same_both_BH_abs05=sum(d&both&abs(z$effect.x)>=.05&abs(z$effect.y)>=.05))
}
h=rbind(pair('GSE73894_GPL13534','GSE63315_GPL13534_baseline'),pair('GSE61258_GPL13534','GSE48325_GPL13534'))
fwrite(h,'shared.tsv',sep='\t')
print(h)
