# RNA and ADT from same cells. Background controls and exposure adjustment unavailable.
source("scripts/02_fit.R")
effects=list()
for(base in c("AD_skin_CITE","PSO_skin_CITE","SSc_CITE_blood")){
 key=if(base=='SSc_CITE_blood')'ssc' else 'skin'
 tag=rd(paste0('adt/',key,'_counts.tsv'));f=rd(paste0('adt/',key,'_features.tsv'))
 stopifnot(!anyDuplicated(tag[c('donor','lineage')]),!anyDuplicated(f$id),all(tag$adt_umi==rowSums(tag[,f$id,drop=FALSE])))
 get=function(k)rd(file.path('analysis',base,k))
 s=get('pseudobulk.tsv');q=get('qc.tsv');tt=get('main_tests.tsv')
 for(k in which(tt$status=='ok')){
  v=tt[k,]
  b=s[s$donor%in%q$donor[q$kept>=100]&s$lineage==v$lineage&s$cells>=20&s$umi>=10000,]
  u=tag[tag$lineage==v$lineage,];u=u[match(b$donor,u$donor),]
  stopifnot(all(b$cells==u$cells),all(u$adt_umi>0),all(b$donor==u$donor),sum(b$arm=='case')==v$n1,sum(b$arm=='control')==v$n0)
  y=log2(as.matrix(u[,f$id,drop=FALSE])+0.5); y=y-rowMeans(y)
  for(j in seq_len(nrow(f))){
   z=robust(y[,j],b,v$adjust)
   effects[[length(effects)+1]]=data.table(job=base,lineage=v$lineage,feature=f$id[j],antibody=f$label[j],n1=v$n1,n0=v$n0,cells1=v$cells1,cells0=v$cells0,adjust=v$adjust,effect=z[1],se=z[2],lo=z[3],hi=z[4],p=z[5])
  }
 }
}
e=rbindlist(effects);stopifnot(all(is.finite(e$p)))
e[,fdr:=p.adjust(p,'BH'),by=.(job,lineage)]
e[,global_fdr:=p.adjust(p,'BH')]
wr(e,'adt/effects.tsv')
print(e[,.(tested=.N,hits=sum(fdr<.05),hits_global=sum(global_fdr<.05)),by=job])
