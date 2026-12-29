# Discovery uses only three unpaired contrasts. Directional intersection-union p-values.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
wr=function(x,p)fwrite(x,p,sep='\t',na='',quote=FALSE)
jobs=c('UC_colon','RA_synovium','PSO_lesion')
dx=lapply(jobs,function(j){
 x=fread(file.path('results',j,'case_control.tsv.gz'),na.strings='');x=x[!is.na(symbol)&symbol!='']
 stopifnot(!anyDuplicated(x$symbol))
 setnames(x,names(x)[-2],paste(j,names(x)[-2],sep='_'))
 x
})
d=Reduce(function(a,b)merge(a,b,by='symbol'),dx)
stack=function(k)as.matrix(d[,paste(jobs,k,sep='_'),with=FALSE])
eff=stack('effect');p=stack('p');bh=stack('fdr')
up=ifelse(eff>0,p/2,1-p/2);dn=ifelse(eff<0,p/2,1-p/2)
d$iut_p=pmin(1,2*pmin(apply(up,1,max),apply(dn,1,max)))
d$iut_bh=p.adjust(d$iut_p,method='BH')
d$direction=ifelse(rowSums(eff>0)==3,1L,ifelse(rowSums(eff<0)==3,-1L,0L))
d$min_abs=apply(abs(eff),1,min);d$max_study_bh=apply(bh,1,max)
d$candidate=as.integer(d$direction!=0 & d$min_abs>=.5 & d$max_study_bh<.05)
setorder(d,iut_p,symbol)
wr(d,'results/discovery_universe.tsv.gz')
panel=d[candidate==1,.(symbol,direction,iut_p,iut_bh,min_abs,max_study_bh)]
panel$weight=panel$direction/nrow(panel)
wr(panel,'design/frozen_panel.tsv')
print(table(d$direction,d$candidate));cat('Conjunction BH',sum(d$iut_bh<.05),' panel overlap',sum(panel$iut_bh<.05),'\n')
if(nrow(panel)<5)message('Do not compute score')
