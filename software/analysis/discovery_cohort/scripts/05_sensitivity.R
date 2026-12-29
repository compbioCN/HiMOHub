# Additional post hoc checks. Compare patient-level scores to source-normalized expressions.
suppressPackageStartupMessages({library(data.table);library(DBI);library(RSQLite)})
setDTthreads(2);options(stringsAsFactors=FALSE)
db=dbConnect(SQLite(),Sys.getenv('HIMO_REGISTRY','../source_registry/source_registry.sqlite'),flags=SQLITE_RO)
ss=dbGetQuery(db,"select distinct name,review_path,file_id from v_project_files where project='ArrayExpress/E-MTAB-14509' and name like '%norm_counts%'")
dbDisconnect(db)
ref=fread('design/gene_reference.tsv',colClasses='character');panel=fread('design/frozen_panel.tsv')
unique1=function(z)!(duplicated(z)|duplicated(z,fromLast=TRUE))
ref=ref[unique1(EnsemblGeneID)&unique1(Symbol)&EnsemblGeneID!='',]
zs=list();stats=list()
for(j in c('PSO_tx_skin','PSO_tx_blood','PSO_tx_repeat')){
 m=readRDS(file.path('results',j,'normalized.rds'));s=m$samples
 f=ss[ss$name==sub('raw_counts','norm_counts',m$configuration$filename),]
 header=scan(f$review_path,what=character(),nlines=1,quiet=TRUE,sep='\t')
 stopifnot(!anyDuplicated(header),all(s$column%in%header))
 ix=match(s$column,header)+1L
 dt=fread(f$review_path,skip=1L,sep='\t',header=FALSE,select=c(1L,ix),check.names=FALSE)
 stopifnot(identical(names(dt),paste0('V',c(1L,ix))),!anyDuplicated(dt[[1]]))
 sy=ref$Symbol[match(dt[[1]],ref$EnsemblGeneID)]
 keep=!is.na(sy)&unique1(sy)
 x=as.matrix(dt[keep,-1,with=FALSE]);sy=sy[keep];rownames(x)=sy
 raw=m$expression;rownames(raw)=m$symbol;ids=intersect(na.omit(m$symbol),sy)
 stopifnot(all(is.finite(x)),length(ids)>9000)
 rho=vapply(seq_along(ix),function(i)cor(x[ids,i],raw[ids,i],method='spearman'),numeric(1))
 sel=which(panel$symbol%in%sy)
 stopifnot(length(sel)>=.7*nrow(panel))
 z=apply(x,2,function(v)mean(((rank(v)[panel$symbol[sel]]-.5)/nrow(x)-.5)*panel$direction[sel])*100)
 stopifnot(all(is.finite(z)))
 zs[[j]]=data.frame(job=j,sample_id=s$sample_id,source_score=z,rho=rho)
 stats[[j]]=data.frame(job=j,source_file=f$name,file_id=f$file_id,n=nrow(s),n_common=length(ids),n_found=length(sel),median_rho=median(rho),min_rho=min(rho),sha256=digest::digest(file=f$review_path,algo='sha256',serialize=FALSE))
 print(stats[[j]])
}
fwrite(rbindlist(stats),'results/normalized_check.tsv',sep='\t')
fwrite(rbindlist(zs),'results/normalized_scores.tsv',sep='\t')
