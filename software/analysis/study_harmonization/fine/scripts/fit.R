suppressPackageStartupMessages({library(data.table);library(edgeR);library(limma)})
setDTthreads(1)
options(warn=1)
tmp=Sys.getenv("SC_CACHE")
rd=function(p)fread(p,sep="\t",quote="",data.table=FALSE,na.strings="")
wr=function(d,p)fwrite(d,p,sep="\t",quote=FALSE,na="")
complete_pairs=function(m,adj){
 if(adj!="paired") return(rep(TRUE,nrow(m)))
 stopifnot(!anyDuplicated(m[c("pair","arm")]))
 m$pair %in% intersect(m$pair[m$arm=="case"],m$pair[m$arm=="control"])
}
design=function(m,adj){
 if(adj=="paired") adj="pair"
 x=cbind(intercept=1,case=1*(m$arm=="case"))
 if(adj!="none")for(k in strsplit(adj,"+",fixed=TRUE)[[1]]){
   a=m[[k]];stopifnot(length(a)==nrow(m),!anyNA(a))
   if(length(unique(a))<2)next
   if(k=="age"){x=cbind(x,age=a-mean(a));next}
   a=factor(a)
   z=model.matrix(~a)[,-1,drop=FALSE];colnames(z)=paste0(k,"_",levels(a)[-1])
   x=cbind(x,z)
 }
 x
}
status=function(X){
 if(min(table(factor(X[,2],levels=0:1)))<3)return("few_donors")
 if(qr(X)$rank!=ncol(X))return("confounded")
 if(nrow(X)-ncol(X)<3)return("few_df")
 "ok"
}
robust=function(y,m,adj){
 if(adj!="paired") return(hc3(y,design(m,adj)))
 i=which(m$arm=="case");j=which(m$arm=="control");stopifnot(setequal(m$pair[i],m$pair[j]))
 z=y[i]-y[j][match(m$pair[i],m$pair[j])];b=mean(z);s=sd(z)/sqrt(length(z));df=length(z)-1
 if(!is.finite(s)||s<1e-10) return(c(b,rep(NA_real_,4)))
 delta=qt(.975,df)*s
 c(b,s,b-delta,b+delta,2*pt(-abs(b/s),df))
}
hc3=function(y,x){
  a=solve(crossprod(x))
  b=a%*%crossprod(x,y)
  h=rowSums((x%*%a)*x)
  if(max(h)>.999999)return(c(b[2],rep(NA_real_,4)))
  z=(y-c(x%*%b))/(1-h)
  se=sqrt((a%*%crossprod(x*z)%*%a)[2,2])
  df=nrow(x)-ncol(x)
  if(se<1e-10)return(c(b[2],rep(NA_real_,4)))
  delta=qt(.975,df)*se
  c(b[2],se,b[2]-delta,b[2]+delta,2*pt(-abs(b[2]/se),df))
}
one=function(base){
 path=file.path("analysis",base)
 gett=function(name)rd(file.path(path,name))
 m=gett('qc.tsv');s=gett('pseudobulk.tsv');f=gett('features.tsv.gz');fine=gett('cell_types.tsv')
 n=nrow(f);p=nrow(s);sy=f$symbol
 sy[duplicated(sy)|duplicated(sy,fromLast=TRUE)]=NA_character_
 counts=matrix(readBin(file.path(tmp,paste0(base,".bin")),what='integer',size=4,n=n*p,endian='little'),n,p)
 stopifnot(all(colSums(counts)==s$umi),!anyDuplicated(f$ensembl),all(counts>=0),sum(m$kept)==sum(s$cells),sum(fine$kept)==sum(s$cells))
 rownames(counts)=f$ensembl
 adj=gett('summary.tsv')$adjust
 for(nm in 'main'){
   job=if(nm=='main')base else paste0(base,'_',nm)
   a=m[m$kept>=100,]
   if(nm=='v3'){a=a[a$chemistry=="10x 3' v3",];adj='study+sex'}
   if(nm=='depth')a=a[a$median_umi>=500,]
   a=a[complete_pairs(a,adj),];status0=list();xx=design(a,adj);code=status(xx)
   for(scope in c('broad')){
    lev=if(scope=='broad')sort(unique(s$lineage)) else sort(unique(fine$cell_type))
    for(label in lev){
     if(length(lev)==1L) next
     if(scope=='broad'){
      u=s[s$lineage==label,];lin=label;v=u$cells[match(a$donor,u$donor)]
     }else{
      u=fine[fine$cell_type==label,];lin=unique(u$lineage);v=u$kept[match(a$donor,u$donor)]
     }
     v[is.na(v)]=0; stopifnot(length(lin)==1L)
     y=100*v/a$kept;grp=xx[,2]==1
     val=if(code=='ok'&&sum(v>0)>=3)robust(y,a,adj) else rep(NA_real_,5)
     z=if(code!='ok')code else if(sum(v>0)<3)'rare' else if(is.na(val[5]))'high_leverage_or_constant' else 'ok'
     status0[[length(status0)+1]]=data.table(job,scope,lineage=lin,cell_type=label,n1=sum(grp),n0=sum(!grp),
      mean1=mean(y[grp]),mean0=mean(y[!grp]),effect=val[1],se=val[2],lo=val[3],hi=val[4],p=val[5],adjust=adj,status=z)
    }
   }
   comp=if(length(status0))rbindlist(status0) else data.table(job=character(),scope=character(),lineage=character(),cell_type=character(),n1=integer(),n0=integer(),mean1=numeric(),mean0=numeric(),effect=numeric(),se=numeric(),lo=numeric(),hi=numeric(),p=numeric(),adjust=character(),status=character())
   comp[,fdr:=p.adjust(p,"BH"),by=scope]
   wr(comp,file.path(path,paste0(nm,"_composition.tsv")))
   tests=list();ds=list()
   for(lin in sort(unique(s$lineage))){
    sub=which(s$donor%in%a$donor & s$lineage==lin & s$cells>=20 & s$umi>=1e4)
    sub=sub[complete_pairs(s[sub,],adj)];b=s[sub,];stopifnot(!anyDuplicated(b$donor))
    g=b$arm=='case';n1=sum(g);n0=sum(!g);cells1=sum(b$cells[g]);cells0=sum(b$cells[!g])
    st="few_donors";nt=nu=nd=0L
    if(lin!='Other' && length(unique(s$lineage[startsWith(s$lineage,paste0(strsplit(lin,'|',fixed=TRUE)[[1]][1],'|'))]))<2)next
    if(min(n1,n0)>=3 && lin=='Other')st='mixed_annotation'
    if(min(n1,n0)>=3 && lin!='Other'){
     x=design(b,adj);st=status(x)
     if(st=='ok'){
      y=DGEList(counts=counts[,sub,drop=FALSE])
      keep=filterByExpr(y,group=b$arm)
      if(sum(keep)<100)st='few_features'
      else{
       y=calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method='TMM')
       obj=voom(y,x,plot=FALSE);fit=eBayes(lmFit(obj,x),robust=TRUE)
       eff=fit$coefficients[,2];se=fit$stdev.unscaled[,2]*sqrt(fit$s2.post);pval=fit$p.value[,2]
       delta=qt(.975,fit$df.total)*se;q=p.adjust(pval,'BH')
       stopifnot(all(is.finite(eff)),all(is.finite(q)),all(is.finite(delta)))
       ds[[lin]]=data.table(job,lineage=lin,feature=f$ensembl[keep],symbol=sy[keep],effect=eff,se,
          lo=eff-delta,hi=eff+delta,p=pval,fdr=q,avg_expr=fit$Amean,n1,n0,cells1,cells0)
       nt=length(eff);nu=sum(q<.05&eff>0);nd=sum(q<.05&eff<0)
      }
     }
    }
    tests[[lin]]=data.table(job,lineage=lin,n1,n0,cells1,cells0,n_test=nt,n_up=nu,n_down=nd,adjust=adj,status=st)
   }
   wr(rbindlist(tests),file.path(path,paste0(nm,'_tests.tsv')))
   if(length(ds))wr(rbindlist(ds),file.path(path,paste0(nm,'_evidence.tsv.gz')))
   cat(job,code,nrow(a),length(ds),sum(rbindlist(tests)$n_test),'\n')
 }
}
if(sys.nframe()==0)for(base in commandArgs(TRUE)){one(base);gc()}
