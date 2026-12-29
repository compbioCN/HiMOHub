# S362 paired donor model. Each call makes a separate filter, TMM normalization and BH family.
suppressPackageStartupMessages({library(edgeR);library(limma)})
options(digits=17,stringsAsFactors=FALSE)
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1,args[1] %in% c("atlas","geo","v2"))
key=args[1]
s=read.delim("qc.tsv")
m=read.delim("counts.tsv",check.names=FALSE,row.names=1)
stopifnot(all(s$sample==colnames(m)),all(s$status=="aligned"),!any(s$pair=="M08"))
n=ifelse(key=="v2",9L,10L)
stopifnot(nrow(s)==2*n,length(unique(s$pair))==n,all(table(s$pair,s$group)==1))
stopifnot(all(s$region==ifelse(s$group==1,"Ileal Involved","Ileal Uninvolved")))
stopifnot(sum(s$chemistry=="v1")==ifelse(key=="v2",0,2))
g=rownames(m)
y=as.matrix(m)
stopifnot(!anyDuplicated(toupper(g)),all(s$profiles>=20),all(y>=0),all(y==floor(y)))
stopifnot(all(colSums(y)==s$depth),min(colSums(y))>=10000)
X=model.matrix(~group+factor(pair),data=s)
stopifnot(ncol(X)==n+1,qr(X)$rank==n+1,all(X[,2]==s$group))
a=DGEList(y)
keep=filterByExpr(a,group=s$group)
stopifnot(sum(keep)>=30)
a=a[keep,,keep.lib.sizes=FALSE]
stopifnot(all(colSums(a$counts)>0))
a=calcNormFactors(a,method="TMM")
v=voom(a,design=X,plot=FALSE)
fit=eBayes(lmFit(v,X))
tt=topTable(fit,coef=2,number=Inf,confint=TRUE,sort.by="P")
stopifnot(nrow(tt)==sum(keep),all(is.finite(as.matrix(tt))),all(fit$df.residual==n-1))
stopifnot(isTRUE(all.equal(tt$adj.P.Val,p.adjust(tt$P.Value,"BH"))))
i=which(s$group==1)
j=which(s$group==0)
stopifnot(all(s$pair[i]==s$pair[j]))
delta=v$E[,i]-v$E[,j]
wt=1/(1/v$weights[,i]+1/v$weights[,j])
beta=rowSums(delta*wt)/rowSums(wt)
se=sqrt(fit$s2.post/rowSums(wt))
checkt=beta/se
p2=2*pt(-abs(checkt),df=fit$df.total)
half=qt(.975,fit$df.total)*se
u=match(rownames(tt),rownames(delta))
stopifnot(!anyNA(u),min(se)>0)
err=max(abs(tt$logFC-beta[u]))
p_err=max(abs(tt$P.Value-p2[u]))
ci_err=max(abs(tt$CI.L-(beta-half)[u]),abs(tt$CI.R-(beta+half)[u]))
stopifnot(err<1e-10,p_err<1e-10,ci_err<1e-10)
out=data.frame(gene=rownames(tt),effect=tt$logFC,lo=tt$CI.L,hi=tt$CI.R,p=tt$P.Value,q=tt$adj.P.Val,
               mean_logCPM=tt$AveExpr,moderated_t=tt$t,moderated_df=fit$df.total[u],
               pairs_higher=rowSums(delta>0)[u],pairs_lower=rowSums(delta<0)[u],pairs_equal=rowSums(delta==0)[u])
stopifnot(all(out$pairs_higher+out$pairs_lower+out$pairs_equal==n))
z=cbind(v$E[u,i],v$E[u,j])
stopifnot(all(is.finite(z)),isTRUE(all.equal(unname(z[,1:n]-z[,n+(1:n)]),unname(delta[u,]))))
writeBin(as.numeric(t(z)),"pairs.bin",size=8,endian="little")
out$mean_involved_logCPM=rowMeans(z[,1:n])
out$mean_uninvolved_logCPM=rowMeans(z[,n+(1:n)])
out$study="GSE134809"
out$model=paste0("GSE134809_ileum_involved_vs_uninvolved_S374_",key)
out$site="Ileal lamina propria"
out$case="Involved"
out$reference="Uninvolved"
out$paired_donors=length(i)
out$profiles_involved=sum(s$profiles[i])
out$profiles_uninvolved=sum(s$profiles[j])
out$scale="log2 fold change"
out$interval="95% confidence interval"
out$bh_tests=nrow(out)
out$method="Donor pseudobulk with TMM and limma-voom, donor fixed effects"
out$correction="BH within model"
out$scope="Exploratory paired CD resections, reference atlas named profiles"
write.table(out,"tested.tsv",sep="\t",row.names=FALSE,quote=FALSE)
writeLines(g[!keep],"filtered.txt")
info=list(r=R.version.string,limma=as.character(packageVersion("limma")),edgeR=as.character(packageVersion("edgeR")),
          rank=qr(X)$rank,residual_df=unique(fit$df.residual),tested=nrow(out),filtered=sum(!keep),q05=sum(out$q<.05),
          q05_higher=sum(out$q<.05 & out$effect>0),q05_lower=sum(out$q<.05 & out$effect<0),p05=sum(out$p<.05),
          min_tmm_factor=min(a$samples$norm.factors),max_tmm_factor=max(a$samples$norm.factors),
          effect_error_max=err,interval_error_max=ci_err,p_error_max=p_err)
write.table(as.data.frame(info),"fit.tsv",sep="\t",quote=FALSE,row.names=FALSE)
