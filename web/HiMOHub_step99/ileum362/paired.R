# One prespecified contrast, same eligibility and gene family as the S46 paired workflow.
suppressPackageStartupMessages({library(edgeR);library(limma)})
options(digits=17,stringsAsFactors=FALSE)
s=read.delim("qc.tsv")
g=readLines("genes.txt")
stopifnot(nrow(s)==22,length(unique(s$pair))==11,all(table(s$pair,s$group)==1))
stopifnot(all(s$region==ifelse(s$group==1,"Inflamed","Adjacent to inflamed")))
stopifnot(length(g)==23229,!anyDuplicated(toupper(g)),all(s$profiles>=20),sum(s$profiles)==60849)
y=matrix(readBin("matrix.bin",integer(),nrow(s)*length(g),size=4,endian="little"),nrow=length(g),dimnames=list(g,NULL))
stopifnot(all(colSums(y)==s$depth),min(y)>=0,min(colSums(y))>=10000)
X=model.matrix(~group+factor(pair),data=s)
stopifnot(ncol(X)==12,qr(X)$rank==12,all(X[,2]==s$group))
a=DGEList(y)
keep=filterByExpr(a,group=s$group)
stopifnot(sum(keep)>=30)
a=a[keep,,keep.lib.sizes=FALSE]
stopifnot(all(colSums(a$counts)>0))
a=calcNormFactors(a,method="TMM")
v=voom(a,design=X,plot=FALSE)
fit=eBayes(lmFit(v,X))
tt=topTable(fit,coef=2,number=Inf,confint=TRUE,sort.by="P")
stopifnot(nrow(tt)==sum(keep),all(is.finite(as.matrix(tt))),all(fit$df.residual==10))
stopifnot(isTRUE(all.equal(tt$adj.P.Val,p.adjust(tt$P.Value,"BH"))))
# Independent check: the blocked two-condition weighted least-squares estimate
# equals the weighted mean of paired differences with inverse variance weights.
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
stopifnot(all(out$pairs_higher+out$pairs_lower+out$pairs_equal==11))
# Same expression values used in the paired fit. One deterministic local order
# per release, without identifiers, dates, clinical covariates or platform per row.
z=cbind(v$E[u,i],v$E[u,j])
stopifnot(all(is.finite(z)),isTRUE(all.equal(unname(z[,1:11]-z[,12:22]),unname(delta[u,]))))
writeBin(as.numeric(t(z)),"pairs.bin",size=8,endian="little")
out$mean_inflamed_logCPM=rowMeans(z[,1:11])
out$mean_adjacent_logCPM=rowMeans(z[,12:22])
out$study="GSE266616"
out$model="GSE266616_TI_inflamed_vs_adjacent_S362"
out$site="Terminal ileum"
out$case="Inflamed"
out$reference="Adjacent to inflamed"
out$paired_donors=length(i)
out$profiles_inflamed=sum(s$profiles[i])
out$profiles_adjacent=sum(s$profiles[j])
out$scale="log2 fold change"
out$interval="95% confidence interval"
out$bh_tests=nrow(out)
out$method="Donor pseudobulk with TMM and limma-voom, donor fixed effects"
out$correction="BH within model"
out$scope="Exploratory CD study, all named profiles"
write.table(out,"tested.tsv",sep="\t",row.names=FALSE,quote=FALSE)
writeLines(g[!keep],"filtered.txt")
info=list(r=R.version.string,limma=as.character(packageVersion("limma")),edgeR=as.character(packageVersion("edgeR")),
          rank=qr(X)$rank,residual_df=unique(fit$df.residual),tested=nrow(out),filtered=sum(!keep),q05=sum(out$q<.05),
          q05_higher=sum(out$q<.05 & out$effect>0),q05_lower=sum(out$q<.05 & out$effect<0),p05=sum(out$p<.05),
          min_tmm_factor=min(a$samples$norm.factors),max_tmm_factor=max(a$samples$norm.factors),
          effect_error_max=err,interval_error_max=ci_err,p_error_max=p_err)
write.table(as.data.frame(info),"fit.tsv",sep="\t",quote=FALSE,row.names=FALSE)
