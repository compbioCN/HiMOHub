suppressPackageStartupMessages({library(igraph);library(uwot);library(RcppHNSW);library(data.table)})
args=commandArgs(TRUE)
d=args[1]
n=as.integer(args[2])
q=as.integer(args[3])
big=args[4]=='Global'
set.seed(7913)
setDTthreads(1)
x=matrix(readBin(file.path(d,'Z.bin'),numeric(),n*q,size=4),nrow=n,byrow=T)
k=min(26L,max(10L,as.integer(sqrt(n))))
nn=hnsw_knn(x,k=k,ef=55,M=12,ef_construction=75,n_threads=if(big)8 else 1)
cat('knn',as.character(Sys.time()),'\n')
if (!big) {
 ids=as.vector(nn$idx[,-1])
 dist=as.vector(nn$dist[,-1])
 src=rep(seq_len(n),k-1)
 sc=pmax(nn$dist[,k],1e-6)
 w=exp(-dist^2/pmax(sc[src]*sc[ids],1e-8))
 g=make_empty_graph(n,directed=FALSE)
 g=add_edges(g,as.vector(rbind(src,ids)),weight=w)
 g=simplify(g,edge.attr.comb=list(weight="sum", "ignore"))
 fit=function(res){
  m=as.integer(membership(cluster_leiden(g,objective_function="modularity",resolution=res,n_iterations=4,weights=E(g)$weight)))
  match(m,names(sort(table(m),decreasing=T)))
 }
 rr=if(n<180).23 else if(n<700).40 else if(n<5000).60 else .80
 groups=cbind(fit(rr*.65),fit(rr),fit(rr*1.45))
 cat('leiden',rr,apply(groups,2,max),'\n')
 fwrite(data.frame(lo=groups[,1],cluster=groups[,2],hi=groups[,3]),file.path(d,'partition.tsv'),sep='\t')
}
u=umap(x,nn_method=list(idx=nn$idx,dist=nn$dist),init='pca',n_neighbors=k,min_dist=.28,n_epochs=if(big)130 else 200,n_threads=if(big)6 else 1,n_sgd_threads=1,verbose=FALSE)
fwrite(data.frame(x=u[,1],y=u[,2]),file.path(d,'umap.tsv'),sep='\t')
cat('done',as.character(Sys.time()),'\n')
