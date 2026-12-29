load("sources/CellChatDB.human.rda")
d=CellChatDB.human
for(k in c("interaction","complex","cofactor")){
 x=d[[k]]
 x=data.frame(key=rownames(x),x)
 write.table(x,file=paste0("sources/", k, ".tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="")
}
print(table(d$interaction$annotation,d$interaction$version))
