suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel); library(patchwork);library(grid)})
source("../HiMOHub_palette.R")
rd=function(f) if(grepl('gz$',f)) fread(cmd=paste('gzip -dc',f),na.strings=c("","NA")) else fread(f,na.strings=c("","NA"))
theme_set(theme_classic(base_size=8.5,base_family="sans")+theme(
 text=element_text(colour="black"),axis.text=element_text(colour="black",size=7.7),axis.line=element_line(linewidth=.34),
 axis.ticks=element_line(linewidth=.32),axis.ticks.length=unit(1.1,'mm'),axis.title=element_text(size=8.2),
 plot.tag=element_text(size=13,face="bold",hjust=0),plot.tag.position="topleft",plot.margin=margin(4,6,5,5),
 strip.background=element_blank(),strip.text=element_text(face="bold",size=8.2,colour="black"),
 legend.text=element_text(size=7.3),legend.title=element_text(size=7.5),legend.key.size=unit(3,'mm'),
 legend.margin=margin(2,3,2,1),legend.box.spacing=unit(2,'mm'),legend.spacing.x=unit(1.5,'mm'),panel.spacing=unit(2.4,'mm')))
set.seed(118)
colors=c(T="#C7AED5",NK="#726BAE",B="#EA945A",DC="#276D9F",MonoMac="#8AB6D6",Fibroblast="#60A897",Epithelial="#E05F48",Endothelial="#86A667",Mural="#ACD48A",Plasma="#F5BC6E",Mast="#6488B9",OPC="#C27596",Neuron="#6C8653",Oligodendrocyte="#906BAD",Microglia="#187A78",Astrocyte="#DB836E",ILC="#77613B",Melanocyte="#618DB6",Neutrophil="#DC9645",Cardiomyocyte="#BC6C8C",Odontoblast="#7E6148",Schwann="#9D98C0")
linnames=c(MonoMac="Mono/Mac",T="T",B="B",DC="DC",NK="NK",Fibroblast="Fibroblast",Endothelial="Endothelial",Epithelial="Epithelial",Plasma="Plasma",Mast="Mast",Mural="Mural",Oligodendrocyte="Oligodendrocyte",Microglia="Microglia",Neuron="Neuron",Astrocyte="Astrocyte",OPC="OPC")
pcols=c("#276D9F","#E05F48","#60A897","#726BAE","#F5BC6E","#C27596","#86A667")
blue='#276D9F';coral='#E05F48';pale='#8AB6D6';teal='#60A897';amber='#F5BC6E'
maptheme=theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position="none",axis.line=element_blank(),axis.title=element_blank())
ticks=function(x,y,w)list(annotate("segment",x=x,y=y,xend=x+w,yend=y,linewidth=.34),annotate("segment",x=x,y=y,xend=x,yend=y+w,linewidth=.34),annotate("text",x=x+w*.65,y=y-w*.3,label="UMAP 1",size=2.35),annotate("text",x=x-.32*w,y=y+w*.67,angle=90,label="UMAP 2",size=2.35))
um=merge(rd('atlas/aligned.tsv'),rd('matrix/profiles.tsv.gz'),by='record')
cent=um[,.(x=median(U1),y=median(U2),n=.N),by=lineage][n>=55]
cent[,lab:=ifelse(lineage %in% names(linnames),linnames[lineage],lineage)]
x0=min(um$U1);y0=min(um$U2);width=diff(range(um$U1))
a=ggplot(um,suppressWarnings(aes(U1,U2)))+geom_point(aes(colour=lineage),size=.39,stroke=0,alpha=.85)+scale_colour_manual(values=colors,na.value="#8a7682")+
 geom_text_repel(data=cent,aes(x=x,y=y,label=lab),size=2.49,max.overlaps=Inf,point.padding=.15,box.padding=.3,seed=7,min.segment.length=.5,segment.size=.2)+
 ticks(x0,y0,.13*width)+maptheme+labs(tag="a")
inv=rd('inventory/projects.tsv')[scope=="RNA",.N,by=level]
inv[,category:=factor(level,levels=rev(c("model","description","library_qc","obs_only","matrix_structure","source_only")),labels=rev(c("Donor models","Descriptive","Library QC","Cell metadata","Matrix structure","Source only")))]
b=ggplot(inv,aes(N,category))+geom_col(aes(fill=category),width=.66,show.legend=FALSE)+scale_fill_manual(values=rev(c(blue,pale,teal,"#C7AED5",amber,"#EA945A")))+geom_text(aes(label=N),hjust=-.28,size=2.7)+scale_x_continuous(limits=c(0,139),breaks=c(0,40,80,120),expand=c(0,0))+labs(x="RNA accessions",y=NULL,tag="b")
mp=rd("atlas/programs.tsv")
bylin=mp[,.(total=.N,subset=sum(fine_blocks>=2)),by=lineage][order(total)]
bylin[,name:=factor(linnames[lineage],levels=linnames[lineage])]
c0=rbind(bylin[,.(name,count=total-subset,type='All other programs')],bylin[,.(name,count=subset,type='Recurrent in subtypes')])
c=ggplot(c0,aes(count,name,fill=type))+geom_col(width=.72)+scale_fill_manual(values=c("All other programs"=pale,"Recurrent in subtypes"=blue))+labs(tag='c',x='Cross-study programs',y=NULL,fill=NULL)+scale_x_continuous(expand=expansion(c(0,.04)),breaks=seq(0,10,2))+theme(legend.position='top',legend.key.size=unit(2.5,'mm'),legend.text=element_text(size=7))
eff=rd('atlas/effects.tsv')
cc=c(SLE_blood="SLE, blood",JDM_blood="JDM, blood",RA_blood="RA, blood",ERA_blood="Early RA, blood",MAFLD_WBC="MAFLD, blood",CD_ileum="CD, ileum",CD_ibdverse="CD, ileum (IBDverse)",CD_paired="CD, paired ileum",CD_activity="CD, activity",PD_gum="Periodontitis, gingiva",Emp_immune="Emphysema, lung",IPF_lung_geo="IPF, lung",COPD_lung_geo="COPD, lung (GEO)",COPD_lung="COPD, lung",COPD_bronchi="COPD, bronchi")
ifn=c("MP_T_01","MP_B_01","MP_NK_01","MP_MonoMac_01")
mt=eff[level=="broad" & contrast%in%names(cc) & program%in%ifn]
mt=merge(CJ(contrast=names(cc),program=ifn),mt,all.x=T,by=c("contrast","program"))
mt[,comparison:=factor(cc[contrast],levels=rev(cc))]
mt[,name:=factor(program,levels=ifn,labels=c("T","B","NK","Mono/Mac"))]
d=ggplot(mt,aes(name,comparison))+geom_tile(aes(fill=beta),colour="white",linewidth=.35)+geom_point(data=mt[q_all<.05],size=.9)+geom_text(data=mt[is.na(beta)],label="NA",size=2.2)+scale_fill_gradient2(low=blue,mid="#FAF9F5",high=coral,limits=c(-15,15),oob=scales::squish,na.value="white",breaks=c(-15,0,15))+scale_x_discrete(position='top',expand=c(0,0))+scale_y_discrete(expand=c(0,0))+labs(tag='d',x=NULL,y=NULL,fill="IFN score\ndifference")+theme(axis.line=element_blank(),axis.ticks=element_blank(),legend.key.height=unit(5,"mm"))
fig1=((a+b+plot_layout(widths=c(1.5,1)))/(c+d+plot_layout(widths=c(.93,1.27))))+plot_layout(heights=c(.92,1.15))
emit=function(k,g,h=6.1){
 f=sprintf('report/Figure_%s',k)
 pdf(paste0(f,'.pdf'),width=7.48,height=h,family="Helvetica",useDingbats=FALSE);print(g);dev.off()
 png(paste0(f,'.png'),width=7.48,height=h,units='in',res=265,type='cairo',bg='white');print(g);dev.off()
}
emit(1,fig1,6.3)
skin=rd('multi/frozen/skin_grid.tsv.gz')[disease_id==6.01]
skin[,donor:=factor(subject,levels=c(1,10,13),labels=c("Donor 1","Donor 2","Donor 3"))]
skin[,site:=factor(tissue_status,levels=c('reference','lesion'),labels=c('Nonlesional','Lesional'))]
skin[,s:=as.integer(factor(section)),by=.(subject,site)]
skin[,x:=array_col-mean(range(array_col)),by=section]
skin[,y:=-sqrt(3)*(array_row-mean(range(array_row))),by=section]
skin[,x:=x+(s-1)*diff(range(skin$x))*1.13]
cap=as.numeric(quantile(skin$SK1,.995))
f3a=ggplot(skin,aes(x,y,colour=SK1))+geom_point(size=.44,stroke=0)+
 facet_grid(site~donor)+coord_equal()+scale_colour_gradientn(colours=c('#C7DDEB','#72ABCB',blue,'#726BAE',coral,'#B12B35'),limits=c(0,cap),oob=scales::squish)+maptheme+
 theme(legend.position="right",legend.key.height=unit(6,"mm"),strip.text.y=element_text(angle=270))+labs(tag='a',colour='SK1')
skinlabels=c(P237='PsO 1',P426='PsO 2',P427='PsA',P238='AD')
sk=rd('multi/frozen/spatial_scores.tsv.gz')[model%in%names(skinlabels)&program=='SK1']
sk[,cohort:=factor(skinlabels[model],levels=skinlabels)]
sk[,site:=factor(arm,levels=c(0,1),labels=c('NL','L'))]
f3b=ggplot(sk,aes(site,score,group=source_unit))+geom_line(linewidth=.36,colour='#33424A')+geom_point(aes(fill=site),size=2.1,shape=21,stroke=.28)+facet_grid(.~cohort)+scale_fill_manual(values=c(amber,coral))+
 labs(y="SK1 score",x=NULL,tag='b')+theme(legend.position='none',panel.spacing=unit(3.5,'mm'))+scale_y_continuous(limits=c(0,100),breaks=seq(0,100,25))
sel=c('SK1','MP_Epithelial_01','MP_T_01')
fx=rd('multi/spatial_effects.tsv')[model%in%names(skinlabels)&program%in%sel]
fx[,cohort:=factor(skinlabels[model],levels=rev(skinlabels))]
fx[,name:=factor(program,levels=sel,labels=c('SK1','Epithelial 1','T cell IFN'))]
f3c=ggplot(fx,aes(beta,cohort,colour=name))+geom_vline(xintercept=0,linewidth=.32,linetype=2)+
 geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.54,position=position_dodge(.68))+
 geom_point(size=1.8,position=position_dodge(.68))+
 scale_colour_manual(values=c(coral,teal,blue))+labs(y=NULL,x="Lesional minus nonlesional score",tag='c',colour=NULL)+theme(legend.position='top')
fig3=(f3a/(f3b+f3c+plot_layout(widths=c(1,1.13))))+plot_layout(heights=c(1.0,1))
emit(3,fig3,5.10)
rc=rbind(rd("therapy/recovery_scores.tsv.gz")[program=="SK1"],rd("therapy/mp_recovery_scores.tsv.gz")[program=="MP_Epithelial_01"])
rc=rc[series%in%c("GSE201827_Secukinumab_84","GSE201827_Placebo_84")&is.finite(N0)&is.finite(Nt)]
rc[,drug:=factor(ifelse(grepl('Secukinumab',series),'Secukinumab','Placebo'),levels=c('Secukinumab','Placebo'))]
rc[,change:=(Lt<=N0 & Lt>Nt)]
rc[,name:=factor(program,levels=sel[1:2],labels=c("SK1","Epithelial 1"))]
print(rc[,.(n=.N,yes=sum(change)),by=.(name,drug)])
path=function(whichgene,tag){
 xx=rc[program==whichgene]
 xx=melt(xx,id.vars=c("drug","pair","change","Lt"),measure.vars=c("N0","Nt"))
 xx[,gap:=Lt-value]
 xx[,reference:=factor(variable,levels=c('N0','Nt'),labels=c("Baseline","Week 12"))]
 ggplot(xx,aes(reference,gap,group=pair,colour=change))+geom_hline(yintercept=0,linetype=2,linewidth=.34)+
 geom_line(linewidth=.37,alpha=.78)+geom_point(size=1.14,stroke=0)+facet_grid(.~drug)+scale_colour_manual(values=c('FALSE'=blue,'TRUE'=coral))+
 labs(tag=tag,x="Time of nonlesional biopsy",y=ifelse(whichgene=='SK1',"SK1 score difference","Epithelial 1 score difference"))+theme(legend.position='none',panel.spacing=unit(4,'mm'))
}
f4a=path("SK1",'a');f4b=path("MP_Epithelial_01",'b')
rates=rc[,.(x=sum(change),n=.N),by=.(name,drug)]
rates[,c('l','h'):=as.list(binom.test(x,n)$conf.int[1:2]*100),by=.(name,drug)]
f4c=ggplot(rates,aes(name,100*x/n,colour=drug))+geom_linerange(aes(ymin=l,ymax=h),position=position_dodge(.52),linewidth=.58)+geom_point(size=2,position=position_dodge(.52))+
 geom_text(aes(y=h+6,label=paste0(x,'/',n)),position=position_dodge(.52),size=2.6,show.legend=FALSE)+
 scale_colour_manual(values=c(teal,blue))+scale_y_continuous(limits=c(0,91),breaks=c(0,20,40,60,80))+theme(legend.position="top")+labs(x=NULL,y="Patients crossing the reference (%)",colour=NULL,tag='c')
ib=rd("therapy/mp_ibd_response.tsv")[response==1&program=="MP_Epithelial_01"&contrast%in%c("L0-H","Lt-H")]
ib[,visit:=factor(paste(model,contrast),levels=c('A258 Lt-H','A258 L0-H','A16 Lt-H','A16 L0-H'),labels=c("CD, week 8","CD, baseline","UC, week 6","UC, baseline"))]
ib[,time:=ifelse(contrast=="Lt-H","Follow-up","Baseline")]
f4d=ggplot(ib,aes(effect,visit,colour=time))+geom_vline(xintercept=0,linewidth=.34,linetype=2)+
 geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.58)+geom_point(size=2)+scale_colour_manual(values=c(coral,teal))+theme(legend.position="top")+
 labs(x="Epithelial 1 score above reference",y=NULL,colour=NULL,tag="d")
fig4=(f4a+f4b)/(f4c+f4d)
emit(4,fig4,5.3)
states=rd('states/states.tsv')
umc=rd('states/umap.tsv.gz')
umc[,id:=as.integer(sub('.*\\.','',state))]
umc[,state_no:=factor(id,levels=1:7)]
sm=function(lin,tag){
 u=umc[lineage==lin]
 stopifnot(nrow(u)>0,setequal(states[lineage==lin]$state,unique(u$state)))
 cent=u[,.(x=median(U1),y=median(U2)),by=.(state,id)]
 cent[,lab:=paste0(ifelse(lin=='T','T','E'),id)]
 width=diff(range(u$U1))
 ggplot(u,aes(U1,U2))+geom_point(aes(colour=state_no),size=.31,stroke=0,alpha=.84)+
 scale_colour_manual(values=pcols)+geom_text_repel(data=cent,aes(x=x,y=y,label=lab),fontface="bold",size=2.85,seed=6,max.overlaps=Inf,segment.size=.2,box.padding=.45)+
 ticks(min(u$U1)-.11*width,min(u$U2)-.06*width,.14*width)+maptheme+labs(tag=tag)
}
r=rd('states/rates.tsv')
u=rd('states/proportions.tsv')
xcs=c(CD_ileum='CD, ileum',CD_ibdverse='CD, IBDverse',SLE_blood='SLE, blood')
fore=function(lin,tag,program0){
 v=r[program==program0 & contrast%in%names(xcs)]
 labs0=states[lineage==lin]
 labs0[,lab:=paste0(ifelse(lin=='T','T','E'),seq_len(.N),'   ',sub('/[^/]*$','',top3))]
 v[,state:=factor(state,levels=rev(labs0$state),labels=rev(labs0$lab))]
 v[,cohort:=factor(xcs[contrast],levels=xcs)]
 ggplot(v,aes(beta,state,colour=cohort))+geom_vline(xintercept=0,linewidth=.3,linetype=2)+
 geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.42,position=position_dodge(.67))+
 geom_point(aes(shape=q<.05),size=1.44,position=position_dodge(.67))+
 scale_colour_manual(values=setNames(c(blue,teal,coral),xcs))+scale_shape_manual(values=c('FALSE'=1,'TRUE'=16),guide="none")+
 labs(x=paste(ifelse(lin=='T','T cell IFN','Epithelial 1'),'difference (log2[1 + CPM])'),y=NULL,tag=tag,colour=NULL)+
 theme(legend.position='top',axis.text.y=element_text(size=7.25),legend.key.width=unit(3.8,'mm'))
}
dec=rd('states/decomposition.tsv')
pick=c('MP_T_01','MP_Epithelial_01','MP_B_01','MP_MonoMac_01')
dd=rbindlist(list(dec[program%in%pick&contrast%in%names(xcs),.(contrast,program,total,within,mixture,method="Full panel")],rd('omitted/decomposition.tsv')[program%in%pick&contrast%in%names(xcs),.(contrast,program,total,within,mixture,method="81 genes omitted")]))
dd[,name:=factor(program,levels=pick,labels=c('T cell IFN','Epithelial 1','B cell IFN','Mono/Mac IFN'))]
dd[,cohort:=factor(xcs[contrast],levels=rev(xcs))]
dd[,frac:=within*100/total]
f2e=ggplot(dd,aes(frac,cohort,colour=method))+geom_vline(xintercept=100,linetype=2,linewidth=.32)+geom_line(aes(group=cohort),colour='black',linewidth=.35)+geom_point(size=1.95)+scale_colour_manual(values=c(blue,coral))+facet_wrap(~name,nrow=1,scales='free_y')+labs(y=NULL,x='Within-state contribution (%)',tag='e',colour=NULL)+theme(legend.position='top',strip.text=element_text(size=7.5))+scale_x_continuous(limits=c(0,110),breaks=c(0,50,100))
fig2=(sm('T','a')+sm('Epithelial','b'))/(fore('T','c','MP_T_01')+fore('Epithelial','d','MP_Epithelial_01'))/f2e+plot_layout(heights=c(.88,1.16,.69))
emit(2,fig2,7.55)
umc[,class:=factor(linnames[lineage],levels=linnames[unique(lineage)])]
umc[,x:=(U1-min(U1))/diff(range(U1)),by=lineage]
umc[,y:=(U2-min(U2))/diff(range(U2)),by=lineage]
label=umc[,.(x=median(x),y=median(y)),by=.(class,id)]
fs1=ggplot(umc,aes(x,y))+geom_point(aes(colour=state_no),stroke=0,size=.265,alpha=.84)+geom_text_repel(data=label,aes(label=id),size=2.64,fontface='bold',seed=17,box.padding=.22,segment.size=.24,max.overlaps=Inf)+scale_colour_manual(values=pcols)+maptheme+facet_wrap(~class,ncol=4)+theme(panel.spacing=unit(3,'mm'))
emit('S1',fs1,7.3)
if(file.exists("atlas/sample.tsv.gz")){
 v=rd("atlas/sample.tsv.gz")
 key=c(colors,Unassigned="#DCDBE4",Other="#928A83",Other_stroma="#999582")
 overview=function(dat,tag,rows=TRUE){
  dat=dat[sample(.N)]
  viz=ggplot(dat,aes(U1,U2,colour=lineage))+geom_point(size=.22,alpha=.76,stroke=0)+scale_colour_manual(values=key,na.value="#BEC5C8",labels=function(z)gsub("Other_stroma","Other stroma",gsub("MonoMac","Mono/Mac",z)))+maptheme+labs(tag=tag,colour=NULL)
  if(rows)viz=viz+guides(colour=guide_legend(ncol=2,override.aes=list(size=1.65)))+theme(legend.position='right')
  viz
 }
 fsa=overview(v,'a')
 fsb=overview(v[annotation=="source"],"b",FALSE)
 fsc=overview(v[annotation=="projected"],"c",FALSE)
 sup2=(fsa/(fsb+fsc))+plot_layout(heights=c(1,1),guides='collect')
 emit('S2',sup2,6.2)
}
sub=rd("states/subprograms.tsv")
sub=sub[grepl("^T[.]",state)]
gg=unique(unlist(strsplit(sub$top30,"|",fixed=TRUE)))
hits=as.matrix(sapply(strsplit(sub$top30,"|",fixed=TRUE),function(x)match(gg,x)))
rownames(hits)=gg;colnames(hits)=sub$subprogram
gg=names(sort(rowSums(!is.na(hits)),decreasing=TRUE))[1:18]
gdata=as.data.table(as.table(hits[gg,,drop=FALSE]))
setnames(gdata,c('gene','subprogram','rank'))
gdata[,gene:=factor(gene,levels=rev(gg))]
gdata[,label:=gsub('^SM_T[.]','T',subprogram)]
gdata[,label:=gsub('_0','.',label)]
fsa3=ggplot(gdata,aes(label,gene))+geom_tile(aes(fill=31-rank),colour='white',linewidth=.36)+
 scale_fill_gradient(low='#D9E8F3',high=blue,na.value='#F4F3EE',breaks=c(1,15,30),labels=c(30,16,1))+labs(x=NULL,y=NULL,fill="Rank",tag="a")+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(angle=55,hjust=1),legend.position="top")
sm4=rd("states/subeffects.tsv")[subprogram=="SM_T.4_01"]
names4=c(SLE_blood="SLE, blood",ERA_blood="Early RA, blood",JDM_blood="JDM, blood",RA_blood="RA, blood",CD_ileum="CD, ileum",CD_ibdverse="CD, IBDverse",CD_activity="CD, activity",CD_paired="CD, paired",CD_LP="CD, lamina propria",CD_sigmoid="CD, sigmoid",AD_skin="AD, skin",AD_paired="AD, paired",PD_gum="Periodontitis",COPD_bronchi="COPD, bronchi",COPD_lung="COPD, lung")
sm4[,name:=factor(names4[contrast],levels=rev(names4))]
sm4[,source:=ifelse(scope=='training_source','Discovery','Other source')]
fsb3=ggplot(sm4,aes(beta,name,colour=source))+geom_vline(xintercept=0,linetype=2,linewidth=.35)+geom_linerange(aes(xmin=lo,xmax=hi),linewidth=.42)+geom_point(aes(shape=q<.05),size=1.6)+scale_colour_manual(values=c(coral,blue))+scale_shape_manual(values=c(1,16),guide="none")+labs(x="T4.1 difference (log2[1 + CPM])",y=NULL,tag="b",colour=NULL)+theme(legend.position="top")
sup3=(fsa3+fsb3)+plot_layout(widths=c(.92,1.08))
emit("S3",sup3,4.34)
if(exists("sup2")){
 pdf("report/cohort_inventory.pdf",width=7.48,height=6.95,useDingbats=FALSE,family="Helvetica")
 for(g in list(fig1,fig2,fig3,fig4,fs1,sup2,sup3))print(g)
 dev.off()
}
