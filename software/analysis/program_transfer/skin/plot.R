source('../../HiMOHub_palette.R')
p=himohub_palette$categorical
s=read.delim('scores.tsv',colClasses='character')
s$SK1=as.numeric(s$SK1)
z=subset(s,source=='201827'&arm=='Secukinumab'&day%in%c('0','84'))
w=reshape(z[,c('person','SK1','site','day')]|>transform(time=paste0(site,day))|>subset(select=c(person,time,SK1)),direction='wide',idvar='person',timevar='time')
w=na.omit(w)
dx=w$SK1.L84-w$SK1.N0
dy=w$SK1.L84-w$SK1.N84
hi=dx<=0 & dy>0
stopifnot(sum(hi)==20,length(hi)==33)
r=read.delim('reference.tsv',colClasses='character')
r=subset(r,day=='84'&program=='SK1'&arm!='Placebo'&contrast%in%c('Lt-N0','Lt-Nt','Lt-H'))
r=r[order(r$source,match(r$contrast,c('Lt-N0','Lt-Nt','Lt-H'))),]
r$effect=as.numeric(r$effect);r$low=as.numeric(r$low);r$high=as.numeric(r$high)
draw=function(){
 ink='#1C3545';gray='#516976';faint='#DFE7EB'
 par(mar=c(1,3.7,.9,1),xaxs='i',yaxs='i',family='sans',fg=ink,col=ink,col.axis=gray,cex.axis=.85,mgp=c(2.3,.55,0),tcl=-.18)
 plot.new()
 text(0,.97,'Residual SK1 signal at week 12 depends on the reference',adj=c(0,1),font=2,cex=1.45)
 text(.001,.45,'SK1   /   SERPINB4, PI3, SERPINB3 and 27 other genes   /   Mean within-sample expression percentile',adj=c(0,1),cex=.92,col=gray)
 par(mar=c(3.8,4.1,5,1))
 xl=range(c(-25,18,dx-2,dx+2));yl=range(c(-8,24,dy-2,dy+2))
 plot(dx,dy,xlim=xl,ylim=yl,type='n',axes=FALSE,xlab='Lesion minus baseline nonlesional skin',ylab='Lesion minus week 12 nonlesional skin')
 rect(xl[1],0,0,yl[2],col='#EAF3F9',border=NA)
 axis(1,col=faint);axis(2,las=1,col=faint)
 abline(h=0,v=0,lty=2,col=gray)
 points(dx,dy,pch=21,bg=ifelse(hi,p[8],p[4]),col='white',lwd=.7,cex=1.34)
 mtext('A    The same 33 patients',3,line=2.8,adj=0,cex=1.04,font=2)
 mtext('Secukinumab    /    GSE201827',3,line=1.4,adj=0,cex=.87,col=gray)
 mtext('20 of 33 lie in the shaded quadrant',3,line=.25,adj=0,col=p[8],cex=.74)
 par(mar=c(3.8,10.9,5,1))
 yy=c(6.4,5.45,4.5,2.5,1.55)
 plot(0,type='n',xlim=c(-11.5,19.5),ylim=c(.5,7.9),axes=FALSE,xlab='Week 12 lesion minus reference',ylab='')
 axis(1,at=seq(-10,15,5),col=faint)
 mtext('B    Residual signal',3,line=2.8,adj=0,cex=1.04,font=2)
 mtext('Mean difference and 95% CI',3,line=1.4,adj=0,cex=.87,col=gray)
 abline(v=0,lty=2,col=gray);abline(h=yy,col=faint)
 cc=c(p[1],p[5],p[8],p[1],p[8])
 for(i in seq_along(yy)){
  text(-12.3,yy[i],c('Baseline nonlesional','Week 12 nonlesional','Healthy skin','Baseline nonlesional','Healthy skin')[i],xpd=NA,adj=1,cex=.83)
  segments(r$low[i],yy[i],r$high[i],yy[i],lwd=2,col=cc[i])
  points(r$effect[i],yy[i],pch=21,bg=cc[i],col='white',cex=1.36)
  text(r$effect[i],yy[i]+.31,sprintf('%+.1f',r$effect[i]),cex=.8)
 }
 text(-26,c(7.35,3.5),c('Secukinumab   /   GSE201827     33 patients, 17 controls','Brodalumab     /   GSE268958     33 patients, 19 controls'),xpd=NA,adj=0,font=2,cex=.84)
}
for(fmt in c('pdf','png')){
 if(fmt=='pdf')cairo_pdf('reference.pdf',width=11,height=5.9)else png('reference.png',width=1760,height=944,res=160,type='cairo')
 layout(matrix(c(1,1,2,3),nrow=2,byrow=T),heights=c(.16,.84),widths=c(1,1.15))
 par(mar=c(0,0,0,0))
 draw()
 dev.off()
}
