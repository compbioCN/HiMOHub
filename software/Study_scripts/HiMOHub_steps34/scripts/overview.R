source("scripts/HiMOHub_palette.R")
library(grid)
p=himohub_palette
ink='#193753';quiet='#576E80';blue='#276D9F';teal='#60A897';orange=p$groups[3];sky=p$groups[1];line='#DDE7EE'
read=function(f)read.delim(file.path('integration',f),check.names=F,quote='',stringsAsFactors=F)
co=read('summary.tsv');kd=subset(read('kidney.tsv'),q<.05);cand=read('candidates.tsv')
mb=read('bulk.tsv.gz');mb=mb[mb$gene%in%cand$gene,]
stopifnot(nrow(cand)==104,nrow(kd)==12)
tt=function(x,y,s,fs=11,col=ink,b=F,j='left') grid.text(s,x/1200,1-y/880,just=c(j,'center'),gp=gpar(fontsize=fs,fontfamily="sans",fontface=if(b)'bold'else'plain',col=col))
rr=function(x,y,w,h,fill)grid.rect(x/1200,1-y/880,w/1200,h/880,just=c('left','top'),gp=gpar(fill=fill,col=NA))
circle=function(x,y,r,col)grid.circle(x/1200,1-y/880,r/1200,gp=gpar(fill=col,col=NA))
fig=function(){
 grid.newpage();rr(0,0,1200,880,"white");rr(0,0,1200,7,blue)
 tt(44,41,"HiMOHub    /    HUMAN INFLAMMATION                                     EXPLORATORY ANALYSIS     01",11,blue,T)
 tt(44,80,"Which tissue signals recur across studies?",26,ink,T)
 tt(44,115,"The analysis required agreement within each disease before comparing diseases. All thresholds use BH-adjusted P < 0.05.",12,quiet)
 rr(44,140,1112,1,line)
 tt(44,172,"A    Replication in two bulk cohorts",16,ink,T)
 tt(44,199,"Numbers show replicated genes out of all genes tested in both studies.",10,quiet)
 lab=c('RA  /  synovium','Crohn’s  /  colon','UC  /  colon','Psoriasis  /  skin','Periodontitis  /  gingiva')
 for(i in 1:5){
  y=240+(i-1)*42
  tt(44,y,lab[i],11,ink,T)
  rr(222,y-8,228,16,'#EEF3F7')
  rr(222,y-8,228*(co$bh05[i]/co$common[i])/.45,16,blue)
  tt(465,y,sprintf("%s / %s",format(co$bh05[i],big.mark=','),format(co$common[i],big.mark=',')),10)
 }
 for(i in 0:3)tt(222+76*i,436,paste0(15*i,'%'),9,quiet,F,'center')
 rr(44,465,523,1,line)
 tt(44,501,"B    Sensitivity to disease selection",16,ink,T)
 for(i in 1:3){
  y=552+68*(i-1)
  tt(44,y,c('1,351','104','0')[i],23,c(blue,teal,orange)[i],T)
  tt(151,y-8,c('Genes supported in at least two of five diseases','Candidates retained after each single omission','Of the 104, genes passing after both IBD')[i],11,ink,T)
  tt(151,y+12,c('19,961 genes were evaluated across disease pairs.','The two IBD diagnoses also counted as one site in a separate test.','diagnoses were removed together.')[i],10,quiet)
 }
 tt(44,746,"The 104 candidates depend on which tissues were studied.",11,ink,T)
 tt(44,768,"Their relevance beyond gut and skin remains uncertain.",11,quiet)
 rr(595,162,1,613,line)
 tt(623,172,"C    Lupus nephritis in glomeruli",16,ink,T)
 tt(623,199,"12 of 305 genes agreed across bulk and both spatial assays.",10,quiet)
 for(i in 1:3)tt(828+(i-1)*122,239,c('Bulk','Xenium','DSP')[i],11,ink,T,'center')
 for(j in 1:nrow(kd)){
  y=273+(j-1)*34
  if(j%%2)rr(618,y-16,538,32,'#F5F8FB')
  tt(631,y,kd$gene[j],11,ink,T)
  for(i in 1:3){
   z=kd[j,1+i];pv=kd[j,4+i]
   circle(828+(i-1)*122,y,3+sqrt(min(-log10(pv),12))*2.05,if(z>0)orange else blue)
  }
 }
 circle(633,691,6,orange);tt(647,691,'Higher',10)
 circle(734,691,6,blue);tt(748,691,'Lower',10)
 tt(834,691,'Dot size reflects nominal P.',10,quiet)
 tt(623,726,"All 12 directions held after removing six samples linked",11,ink,T)
 tt(623,746,"to ambiguous biopsy identifiers in Xenium.",11,ink,T)
 tt(623,768,"The control groups differ across technologies.",11,quiet)
 rr(44,801,1112,1,line)
 tt(44,825,"RA, rheumatoid arthritis. UC, ulcerative colitis. IBD, inflammatory bowel disease. DSP, digital spatial profiling.",10,quiet)
 tt(44,851,"Data and model identifiers are in integration/design.tsv and integration/kidney.tsv. Clinical response prediction was not evaluated.",9,quiet)
}
cairo_pdf("report/HiMOHub_evidence.pdf",width=1200/72,height=880/72);fig();dev.off()
png("report/HiMOHub_evidence.png",width=1920,height=1408,res=115.2,type='cairo');fig();dev.off()
