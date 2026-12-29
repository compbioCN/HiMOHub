# Plot pre-aggregated embedding coordinates. All positions below are in physical inches.
source("atlas_fonts.R")
suppressPackageStartupMessages({library(grid); library(data.table)})
setDTthreads(3L)
source("../../HiMOHub_palette.R")
pal <- himohub_palette
ink <- himohub_figure_style$text_colour
font <- himohub_figure_style$family
major <- fread("../names/major.tsv")[, .(lineage, label)]
assigned <- fread("../release/clusters.tsv",colClasses=list(character="cluster"))[
  lineage %chin% major$lineage & !endsWith(cluster,".00") &
  kind %chin% c("named_cluster","provisional_cluster") &
  !is.na(name) & nzchar(trimws(name)) &
  !grepl("unassigned|unknown|unresolved|unclassified|undetermined",name,ignore.case=TRUE)]
named <- assigned[kind=="named_cluster" & confidence %chin% c("high","moderate")]
stopifnot(!anyDuplicated(named$cluster),setequal(named$lineage,major$lineage),
          nrow(named)==258L,sum(named$n)==23031807)
full_names <- setNames(major$label,major$lineage)
brief <- full_names
brief[c("NK","ILC","Plasma","MonoMac","DC","HSPC","Platelet","OPC","Glia")] <-
  c("NK cells","ILCs","Plasma cells","Monocytes / macrophages","DCs","HSPCs",
    "Platelets / MKs","OPCs","Peripheral and\nother glia")
# Match the reference palette wherever an exact cell family is present.
colors <- c(T="#C7AED5",B="#EA945A",NK="#726BAE",ILC="#AA68AA",Plasma="#F5BC6E",
  MonoMac="#8AB6D6",DC="#276D9F",Mast="#6488B9",Neutrophil="#78C4D4",
  Basophil="#485A9C",Eosinophil="#4994BA",HSPC="#BD7090",Erythroid="#BC454C",
  Platelet="#E5948E",Epithelial="#E05F48",Endothelial="#86A667",Fibroblast="#60A897",
  Mural="#ACD48A",Mesothelial="#208478",Adipocyte="#C6A550",Hepatocyte="#BC632E",
  Cholangiocyte="#D88778",Stellate="#3C835D",Cardiomyocyte="#9F415C",Chondrocyte="#44959B",
  Odontoblast="#837635",Melanocyte="#8D5A44",Neuron="#A064B3",Astrocyte="#65BCCD",
  Oligodendrocyte="#4C70A2",OPC="#7C94D7",Microglia="#2E828C",Glia="#915C84")
ct <- c(T="T",B="B cells",NK="NK",Plasma="Plasma cells", MonoMac="Myeloid cells",
        Mast="Mast cells", Epithelial="Epithelial cells", Endothelial="Endothelial cells",
        Fibroblast="Fibroblasts",Mural="Mural cells")
colors[names(ct)] <- pal$cell_type[ct]
num <- function(n) format(n, big.mark=",",scientific=FALSE,trim=TRUE)
inch <- function(x) unit(x,"inches")
style <- function(size, face=1, color=ink) gpar(fontfamily=font,fontsize=size,fontface=face,col=color,lineheight=1.02)
txt <- function(s,x,y,size=11,face=1,col=ink,align="center",rot=0) {
  grid.text(s,inch(x),inch(y),just=c(align,"center"),gp=style(size,face,col),rot=rot)
}
width <- function(s,size,face=1) {
  pushViewport(viewport(gp=style(size,face)))
  on.exit(popViewport())
  convertWidth(stringWidth(s),"inches",valueOnly=TRUE)
}
seg <- function(x0,y0,x1,y1,col=ink,lwd=0.8,arrow=NULL) {
  grid.segments(inch(x0),inch(y0),inch(x1),inch(y1),gp=gpar(col=col,lwd=lwd,fill=col),arrow=arrow)
}
fillbox <- function(x,y,w,h,col) {
  grid.rect(inch(x),inch(y),width=inch(w),height=inch(h),gp=gpar(col=NA,fill=col))
}
putmap <- function(r,p) grid.raster(r,inch(p$cx),inch(p$cy),width=inch(p$w),height=inch(p$h),interpolate=TRUE)
axes <- function(x,y,len=.45,size=10) {
  seg(c(x,x),c(y,y),c(x+len,x),c(y,y+len),lwd=1.12,
      arrow=arrow(length=inch(.053),type="closed",angle=22))
  txt("UMAP 1",x+len*.54,y-.117,size)
  txt("UMAP 2",x-.121,y+len*.54,size,rot=90)
}
heading <- function(letter,title,N,x,y,maxw,size=15) {
  letter_size <- himohub_figure_style$size_pt[["tag"]]
  letter_offset <- .27
  amount <- paste0(" (",num(N),")")
  while(width(title,size,2)+width(amount,size*.82)+letter_offset>maxw && size>=10)size<-size-.3
  txt(letter,x,y,letter_size,2,ink,"left")
  txt(title,x+letter_offset,y,size,2,ink,"left")
  txt(amount,x+letter_offset+width(title,size,2)+.02,y-.006,size*.82,1,ink,"left")
}
# A shared x/y scale preserves the shape of the input coordinate system.
domain <- function(d) {
  a <- min(d$x); b <- min(d$y)
  list(x=a,y=b,w=max(d$x)-a+1L,h=max(d$y)-b+1L)
}
frame <- function(e,x,y,w,h,pad=.05) {
  f <- min((w-2*pad)/e$w,(h-2*pad)/e$h)
  list(cx=x+w/2,cy=y+h/2,w=e$w*f,h=e$h*f,unit=f)
}
as_map <- function(z,cols,w,h,bg="white"){
  v <- rep(bg,w*h)
  v[z$X+1L+(h-1L-z$Y)*w] <- cols
  as.raster(matrix(v,nrow=h,byrow=TRUE))
}
prepare <- function(d,by,palette,e=domain(d)) {
  z <- d[,.(n=sum(as.numeric(n))),by=c("x","y",by)]
  setnames(z,by,"id")
  z[, `:=`(X=x-e$x,Y=y-e$y)]
  stopifnot(all(as.character(z$id)%in%names(palette)))
  c <- t(col2rgb(palette[as.character(z$id)]))
  z[, `:=`(r=n*c[,1],g=n*c[,2],b=n*c[,3])]
  p <- z[,.(n=sum(n),r=sum(r),g=sum(g),b=sum(b)),by=.(X,Y)]
  # Count-weighted mixtures preserve the contribution of every lineage at shared coordinates.
  den <- max(1,unname(quantile(p$n,.975)))
  alpha <- if(den>10) .09+.91*pmin(1,log1p(p$n/3)/log1p(den/3)) else .33+.67*pmin(1,p$n/den)^.26
  tone <- function(w) pmin(255,pmax(0,(1-alpha)*255+alpha*w/p$n))
  pix <- rgb(tone(p$r),tone(p$g),tone(p$b),maxColorValue=255)
  img <- as_map(p,pix,e$w,e$h)
  q <- max(2L,round(max(e$w,e$h)/50))
  a <- z[,.(s=sum(n),xx=weighted.mean(X+.5,n),yy=weighted.mean(Y+.5,n)),
          by=.(id,xxi=X%/%q,yyi=Y%/%q)]
  a[,total:=sum(s),by=.(xxi,yyi)]
  a[,score:=s*(.12+.88*s/total)]
  a[,count:=sum(s),by=id]
  if(by=="lineage") {
    # Prefer a dense area near the lineage centroid, avoiding isolated UMAP vertices.
    a[, `:=`(mx=weighted.mean(xx,s),my=weighted.mean(yy,s)),by=id]
    r <- .085*max(e$w,e$h)
    a[,score:=sqrt(s)*(.12+.88*s/total)/(1+((xx-mx)^2+(yy-my)^2)/r^2)]
  }
  setorderv(a,c("id","score","s","xxi","yyi"),c(1L,-1L,-1L,1L,1L))
  anchor <- a[!duplicated(id),.(id,xx,yy,count)]
  list(img=img,pix=p[,.(X,Y,n)],point_color=pix,e=e,anchor=anchor)
}
# Deterministic search for clear label positions. Compact labels can sit over their mode.
# Longer labels preferentially occupy whitespace and point to a local concentration peak.
draw_local <- function(a,p) {
  if(nrow(a$pix)>16000L) return(putmap(a$img,p))
  pts <- a$pix
  r0 <- max(.0058,min(.022,.42/sqrt(nrow(pts))))
  radii <- r0*(1+.16*log2(pmin(6,pts$n)))
  grid.circle(inch(p$cx-p$w/2+(pts$X+.5)*p$unit),
              inch(p$cy-p$h/2+(pts$Y+.5)*p$unit),r=inch(radii),
              gp=gpar(col=NA,fill=a$point_color))
}
labelmap <- function(a,p,bounds,labels,size=11,number=FALSE) {
  v <- copy(a$anchor)
  v[, `:=`(ax=p$cx-p$w/2+xx*p$unit,ay=p$cy-p$h/2+yy*p$unit)]
  v[, target:=labels[as.character(id)]]
  stopifnot(!anyNA(v$target))
  v[, w:=width(target,size,if(number)2 else 1)+if(number).055 else .088]
  if(number) v[,w:=pmax(.17,w)]
  v[, h:=(size/72)*(ifelse(grepl("\n",target,fixed=TRUE),2.06,1.13))+.024]
  v[, `:=`(lx=NA_real_,ly=NA_real_)]
  # Occupancy image and prefix sums for fast text-box queries.
  sub <- max(1L,round(max(a$e$w,a$e$h)/235))
  z <- a$pix
  W <- ceiling(a$e$w/sub); H <- ceiling(a$e$h/sub)
  image <- matrix(0,W+1L,H+1L)
  im <- z[,.(s=sum(n)),by=.(u=X%/%sub+2L,v=Y%/%sub+2L)]
  image[cbind(im$u,im$v)] <- pmin(1,(im$s/max(1,quantile(im$s,.95)))^.42)
  cs <- t(apply(apply(image,2,cumsum),1,cumsum))
  f <- function(x,y)cs[cbind(pmax(1,pmin(W+1,x)),pmax(1,pmin(H+1,y)))]
  occupancy <- function(x,y,w,h) {
    x <- (x-(p$cx-p$w/2))/(p$unit*sub)
    y <- (y-(p$cy-p$h/2))/(p$unit*sub)
    w <- w/(p$unit*sub); h <- h/(p$unit*sub)
    a <- floor(x-w/2)+1; b <- ceiling(x+w/2)+1
    c <- floor(y-h/2)+1; d <- ceiling(y+h/2)+1
    (f(b,d)+f(a,c)-f(a,d)-f(b,c))/((b-a)*(d-c))
  }
  ang <- rep(seq(0,2*pi,length.out=29)[-29],each=13)
  radius <- rep(seq(.04,if(number).66 else 1.37,length.out=13),28)
  # Dense neighborhoods are resolved before isolated groups.
  nearby <- as.matrix(dist(cbind(v$ax,v$ay)))
  setindex(v,NULL)
  priority <- order(-rowSums(nearby<if(number).40 else .90),-v$w,-v$count)
  margin <- if(number).012 else .025
  for(i in priority) {
    w <- v$w[i]; h <- v$h[i]; x <- v$ax[i]; y <- v$ay[i]
    X <- x+c(0,cos(ang)*radius); Y <- y+c(0,sin(ang)*radius)
    X <- pmax(bounds[1]+w/2,pmin(bounds[2]-w/2,X))
    Y <- pmax(bounds[3]+h/2,pmin(bounds[4]-h/2,Y))
    dx <- X-x; dy <- Y-y
    dst <- sqrt(dx^2+dy^2)
    cost <- dst+.35*dst^2
    if(!number) {
      cost <- cost+1.35*occupancy(X,Y,w,h)+.05*(dst>0)
      if(v$count[i]/sum(v$count)>.029)cost<-cost+.84*(dst>.018)
      if(v$count[i]/sum(v$count)<.014)
        cost <- cost+1.25*(abs(dx)<w/2+.16 & abs(dy)<h/2+.16)
    } else if(v$count[i]<80 || v$count[i]/sum(v$count)<.006) {
      cost <- cost+.33*(dst<.18)
    }
    for(j in seq_len(nrow(v))) if(i!=j) {
      hit <- abs(X-v$ax[j])<w/2+.03 & abs(Y-v$ay[j])<h/2+.03
      cost <- cost + hit*(if(number).18 else 1.06)
      if(is.na(v$lx[j]))next
      if(!number){
        for(t0 in c(.30,.58,.81)){
          cost <- cost+.64*(abs(x+t0*dx-v$lx[j])<v$w[j]/2 & abs(y+t0*dy-v$ly[j])<v$h[j]/2)
          cost <- cost+.64*(abs(X-(v$ax[j]+t0*(v$lx[j]-v$ax[j])))<w/2 &
                           abs(Y-(v$ay[j]+t0*(v$ly[j]-v$ay[j])))<h/2)
        }
      }
      overlap <- abs(X-v$lx[j])<(w+v$w[j])/2+margin & abs(Y-v$ly[j])<(h+v$h[j])/2+margin
      cost <- cost+overlap*1000
      rx <- v$lx[j]-v$ax[j];ry <- v$ly[j]-v$ay[j]
      if(rx^2+ry^2>0.01) {
        det <- dx*ry-dy*rx
        s <- ((v$ax[j]-x)*ry-(v$ay[j]-y)*rx)/det
        t <- ((v$ax[j]-x)*dy-(v$ay[j]-y)*dx)/det
        cross <- is.finite(s)&is.finite(t)&s>.015&s<1&t>.015&t<1
        cost <- cost+.82*cross
      }
    }
    cost <- cost+1000*(X-w/2<bounds[1]+.6 & Y-h/2<bounds[3]+.65)
    k <- which.min(cost)
    if(cost[k]>=100) warning("Potential label collision for ",v$target[i])
    v$lx[i] <- X[k];v$ly[i] <- Y[k]
  }
  # Refine leader placement in the narrow gap between liver and neural populations.
  # Only label text moves, and only when the same landmarks occupy this part of the page.
  if(!number) {
    nudge <- function(id,ax,ay,x,y) {
      i <- which(v$id==id)
      if(!length(i) || abs(v$ax[i]-ax)>.21 || abs(v$ay[i]-ay)>.21)return(invisible(NULL))
      taken <- abs(v$lx-x)<(v$w+v$w[i])/2+.02 & abs(v$ly-y)<(v$h+v$h[i])/2+.02
      if(!any(taken[-i])) {
        set(v,i=i,j="lx",value=x)
        set(v,i=i,j="ly",value=y)
      }
    }
    nudge("Hepatocyte",6.12,4.81,5.70,5.26)
    nudge("OPC",6.45,5.40,6.66,5.75)
    nudge("Cholangiocyte",6.00,4.48,6.31,4.60)
    nudge("Endothelial",4.08,3.55,3.62,2.62)
  }
  d <- sqrt((v$lx-v$ax)^2+(v$ly-v$ay)^2)
  edge <- pmin((v$w/2)/pmax(.00001,abs(v$lx-v$ax)),(v$h/2)/pmax(.00001,abs(v$ly-v$ay)))
  long <- which(edge<.85)
  if(length(long)) {
    fin <- pmax(.01,1-edge[long])
    ex <- v$ax[long]+(v$lx[long]-v$ax[long])*fin
    ey <- v$ay[long]+(v$ly[long]-v$ay[long])*fin
    seg(v$ax[long],v$ay[long],ex,ey,"#FFFFFFCA",1.65)
    seg(v$ax[long],v$ay[long],ex,ey,"#3B4754",.64)
    grid.circle(inch(v$ax[long]),inch(v$ay[long]),r=inch(.014),gp=gpar(fill="#28384B",col=NA))
  }
  if(number) {
    grid.circle(inch(v$lx),inch(v$ly),r=inch(ifelse(nchar(v$target)>1,.091,.080)),
                gp=gpar(fill="#FFFFFFDB",col=NA))
    txt(v$target,v$lx,v$ly,size,2)
  } else {
    # A narrow white halo preserves legibility over dense pixels.
    for(phi in seq(0,2*pi,length.out=9)[-9])
      txt(v$target,v$lx+.011*cos(phi),v$ly+.011*sin(phi),size,col="#FFFFFFF3")
    txt(v$target,v$lx,v$ly,size)
  }
  v
}

read_grid <- function(path,sub=FALSE){
  names <- c("x","y","lineage","n",if(sub)"cluster"else c("mode","arm"))
  d <- fread(path,select=names,na.strings=NULL,showProgress=FALSE,
             colClasses=list(character=intersect(names,c("lineage","cluster","mode","arm"))))
  stopifnot(all(names%in%colnames(d)),nrow(d)>0,all(is.finite(d$n)),all(d$n>=0),
            all(d$n==floor(d$n)),all(is.finite(d$x)),all(is.finite(d$y)))
  # Subset before domains, label anchors, denominators, backgrounds and RGB blending.
  d <- d[n>0 & lineage %chin% major$lineage]
  if(sub) {
    d <- d[cluster %chin% named$cluster]
    stopifnot(all(d$lineage == named$lineage[match(d$cluster,named$cluster)]))
  }
  expected <- named[,.(profiles=sum(n)),by=lineage]
  actual <- d[,.(profiles=sum(n)),by=lineage]
  stopifnot(setequal(actual$lineage,expected$lineage),
            all(actual$profiles==expected$profiles[match(actual$lineage,expected$lineage)]))
  d[, `:=`(x=as.integer(x),y=as.integer(y))]
  message(path,"   ",num(sum(d$n))," profiles, ",uniqueN(d$lineage)," lineages")
  d
}

plot_global <- function(d,stem="Atlas_global"){
  all0 <- unique(d$lineage)
  if(length(setdiff(all0,names(colors))))stop("Unmapped lineage ",paste(setdiff(all0,names(colors)),collapse=" / "))
  a <- prepare(d,"lineage",colors)
  e <- a$e
  # Small multiples use 3 x 3 original bins and one common scale per million profiles.
  by <- max(1L,round(max(e$w,e$h)/300))
  z <- d[,.(s=sum(as.double(n))),by=.(X=(x-e$x)%/%by,Y=(y-e$y)%/%by,mode,arm)]
  groups <- list(z[mode=="cell"],z[mode=="nucleus"],z[arm=="case"],z[arm=="control"])
  captions <- c("Single cells","Nuclei","Disease","Controls")
  small <- lapply(groups,function(u){
    t0 <- u[,.(n=sum(s)),by=.(X,Y)]
    if(!nrow(t0))stop("An empty small multiple would be misleading")
    t0[,rate:=n/sum(n)*1e6]
    t0
  })
  totals <- c(sum(d$n),vapply(small,function(g)sum(g$n),numeric(1)))
  w <- ceiling(e$w/by); h <- ceiling(e$h/by)
  background <- unique(z[,.(X,Y)])
  # No clipping. White space means zero and the grey silhouette denotes the full atlas.
  peak <- max(vapply(small,function(g)max(g$rate),numeric(1)))
  limit <- 10^floor(log10(peak))*ceiling(peak/10^floor(log10(peak)))
  transform <- function(v)log1p(v/4)/log1p(limit/4)
  sequence <- colorRampPalette(c("#D9EAF2",pal$groups[1],pal$cell_type["Mast cells"],
                                 pal$categorical[8],"#143B61","#0A1C35"),space="Lab")(256)
  map <- function(v)sequence[1+pmin(255L,round(255*transform(v)))]
  density <- lapply(small,function(g){
    m <- as_map(background,rep("#EDF0F3",nrow(background)),w,h)
    m[cbind(h-g$Y,g$X+1L)] <- map(g$rate)
    m
  })
  W <- 14.30; H <- 7.32
  cairo_pdf(paste0(stem,".pdf"),width=W,height=H,family=font,bg="white",fallback_resolution=360)
  on.exit(dev.off())
  draw_main <- function(standalone=FALSE){
    grid.newpage()
    if (standalone) {
      txt(paste0("Integrated atlas (",num(totals[1]),")"),.17,H-.24,16,2,ink,"left")
    } else heading("A","Integrated atlas",totals[1],.14,H-.24,6.95,16)
    main <- frame(e,.18,.22,6.83,H-.77,.12)
    putmap(a$img,main)
    labels <- brief
    labels['MonoMac'] <- "Monocytes and\nmacrophages"
    lab <- labelmap(a,main,c(.19,7.02,.19,H-.52),labels,11.7)
    axes(.40,.39,.48,10.3)
    lab
  }
  cairo_pdf(paste0(stem,"_main.pdf"),width=7.15,height=H,family=font,bg="white",fallback_resolution=360)
  tryCatch(draw_main(TRUE),finally=dev.off())
  lab <- draw_main()
  for(i in 1:4){
    x <- 7.15+((i-1)%%2)*3.12
    y <- H-.24-((i-1)%/%2)*3.56
    heading(LETTERS[i+1],captions[i],totals[i+1],x,y,3.065,13.8)
    p <- frame(list(w=w,h=h),x,y-3.35,3.055,3.06,.028)
    putmap(density[[i]],p)
  }
  lgx <- 13.58; lgy <- 3.56; lgh <- 2.30
  ramp <- as.raster(matrix(rev(sequence),ncol=1))
  grid.raster(ramp,inch(lgx),inch(lgy),width=inch(.122),height=inch(lgh))
  ticks <- unique(c(0,10^(0:floor(log10(limit))),limit))
  if(length(ticks)>2 && diff(tail(transform(ticks),2))<.072) ticks<-ticks[-(length(ticks)-1)]
  if(length(ticks)>2 && diff(head(transform(ticks),2))<.072) ticks<-ticks[-2]
  ypos <- lgy-lgh/2+lgh*transform(ticks)
  seg(lgx+.058,ypos,lgx+.111,ypos,lwd=.85)
  txt(num(ticks),lgx+.148,ypos,10.6,align="left")
  txt("Profiles per million",lgx-.165,lgy,11.5,rot=90)
  fwrite(data.table(panel=LETTERS[1:5],label=c("Integrated atlas",captions),profiles=totals,
                    grid_bucket=c(1,rep(by,4))),paste0(stem,"_panels.tsv"),sep="\t")
  fwrite(data.table(lineage=lab$id,label=unname(full_names[lab$id]),profiles=lab$count,
                    color=unname(colors[lab$id]),x=lab$xx+e$x-.5,y=lab$yy+e$y-.5),
         paste0(stem,"_lineages.tsv"),sep="\t")
  invisible(TRUE)
}

sub_colors <- function(lineage,k){
  first <- colors[lineage]
  bank <- unique(c(first,pal$categorical[c(1,4,5,8,13,9,7,2,6,15,12,10,16,11)],
                   "#AB628B","#A76435","#485787","#408C74","#CC6383",
                   "#87933C","#0B9093","#9974B8","#D5A657","#41709A",
                   "#B14347","#9F6E4B","#99B8CA","#4A735A","#9F3F72"))
  if(k>length(bank))bank <- c(bank,hcl.colors(k-length(bank),"Dark 3"))
  out<-bank[1]
  # Avoid near-identical adjacent legend colors.
  while(length(out)<k) {
    x <- t(col2rgb(bank))
    sel <- match(tail(out,1),bank)
    dist <- rowSums((sweep(x,2,x[sel,]))^2)
    cand <- which(!bank%in%out & dist>3500)
    if(!length(cand))cand <- which(!bank%in%out)
    out<-c(out,bank[cand[1]])
  }
  unname(out)
}
# Use complete curated labels whenever the column permits.
compact_names <- function(z) {
  z <- gsub("monocytes and macrophages","monocytes / macrophages",z,fixed=TRUE)
  z <- gsub("oligodendrocyte precursors","OPCs",z,fixed=TRUE)
  z <- gsub("natural killer","NK",z,fixed=TRUE)
  z <- gsub("hematopoietic progenitors","HSPCs",z,fixed=TRUE)
  z <- gsub("dendritic cells","DCs",z,fixed=TRUE)
  z <- gsub("innate lymphoid cells","ILCs",z,fixed=TRUE)
  z <- gsub("platelets and megakaryocytes","platelets / MKs",z,fixed=TRUE)
  z
}
pack_pages <- function(n){
  if(n<=6)return(n)
  m <- floor(n/4);r <- n-4*m
  if(r==0)rep(4,m) else if(r==1) c(rep(4,m-1),5) else if(r==2)c(rep(4,m-1),6) else c(rep(4,m),3)
}
legend_names <- function(nm,cols,x,y,w,h,ids=seq_along(nm)){
  count <- length(nm)
  sz <- min(11.65,h*72/max(1,count)/1.20)
  text_left <- .398
  nm <- trimws(nm)
  ii <- width(nm,sz)>w-text_left
  nm[ii] <- compact_names(nm[ii])
  while(any(width(nm,sz)>w-text_left) && sz>9.6)sz<-sz-.2
  # Wrap unusually long names without dropping the discriminating gene.
  lines <- nm
  for(i in which(width(nm,sz)>w-text_left)){
    v <- strsplit(nm[i]," ",fixed=TRUE)[[1]]
    if(length(v)<2)next
    a <- sapply(seq_along(v),function(j)paste(v[seq_len(j)],collapse=" "))
    j <- max(1,which(width(a,sz)<w-text_left))
    if(j<length(v))lines[i] <- paste0(a[j],"\n",paste(v[-seq_len(j)],collapse=" "))
  }
  k <- ifelse(grepl("\n",lines,fixed=TRUE),2L,1L)
  sz <- min(sz,h*72/sum(k+.22))
  if(sz<9)stop("Legend needs more space at publication size")
  step <- min(sz/72*1.46,h/sum(k))
  heights <- k*step
  pos <- y+sum(heights)/2-cumsum(heights)+heights/2
  if(any(width(lines,sz)>w-text_left+.015))warning("Subtype legend exceeds reserved column")
  fillbox(x+.053,pos,.102,.102,cols)
  txt(as.character(ids),x+.326,pos,max(9,sz*.94),2,align="right")
  txt(lines,x+text_left,pos,sz,align="left")
  list(text=gsub("\n"," ",lines,fixed=TRUE),size=sz)
}
plot_sub <- function(d,s,stem="Atlas_subtypes"){
  stopifnot(all(c("lineage","cluster","name","confidence","kind")%in%names(s)),
            setequal(s$cluster,named$cluster))
  d <- d[cluster %chin% s$cluster]
  s[,cluster:=as.character(cluster)]
  stopifnot(!anyDuplicated(s[,.(lineage,cluster)]))
  d[,cluster:=as.character(cluster)]
  key <- d[,.(count=sum(as.double(n))),by=.(lineage,cluster)]
  key <- s[,.(lineage,cluster,name,confidence,kind)][key,on=.(lineage,cluster)]
  if(any(is.na(key$name)|key$name==""))stop("Some plotted subtypes lack a name")
  stopifnot(setequal(key$cluster,s$cluster),all(key$count==s$n[match(key$cluster,s$cluster)]))
  setorderv(key,c("lineage","count","cluster"),c(1,-1,1))
  key[,rank:=seq_len(.N),by=lineage]
  idx <- key[,.(nc=.N,total=sum(count)),by=lineage]
  setorderv(idx,c("nc","total"),c(-1,-1))
  # Allocate a full-width panel to a large family, sharing its page with two smaller families.
  page_index <- list()
  pool <- seq_len(nrow(idx))
  while(length(pool)>=6L && idx$nc[pool[1]]>25L && sum(idx$nc[pool]<=25L)>=2L) {
    start <- c(pool[1],head(pool[idx$nc[pool]<=25L],2))
    page_index[[length(page_index)+1L]] <- start
    pool <- setdiff(pool,start)
  }
  pages <- pack_pages(length(pool))
  for(i in seq_along(pages)) {
    page_index[[length(page_index)+1L]] <- head(pool,pages[i])
    pool <- tail(pool,-pages[i])
  }
  stopifnot(all(sort(unlist(page_index))==seq_len(nrow(idx))))
  W <- 14.50;H <- 10.2
  cairo_pdf(paste0(stem,".pdf"),width=W,height=H,family=font,bg="white",fallback_resolution=360,onefile=TRUE)
  on.exit(dev.off())
  for(page in seq_along(page_index)){
    slots <- page_index[[page]]
    n <- length(slots)
    grid.newpage()
    nr <- ceiling(n/2); ph <- (H-.16)/nr
    for(j in seq_len(n)){
      code <- idx$lineage[slots[j]]
      k <- key[lineage==code]
      # Keep the original cluster color key even as the displayed cohort narrows.
      family <- assigned[lineage==code][order(-n,cluster)]
      cols <- setNames(sub_colors(code,nrow(family)),family$cluster)[k$cluster]
      z <- d[lineage==code]
      a <- prepare(z,"cluster",cols)
      broad <- n==3L && idx$nc[slots[1]]>25L
      full <- broad && j==1L
      xpos <- if(full)0 else if(broad)j-2L else if(j==n && n%%2==1).5 else (j-1)%%2
      ox <- .16+xpos*7.15
      top <- H-.07-(if(broad)as.integer(j>1L)else (j-1)%/%2)*ph
      title <- if(code%in%names(full_names))full_names[code]else code
      heading(LETTERS[j],title,sum(k$count),ox,top-.23,6.97,14.1)
      hh <- ph-.66;ww <- if(full)4.51 else 3.68
      cy <- top-.51-hh/2
      p <- frame(a$e,ox+.07,cy-hh/2,ww-.08,hh,.12)
      px <- p$cx-p$w/2+(a$pix$X+.5)*p$unit
      py <- p$cy-p$h/2+(a$pix$Y+.5)*p$unit
      if(any(px < ox+.64 & py < cy-hh/2+.63)){
        p <- frame(a$e,ox+.07,cy-hh/2+.53,ww-.08,hh-.53,.12)
      }
      draw_local(a,p)
      bounds <- c(ox+.09,ox+ww,cy-hh/2+.05,cy+hh/2-.03)
      labelmap(a,p,bounds,setNames(as.character(k$rank),k$cluster),9.6,TRUE)
      axes(ox+.225,cy-hh/2+.215,.40,10)
      nc <- if(full) min(3L,ceiling(nrow(k)/24)) else 1L
      block <- if(full)(14.05-ww-.12)/nc else 3.24
      groups <- split(seq_len(nrow(k)),ceiling(seq_len(nrow(k))/ceiling(nrow(k)/nc)))
      used <- lapply(seq_along(groups),function(z){
        ids <- groups[[z]]
        a <- legend_names(k$name[ids],cols[ids],ox+ww+.13+(z-1)*block,cy,block-.10,hh-.10,as.character(k$rank[ids]))
        data.table(txt=a$text,pt=round(a$size,1))
      })
      used <- rbindlist(used)
      key[lineage==code,`:=`(sheet=page,panel=LETTERS[j],printed_name=used$txt,
                          color=unname(cols),type_pt=used$pt)]
      message("Sheet ",page,LETTERS[j],"  ",code,"  ",nrow(k)," clusters, ",num(sum(k$count))," profiles")
    }
  }
  setorderv(key,c("sheet","panel","rank"))
  fwrite(key,paste0(stem,"_key.tsv"),sep="\t")
  invisible(TRUE)
}
