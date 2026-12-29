#!/usr/bin/env Rscript
# Run from program_transfer. Base R only. Audit estimates derived from archived
# scores, with source pseudobulk tables supplying covariates for IR_Epithelial_05.
options(stringsAsFactors=FALSE, digits=15, warn=2)
readtab <- function(path) read.delim(path, quote="", comment.char="", check.names=FALSE,
                                     na.strings=c("", "NA"), colClasses=c("character"))
one <- function(x) {stopifnot(nrow(x)==1L); x}
number <- function(x) {v <- as.numeric(x); stopifnot(all(is.finite(v))); v}
records <- list()
record <- function(module,id,contrast,method,n1,n0,observed,expected,tol=1e-8) {
    stopifnot(identical(names(observed),names(expected)),length(observed)>0,
              all(is.finite(observed)),all(is.finite(expected)))
    err <- max(abs(observed-expected))
    if(err>tol) {
        print(rbind(observed,expected))
        stop(sprintf("%s / %s / %s max difference %.4g",module,id,contrast,err))
    }
    records[[length(records)+1L]] <<- data.frame(
        module=module,source=id,contrast=contrast,method=method,n1=n1,n0=n0,
        estimate=observed[[1]],reference=expected[[1]],
        lo=unname(observed["lo"]),hi=unname(observed["hi"]),
        checked=paste(names(expected),collapse="|"),max_error=err,tolerance=tol,pass=TRUE)
}
# HC3 variance of the coefficient equals the sum of squared changes from
# deleting each individual. This avoids reusing the Python hat-matrix code.
hc3 <- function(df,formula) {
    X <- model.matrix(formula,df)
    y <- df$score
    fit <- lm.fit(X,y)
    stopifnot(fit$rank==ncol(X),fit$df.residual>2,which(colnames(X)=="case")==2L)
    b <- unname(fit$coefficients["case"])
    deleted <- vapply(seq_len(nrow(df)), function(k)
        unname(lm.fit(X[-k,,drop=FALSE],y[-k])$coefficients["case"]), numeric(1))
    stopifnot(all(is.finite(deleted)))
    se <- sqrt(sum((deleted-b)^2))
    d <- qt(.975,fit$df.residual)*se
    c(beta=b,lo=b-d,hi=b+d,se=se,p=2*pt(-abs(b/se),fit$df.residual),
      loo_min=min(deleted),loo_max=max(deleted))
}
compare <- function(module,id,label,method,df,formula,target,extra=NULL) {
    target <- one(target)
    n1 <- sum(df$case); n0 <- nrow(df)-n1
    stopifnot(n1==number(target$n1),n0==number(target$n0))
    b <- hc3(df,formula)
    if(!is.null(extra)) b["adjusted_beta"] <- unname(coef(lm(extra,data=df))["case"])
    expected <- vapply(target[names(b)],number,numeric(1))
    record(module,id,label,method,n1,n0,b,expected)
}

focus <- "IR_Epithelial_05"
manifest <- readtab("atlas/inputs.tsv")
inputs <- function(job,name) {
    path <- one(manifest[manifest$job==job & basename(manifest$path)==name,,drop=FALSE])$path
    readtab(file.path("..",path))
}
upstream <- function(job) {
    p <- inputs(job,"pseudobulk.tsv")
    q <- inputs(job,"qc.tsv")
    p <- p[p$lineage=="Epithelial",]
    if(job=="CD_activity") p <- p[p$arm=="control",]
    stopifnot(!anyDuplicated(p$donor),!anyDuplicated(q$donor))
    p$kept <- number(q$kept[match(p$donor,q$donor)])
    p <- p[p$kept>=100 & number(p$cells)>=20 & number(p$umi)>=10000,]
    p$origin <- job
    p
}
states <- readtab("atlas/state_scores.tsv.gz")
states <- states[states$program==focus,]
ref <- readtab("atlas/ileum_states.tsv")
ref <- ref[ref$program==focus,]
for(section in c("A","B")) {
    meta <- if(section=="A") upstream("CD_ileum") else rbind(upstream("CD_ibdverse"),upstream("CD_activity"))
    x <- states[states$subset==section,]
    stopifnot(!anyDuplicated(meta$donor),!anyDuplicated(x$donor),setequal(x$donor,meta$donor))
    x <- merge(x,meta,by="donor")
    if(section=="B") {
        check <- ifelse(x$origin=="CD_activity","uninflamed",ifelse(x$arm=="case","inflamed","normal"))
        stopifnot(all(check==x$state))
    } else stopifnot(all((x$arm=="control")==(x$state=="normal")))
    x$score <- number(x$score)
    x$lib <- log(number(x$umi))
    x$fraction <- qlogis((number(x$cells)+.5)/(x$kept+1))
    form <- if(section=="A") score ~ case+sex else score ~ case+factor(agebin)+sex
    for(grp in list(c("uninflamed","normal"),c("inflamed","normal"),c("inflamed","uninflamed"))) {
        d <- x[x$state %in% grp,]
        d$case <- as.integer(d$state==grp[1])
        target <- ref[ref$subset==section & ref$group1==grp[1] & ref$group0==grp[2],]
        compare(focus,section,paste(grp,collapse="_vs_"),paste0("HC3_",target$adjust),d,form,
                target,update(form,.~.+lib+fraction))
    }
}

bulk <- readtab("atlas/ileum_scores.tsv.gz")
bulk <- bulk[bulk$program==focus,]
ref <- readtab("atlas/ileum.tsv")
ref <- ref[ref$program==focus,]
for(gse in c("GSE112366","GSE75214")) {
    x <- bulk[bulk$source==gse,]
    x$score <- number(x$score)
    levels <- if(gse=="GSE112366") c("reference","SES0","SESpositive") else c("reference","inactive","active")
    stopifnot(!anyDuplicated(x$sample),setequal(x$group,levels))
    comps <- list(low_vs_ref=c(2,1),high_vs_ref=c(3,1),high_vs_low=c(3,2))
    for(label in names(comps)) {
        grp <- levels[comps[[label]]]
        d <- x[x$group %in% grp,]
        d$case <- as.integer(d$group==grp[1])
        compare(focus,gse,label,"HC3",d,score~case,ref[ref$source==gse & ref$contrast==label,])
    }
}

skin <- readtab("skin/scores.tsv")
skin <- skin[skin$source=="201827" & skin$day %in% c("0","84"),]
skin$SK1 <- number(skin$SK1)
hc <- skin[skin$dx=="HC",]
stopifnot(nrow(hc)==17L,!anyDuplicated(hc$person))
skin <- skin[skin$dx=="PSO",]
skin$visit <- paste0(skin$site,skin$day)
stopifnot(!anyDuplicated(skin[c("person","visit")]),all(tapply(skin$arm,skin$person,function(v) length(unique(v)))==1L))
x <- reshape(skin[c("person","arm","visit","SK1")],idvar=c("person","arm"),timevar="visit",direction="wide")
x <- x[complete.cases(x),]
x$dL <- x$SK1.L84-x$SK1.L0
x$dN <- x$SK1.N84-x$SK1.N0
x[["d(L-N)"]] <- (x$SK1.L84-x$SK1.N84)-(x$SK1.L0-x$SK1.N0)
treated <- x$arm=="Secukinumab"
stopifnot(sum(treated)==33L,sum(x$arm=="Placebo")==22L,nrow(x)==55L)
ref <- readtab("skin/controlled.tsv")
for(label in c("dL","dN","d(L-N)")) {
    v <- x[[label]]
    w <- t.test(v[treated],v[!treated],var.equal=FALSE)
    row <- one(ref[ref$source=="201827" & ref$program=="SK1" & ref$contrast==label,])
    stopifnot(number(row$n_1)==33L,number(row$n_2)==22L)
    val <- c(beta=unname(w$estimate[1]-w$estimate[2]),lo=w$conf.int[1],hi=w$conf.int[2],p=w$p.value)
    expected <- c(beta=number(row$effect),lo=number(row$low),hi=number(row$high),p=number(row$p))
    record("SK1","GSE201827",label,"Welch_complete_4",33,22,val,expected,2e-5)
}
ref <- readtab("skin/reference_switch.tsv")
u <- x[treated,]
for(label in c("Lt<=N0_and_Lt>Nt","Lt<=N0_and_Lt>HCmedian")) {
    comparator <- if(grepl("Nt$",label)) u$SK1.N84 else median(hc$SK1)
    hit <- sum(u$SK1.L84<=u$SK1.N0 & u$SK1.L84>comparator)
    row <- one(ref[ref$source=="201827" & ref$program=="SK1" & ref$contrast==label,])
    stopifnot(hit==20L,number(row$denom)==nrow(u))
    record("SK1","GSE201827",label,"count_among_n1",nrow(u),NA,c(hit=hit),c(hit=number(row$hit)),0)
}

# Equal marginal counts do not imply the same patients meet both conditions.
both <- with(u,sum(SK1.L84<=SK1.N0 & SK1.L84>SK1.N84 & SK1.L84>median(hc$SK1)))
stopifnot(both==18L)
cat("Both SK1 conditions met by",both,"of",nrow(u),"treated participants.\n")

r <- readtab("atlas/ifn_donors.tsv")
ref <- readtab("atlas/pairs.tsv")
key <- "BM_T_04__BM_MonoMac_01"
ref <- ref[ref$pair==key,]
stopifnot(!anyDuplicated(r[c("contrast","donor")]),setequal(ref$contrast,r$contrast))
for(job in sort(unique(r$contrast))) {
    d <- r[r$contrast==job,]
    row <- one(ref[ref$contrast==job,])
    stopifnot(sum(d$arm=="case")==number(row$n1),sum(d$arm=="control")==number(row$n0))
    z <- cor(number(d$residual_T),number(d$residual_MonoMac),method="pearson")
    record(key,job,"exclusive_cor","Pearson_residual",number(row$n1),number(row$n0),
           c(r=z),c(r=number(row$exclusive_cor)))
}
result <- do.call(rbind,records)
stopifnot(nrow(result)==17L+nrow(ref),all(result$pass))
write.table(result,"report/independent_R.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="")
print(aggregate(max_error~module,result,max))
cat("Independent score-level checks passed:",nrow(result),"\n")
