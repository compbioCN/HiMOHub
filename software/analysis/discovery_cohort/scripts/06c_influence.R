# Post hoc control influence analysis. Run from discovery_cohort with
# Rscript --vanilla scripts/06c_influence.R > logs/influence.log 2>&1
# Each iteration omits just one control sample from one array comparison.
# RA has sample-level identifiers only. Other discovery contrasts stay fixed.
suppressPackageStartupMessages({library(data.table); library(limma)})
setDTthreads(2)
options(warn=1)
jobs <- c("UC_colon","RA_synovium","PSO_lesion")
counts <- list(UC_colon=c(case=550L,control=18L), RA_synovium=c(case=16L,control=7L))
d <- fread("results/discovery_universe.tsv.gz",sep="\t",quote="")
panel <- fread("design/frozen_panel.tsv",sep="\t",quote="")
stopifnot(nrow(d)==15223L, !anyDuplicated(d$symbol), !anyNA(d$symbol),
          !anyDuplicated(panel$symbol), setequal(d$symbol[d$candidate==1L],panel$symbol))
target <- which(d$candidate==1L | d$iut_bh<.05)
stopifnot(all(abs(d$direction[target])==1L))
stack <- function(field) as.matrix(d[,paste(jobs,field,sep="_"),with=FALSE])
effects <- stack("effect")
pvals <- stack("p")
fdrs <- stack("fdr")
# For signs that agree, the directional IUT with both directions tested
# equals the largest of the two-sided p values. Discordant signs yield p=1.
joint <- function(e,p,f) {
    pos <- rowSums(e>0)==3L
    neg <- rowSums(e<0)==3L
    pmax3 <- pmax(p[,1],p[,2],p[,3])
    pmax3[!(pos|neg)] <- 1
    list(q=p.adjust(pmax3,method="BH"), direction=as.integer(pos)-as.integer(neg),
         candidate=(pos|neg) & rowSums(abs(e)>=.5)==3L & rowSums(f<.05)==3L)
}
baseline <- joint(effects,pvals,fdrs)
stopifnot(max(abs(baseline$q-d$iut_bh))<1e-10, all(baseline$direction==d$direction),
          all(baseline$candidate==d$candidate))
cat("Post hoc leave-one-control-out analysis. limma",as.character(packageVersion("limma")),"\n")
cat("Common genes",nrow(d),"panel",nrow(panel),"joint BH <0.05",sum(d$iut_bh<.05),
    "union",length(target),"\n")
run_job <- function(j) {
    k <- match(j,jobs)
    m <- readRDS(file.path("results",j,"normalized.rds"))
    obs <- m$samples
    y <- m$expression
    control <- which(obs$arm=="control")
    n <- length(control)
    stopifnot(identical(m$scale,"log2_signal"),identical(m$symbol,rownames(y)),
              identical(colnames(y),obs$sample_id), !anyDuplicated(m$symbol),
              all(obs$job==j),all(obs$arm %in% c("case","control")),
              n==counts[[j]]["control"],sum(obs$arm=="case")==counts[[j]]["case"])
    ix <- match(d$symbol,m$symbol)
    stopifnot(!anyNA(ix))
    design <- cbind(intercept=1,case_control=as.numeric(obs$arm=="case"))
    original <- fread(file.path("results",j,"case_control.tsv.gz"),sep="\t",quote="")
    stopifnot(nrow(original)==nrow(y),setequal(original$symbol,m$symbol))
    fit <- function(keep) {
        lm <- lmFit(y[,keep,drop=FALSE],design[keep,,drop=FALSE])
        model <- eBayes(lm,robust=TRUE,trend=TRUE)
        eff <- model$coefficients[,2]
        p <- model$p.value[,2]
        stopifnot(all(is.finite(eff)),all(is.finite(p)))
        # Within-study adjustment must precede restriction to the common genes.
        list(effect=eff,p=p,fdr=p.adjust(p,"BH"))
    }
    # Require an exact reconstruction of the original full-feature fit
    # (up to the precision of the saved table) before omitting any sample.
    full <- fit(seq_len(ncol(y)))
    reference <- match(m$symbol,original$symbol)
    err <- max(vapply(names(full),function(field)
        max(abs(full[[field]]-original[[field]][reference])),numeric(1)))
    stopifnot(err<1e-10,max(abs(full$effect[ix]-effects[,k]))<1e-10,
              max(abs(full$p[ix]-pvals[,k]))<1e-10,max(abs(full$fdr[ix]-fdrs[,k]))<1e-10)
    cat(j,"features",nrow(y),"controls",n,"full fit max absolute error",err,"\n")
    e <- effects
    p <- pvals
    f <- fdrs
    delta <- q <- matrix(NA_real_,nrow=length(target),ncol=n)
    direction <- candidate <- matrix(FALSE,nrow=length(target),ncol=n)
    counts_by_omission <- matrix(0L,nrow=n,ncol=5,
        dimnames=list(NULL,c("all_reselected_panel","original_panel_retained",
                              "new_nonpanel_selected","all_joint_BH","original_joint_retained")))
    for(i in seq_along(control)) {
        r <- fit(-control[i])
        e[,k] <- r$effect[ix]
        p[,k] <- r$p[ix]
        f[,k] <- r$fdr[ix]
        test <- joint(e,p,f)
        delta[,i] <- e[target,k]
        q[,i] <- test$q[target]
        direction[,i] <- test$direction[target]==d$direction[target]
        candidate[,i] <- test$candidate[target]
        counts_by_omission[i,] <- c(sum(test$candidate),sum(test$candidate & baseline$candidate),
            sum(test$candidate & !baseline$candidate),sum(test$q<.05),sum(test$q<.05 & baseline$q<.05))
    }
    stopifnot(all(is.finite(q)),all(is.finite(delta)))
    stopifnot(all(counts_by_omission[,1]==counts_by_omission[,2]+counts_by_omission[,3]))
    for(metric in colnames(counts_by_omission)) {
        z <- counts_by_omission[,metric]
        cat(j,metric,"min",min(z),"median",median(z),"max",max(z),
            "omissions with <5 genes",sum(z<5L),"/",n,"\n")
    }
    out <- data.table(job=j,symbol=d$symbol[target],n_loo=n,
        original_direction=d$direction[target],original_effect=effects[target,k],
        original_candidate=d$candidate[target],original_iut_q=d$iut_bh[target],
        original_iut=as.integer(d$iut_bh[target]<.05),
        min_effect=apply(delta,1,min),max_effect=apply(delta,1,max),
        min_iut_q=apply(q,1,min),max_iut_q=apply(q,1,max),
        n_same_direction=as.integer(rowSums(direction)),
        n_candidate=as.integer(rowSums(candidate)),
        n_iut_significant=as.integer(rowSums(q<.05)))
    cat(j,"unchanged direction in every omission",sum(out$n_same_direction==n),"/",nrow(out),
        "retained panel",sum(out$original_candidate==1L & out$n_candidate==n),"/",nrow(panel),
        "retained joint",sum(out$original_iut==1L & out$n_iut_significant==n),"/",sum(out$original_iut),"\n")
    out
}
summary_dt <- rbindlist(lapply(names(counts),run_job))
stopifnot(nrow(summary_dt)==length(target)*length(counts),!anyDuplicated(summary_dt,by=c("job","symbol")))
both <- summary_dt[,.(panel=all(original_candidate==1L & n_candidate==n_loo),
                      joint=all(original_iut==1L & n_iut_significant==n_loo),
                      same=all(n_same_direction==n_loo)),by=symbol]
cat("Across all separate omissions, same direction",sum(both$same),
    "retained panel",sum(both$panel),"retained joint",sum(both$joint),"\n")
print(summary_dt[original_iut==1L,.(job,symbol,n_loo,n_candidate,n_iut_significant,min_iut_q,max_iut_q)])
fwrite(summary_dt,"results/control_influence.tsv",sep="\t",quote=FALSE)
cat("PASS",nrow(summary_dt),"aggregate rows\n")
