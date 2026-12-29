from pathlib import Path
import csv, sqlite3

r = Path("../../bulk_contrasts/therapy/rank.R").read_text()
r = r.replace(
    "for(id in seq_along(runs)){",
    'for(id in seq_along(runs)){\n if(!any(plan[fn==runs[id]]$model%in%c("A823","A833","A852","A1001","B99")))next',
)
r = r.replace(" for(k in subp$model){", " for(k in subp$model[1]){")
r = (
    r[: r.index("   ss=mm[model==k]")]
    + """
   x=raw[ix,,drop=FALSE]
   stopifnot(all(is.finite(x)))
   ranks=apply(x,2,function(v)(rank(v)-.5)/length(v)*100)
   q=data.table(gene=map$gene,ranks);setnames(q,c('gene',colnames(raw)))
   fwrite(q,paste0('work/X',k,'.rank.tsv'),sep='\\t',quote=FALSE)
   cat('SUCCESS',k,ncol(x),'\\n')
  },error=function(e)stop(e))
 }
 rm(raw);gc()
}
"""
)
Path("work/supp.R").write_text(r)
