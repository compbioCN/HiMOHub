"""Statistics at the same row level as the released expression matrices and contrasts."""

from functools import lru_cache
from pathlib import Path
import numpy as np

VIEWS = ("gene_features", "probe_features")


def summarize(x):
    """Use the measured sample values in the published matrix, one row at a time."""
    out = np.full((len(x), 3), np.nan)
    step = max(1, 200000 // max(1, x.shape[1]))
    for start in range(0, len(x), step):
        y = np.array(x[start : start + step], dtype="d", copy=True)
        dest = out[start : start + step]
        valid = np.isfinite(y)
        n = valid.sum(axis=1)
        dest[:, 2] = n
        y[~valid] = 0
        np.divide(y.sum(axis=1), n, where=n > 0, out=dest[:, 0])
        y -= dest[:, 0, None]
        y[~valid] = 0
        np.square(y, out=y)
        np.divide(y.sum(axis=1), n - 1, where=n > 1, out=dest[:, 1])
        np.sqrt(dest[:, 1], out=dest[:, 1])
    return out


def install(arrays, cached):
    bulk = cached.svc.bulk
    if getattr(bulk, "arraystats107", False):
        return
    query, download = bulk.query, bulk.download

    @lru_cache(maxsize=4)
    def index(k):
        _, ids, gs = bulk.matrix(k)
        names, links = arrays.genes(k)
        loc = {g: i + 1 for i, g in enumerate(names)}
        rows = [[] for g in names]
        for i, g in enumerate(gs):
            if g:
                rows[loc[g] - 1].append(i)
        if not all(
            group and "|".join(ids[i] for i in group) == links[j] for j, group in enumerate(rows)
        ):
            raise ValueError("Source and gene rows are not aligned.")
        return names, links, loc, rows, gs, ids

    @lru_cache(maxsize=4)
    def stats(k, gene):
        if gene:
            values = summarize(arrays.aggregate(k)[0])
        else:
            values = np.load(bulk.qc_path(k, ".stat.npy"), mmap_mode="r", allow_pickle=False)
            if values.shape != (arrays.ARRAYS[k]["features"], 3):
                raise ValueError("Source statistics are not aligned.")
        order = np.argsort(-values[:, 1], kind="stable")
        return values, order

    def show(d, full=False):
        _, k, m = bulk.resolve(d)
        if (
            not k
            or k != d.get("key")
            or k not in arrays.ARRAYS
            or not m.get("gene_level")
            or m.get("model_matrix")
        ):
            raise ValueError("Select a mapped source microarray matrix.")
        gene = d["view"] == VIEWS[0]
        term = d.get("term", "").strip().upper()
        if len(term) > 128:
            raise ValueError("Enter a gene or probe ID up to 128 characters.")
        names, links, loc, rows, gs, ids = index(k)
        values, order = stats(k, gene)
        left, right = (names, links) if gene else (gs, ids)
        total = len(order)
        if term:
            matches = [
                i
                for i, (s, p) in enumerate(zip(left, right))
                if term in s.upper() or term in p.upper()
            ]
            exact = [
                i
                for i in matches
                if term == left[i].upper()
                or (
                    any(term == ids[j].upper() for j in rows[i])
                    if gene
                    else term == right[i].upper()
                )
            ]
            # An exact unmapped probe has no gene. A suffix in another probe is not a mapping.
            if gene and not exact and any(term == p.upper() for p in ids):
                matches = []
            keep = set(exact or matches)
            order = [i for i in order if i in keep]
        cols = (
            ["Gene", "Gene row"]
            + (["Probes", "Source IDs", "Probe rows"] if gene else ["Source ID", "Probe row"])
            + ["Mean", "SD", "Measured"]
        )

        def result(offsets):
            for j in offsets:
                g = left[j]
                if gene:
                    r = [
                        g,
                        str(j + 1),
                        len(rows[j]),
                        right[j],
                        "|".join(str(i + 1) for i in rows[j]),
                    ]
                else:
                    r = [g, str(loc.get(g, "")), right[j], str(j + 1)]
                mean, sd, n = values[j]
                yield r + [
                    bulk.tag(mean) if n > 0 else None,
                    bulk.tag(sd) if n > 1 else None,
                    int(n),
                ]

        if full:
            return (
                "HiMOHub-" + k + "-" + d["view"] + ".tsv",
                "text/tab-separated-values; charset=utf-8",
                bulk.export(cols, result(order)),
            )
        offset = max(0, int(d.get("offset") or 0))
        return dict(
            columns=cols,
            total=total,
            n=len(order),
            meta={},
            offset=offset,
            rows=list(result(order[offset : offset + 30])),
        )

    bulk.query = lambda d: show(d) if d.get("view") in VIEWS else query(d)
    bulk.download = lambda d: show(d, True) if d.get("view") in VIEWS else download(d)
    bulk.arraystats107 = True


def build(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    s = (Path(__file__).resolve().parents[2] / "HiMOHub_step68/public/bk31.js").read_text()

    def once(old, new):
        nonlocal s
        assert s.count(old) == 1, (old, s.count(old))
        s = s.replace(old, new)

    once("term='',library='',rank=''", "term='',library='',rank='',featureView107='gene_features'")
    once("m=data.meta;k=m.key;", "m=data.meta;k=m.key;featureView107='gene_features';")
    once(
        "['features','Feature statistics']",
        "...(probes?[['gene_features','Gene statistics TSV'],['probe_features','Probe statistics TSV']]:[['features','Feature statistics']])",
    )
    once(
        "feature=tab==='features',fields=",
        "feature=tab==='features',array107=feature&&m.gene_level&&!m.model_matrix,fields=",
    )
    once(
        "+(path?sel('lib'",
        "+(array107?sel('scope107','Show',opt('gene_features','Genes ('+fmt(m.mapped_genes)+')')+opt('probe_features','Source probes ('+fmt(m.measured)+')')):'')+(path?sel('lib'",
    )
    once(
        "path?'Pathway':m.target_kind?", "path?'Pathway':array107?'Gene or probe ID':m.target_kind?"
    )
    once("view:tab,term,", "view:array107?featureView107:tab,term,")
    once(
        "link(p,'Download filtered TSV')",
        "link(p,array107?(featureView107==='gene_features'?'Filtered gene TSV':'Filtered probe TSV'):'Download filtered TSV')",
    )
    once(
        "bind('lib',library,",
        "bind('scope107',featureView107,v=>{featureView107=v;page()});bind('lib',library,",
    )
    # Expose the original expression plot for the same gene or probe with one click.
    once(
        "    $('prev').disabled=",
        """    if(array107)$('table').querySelectorAll('tbody tr').forEach((tr,j)=>{
     const col=featureView107==='gene_features'?0:2,value=z.rows[j][col]
     if(!value||value.length>128)return
     const a=document.createElement('a')
     a.href='#';a.textContent=value;a.title='Plot expression'
     a.onclick=e=>{e.preventDefault();gene=value;second='';tab='expression';paint()}
     tr.cells[col].replaceChildren(a)
    })
    $('prev').disabled=""",
    )
    (out / "bk31.js").write_text(s)


if __name__ == "__main__":
    build(Path(__file__).resolve().parent / "public")
