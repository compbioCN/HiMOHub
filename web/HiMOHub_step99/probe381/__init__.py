"""Preserve exact source IDs when folded symbols collide in the public arrays."""

from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

# Verified in audit.json. A missing target remains unannotated.
D = Path(__file__).resolve().parent
KEY = "m756_f304140cbe52"
RAW = "Gcom1"
SYMBOL = "GCOM1"
SOURCE = 11836
MAPPED = 17381
MULTI = "m1133_8105a719a198"
TARGET = "PTPRC"
DIRECT = 662
TOKEN = "PTPRC · source row 662"


def verify(k, ids, genes):
    if k == KEY:
        name = SYMBOL
        expected = [(SOURCE, RAW, ""), (MAPPED, SYMBOL, SYMBOL)]
    elif k == MULTI:
        name = TARGET
        expected = [(145, "CD45R0", name), (146, "CD45RA", name), (DIRECT, name, name)]
    else:
        raise ValueError("Source identifier outside this matrix.")
    hits = [
        (j, p, g)
        for j, (p, g) in enumerate(zip(ids, genes), 1)
        if p.upper() == name or g.upper() == name
    ]
    if hits != expected:
        raise ValueError("Source identifier index changed.")


def install(cached, arrays):
    svc = cached.svc
    bk = svc.bulk
    if getattr(bk, "case381", False):
        return
    original, query0, download0 = bk.trace, bk.query, bk.download

    def trace(k, m, d):
        if k not in (KEY, MULTI):
            return original(k, m, d)
        # PTPRC alone must still aggregate all its probes. The explicit source
        # label also survives plot links, replot, second profile and downloads.
        selector, row, title = (
            (RAW, SOURCE, RAW + " · source row " + str(SOURCE))
            if k == KEY
            else (TOKEN, DIRECT, TOKEN)
        )
        if not any(d.get(field, "").strip() == selector for field in ("gene", "gene2")):
            return original(k, m, d)
        x, ids, genes = bk.values(k, m)
        verify(k, ids, genes)
        # Let the normal resolver handle any other partner, including gene sets.
        labels, counts, series = [], [], []
        for field in ("gene", "gene2"):
            term = d.get(field, "").strip()
            if not term:
                continue
            if term == selector:
                labels.append(title)
                counts.append(1)
                series.append(list(map(bk.tag, x[row - 1])))
            else:
                item = original(k, m, dict(gene=term))
                labels.extend(item["labels"])
                counts.extend(item["counts"])
                series.extend(item["series"])
        out = dict(labels=labels, counts=counts, series=series)
        if len(series) == 2:
            values = np.asarray(series, float)
            valid = np.isfinite(values).all(0)
            out["n"] = int(valid.sum())
            if out["n"] >= 3:
                rho, p = spearmanr(*values[:, valid])
                out.update(rho=bk.tag(rho), p=bk.tag(p))
        elif d.get("field"):
            field = d["field"]
            if field not in m["fields"]:
                raise ValueError("Unknown grouping.")
            out["stats"] = arrays.box_tests(svc, k, m, field, series[0])
        return out

    def empty_gene(d):
        if d.get("view") != "gene_features" or d.get("term", "").strip() != RAW:
            return False
        if d.get("key") != KEY and str(d.get("idx")) != "756":
            return False
        if bk.resolve(d)[1] != KEY:
            return False
        verify(KEY, *bk.matrix(KEY)[1:])
        return True

    def query(d):
        output = query0(d)
        if empty_gene(d):
            return dict(output, n=0, rows=[], source381=dict(source=RAW, row=SOURCE, symbol=SYMBOL))
        if (
            d.get("view") == "probe_features"
            and (d.get("key") == MULTI or str(d.get("idx")) == "1133")
            and bk.resolve(d)[1] == MULTI
            and any(r[2] == TARGET and r[3] == str(DIRECT) for r in output["rows"])
        ):
            verify(MULTI, *bk.matrix(MULTI)[1:])
            return dict(output, explicit381={str(DIRECT): TOKEN})
        return output

    def download(d):
        if empty_gene(d):
            return (
                "HiMOHub-" + KEY + "-gene_features.tsv",
                "text/tab-separated-values; charset=utf-8",
                bk.export(query0(d)["columns"], []),
            )
        return download0(d)

    bk.trace, bk.query, bk.download = trace, query, download
    bk.case381 = True


def server_patch(src, once):
    marker = "class Handler30(v29.Handler29):"
    return once(src, marker, "import probe381\nprobe381.install(cached46,array59)\n" + marker)


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    name = "bk31.js"
    src = Path((assets or {}).get(name, D.parents[1] / "HiMOHub_step291/public" / name))
    js = src.read_text()
    onpick = "     a.onclick=e=>{e.preventDefault();gene=value;second='';tab='expression';paint()}"
    if js.count(onpick) != 1:
        raise ValueError("Review probe selection before applying S381.")
    js = js.replace(
        onpick,
        """     const source381=z.explicit381?.[z.rows[j][3]]
     if(source381)a.title='Plot '+source381
     a.onclick=e=>{e.preventDefault();gene=source381||value;second='';tab='expression';paint()}""",
    )
    marker = "    if(draw111)draw111(z)"
    if js.count(marker) != 1:
        raise ValueError("Review the feature table before applying S381.")
    addition = """    if(z.source381&&array107&&featureView107==='gene_features'){
     const {source,row,symbol}=z.source381
     const box=document.createElement('div')
     box.className='bk-line';box.dataset.source381=''
     for(const [key,title]of [[source,source+' · source row '+row],[symbol,symbol+' · gene']]){
      const button=document.createElement('button')
      button.type='button';button.textContent=title
      button.onclick=()=>{gene=key;second='';tab='expression';paint()}
      box.append(button)
     }
     $('table').prepend(box)
    }
"""
    target = out / name
    target.write_text(js.replace(marker, addition + marker))
    return {name: target}
