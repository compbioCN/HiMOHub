"""Exact RNA aliases after matrix-local probe and symbol resolution."""

from pathlib import Path
import json
from aliases373 import DASH

D = Path(__file__).resolve().parent
SOURCE = (D / "terms.json").read_text().strip()
VOCAB = json.loads(SOURCE)
ALIAS = VOCAB["alias"]
GROUPS = VOCAB["groups"]
DISPLAY = VOCAB["display"]
KEYS = ALIAS.keys() | GROUPS.keys()
INDEX = json.loads((D / "index.json").read_text())
PANELS = tuple(frozenset(p) for p in INDEX["classes"])
INDEXED = INDEX["keys"]
LOOKUP = {"trace": ("gene", "gene2"), "gene_features": ("term",), "probe_features": ("term",)}


def normalized(term):
    if isinstance(term, str) and 0 < len(term) <= 128:
        return term.strip().translate(DASH).upper()
    return ""


def mapped(k, d, view):
    """Convert only a unique annotation with an actual gene row here."""
    item = INDEXED.get(k)
    if not item:
        return d
    _, _, panel, native = item
    available = PANELS[panel]
    result = d
    for field in LOOKUP[view]:
        key = normalized(d.get(field))
        if not key or key in native:
            continue
        if key in GROUPS:
            if view == "trace":
                items = [DISPLAY.get(g, g) for g in GROUPS[key] if g in available]
                if not items:
                    raise ValueError("No matching gene is annotated in this matrix.")
                raise ValueError("Choose a gene symbol for " + key + " (" + ", ".join(items) + ").")
            continue
        gene = ALIAS.get(key)
        if not gene:
            continue
        if gene not in available:
            if view == "trace":
                raise ValueError(gene + " has no mapped probe in this matrix.")
            continue
        if result is d:
            result = d.copy()
        result[field] = gene
    return result


def install(cached, arrays):
    bulk = cached.svc.bulk
    if getattr(bulk, "alias387", False):
        return
    for k, (idx, signature, _, _) in INDEXED.items():
        item = arrays.ARRAYS[k]
        if str(item["idx"]) != str(idx) or item["fingerprint"] != signature:
            raise ValueError("Refresh the probe and gene identifier index.")
    trace0, query0, download0 = bulk.trace, bulk.query, bulk.download

    def trace(k, m, d):
        # Also covers callers using the low-level expression service (S384).
        return trace0(k, m, mapped(k, d, "trace"))

    def convert(d):
        view = d.get("view")
        if view not in LOOKUP or not any(normalized(d.get(w)) in KEYS for w in LOOKUP[view]):
            return d
        k = d.get("key")
        if k not in INDEXED or str(INDEXED[k][0]) != str(d.get("idx")):
            _, k, _ = bulk.resolve(d)
        return mapped(k, d, view)

    def query(d):
        result = query0(convert(d))
        if d.get("view") == "info" and str(d.get("resolve258")) == "1":
            meta = result.get("meta", {})
            record = INDEXED.get(meta.get("key"))
            if record and meta.get("gene_level") and not meta.get("model_matrix"):
                _, _, panel, native = record
                local = dict(measured=list(INDEX["classes"][panel]), native=list(native))
                return dict(result, meta=dict(meta, lookup387=local))
        return result

    def download(d):
        return download0(convert(d))

    bulk.trace, bulk.query, bulk.download = trace, query, download
    bulk.alias387 = True


def server_patch(src, once):
    marker = "class Handler30(v29.Handler29):"
    return once(
        src, marker, "import arrayalias387\narrayalias387.install(cached46,array59)\n" + marker
    )


def one(src, anchor, new):
    if src.count(anchor) != 1:
        raise ValueError("Check S387 browser anchor " + anchor[:70])
    return src.replace(anchor, new)


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    name = "bk31.js"
    src = Path((assets or {}).get(name, D.parents[1] / "HiMOHub_step381/public" / name))
    js = src.read_text()
    header = js.index("'use strict'") + len("'use strict'")
    js = js[:header] + "\nconst terms387=" + SOURCE + js[header:]
    anchor = " let carry274=null"
    js = one(js, anchor, (D / "controls.js").read_text() + anchor)
    for anchor in (
        "   $('plot').onclick=draw\n   body.querySelectorAll('input')",
        "  const draw111=array107&&pick111?featurePicker111():null",
    ):
        js = one(
            js,
            anchor,
            "  if(m.lookup387)body.querySelectorAll('input').forEach(el=>el.addEventListener('input',()=>body.querySelector('[data-alias387]')?.remove()))\n"
            + anchor,
        )
    anchor = "    $('draw').textContent='Loading…'"
    js = one(
        js,
        anchor,
        """    if(m.lookup387){
     const parent=$('draw')
     parent.parentElement.querySelector('[data-alias387]')?.remove()
     const options=document.createElement('div')
     options.dataset.alias387=''
     let pending=false
     for(const field of (score?['y']:['x','y'])){
      const fieldEl=$(field)
      const output=options387(options,fieldEl.value,key=>{fieldEl.value=key;draw()})
      if(output){pending=true;break}
     }
     if(options.childElementCount)parent.before(options)
     if(pending){parent.replaceChildren();return}
    }
"""
        + anchor,
    )
    anchor = "    if(draw111)draw111(z)"
    js = one(
        js,
        anchor,
        """    if(m.lookup387&&array107&&term&&$('term').value===term){
     const options=document.createElement('div')
     options.dataset.alias387=''
     options387(options,term,key=>{$('term').value=key;page()})
     if(options.childElementCount)$('table').prepend(options)
    }
"""
        + anchor,
    )
    target = out / name
    target.write_text(js)
    return {name: target}
