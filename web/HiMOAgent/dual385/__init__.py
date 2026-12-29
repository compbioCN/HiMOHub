"""S385. Link an existing expression row to a verified study co-detection result."""

from pathlib import Path
from functools import lru_cache
from hashlib import sha256
from urllib.parse import parse_qs
import re
import numpy as np

D = Path(__file__).resolve().parent


@lru_cache(maxsize=520)
def _labels(b, i, level):
    # Require exactly the ordering used by the destination's group selector.
    info = b.sc.info(i)
    labels = tuple((t["label"], int(t["n"])) for t in info["fields"][level])
    raw = tuple(tuple(b.labels[k][2:]) for k in b.ixs[i, level])
    if (
        raw != labels
        or len(set(x for x, _ in labels)) != len(labels)
        or sum(n for _, n in labels) != info["n"]
        or info["n"] != b.S[i]["n"]
    ):
        raise ValueError("Study labels do not match.")
    return labels


@lru_cache(maxsize=520)
def _weights(b, i, level):
    """Selected reference atlas profiles per source unit and annotation, never expression vectors."""
    labels = _labels(b, i, level)
    n = b.S[i]["n"]
    with np.load(b.sc.path(i) / "layout.npz", allow_pickle=False) as data:
        codes = data[level]
    if len(codes) != n:
        raise ValueError("Invalid annotation length.")
    result = []
    stop = 0
    for _, offset, size in b.sc._UNITS[i]:
        if offset != stop:
            raise ValueError("Missing study unit.")
        stop += size
        result.append(np.bincount(codes[offset:stop].astype(np.int64), minlength=len(labels)))
    weights = np.asarray(result)
    if stop != n or not np.array_equal(weights.sum(axis=0), [x[1] for x in labels]):
        raise ValueError("Unit counts do not match.")
    weights.setflags(write=False)
    return weights


def _metadata(b, i, level, genes):
    k = "lineage" if level == "project" else level
    labels = _labels(b, i, k)
    units = b.sc._UNITS[i]
    if not units or sum(n for _, _, n in units) != b.S[i]["n"]:
        raise ValueError("Invalid study units.")
    # Exactly the same finite-value rule as sc.values in engine78. Cover
    # describes whether a feature was measured in a unit, not its detection.
    measured = b.sc._COVER[np.ix_([u for u, _, _ in units], genes)].astype(bool)
    masks = np.column_stack((measured, measured.all(axis=1))).T
    if level == "project":
        n = b.S[i]["n"]
        x, y, z = masks @ np.asarray([size for _, _, size in units], dtype=np.int64)
        return [["All profiles", n, int(x), int(y), int(z)]]
    if np.all(masks == masks[:, 0:1]):
        return [
            [label, n, n if masks[0, 0] else 0, n if masks[1, 0] else 0, n if masks[2, 0] else 0]
            for label, n in labels
        ]
    counts = masks @ _weights(b, i, k)
    return [
        [label, n, *values] for (label, n), values in zip(labels, counts.T.tolist(), strict=True)
    ]


def resolve(b, query):
    fields = parse_qs(query, keep_blank_values=True, max_num_fields=3)
    if set(fields) != {"gene", "ids", "level"} or any(len(v) != 1 for v in fields.values()):
        raise ValueError("Choose two genes and one project list.")
    g, ids, level = (fields[k][0] for k in ("gene", "ids", "level"))
    chosen = ids.split(",")
    if (
        level not in ("lineage", "subtype", "project")
        or not re.fullmatch(r"[A-Za-z0-9_.-]{1,48},[A-Za-z0-9_.-]{1,48}", g)
        or not 1 <= len(chosen) <= 260
        or len(chosen) != len(set(chosen))
        or any(not re.fullmatch(r"0|[1-9][0-9]{0,2}", x) or int(x) >= len(b.S) for x in chosen)
    ):
        raise ValueError("Invalid gene pair or annotation.")
    genes = b.parse({"gene": g})
    if len(genes) != 2 or g != ",".join(b.sym[j] for j in genes):
        raise ValueError("Use two different atlas symbols.")
    return dict(
        gene=g, level=level, studies={k: _metadata(b, int(k), level, genes) for k in chosen}
    )


def server_patch(src, once):
    tag = "    ops={f.__name__:f for f in [b.rankgene"
    return once(
        src,
        tag,
        """    if p=='/api/browse30/dual385':
     import dual385
     return web69.deliver(self,web69.object_data(web69.encode(dual385.resolve(b,u.query))),'application/json')
"""
        + tag,
    )


def _once(s, anchor, new):
    if s.count(anchor) != 1:
        raise ValueError(("dual385", anchor[:60], s.count(anchor)))
    return s.replace(anchor, new)


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)

    def read(name):
        path = (
            Path(assets[name])
            if assets and name in assets
            else D / "inputs" / name
        )
        return path.read_text()

    s = read("side380.js")
    s = _once(
        s,
        "export function create(",
        (D / "verify.js").read_text() + "\nexport async function create(",
    )
    s = _once(
        s,
        "  const peak=rows.reduce",
        """  const links385=await verified385(data,order,g,a.level)
  const peak=rows.reduce""",
    )
    s = _once(
        s,
        "+'</th>'+pair.map(cell).join('')",
        "+links385.badge(id,pop)+'</th>'+pair.map(cell).join('')",
    )
    s = _once(
        s,
        "  function sync(){\n    output.disabled=",
        """  list.addEventListener('click',ev=>{
    const link=ev.target.closest('.dual385')
    if(!link)return
    sync()
    if(output.disabled)return
    try{history.replaceState({...history.state,dual385:{link:link.dataset.href,top:list.scrollTop}},'')}catch{}
    location.href=link.dataset.href
  })
  function sync(){
    output.disabled=""",
    )
    s = _once(
        s,
        "f.elements[k].value!==a[k])\n  }",
        """f.elements[k].value!==a[k])
    list.classList.toggle('draft385',output.disabled)
  }""",
    )
    s = _once(
        s,
        "project_link:studyURL(id),query_link:query",
        "...links385.record(id,pop),project_link:studyURL(id),query_link:query",
    )
    s = _once(
        s,
        "css.textContent=css380;",
        "css.textContent=css380+" + repr((D / "style.css").read_text()) + ";",
    )
    s = _once(
        s,
        "    if(!auto)$('#close380').focus({preventScroll:true})",
        """    if(!auto)$('#close380').focus({preventScroll:true})
    else if(history.state?.dual385){
      const {dual385:prev,...state}=history.state
      const node=[...list.querySelectorAll('.dual385')].find(x=>x.dataset.href===prev.link)
      if(node&&Number.isSafeInteger(Math.round(prev.top))){
        list.scrollTop=prev.top
        node.focus({preventScroll:true})
      }
      try{history.replaceState(state,'')}catch{}
    }""",
    )
    main = read("main.js")
    main = _once(
        main,
        "widget=mod.create({rows,count:first.count,",
        "widget=await mod.create({rows,count:first.count,",
    )
    path = re.findall(r"/v30/side380\.js\?v=[a-f0-9]+", main)
    if len(path) != 1:
        raise ValueError("Missing S380 entry")
    main = _once(main, path[0], "/v30/side380.js?v=" + sha256(s.encode()).hexdigest()[:12])
    study = read("study44.js")
    study = _once(
        study,
        " const levels=['lineage','subtype','local'],cache=new Map()",
        """ let lock385=par.get('match385')
 const levels=['lineage','subtype','local'],cache=new Map()""",
    )
    study = _once(
        study,
        " const rows=validate(d,level,index,query),a=d.co78",
        """ const rows=validate(d,level,index,query),a=d.co78
     if(lock385!==null){
       const rec=rows[index]
       const key=JSON.stringify([id,level,index,a.x,a.y,rec.label,rec.profiles,rec.x_measured,rec.y_measured,rec.x_positive,rec.y_positive,rec.shared])
       if(par.getAll('match385').length!==1||!rec.shared||key!==lock385)throw Error('Unmatched population')
     }""",
    )
    study = _once(
        study,
        "studyURL(id,{tab:'pair',group:u.group.value,index:u.index.value,gene})",
        "studyURL(id,{tab:'pair',group:u.group.value,index:u.index.value,gene,match385:lock385})",
    )
    # Invalidate the link's original scope only after an explicit user edit.
    study = _once(
        study,
        " const refresh=()=>names().every(Boolean)?run():draft()",
        """ form.addEventListener('input',()=>{lock385=null},true)
 out.addEventListener('click',event=>{if(event.target.closest('button.pop44'))lock385=null},true)
 const refresh=()=>names().every(Boolean)?run():draft()""",
    )
    result = {}
    for k, content in [("main.js", main), ("side380.js", s), ("study44.js", study)]:
        result[k] = out / k
        result[k].write_text(content)
    return result
