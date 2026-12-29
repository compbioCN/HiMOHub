"""Share ordered, measured markers in the two curated paired skin panels."""

from functools import wraps
from hashlib import sha256
from pathlib import Path
from urllib.parse import parse_qs
import re

D = Path(__file__).resolve().parent
SITES = {"GEO/GSE206391": ("pso", "atd", "lp"), "GEO/GSE202011": ("pso", "psa")}
DX = {
    "Psoriasis": "pso",
    "Atopic dermatitis": "atd",
    "Lichen planus": "lp",
    "Psoriatic arthritis": "psa",
}
CODE = re.compile(r"[1-9][0-9]{0,4}")
SYMBOL = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_.-]{0,63}")
TAG = re.compile(r"[0-9a-f]{16}")


def catalogue(sp, key):
    import paired335

    project = sp.META.get(key, {}).get("project")
    if project not in SITES:
        return
    record = paired335.read()[project][0].get(key)
    if not record or any(record[k] != sp.META[key][k] for k in ("n", "tissue", "condition")):
        return
    genes, index = sp.features(key)
    if not len(genes) == len(index) == sp.META[key]["genes"]:
        return
    # Bind the position codes to this public assay and the exact feature order.
    checksum = sha256(project.encode() + b"\0" + genes.dtype.str.encode())
    checksum.update(memoryview(genes).cast("B"))
    return project, genes, index, checksum.hexdigest()[:16]


def resolve(source, fragment):
    bad = ValueError("Open the latest comparison from the source section.")
    if not source or len(fragment) > 220:
        raise bad
    parts = fragment.split(".")
    if len(parts) != 6:
        raise bad
    tag, dx, level, metric, cursor, sequence = parts
    project, genes, index, version = source
    codes = sequence.split(",")
    if (
        not TAG.fullmatch(tag)
        or tag != version
        or dx not in SITES[project]
        or level not in ("paired", "sections", "donors")
        or metric not in ("moran", "detection")
        or not 2 <= len(codes) <= 24
        or len(set(codes)) != len(codes)
        or not CODE.fullmatch(cursor)
        or int(cursor) > len(codes)
        or not all(CODE.fullmatch(i) and int(i) <= len(genes) for i in codes)
    ):
        raise bad
    names = [str(genes[int(i) - 1]) for i in codes]
    if any(not SYMBOL.fullmatch(g) or index[g.upper()] != int(i) - 1 for g, i in zip(names, codes)):
        raise bad
    return ",".join(names)


def install(panel322):
    old = panel322.reply
    if getattr(old, "_panels366", False):
        return

    @wraps(old)
    def reply(sp, raw):
        p = parse_qs(raw, max_num_fields=4, keep_blank_values=True)
        if "panel366" in p:
            if (
                set(p) != {"view", "id", "panel366"}
                or p["view"] != ["panel322"]
                or any(len(v) != 1 for v in p.values())
            ):
                raise ValueError("Invalid shared panel.")
            key = p["id"][0]
            catalog = catalogue(sp, key)
            fragment = p["panel366"][0]
            names = resolve(catalog, fragment)
            if DX.get(sp.META[key]["condition"].split(" · ")[0]) != fragment.split(".")[1]:
                raise ValueError("The source section belongs to another group.")
            data = panel322.query(sp, dict(id=key, view="panel322", genes=names))
        else:
            data = old(sp, raw)
            if data.get("project") not in SITES or len(data["rows"]) < 2:
                return data
            catalog = catalogue(sp, data["id"])
            if not catalog:
                return data
        project, labels, index, version = catalog
        codes = []
        for row in data["rows"]:
            symbol = row["gene"]
            j = index.get(symbol.upper())
            valid = (
                j is not None
                and SYMBOL.fullmatch(symbol)
                and str(labels[j]) == symbol
                and row["status"] in ("Tested", "Not tested")
                and row["positive"] is not None
            )
            codes.append(int(j) + 1 if valid else None)
        if "panel366" in p and None in codes:
            raise ValueError("Panel changed.")
        return dict(data, panel366=dict(version=version, codes=codes))

    reply._panels366 = True
    panel322.reply = reply


def server_patch(src, once):
    at = "spatial361.install(multi325)"
    return once(src, at, at + "\nimport panel322, panels366\npanels366.install(panel322)")


def patch(js):
    def put(a, b):
        nonlocal js
        if js.count(a) != 1:
            raise ValueError("Review spatial anchor " + a[:88])
        js = js.replace(a, b)

    def prepend(a, f):
        put(a, (D / f).read_text() + "\n" + a)

    prepend(" const titles={qc:'Overview & QC'", "entry.js")
    a = " function state(){"
    put(
        a,
        a
        + """
   const share=root.querySelector('.copy366')
   if(share)share.disabled=!!box231
   if(pin366){
     if(token===pin366.job&&view==='expression'&&id===pin366.id&&!box231&&
        (pin366.gene===gene||pin366.focus?.(gene)))return
     pin366=null
   }""",
    )
    a = "   const demo327=guided327"
    put(
        a,
        """   const opened366=job===pin366?.job&&start366?.id===key
   if(opened366){draft322=start366.rows.map(r=>r.gene).join(', ');open322=true}
"""
        + a,
    )
    a = "   const clear=()=>{"
    put(
        a,
        a
        + """
     if(turn>0&&job===token&&pin366){
       const previous=pin366.gene
       pin366=null
       history.replaceState(null,'','/spatial?'+new URLSearchParams({id:key,view:'expression',gene:previous}))
     }""",
    )
    a = "        const data=await api({view:'panel322',id:key,genes:names.join(',')})"
    put(a, a.replace("=await api", "=opened366&&req===1?start366:await api"))
    a = "            const response=await api({view:'multi325',id:key,genes:names.join(',')})"
    put(a, a.replace("=await api", "=opened366&&req===1&&pin366?.pack?pin366.pack:await api"))
    a = "              const can360=()=>"
    prepend(a, "share.js")
    a = "              function remember360(){"
    put(a, a + "\n                if(remember366())return")
    put("                mark360()", "                mark360();refresh366()")
    a = "              if(opened335&&req===1){\n                area.open=true;load360()"
    put(
        a,
        """              if(opened366&&req===1){
                if(!restore366())throw Error('Comparison unavailable')
                requestAnimationFrame(()=>{if(current())area.scrollIntoView({block:'start'})})
              }else if(opened335&&req===1){
                area.open=true;load360()""",
    )
    put("if((demo327||opened335", "if((opened366||demo327||opened335")
    put("if(demo327||opened335", "if(opened366||demo327||opened335")
    return js


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    result = {}
    for name in ("spatial30.js", "spatial30.css"):
        path = (
            Path(assets[name])
            if assets and name in assets
            else D.parents[1] / "HiMOHub_step361/public" / name
        )
        src = path.read_text()
        data = patch(src) if name.endswith(".js") else src + "\n" + (D / "style.css").read_text()
        result[name] = out / name
        result[name].write_text(data)
    return result
