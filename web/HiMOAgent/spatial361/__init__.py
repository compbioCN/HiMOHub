"""Independent donor summaries on three verified spatial study panels, no pooling or paired inference."""

from fractions import Fraction
from functools import lru_cache, wraps
from math import isfinite
from pathlib import Path
from statistics import median
import json

D = Path(__file__).resolve().parent


@lru_cache(1)
def designs():
    return json.loads((D / "design.json").read_text())


def number(v):
    return None if v is None else float(v)


def summarize(measures, people):
    """One donor weight per available donor. Exclusions are metric-specific."""
    groups = [{}, {}]
    values = []
    used = []
    for i, person in enumerate(people):
        valid = [measures[s] for s in person["records"] if measures[s] is not None]
        used.append(len(valid))
        v = median(valid) if valid else None
        values.append(number(v))
        if v is not None:
            groups[person["arm"]][i] = v
    counts = [len(g) for g in groups]
    med = [median(g.values()) if g else None for g in groups]
    delta = med[0] - med[1] if min(counts) >= 2 else None
    omissions = [None] * len(people)
    limits = None
    if min(counts) >= 3:
        for arm, group in enumerate(groups):
            for i in group:
                new = median(v for j, v in group.items() if j != i)
                omissions[i] = number(med[0] - new if arm else new - med[1])
        valid = [v for v in omissions if v is not None]
        limits = [min(valid), max(valid)]
    return dict(
        n=counts,
        medians=list(map(number, med)),
        delta=number(delta),
        values=values,
        used=used,
        omit_delta=omissions,
        limits=limits,
    )


def comparison(data):
    project = data.get("project")
    config = designs().get(project)
    if config is None:
        return
    import across253

    linked = data.get("linked335") or {}
    meta = linked.get("records") or {}
    full = config["records"]
    if (
        meta.keys() != full.keys()
        or linked.get("groups") != []
        or linked.get("unit") != config["unit"]
        or linked.get("donor_field") != config["field"]
        or data.get("id") not in full
        or data.get("excluded") != 0
        or (data.get("unit"), data.get("tissue"), data.get("platform"))
        != ("spots", config["tissue"], config["technology"])
    ):
        return
    sections = data.get("sections") or []
    if len(sections) != len(full) or {s.get("id") for s in sections} != full.keys():
        return
    groups = [{}, {}]
    arms = [config["case"], config["control"]]
    byid = {}
    genes = None
    for s in sections:
        sid = s["id"]
        source = full[sid]
        if (
            across253.INDEX.get(sid) != config["panel"]
            or s.get("unit") != "spots"
            or s.get("project") != project
            or any(s.get(k) != source[k] for k in ("n", "condition"))
            or any(meta[sid].get(k) != source[k] for k in ("donor", "sample", "source"))
        ):
            return
        if sid in config["excluded"]:
            continue
        source_arm = source["condition"]
        if source_arm not in arms:
            return
        donor = source["donor"]
        groups[arms.index(source_arm)].setdefault(donor, []).append(sid)
        names = [v.get("gene") for v in s.get("rows", [])]
        if (
            not names
            or None in names
            or len(names) != len(set(names))
            or (genes and names != genes)
        ):
            return
        genes = names
        byid[sid] = s
    if (
        groups[0].keys() & groups[1].keys()
        or list(map(len, groups)) != config["donors"]
        or [sum(map(len, g.values())) for g in groups] != config["n"]
    ):
        return
    people = [
        dict(arm=arm, donor=d, records=sorted(ids))
        for arm, g in enumerate(groups)
        for d, ids in sorted(g.items())
    ]
    out = []
    for i, gene in enumerate(genes):
        detection = {}
        moran = {}
        for sid, s in byid.items():
            x = s["rows"][i]
            pos, stat, I = x.get("positive"), x.get("status"), x.get("I")
            if stat not in ("Tested", "Not tested", "Not in panel"):
                return
            if (stat == "Not in panel") != (pos is None) or (stat == "Tested") != (I is not None):
                return
            if pos is not None and (type(pos) is not int or not 0 <= pos <= s["n"]):
                return
            if I is not None and (type(I) not in (float, int) or not isfinite(I)):
                return
            detection[sid] = None if pos is None else Fraction(100 * pos, s["n"])
            moran[sid] = None if I is None else Fraction(str(I))
        out.append(
            dict(gene=gene, detection=summarize(detection, people), moran=summarize(moran, people))
        )
    return dict({k: v for k, v in config.items() if k != "records"}, people=people, rows=out)


def install(multi325):
    old = multi325.related
    if getattr(old, "_spatial361", False):
        return

    @wraps(old)
    def related(sp, d):
        data = old(sp, d)
        extra = comparison(data)
        return dict(data, independent361=extra) if extra else data

    related._spatial361 = True
    multi325.related = related


def server_patch(src, once):
    a = "regions353.install(multi325)"
    return once(src, a, a + "\nimport spatial361\nspatial361.install(multi325)")


def patch(js, css):
    def swap(a, b):
        nonlocal js
        if js.count(a) != 1:
            raise ValueError("Check spatial anchor " + a[:60])
        js = js.replace(a, b)

    a = "   if(opened335){draft322=gene;open322=true}"
    start = "window.spatial30=async(root,params,index318)=>{"
    swap(start, start + "\n const entryMoran361=location.hash==='#moran'")
    swap(
        a,
        """   const opened361=params.get('groups361')==='1'&&job===1&&params.get('id')===key&&view==='expression'&&
      __PROJECTS__.includes(m.project)&&/^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$/.test(gene)&&
      [...params.keys()].sort().join(',')==='gene,groups361,id,view'
   if(opened335||opened361){draft322=gene;open322=true}""".replace(
            "__PROJECTS__", json.dumps(list(designs()))
        ),
    )
    swap(
        "   const clear=()=>{turn++;draft322=input.value;",
        """   const clear=()=>{
     if(opened361&&turn>0&&job===token&&location.search.includes('groups361=')){
       history.replaceState(null,'','/spatial?'+new URLSearchParams({id:key,view:'expression',gene}))
     }
     turn++;draft322=input.value;""",
    )
    swap(
        "if((demo327||opened335)&&req===1&&wrap.open)",
        "if((demo327||opened335||opened361)&&req===1&&wrap.open)",
    )
    swap(
        "if(demo327||opened335)wrap.querySelector('form').requestSubmit()",
        "if(demo327||opened335||opened361)wrap.querySelector('form').requestSubmit()",
    )
    anchor = "            if(linked335&&linked335.groups.length){"
    if js.count(anchor) != 1:
        raise ValueError("Check S360 spatial comparison anchor")
    js = js.replace(anchor, (D / "view.js").read_text() + anchor)
    return js, css + "\n" + (D / "style.css").read_text()


def build(out, *, assets=None):
    """Read base assets by filename from the supplied mapping or local inputs/."""
    dest = Path(out)
    dest.mkdir(exist_ok=True, parents=True)
    text = {}
    for k in ("spatial30.js", "spatial30.css"):
        src = (
            Path(assets[k])
            if assets and k in assets
            else D / "inputs" / k
        )
        text[k] = src.read_text()
    js, css = patch(*text.values())
    paths = {}
    for k, s in zip(text, (js, css)):
        paths[k] = dest / k
        paths[k].write_text(s)
    return paths
