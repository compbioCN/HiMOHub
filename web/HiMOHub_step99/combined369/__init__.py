"""Offer a joint view only for two measured markers within one study and disease."""

from functools import wraps
from pathlib import Path
from urllib.parse import urlencode

D = Path(__file__).resolve().parent


def collect(d, sp):
    import panels366, metric360

    entry = {"HiMOAgent 336": "space336", "HiMOAgent 340": "space340"}.get(d.get("version"))
    s = d.get(entry) if entry else None
    if not s or s.get("needs") or d.get("compact"):
        return []
    genes = s.get("genes") or []
    dx = s.get("disease")
    code = panels366.DX.get(dx)
    level = {"default": "paired", "sections": "sections", "donors": "donors"}.get(s.get("level"))
    metrics = s.get("metrics")
    if (
        not level
        or not code
        or len(genes) != 2
        or not all(isinstance(g, str) for g in genes)
        or len({g.upper() for g in genes}) != 2
        or metrics not in (["detection"], ["moran"], ["detection", "moran"])
    ):
        return []
    metric = "moran" if metrics == ["moran"] else "detection"
    records = d.get("records") or []
    refs = {e["id"]: e["url"] for e in d.get("result", {}).get("evidence", ())}
    projects = s.get("projects") or []
    if (
        not 1 <= len(projects) <= 2
        or len(projects) != len(set(projects))
        or len(records) != 2 * len(projects)
        or len(refs) != len(records)
    ):
        return []
    out = []
    for project in projects:
        study = "GEO/" + project
        if code not in panels366.SITES.get(study, ()):
            continue
        matches = [r for r in records if r.get("stats", {}).get("project") == project]
        if len(matches) != 2:
            continue
        rows = [r["stats"] for r in matches]
        symbols = [x.get("gene") for x in rows]
        key = rows[0].get("section")
        if (
            not key
            or not all(symbols)
            or [g.upper() for g in symbols] != [g.upper() for g in genes]
        ):
            continue
        if any(
            x.get("section") != key
            or x.get("disease") != dx
            or x.get("measured") is False
            or not x.get("n_pairs")
            or x.get("n_detection") != x["n_pairs"]
            for x in rows
        ):
            continue
        if any(
            rows[0].get(k) != rows[1].get(k)
            for k in ("n_pairs", "n_donors", "n_lesional_records", "n_nonlesional_records")
        ):
            continue

        def matches_ref(record, symbol):
            url = "/spatial?" + urlencode(dict(id=key, view="expression", gene=symbol, paired335=1))
            url = metric360.link({"url": url}, s)["url"]
            return refs.get(record.get("id")) == url == record.get("url")

        if not all(matches_ref(r, g) for r, g in zip(matches, symbols)):
            continue
        catalog = panels366.catalogue(sp, key)
        if not catalog or catalog[0] != study or sp.META[key]["condition"].split(" · ")[0] != dx:
            continue
        _, _, index, version = catalog
        if not all(g.upper() in index for g in symbols):
            continue
        positions = ",".join(str(index[g.upper()] + 1) for g in symbols)
        fragment = ".".join((version, code, level, metric, "1", positions))
        if panels366.resolve(catalog, fragment) != ",".join(symbols):
            continue
        out.append(
            dict(
                project=project,
                ids=[r["id"] for r in matches],
                url="/spatial?" + urlencode(dict(id=key)) + "#panel366=" + fragment,
            )
        )
    return out


def install(assistant65, sp=None):
    import molecule292

    if sp is None:
        import spatial_service30 as sp
    old = molecule292.answer
    if getattr(old, "_combined369", False):
        return
    if not getattr(old, "_metric360", False):
        raise ValueError("Install S360 before combined369.")

    @wraps(old)
    def answer(a, q, h, s, mode, version, *args, **kw):
        d = old(a, q, h, s, mode, version, *args, **kw)
        if version in (336, 340) and mode == "paired spatial skin":
            try:
                links = collect(d, sp)
            except (ValueError, KeyError, IndexError, TypeError, OSError, AttributeError):
                # A failed panel lookup must leave the original citations intact.
                links = []
            if links:
                return dict(d, combined369=links)
        return d

    answer._combined369 = True
    molecule292.answer = answer


def server_patch(src, once):
    anchor = "import latency190\nlatency190.install(assistant65)"
    return once(src, anchor, "import combined369\ncombined369.install(assistant65)\n" + anchor)


def patch(s):
    def add(a, b):
        nonlocal s
        if s.count(a) != 1:
            raise ValueError("Review S369 anchor " + a[:64])
        s = s.replace(a, b)

    a = " function recipe351(d){"
    add(a, (D / "view.js").read_text() + "\n" + a)
    a = "   if(data.panel88)body+=panel88(data,zh)"
    add(a, "   body=open369(data,zh)+body\n" + a)
    a = "   if(info.task==='spatial_skin')body.spatial_status351="
    add(a, "   const full=links369(d)\n   if(full.length)body.combined369=full\n" + a)
    a = "     row.push(new URL(r.url,location.origin).href)\n     lines.push(row.join('\\n'))\n   }"
    add(
        a,
        a
        + """
   for(const item of links369(d)){
     const name=zh?'打开完整比较':'Open both markers'
     lines.push(name+' · '+item.project+' ['+item.ids.join(' / ')+']\\n'+new URL(item.url,location.origin).href)
   }""",
    )
    a = "       const reports=data.records\n"
    add(
        a,
        a
        + """       const extra369=links369(data)
       const combinedURL369=project=>{
         const row=extra369.find(x=>x.project===project)
         return row?new URL(row.url,location.origin).href:''
       }
""",
    )
    a = "          comparison_url:new URL(r.url,location.origin).href\n"
    add(
        a,
        a.rstrip()
        + ",\n          ...(extra369.length?{panel_url:combinedURL369(r.stats.project)}:{})\n",
    )
    return s


def build(out, *, assets=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    name = "agent65.js"
    src = (
        Path(assets[name])
        if assets and name in assets
        else D.parents[1] / "HiMOHub_step363/public" / name
    )
    (out / name).write_text(patch(src.read_text()))
    return {name: out / name}
