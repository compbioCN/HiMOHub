"""Named tissue strata shared by the donor-aware service and comparison links."""

from pathlib import Path
from urllib.parse import urlencode
import json
from .derive import derive

D = Path(__file__).resolve().parent
K = "m905_1db8e8746c90"
MATCHES = {
    K + "c" + str(i): dict(
        idx="905",
        key=K,
        selected=K,
        field="Subject status · " + name,
        a="Allergic Asthmatic",
        b="Healthy Control",
        level="gene",
        mode="contrast",
    )
    for i, name in enumerate(("PBMC", "whole blood"))
}
URLS = {k: "/assay?" + urlencode(args) for k, args in MATCHES.items()}


def install(cached):
    import compare267

    svc = cached.svc
    if hasattr(svc, "scopes270"):
        return
    new = derive(svc)
    for k, items in new.items():
        row = svc.INDEX[k]
        assert not set(t["name"] for t in items).intersection(row["fields"])
        extra = {t["name"]: t["arms"] for t in items}
        row["fields"] = {**extra, **row["fields"]} if k == K else {**row["fields"], **extra}
    # Confirm both archived sample sets and the analysis units before publishing replay links.
    row = svc.INDEX[K]
    raw = json.loads((svc.bulk.D / (K + ".json")).read_text())["samples"]
    meta = svc.bulk.index((svc.bulk.W / "index.json").stat().st_mtime_ns)["905"]
    for key, args in MATCHES.items():
        p = next(p for p in meta["comparisons"] if p["key"] == key)
        t = p["name"].split(" · ")[-1]
        assert args["field"].split(" · ")[-1] == t.replace("_", " ")
        x, y, m = svc.design(row, args)
        valid = [
            s if s.get("tissue") == t and s.get("visit") in ("baseline", "pre", None) else {}
            for s in raw
        ]
        a, b, pair = svc.bulk.validgroups(
            [{"group": s.get("group"), "donor": s.get("donor")} for s in valid],
            "group",
            "case",
            "healthy_label",
        )
        assert (p["case"], p["ref"], len(x), len(y)) == (5, 5, 5, 5)
        assert not pair and not m["paired"] and not m["collapsed"] and not m["missingDonor"]
        assert sorted(a) == sorted(v[0] for v in x) and sorted(b) == sorted(v[0] for v in y)
        compare267.FAMILY[key]["current_url"] = URLS[key]
    # Keep the comparison-specific subsets out of all-sample trace and PCA.
    # A column from another tissue should never appear as an unlinked patient.
    original = svc.bulk.resolve

    def resolve(d):
        r, k, m = original(d)
        if k in new and d.get("view", "info") in ("info", "trace", "samples"):
            hidden = {spec["name"] for spec in new[k]}
            m = dict(
                m,
                fields={f: arms for f, arms in m["fields"].items() if f not in hidden},
                samples=[
                    {f: v for f, v in sample.items() if f not in hidden} for sample in m["samples"]
                ],
            )
        return r, k, m

    svc.bulk.resolve = resolve
    svc.scopes270 = new


def build(out):
    root = D.parents[1]
    js = (root / "HiMOHub_step267/public/bk31.js").read_text()
    anchor = "const size267="
    assert js.count(anchor) == 1
    js = js.replace(
        anchor,
        "for(const [id,url] of Object.entries("
        + json.dumps(URLS, separators=(",", ":"))
        + "))updates267[id].url=url\n"
        + anchor,
    )

    anchor = "bind('matrix',k,key=>{gene='';second='';open(key)})"
    assert js.count(anchor) == 1
    js = js.replace(
        anchor,
        """bind('matrix',k,key=>{
    gene='';second=''
    const saved=document.querySelector('#saved47 .origin258')?.closest('#saved47')
    if(saved){
     saved.hidden=true
     saved.inert=true
     saved.querySelector('.origin258').replaceChildren()
    }
    open(key).then(()=>{
     if(saved&&k===key&&root.isConnected&&root.querySelector('[data-bk=matrix]')){
      saved.hidden=false
      saved.inert=false
     }
    })
   })""",
    )
    (out / "bk31.js").write_text(js)
