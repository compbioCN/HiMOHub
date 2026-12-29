"""Reconciled diagnostic strata. Local assay identifiers never serve as donor identifiers."""

import json, hashlib
from pathlib import Path
from itertools import combinations

BASE = Path(__file__).resolve().parent


def priority(f):
    if f.startswith(("Disease", "Diagnosis")):
        return 0
    return {"Sample group": 3, "Visit": 4, "Tissue": 5, "Cell type": 6, "Sex": 7}.get(f, 2)


def patch(index):
    overlay = json.loads((BASE / "overlay.json").read_text())
    for k, v in overlay.items():
        r = index[k]
        assert (v["idx"], v["n"]) == (r["idx"], r["n"])
        assert not v.get("donors") or len(v["donors"]) == r["n"]
        for f, arms in v["fields"].items():
            ids = sum(arms.values(), [])
            assert (
                len(arms) > 1 and min(ids) > 0 and max(ids) <= r["n"] and len(ids) == len(set(ids))
            )
        r.update(v)
    for k, r in index.items():
        fields = {}
        for f in sorted(r["fields"], key=priority):
            if (
                f == "Sample group"
                and {"case", "case_untyped"} <= set(r["fields"][f])
                and ("Disease" in r["fields"] or "Group" in r["fields"])
            ):
                continue
            arms = {
                a: g
                for a, g in r["fields"][f].items()
                if a.lower()
                not in (
                    "none_reported",
                    "na",
                    "n/a",
                    "unknown",
                    "not reported",
                    "not available",
                    "undefined diagnosis",
                    "missing",
                    "unassigned",
                )
            }
            if len(arms) >= 2:
                fields[f] = arms
        r["fields"] = fields
    return overlay


def install(cached):
    if getattr(cached, "revision48", False):
        return
    import contrasts

    svc = cached.svc
    overlay = patch(svc.INDEX)
    old = svc.design

    def design(r, d):
        if r.get("manual") is False and d.get("field") == svc.MANUAL:
            raise ValueError(r.get("reason") or "Use the curated groups for this study.")
        a, b, m = old(r, d)
        if r.get("unit"):
            m["unit"] = r["unit"]
        return a, b, m

    svc.design = design
    normal = cached.folder

    def folder(k, f, a, b):
        if k not in overlay:
            return normal(k, f, a, b)
        raw = json.dumps(
            [k, f, a, b, overlay[k]["fields"].get(f), overlay[k]["donors"]], separators=(",", ":")
        )
        return BASE / "cache" / hashlib.sha256(raw.encode()).hexdigest()[:24]

    contrasts.folder = cached.folder = folder
    before = cached.run

    def run(d, download):
        v = before(d, download)
        if not download and d.get("view", "groups") == "groups":
            r = svc.INDEX[d["key"]]
            v = {**v, "manual": r.get("manual", True), "reason": r.get("reason", "")}
            if r.get("context"):
                v["context"] = r["context"]
            v["fields"] = {}
            v["incompatible"] = []
            for f, arms in r["fields"].items():
                ok = set()
                for a, b in combinations(arms, 2):
                    try:
                        design(r, dict(field=f, a=a, b=b))
                    except ValueError as exc:
                        v["incompatible"].append([f, a, b, str(exc)])
                    else:
                        ok.update([a, b])
                if ok:
                    v["fields"][f] = {a: arms[a] for a in arms if a in ok}
        return v

    cached.run = run
    cached.revision48 = True
    bulk = svc.bulk
    original = bulk.resolve

    def resolve(d):
        reg, k, m = original(d)
        if d.get("de") == "custom":
            raise ValueError("Use /api/matrix44 for sample comparisons with donor-aware groups.")
        if k in svc.INDEX and d.get("view", "info") in ("info", "samples", "trace"):
            r = svc.INDEX[k]
            fields = run(dict(idx=r["idx"], key=k, view="groups"), False)["fields"]
            m["fields"] = {}
            for f, arms in fields.items():
                labels = {j: display(a) for a, ix in arms.items() for j in ix}
                m["fields"][f] = [display(x) for x in arms]
                for j, t in enumerate(m["samples"], 1):
                    t[f] = labels.get(j, "")
            if k in overlay and r.get("donors"):
                for t, u in zip(m["samples"], r["donors"]):
                    t["donor"] = "D" + str(u) if u else ""
        return reg, k, m

    bulk.resolve = resolve


def display(a):
    return {
        "healthy_label": "Healthy",
        "control_label": "Control",
        "case_untyped": "Case (unspecified)",
        "case": "Case",
    }.get(a, a)
