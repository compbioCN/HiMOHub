from env60 import *
from collections import defaultdict, Counter


def index(file):
    return {(v["id"], v["code"]): v for v in read(file)}


q = index(HERE / "audit/qc.tsv")
markers = index(HERE / "markers/clusters.tsv")
sources = index(HERE / "source/clusters.tsv")
assert len(q) == 5210 and q.keys() == markers.keys() == sources.keys()
for k, v in (
    index(HERE / "source/extras/clusters.tsv") | index(HERE / "source/secondary/clusters.tsv")
).items():
    assert sources[k]["linked"] == "0"
    sources[k] = v
old = read(ANN / "cluster_summary.tsv")
assert len(old) == len(q)


def num(v):
    if v == "":
        return None
    return float(v) if "." in v else int(v)


def short(s):
    return {
        "Monocytes / macrophages": "MonoMac",
        "Natural killer cells": "NK",
        "Dendritic cells": "DC",
        "Innate lymphoid cells": "ILC",
        "Platelets / megakaryocytes": "Platelets",
        "Plasma cells / plasmablasts": "Plasma",
        "Oligodendrocyte precursors": "OPC",
    }.get(s, s.removesuffix(" cells"))


records = []
by = defaultdict(list)
for v in old:
    code = v["local"].split(" ")[0]
    key = v["id"], code
    a, m, s = q[key], markers[key], sources[key]
    assert (
        v["n"] == a["n"] == s["n"] == m["n"]
        and v["lineage_top"] == a["atlas"]
        and v["lineage_n"] == a["atlas_n"]
        and s["project"] == v["project"]
    )
    n = int(v["n"])
    i = int(v["id"])
    top, nn = a["atlas"], int(a["atlas_n"])
    f = nn / n
    reasons = []
    if nn * 2 < n:
        reasons.append("Below 50%")
    elif nn * 2 == n:
        reasons.append("Exactly 50%")
    elif f < 0.8:
        reasons.append("Below 80%")
    if nn == int(a["second_n"]):
        reasons.append("Tied leaders")
    strong = m["strength"] in ("strong", "moderate")
    if strong and m["lineage"] != top:
        reasons.append("Marker disagreement")
    if m["flag"] in ("competing_detection", "competing"):
        reasons.append("Competing markers")
    if (
        int(s["mapped"]) >= max(20, 0.5 * n)
        and int(s["lineage_n"]) >= 0.8 * int(s["mapped"])
        and s["lineage"] != top
    ):
        reasons.append("Source disagreement")
    if n < 20:
        reasons.append("Under 20 profiles")
    if f < 0.8:
        status = "Mixed"
        name = "Mixed" + (
            f" ({short(top)} / {short(a['second'])})" if int(a["second_n"]) * 10 >= n else ""
        )
    elif reasons:
        status = "Review"
        name = f"Review ({short(top)})"
    elif strong:
        status = "Supported"
        genes = m["support"].split("|")
        preferred = list(
            dict.fromkeys([g for g in m["top_markers"].split("|") if g in genes] + genes)
        )
        assert preferred[0]
        name = top + " (" + ", ".join(preferred[:2]) + ")"
    else:
        status = "Atlas only"
        reasons.append("Limited marker support")
        name = top
    r = dict(
        id=i,
        project=v["project"],
        code=code,
        label=code + " · " + name,
        previous=v["local"],
        n=n,
        status=status,
        reason=" | ".join(reasons),
        atlas=top,
        atlas_n=nn,
        atlas_pct=round(f * 100, 3),
        second=a["second"],
        second_n=int(a["second_n"]),
        subtype=v["subtype_top"],
        subtype_n=int(v["subtype_n"]),
        lineages=int(v["lineage_ct"]),
        subtypes=int(v["subtype_ct"]),
        marker_lineage=m["lineage"],
        strength=m["strength"],
        marker_flag=m["flag"],
        top_markers=m["top_markers"],
        support=m["support"],
        runner_up=m["runner_up"],
        runner_support=m["runner_support"],
        detection_competitor=m["detection_competitor"],
        detection_markers=m["detection_markers"],
        source_label=s["top_label"],
        source_n=int(s["top_n"]),
        source_linked=int(s["linked"]),
        source_lineage=s["lineage"],
        source_lineage_n=int(s["lineage_n"]),
        source_mapped=int(s["mapped"]),
        source_used=int(s["used"]),
        source_lineage_tie=int(s["lineage_tie"]),
    )
    r.update({k: num(t) for k, t in a.items() if k not in r})
    records.append(r)
    by[i].append(r)
assert len(by) == 260 and sum(v["n"] for v in records) == 23031807
assert len({(v["id"], v["code"]) for v in records}) == 5210
assert sum(v["status"] == "Mixed" for v in records) == 671


def summary(rows):
    mixed = [r for r in rows if r["status"] == "Mixed"]
    return dict(
        n=sum(r["n"] for r in rows),
        clusters=len(rows),
        renamed=sum(r["label"] != r["previous"] for r in rows),
        supported=sum(r["status"] == "Supported" for r in rows),
        atlas_only=sum(r["status"] == "Atlas only" for r in rows),
        review=sum(r["status"] == "Review" for r in rows),
        mixed=len(mixed),
        below50=sum(r["atlas_n"] * 2 < r["n"] for r in rows),
        source_clusters=sum(r["source_linked"] > 0 for r in rows),
        source_profiles=sum(r["source_linked"] for r in rows),
        mixed_sample_evaluable=sum(r["sample_eligible"] > 0 for r in mixed),
        within_sample=sum(r["sample_mixed"] > 0 for r in mixed),
        mixed_donor_evaluable=sum(r["donor_eligible"] > 0 for r in mixed),
        within_donor=sum(r["donor_mixed"] > 0 for r in mixed),
    )


projects = [
    dict(id=i, project=rows[0]["project"], **summary(rows)) for i, rows in sorted(by.items())
]
totals = dict(
    projects=len(projects),
    **summary(records),
    projects_mixed=sum(x["mixed"] > 0 for x in projects),
    projects_source=sum(x["source_clusters"] > 0 for x in projects),
    reasons=Counter(t for r in records for t in r["reason"].split(" | ") if t),
)
print(totals)
save(HERE / "summary.json", totals)
write(HERE / "annotations.tsv", records)
write(HERE / "project_summary.tsv", projects)
write(HERE / "review.tsv", [r for r in records if r["status"] in ("Review", "Mixed")])
write(HERE / "mixed.tsv", [r for r in records if r["status"] == "Mixed"])
for directory in ["by_study", "tables"]:
    (HERE / directory).mkdir(exist_ok=True)
stats = defaultdict(list)
for t in read(HERE / "markers/support.tsv"):
    stats[int(t["id"]), t["code"]].append(
        [t["gene"], *[round(float(t[k]), 3) for k in ("detected_pct", "rest_pct", "delta")]]
    )
for i, rows in by.items():
    write(HERE / "tables" / f"{i}.tsv", rows)
    doc = json.loads((ANN / "by_study" / f"{i}.json").read_text())
    names = {r["previous"]: r["label"] for r in rows}
    for line in doc["rows"]:
        line[0] = names[line[0]]
    assert doc["n"] == projects[i]["n"] == sum(x[-1] for x in doc["rows"])
    doc.update(
        clusters=[dict(r, support_stats=stats[i, r["code"]]) for r in rows], counts=projects[i]
    )
    save(HERE / "by_study" / f"{i}.json", doc)
