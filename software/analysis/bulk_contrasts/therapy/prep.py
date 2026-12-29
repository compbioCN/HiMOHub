from peek import *
import hashlib
from scipy.sparse import load_npz
import numpy as np

c = db("source_registry/source_registry.sqlite")
c.row_factory = sqlite3.Row
samples = tsv(p2 / "design/samples.tsv")
geo = {v: tsv(d / "membership.tsv") for v, d in paths.items()}
qc = {
    v: {(s["contrast"], s["sample_id"]): s for s in tsv(d / "sample_qc.tsv")}
    for v, d in paths.items()
    if (d / "sample_qc.tsv").exists()
}
plans = []
ss = []
markers = []
for k in bulk + ref + sc:
    r = data[k]
    db0 = a if k.startswith("A") else b
    tag = r["contrast"]
    project = r["project"]
    typ = r.get("category", r.get("batch"))
    n = len(ss)

    def add(col, sid, arm, pair, pasi="", response="", label=""):
        h = (
            hashlib.sha256((project + "#" + k + "#" + str(pair)).encode()).hexdigest()[:20]
            if pair
            else ""
        )
        ss.append(
            dict(
                model=k,
                sid=sid,
                col=col,
                arm=arm,
                pair=h,
                pasi=pasi,
                response=response,
                label=label,
            )
        )

    if typ == "bulk2":
        job, z = tag.split("__")
        src = "rds"
        fn = str(p2 / "results" / job / "normalized.rds")
        trans = ""
        for i, t in enumerate([x for x in samples if x["job"] == job], 1):
            if k in ref:
                if t["arm"] in ["control", "case"]:
                    add(i, t["sample_id"], t["arm"], "")
            else:
                drug, _, end = z.partition("_week")
                if t["arm"] != drug or t["time"] not in [
                    "0",
                    "pre",
                    end or ("post" if job == "RA_tx" else "6"),
                ]:
                    continue
                add(
                    i,
                    t["sample_id"],
                    "control" if t["time"] in ["pre", "0"] else "case",
                    t["subject"],
                    t["pasi"],
                    t["response"],
                )
    elif k in sc:
        src = "sc"
        trans = ""
        p = p3 / ("extra" if k == "A1167" else "geo") / "analysis" / tag
        xs = tsv(p / "pseudobulk.tsv")
        good = {v["donor"] for v in tsv(p / "qc.tsv") if int(v["kept"]) >= 100}
        keep = [
            (i, v)
            for i, v in enumerate(xs, 1)
            if v["lineage"] == r["lineage"]
            and int(v["umi"]) >= 10000
            and int(v["cells"]) >= 20
            and v["donor"] in good
        ]
        done = {q["pair"] for i, q in keep if q["arm"] == "case"} & {
            q["pair"] for i, q in keep if q["arm"] == "control"
        }
        for i, t in keep:
            if t["pair"] in done:
                add(i, t["donor"], t["arm"], t["pair"], label=t.get("drug", ""))
        fn = str(p)
        x = load_npz(p / "counts.npz")
        assert np.array_equal(np.asarray(x.sum(1)).ravel(), [int(t["umi"]) for t in xs])
        x.toarray().astype("<i4").tofile("work/" + k + ".bin")
    else:
        z = row(k)
        src = z["platform"] if z["assay"] == "array" else "rna"
        fn = "work/" + z["filename"]
        trans = z["transform"]
        tt = {
            v["sample_id"]: dict(v)
            for v in c.execute("select * from geo_samples where project=?", [project])
        }
        for t in geo[typ]:
            if t["contrast"] != tag:
                continue
            sid = t["sample_id"]
            q = tt[sid]
            pair = ""
            if r["unit"] == "paired_person":
                if typ in qc:
                    pair = qc[typ][(tag, sid)]["pair"]
                elif k in ["A300", "A302"]:
                    pair = q["title"].split("_")[1]
                else:
                    pair = q["donor_id"]
                assert pair, (k, sid)
            add(t["col"], sid, t["arm"], pair, response=q["response_raw"] or "")
    if k in bulk + sc or r["unit"] == "paired_person":
        groups = collections.defaultdict(list)
        for v in ss[n:]:
            groups[v["pair"]].append(v["arm"])
        assert len(groups) == r["n1"] and all(
            sorted(g) == ["case", "control"] for g in groups.values()
        ), (k, groups)
    else:
        assert len(ss) - n == r["n1"] + r["n0"], k
    plans.append(dict(model=k, project=project, src=src, fn=fn, transform=trans))
    rr = [
        dict(v)
        for v in db0.execute(
            "select feature,gene,effect,se,lo,hi,p,fdr from measurement where id=? and gene!='' and gene is not null",
            [r["id"]],
        )
    ]
    counts = collections.Counter(v["gene"] for v in rr)
    rr = [v for v in rr if counts[v["gene"]] == 1]
    out("work/" + k + ".map.tsv", [dict(feature=v["feature"], gene=v["gene"]) for v in rr])
    markers.extend(dict(model=k, **v) for v in rr if v["gene"] in targets)
    print(k, len(ss) - n, len(rr), flush=True)
out("members.tsv", ss)
out("plan.tsv", plans)
out("old_markers.tsv", markers)
out("work/target.tsv", [dict(gene=v) for v in sorted(targets)])
