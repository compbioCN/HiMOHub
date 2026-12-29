"""Distinguish missing or invariant data from a completed association test."""

from pathlib import Path
import json, subprocess

D = Path(__file__).resolve().parent
EXAMPLES = json.loads((D / "examples.json").read_text())


def annotate(z):
    group = z["field274"]
    pts = {r["arm"]: [] for r in z["by_arm"]}
    for s, x, y in zip(z["units274"], *z["series"]):
        if x is not None and y is not None:
            pts[s.get(group, "All samples")].append((x, y))
    for row in z["by_arm"]:
        v = pts[row["arm"]]
        if row["n"] != len(v):
            raise ValueError("Complete observations do not match the test.")
        row["reason281"] = ""
        if row["p"] is not None:
            continue
        if not v:
            reason = "No complete observations"
        elif len(v) < 3:
            reason = "Fewer than 3 complete observations"
        else:
            fixed = [len(set(x)) == 1 for x in zip(*v)]
            reason = (
                "Both profiles constant"
                if all(fixed)
                else "First profile constant"
                if fixed[0]
                else "Second profile constant"
                if fixed[1]
                else "Not estimable"
            )
        row["reason281"] = reason
    return z


def install(cached):
    bulk = cached.svc.bulk
    if getattr(bulk, "viability281", False):
        return
    query0 = bulk.query
    download0 = bulk.download

    def query(d):
        z = query0(d)
        return annotate(z) if d.get("view") == "trace" and "by_arm" in z else z

    def download(d):
        if d.get("view") != "trace" or d.get("data274") != "ranks":
            return download0(d)
        if d.get("by275") != "1" and d.get("field") not in bulk.tissue274.get(d.get("key"), {}):
            return download0(d)
        data = query(d)
        if not data.get("by_arm"):
            raise ValueError("Two profiles are required.")
        cols = ["Matrix", "Grouping", "X", "Y", "Unit", "Test"]
        h = ["arm", "n", "rho", "p", "holm", "exact", "trials", "extreme", "seed"]
        test = "Two-sided permutation of |Spearman rho|"
        prefix = [d["key"], d.get("field") or "All samples", *data["labels"]]
        if "unassigned275" in data:
            name = "correlations"
            h = ["arm", "unit", "source_n", "eligible_n", *h[1:]]
            cols = cols[:4] + [
                "Test",
                *h,
                "Unlinked samples omitted",
                "Samples outside groups",
                "reason",
            ]
            rows = (
                [
                    *prefix,
                    test,
                    *(r.get(k) for k in h),
                    "|".join(r["omitted"]),
                    data["unassigned275"],
                    r["reason281"],
                ]
                for r in data["by_arm"]
            )
        else:
            name = "spearman"
            cols += [*h, "reason"]
            rows = (
                [*prefix, data["units274"][0]["unit"], test, *(r.get(k) for k in h), r["reason281"]]
                for r in data["by_arm"]
            )
        suffix = "-group-correlations.tsv" if name == "correlations" else "-spearman.tsv"
        return (
            "HiMOHub-" + d["key"] + suffix,
            "text/tab-separated-values; charset=utf-8",
            bulk.export(cols, rows),
        )

    bulk.query = query
    bulk.download = download
    bulk.viability281 = True


def build(out):
    s = (D.parents[1] / "HiMOHub_step275/public/bk31.js").read_text()

    def change(a, b):
        nonlocal s
        assert s.count(a) == 1, a
        s = s.replace(a, b)

    examples = {
        k: dict(field=o["field"], pair=o["pair"])
        for k, o in EXAMPLES.items()
        if o.get("groups") == o["total"]
    }
    helper = (
        (D / "examples.js")
        .read_text()
        .replace(
            "EXAMPLE_PAIRS_281", json.dumps(examples, ensure_ascii=False, separators=(",", ":"))
        )
    )
    change(
        "function evidence275(z,params,score){", helper + "\nfunction evidence275(z,params,score){"
    )
    assert s.count("r.p==null?'–':r.exact?") == 2
    s = s.replace("r.p==null?'–':r.exact?", "r.p==null?r.reason281||'–':r.exact?")
    change(
        "     if(!score&&catalog251[k]&&state251?.selected===gene",
        """     if(!score)example281($('draw'),params,z)
     if(!score&&catalog251[k]&&state251?.selected===gene""",
    )
    (out / "bk31.js").write_text(s)
    subprocess.run(["node", "--check", out / "bk31.js"], check=True)
