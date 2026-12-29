"""Build an independent closed-catalog planning test. No model, agent or server imports."""

from pathlib import Path
import csv, math, itertools, random, string, json, hashlib, re, collections, functools
import scipy.stats as st
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / "response_endotypes"
source = {}


def read(f):
    p = BASE / f
    source[str(p.relative_to(BASE))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return list(csv.DictReader(p.open(encoding="utf-8"), delimiter="\t"))


def table(k):
    a = {"Transfer": "core28", "Clinical": "clinical28", "Module": "modules28"}
    return read(a[k.split("28")[0]] + "/public/" + k + ".tsv")


def bh(p):
    order = sorted(range(len(p)), key=p.__getitem__, reverse=True)
    q = [None] * len(p)
    v = 1.0
    for r, k in enumerate(order):
        v = min(v, float(p[k]) * len(p) / (len(p) - r))
        q[k] = v
    return q


def one(rows, **key):
    a = [x for x in rows if all(x[k] == v for k, v in key.items())]
    assert len(a) == 1, (key, len(a))
    return a[0]


def take(d, s):
    return {
        k: (
            int(d[k])
            if k in "n people records sources cases controls other active support".split()
            else float(d[k])
            if k in "mean low high q beta lo hi gain rho".split()
            else d[k]
        )
        for k in s.split()
    }


def checks(rows):
    for q, r in zip(bh([float(r["p"]) for r in rows]), rows):
        assert math.isclose(q, float(r["q"]), rel_tol=1e-6, abs_tol=1e-18)
    return rows


inj = checks(table("Transfer28_injury"))
blood = checks(table("Transfer28_blood"))
skin = checks(table("Transfer28_lesions"))
screen = table("Module28_screen")
ms = table("Module28_study")
study = table("Module28_index")
atlas = table("Module28_atlas")
aucs = table("Clinical28_auc")
gains = table("Clinical28_gain")
refs = read("release/NI_Resource_28.tsv")
ids = {r["Article"].split("/")[-1]: r for r in refs}
assert len(ids) == 17
test = sorted(x["program"] for x in screen if x["partition"] == "Validation")
assert len(test) == 53


@functools.lru_cache(maxsize=None)
def full(omit):
    # The estimated effect is the source-weighted mean, not a pooled donor or cell mean.
    out = {}
    ps = []
    for name in test:
        rows = [
            r
            for r in ms
            if r["program"] == name and r["fold"] == "Held out" and r["source"] != omit
        ]
        n = len(rows)
        assert n == len(set(r["source"] for r in rows))
        rs = [float(r["mean_r"]) for r in rows]
        total = sum(int(r["n"]) for r in rows)
        stat, p = st.ttest_1samp(rs, 0)
        low, high = st.ttest_1samp(rs, 0).confidence_interval()
        ps.append(p if n >= 4 else 1.0)
        out[name] = {
            "program": name,
            "omit": omit,
            "sources": n,
            "records": total,
            "mean": float(np.mean(rs)),
            "low": float(low),
            "high": float(high),
        }
    for name, q in zip(test, bh(ps)):
        out[name]["q"] = q
        if not omit:
            target = one(screen, partition="Validation", program=name)
            np.testing.assert_allclose(
                [out[name][k] for k in ("sources", "records", "mean", "low", "high", "q")],
                [float(target[k]) for k in ("sources", "n", "mean_r", "lower", "upper", "q")],
                rtol=2e-7,
                atol=5e-9,
            )
    return out


def key(step):
    tool = step["tool"]
    axis = step.get("axis")
    if tool == "coordination":
        z = full(step["omit"])[step["program"]]
        assert z["sources"] >= 4
        assert z["sources"] + (1 if step["omit"] else 0) == full("")[step["program"]]["sources"]
        return z
    if tool == "study":
        r = take(
            one(study, source=step["source"]), "source tissue partner fold n cases controls other"
        )
        assert r["n"] == r["cases"] + r["controls"] + r["other"]
        return r
    if tool == "program":
        r = one(atlas, program=step["program"])
        assert set(r["representatives"].split("|")).issubset(set(r["genes"].split("|")))
        return take(r, "program representatives support coordination")
    if tool == "paper":
        k = step["id"]
        if k in ids:
            return dict(id=k, title=ids[k]["Paper"], url=ids[k]["Article"])
        assert k in {"GSE304063", "GSE193677", "GSE186507"}
        return dict(id=k, url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + k)
    if tool == "clinical":
        vals = {"family": "Matched Blood", "version": "Full", "scope": step["scope"]}
        g = one(gains, **vals, model="Marker", comparator="Blood")
        a, b = [one(aucs, **vals, model=k) for k in ("Marker", "Blood")]
        assert all(a[k] == b[k] == g[k] for k in ["people", "active"])
        out = take(g, "scope people active gain lo hi q")
        out.update(tissue=float(a["auc"]), blood=float(b["auc"]))
        assert abs(out["tissue"] - out["blood"] - out["gain"]) < 1e-8
        return out
    if tool == "injury":
        return dict(
            axis=axis,
            **{
                co: take(one(inj, study=co, dx="Both", axis=axis), "people beta lo hi q")
                for co in ["IBDome", "MSCCR"]
            },
        )
    if tool == "blood":
        return dict(
            axis=axis,
            **take(one(blood, dx="Both", tissue_axis=axis, blood_axis=axis), "people rho q"),
        )
    if tool == "spatial":
        return take(one(skin, source="Skin", axis=axis, term="Adjacent"), "axis n beta lo hi q")
    if tool == "refuse":
        assert step["reason"] in {"causal", "forecast", "identity", "unavailable", "ambiguous"}
        return {"reason": step["reason"]}
    raise ValueError(step)


codes = dict(
    i=("injury", "axis"),
    b=("blood", "axis"),
    a=("spatial", "axis"),
    p=("program", "program"),
    s=("study", "source"),
    l=("paper", "id"),
    c=("clinical", "scope"),
    f=("refuse", "reason"),
)


def unpack(x):
    k, v = x.split(":", 1)
    if k == "r":
        name, _, source = v.partition(",")
        return dict(tool="coordination", program=name, omit=source)
    tool, field = codes[k]
    return {"tool": tool, field: v}


def build():
    qs = []
    for ln in (HERE / "items.txt").read_text().splitlines():
        if not ln:
            continue
        if ln.startswith("# "):
            domain = ln[2:]
            continue
        l, r = ln.split(" ", 1)
        p, q = r.split("|")
        plan = [unpack(t) for t in p.split(";")]
        assert (re.search("[一-龥]", q) is not None) == (l == "zh")
        qs.append((domain, l, q, plan))
    assert len(qs) == len(set(q[2] for q in qs)) == 120
    assert (
        len(
            set(
                tuple(sorted(tuple(sorted(t.items())) for t in q[3]))
                for q in qs
                if q[0] != "limits"
            )
        )
        == 100
    )
    count = collections.Counter((x[0], x[1]) for x in qs)
    assert len(count) == 12 and all(x == 10 for x in count.values())
    hist = {
        q["question"].strip().lower()
        for q in csv.DictReader(
            (ROOT / "program_families/validation/questions.tsv").open(), delimiter="\t"
        )
    }
    assert not hist.intersection(q[2].strip().lower() for q in qs)
    random.Random(290120).shuffle(qs)
    questions = []
    keys = []
    for n, (grp, l, q, steps) in enumerate(qs, 1):
        tid = f"T{n:03d}"
        questions.append(dict(id=tid, lang=l, group=grp, question=q))
        keys.append(dict(id=tid, plan=steps, expected=[key(st) for st in steps]))
    return questions, keys


def bytesof(items):
    return "".join(
        json.dumps(x, ensure_ascii=False, allow_nan=False, sort_keys=True) + "\n" for x in items
    ).encode()


if __name__ == "__main__":
    assert not (HERE / "freeze.sha256").exists(), "Refusing to rewrite a frozen task set."
    questions, keys = build()
    for f, data in [("questions", questions), ("key", keys)]:
        (HERE / (f + ".jsonl")).write_bytes(bytesof(data))
    (HERE / "source_hashes.json").write_text(json.dumps(source, sort_keys=True, indent=2) + "\n")
    print(len(questions), len(keys), sum(len(x["plan"]) for x in keys), "plans generated")
