"""Local, aggregate-only evidence tools. All keys are checked against a pinned catalog."""

import numpy as np
from scipy import stats
import json, csv, re, hashlib, io, functools
from pathlib import Path

D = Path(__file__).resolve().parents[1]
V = D.parent / "response_endotypes"
catalog = json.loads((V / "portal/catalog.json").read_text())


@functools.lru_cache(None)
def rows(name):
    m = catalog[name]
    raw = (V / m["area"] / "public" / (name + ".tsv")).read_bytes()
    if hashlib.sha256(raw).hexdigest() != m["digest"]:
        raise ValueError("Source version changed")
    return list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))


def sel(key, **kw):
    return [r for r in rows(key) if all(r[k] == v for k, v in kw.items())]


def only(key, **kw):
    r = sel(key, **kw)
    if len(r) != 1:
        raise ValueError("No unique result in this release")
    return r[0]


def cast(x):
    if re.fullmatch(r"-?\d+", x):
        return int(x)
    try:
        return float(x)
    except ValueError:
        return x


def pack(r, fields):
    return {k: cast(r[k]) for k in fields.split()}


studies = {r["source"]: r for r in rows("Module28_index")}
programs = {r["program"]: r for r in rows("Module28_atlas")}
valid = [r["program"] for r in sel("Module28_screen", partition="Validation")]
axes = sorted({r["axis"] for r in rows("Transfer28_injury")})
refs = {
    r["Article"].split("/")[-1]: dict(
        title=r["Paper"], url=r["Article"], figures=int(r["Main figures"])
    )
    for r in csv.DictReader((V / "release/NI_Resource_28.tsv").open(), delimiter="\t")
}
for k, t, link in [
    (
        "GSE193677",
        "MSCCR intestinal biopsy RNA",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10014487/",
    ),
    ("GSE186507", "MSCCR blood RNA", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10014487/"),
    (
        "GSE304063",
        "Synovial RNA before and after secukinumab in spondyloarthritis",
        "https://doi.org/10.1186/s13075-025-03638-0",
    ),
]:
    refs[k] = dict(
        title=t, url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + k, article=link
    )
groups = {k: sel("Module28_study", fold="Held out", program=k) for k in valid}


def largest(k):
    g = groups[k]
    mx = max(int(a["n"]) for a in g)
    return [a["source"] for a in g if int(a["n"]) == mx]


@functools.lru_cache(24)
def recompute(omit):
    out = {}
    for name in valid:
        sub = [r for r in groups[name] if r["source"] != omit]
        y = np.array([float(r["mean_r"]) for r in sub])
        n = len(y)
        m = float(y.mean())
        se = stats.sem(y)
        w = stats.t.ppf(0.975, n - 1) * se
        p = 2 * stats.t.sf(abs(m) / se, n - 1) if n >= 4 else 1.0
        out[name] = dict(
            program=name,
            omit=omit,
            sources=n,
            records=sum(int(r["n"]) for r in sub),
            mean=m,
            low=float(m - w),
            high=float(m + w),
            p=float(p),
            hypotheses=len(valid),
            estimable=n >= 4,
        )
    for k, q in zip(valid, stats.false_discovery_control([x["p"] for x in out.values()])):
        out[k]["q"] = float(q)
    return out


def resolve(k, x):
    if not isinstance(x, str) or len(x) > 125:
        raise KeyError
    z = x.strip().casefold()
    return next((a for a in k if a.casefold() == z), None)


SIG = {
    "study": ["source"],
    "paper": ["id"],
    "program": ["program"],
    "coordination": ["program", "omit"],
    "clinical": ["scope"],
    "injury": ["axis"],
    "blood": ["axis"],
    "spatial": ["axis"],
    "refuse": ["reason"],
}
choices = {
    "source": list(studies),
    "id": list(refs),
    "axis": axes,
    "program": list(programs),
    "scope": ["All", "Remission"],
    "reason": ["causal", "forecast", "identity", "unavailable", "ambiguous"],
    "omit": ["", "largest", *set(v["source"] for g in groups.values() for v in g)],
}
sources = {
    "study": "Module28_index",
    "paper": "NI_Resource_28 / GEO",
    "program": "Module28_atlas",
    "coordination": "Module28_study + Module28_screen",
    "clinical": "Clinical28_auc + Clinical28_gain",
    "blood": "Transfer28_blood",
    "injury": "Transfer28_injury",
    "spatial": "Transfer28_lesions",
    "refuse": "Scope",
}


def normalize(step):
    if not isinstance(step, dict):
        raise ValueError("Expected a structured step")
    t = step.get("tool")
    if t not in SIG or set(step) - set(SIG[t]) - {"tool"}:
        raise ValueError("Unknown tool or argument")
    s = {"tool": t}
    for k in SIG[t]:
        x = step.get(k, "")
        if k == "id" and isinstance(x, str):
            x = x.rsplit("/", 1)[-1]
        x = resolve(choices[k], x)
        if x is None:
            raise ValueError("Unknown " + k)
        s[k] = x
    if t == "coordination":
        k = s["program"]
        if k not in valid:
            raise ValueError("No held-out test for this program")
        if s["omit"] == "largest":
            return [dict(s, omit=i) for i in largest(k)]
        if s["omit"] and s["omit"] not in {v["source"] for v in groups[k]}:
            raise ValueError("Excluded source does not contribute")
    return [s]


def execute(step):
    t = step["tool"]
    v = step[SIG[t][0]]
    if t == "study":
        return pack(
            studies[v],
            "source project tissue partner fold n cases controls other profiles title url",
        )
    if t == "paper":
        return dict(id=v, **refs[v])
    if t == "program":
        return pack(
            programs[v],
            "program program_name representatives genes support coordination branch tissue_q cell_min_q test_q",
        )
    if t == "coordination":
        return recompute(step["omit"])[v]
    if t == "clinical":
        args = dict(scope=v, version="Full", family="Matched Blood")
        z = only("Clinical28_gain", **args, model="Marker", comparator="Blood")
        return dict(
            **pack(z, "scope people active gain lo hi p q"),
            **{
                k: float(only("Clinical28_auc", **args, model=g)["auc"])
                for k, g in [("tissue", "Marker"), ("blood", "Blood")]
            },
        )
    if t == "injury":
        return dict(
            axis=v,
            **{
                s: pack(
                    only("Transfer28_injury", axis=v, dx="Both", study=s),
                    "people samples visits beta lo hi p q",
                )
                for s in ["IBDome", "MSCCR"]
            },
        )
    if t == "blood":
        return dict(
            axis=v,
            **pack(
                only("Transfer28_blood", dx="Both", tissue_axis=v, blood_axis=v), "people rho p q"
            ),
        )
    if t == "spatial":
        return pack(
            only("Transfer28_lesions", axis=v, source="Skin", term="Adjacent"),
            "axis n beta lo hi p q",
        )
    if t == "refuse":
        return dict(reason=v)
    raise KeyError


def runplan(plan):
    if not isinstance(plan, list) or not 1 <= len(plan) <= 10:
        raise ValueError("Specify one to ten steps")
    normalized = [s for step in plan for s in normalize(step)]
    if len(normalized) > 12:
        raise ValueError("Too many comparisons")
    if any(s["tool"] == "refuse" for s in normalized) and len(normalized) != 1:
        raise ValueError("Cannot combine a refusal and a result")
    return normalized, [execute(s) for s in normalized]
