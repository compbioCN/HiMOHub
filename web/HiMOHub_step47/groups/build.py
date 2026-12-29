"""Run with python -B HiMOHub_step47/groups/build.py."""

import csv, gzip, sys, json, itertools, hashlib, re
from pathlib import Path
import numpy as np
from difflib import SequenceMatcher
import groups47 as g
from groups47 import BASE, OUT, RES, GS, RA, IBD, MASH, MANUAL, load

ROOT = BASE.parents[1]
OLD = ROOT / "HiMOHub_step46"
sys.path.insert(0, str(OLD))
sys.path.insert(0, str(ROOT / "HiMOHub_step30/portal31"))
import server31
import cached46, design46, compare44

svc = cached46.svc
EXT = ROOT / "HiMOHub_steps34/extended"
T = EXT / "tables"
BK = ROOT / "HiMOHub_step30/bulk31"
MX = ROOT / "HiMOHub_step30/multi31/mat"


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(p, rows):
    with open(p, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def dump(p, v):
    p.write_text(json.dumps(v, ensure_ascii=False, allow_nan=False))


def cols(rows, pred):
    return [j for j, r in enumerate(rows, 1) if pred(r)]


old = load(OLD / "release/contrasts.json")
similar = []
for r in old:
    a, b = map(str.lower, [r["a"], r["b"]])
    if set(re.findall(r"\d+", a)) != set(re.findall(r"\d+", b)):
        continue
    if (
        a == b
        or re.sub(r"[^a-z0-9]", "", a) == re.sub(r"[^a-z0-9]", "", b)
        or min(len(a), len(b)) >= 7
        and SequenceMatcher(None, a, b).ratio() > 0.92
    ):
        status = (
            "Harmonized"
            if r["key"] == GS and "pemphigoig" in a + b and "uninflamed" in a and "uninflamed" in b
            else "Preserved"
        )
        similar.append(
            {key: r[key] for key in ("project", "key", "field", "a", "b")} | dict(action=status)
        )
write(BASE / "similar_labels.tsv", similar)
print(
    "Checked",
    len(old),
    "pairs.",
    len(similar),
    "similar",
    sum(r["action"] == "Harmonized" for r in similar),
    "merged",
)

ov = {}
cov = {}
assignments = []


def add(k, fields, notes, description, meta, annotation):
    r = svc.INDEX[k]
    n = r["n"]
    assert set(notes) == set(fields) | {MANUAL} and len(meta) == n
    if k == GS:
        labels = [s["id"] for s in load(BK / "data" / (GS + ".json"))["samples"]]
    else:
        labels = load(MX / k / "info.json")["labels"]
    for j, (lab, row) in enumerate(zip(labels, meta), 1):
        annotations = annotation(row)
        choices = []
        for field, arms in fields.items():
            grp = [name for name, v in arms.items() if j in v]
            assert len(grp) <= 1
            if grp:
                choices.append(field + " = " + grp[0])
        assignments.append(
            dict(idx=r["idx"], key=k, column=j, code=lab, **annotations, groups=" | ".join(choices))
        )
    ov[k] = dict(
        idx=r["idx"],
        n=n,
        m=len(svc.open_matrix(k, r)[0]),
        fields=fields,
        context=notes,
        source=description,
        cache=[],
    )


ra = list(read(T / "gsa_samples.tsv"))
with gzip.open(T / "gsa_genus.tsv.gz", "rt") as f:
    rd = csv.reader(f, delimiter="\t")
    names = next(rd)[1:]
    rr = list(rd)
raw = np.array([row[1:] for row in rr], int)
assert len(set(names)) == 2238 and names == [r["sample"] for r in ra]
assert np.array_equal(raw.sum(0), [int(r["assigned"]) for r in ra])
assert np.array_equal(raw, np.load(MX / RA / "matrix.npy"))
assert [r[0] for r in rr] == (MX / RA / "names.txt").read_text().splitlines()
assert all(r["sample"].startswith("HC" if r["group"] == "1" else "RA") for r in ra)
shared = set(x["region"] for x in ra if x["group"] == "1") & set(
    x["region"] for x in ra if x["group"] == "2"
)
assert shared == {"Beijing", "Guangdong", "Henan", "Shanxi"}


def arm(regions):
    return {
        name: cols(ra, lambda t: t["region"] in regions and t["group"] == level)
        for name, level in [("RA", "2"), ("Healthy", "1")]
    }


raf = {"Disease": arm(shared), "Disease · Beijing": arm({"Beijing"})}
cov[RA] = {
    "Disease": [[x["region"] for x in ra], [x["month"] for x in ra]],
    "Disease · Beijing": [[x["month"] for x in ra]],
}
add(
    RA,
    raf,
    {
        "Disease": "Four regions with both groups. Adjusted means account for region and collection month. Hubei had 47 RA samples only.",
        "Disease · Beijing": "Beijing subset. Adjusted means account for collection month.",
        MANUAL: "Unadjusted sample comparison. Genera present in at least 10% of selected samples.",
    },
    "CRA003232 metadata matched by sample ID. Disease uses four regions with both groups. Beijing is a subset. Log₂ CLR, 10% prevalence and HC3 standard errors.",
    ra,
    lambda r: dict(
        source_group="RA" if r["group"] == "2" else "Healthy",
        context=r["region"],
        note="RA-only region" if r["region"] == "Hubei" else "",
    ),
)
mash = list(read(T / "MASH_16S_samples.tsv"))
ibd = list(read(T / "IBDome_16S_samples.tsv"))
for k, rows, src, name in [(MASH, mash, "MASH_16S", "counts"), (IBD, ibd, "IBDome_16S", "genus")]:
    obj = np.load(T / (src + ".npz"))
    assert np.array_equal(obj[name].T, np.load(MX / k / "matrix.npy"))
    assert np.array_equal(
        obj["raw" if k == IBD else "counts"].sum(1), [int(r["depth"]) for r in rows]
    )
    assert [r["donor"] for r in rows] == [
        list(dict.fromkeys(r["donor"] for r in rows))[i - 1] for i in svc.INDEX[k]["donors"]
    ]
    assert (
        obj["labels" if k == IBD else "asv"].tolist()
        == (MX / k / "names.txt").read_text().splitlines()
    )
assert [x["sample"] for x in mash[41:]] == ["gDNA_pos", "PBS_neg"]
vs = {
    "Visit": {
        name: cols(
            mash,
            lambda t: t["time"] == week
            and t["donor"].startswith("PartID_")
            and int(t["depth"]) >= 1000,
        )
        for name, week in [("Week 12", "12"), ("Week 24", "24"), ("Baseline", "0")]
    }
}
add(
    MASH,
    vs,
    {
        "Visit": "Complete participant pairs only. ASVs present in at least 25% of paired samples.",
        MANUAL: "Participant samples only. ASVs present in at least 25% of the selected samples.",
    },
    "E-MTAB-14061 visit and participant IDs. Positive and negative technical controls excluded. Paired log₂ CLR.",
    mash,
    lambda r: dict(
        source_group="Week " + r["time"] if r["donor"].startswith("PartID_") else "Assay control",
        context="Diet intervention",
        note="" if r["donor"].startswith("PartID_") else "Excluded",
    ),
)
ibdf = {
    "Disease": {
        name: cols(ibd, lambda r: r["arm"] == arm)
        for name, arm in [("Crohn’s disease", "case"), ("Non-IBD", "control")]
    }
}
cov[IBD] = {"Disease": [[x["center"] for x in ibd]]}
add(
    IBD,
    ibdf,
    {
        "Disease": "Adjusted means account for center. Non-IBD controls may have other conditions.",
        MANUAL: "Unadjusted comparison. Genera present in at least 20% of the selected samples.",
    },
    "IBDome stool microbiome. One sample without diagnosis excluded. Log₂ CLR, 20% prevalence and center-adjusted HC3 model.",
    ibd,
    lambda r: dict(
        source_group=dict(case="Crohn’s disease", control="Non-IBD", missing="Unknown")[r["arm"]],
        context="Stool",
        note="Excluded" if r["arm"] == "missing" else "",
    ),
)
orig = {
    r["sample_id"]: r
    for r in read(ROOT / "HiMOHub_phase1/tables/geo_samples.tsv.gz")
    if r["project"] == "GEO/GSE77361"
}
gs = [orig[i] for i in load(BK / "sources" / (GS + ".json"))["samples"]]
assert len(gs) == len(orig) == 24 and gs[-1]["title"] == "C23_2" and gs[10]["title"] == "C23"
assert [
    (r["sample_id"], r["source_name"]) for r in gs if r["disease_raw"] == "Uninflamed pemphigoig"
] == [(s, "Conjunctival whole tissue") for s in ["GSM2050703", "GSM2050705", "GSM2050707"]]
tissue = {
    name: cols(
        gs,
        lambda r: r["source_name"] == "Conjunctival whole tissue"
        and r["disease_raw"].replace("pemphigoig", "pemphigoid") == name,
    )
    for name in ("Inflamed pemphigoid", "Uninflamed pemphigoid", "Control")
}
assert [len(v) for v in tissue.values()] == [6, 6, 6]
assert [r["title"] for r in gs if "fibroblasts" in r["source_name"]] == [
    "F_SC4",
    "F_SC6",
    "F_SU6",
    "F_SU8",
    "F_SP5",
    "F_SP8",
]
sf = "Disease · omit C23_2"
gsf = {"Disease": tissue, sf: {**tissue, "Control": tissue["Control"][:-1]}}
assert set([24]) == set(tissue["Control"]) - set(gsf[sf]["Control"])
arr = np.load(BK / "sources" / (GS + ".npy"))
assert arr.min() > 0 and arr.max() > 24000 and arr.shape == (47231, 24)
assert np.array_equal(arr, svc.open_matrix(GS, svc.INDEX[GS])[0])
add(
    GS,
    gsf,
    {
        "Disease": "Whole-tissue arrays. Controls C23 and C23_2 may be replicates. Donor IDs are unavailable.",
        sf: "Whole-tissue arrays excluding possible replicate C23_2.",
        MANUAL: "Whole-tissue arrays only. C23 and C23_2 may be replicates.",
    },
    "GSE77361 whole conjunctival tissue. One source spelling corrected for three GSM records. Two fibroblast arrays per arm were excluded. Log₂(intensity + 1).",
    gs,
    lambda r: dict(
        source_group=r["disease_raw"],
        context=r["source_name"],
        note="Possible repeat"
        if r["title"] == "C23_2"
        else "Fibroblast culture excluded"
        if "fibroblasts" in r["source_name"]
        else "",
    ),
)
write(BASE / "assignments.tsv", assignments)
dump(BASE / "covariates.json", cov)
dump(BASE / "overlay.json", ov)
g.patch(svc.INDEX)
origins = {
    (RA, "Disease"): ("RA_16S_shared", 1),
    (RA, "Disease · Beijing"): ("RA_16S_Beijing", 1),
    (IBD, "Disease"): ("CD_IBDome_16S", 1),
    (MASH, "Week 12"): ("MASH_16S_w12", 1),
    (MASH, "Week 24"): ("MASH_16S_w24", 1),
}
evidence = {}
for v in read(EXT / "evidence.tsv.gz"):
    if v["job"] in {j[0] for j in origins.values()}:
        evidence.setdefault(v["job"], {})[v["feature"]] = v
links = {r["key"]: r for r in read(OLD / "release/matrices.tsv") if r["key"] in g.REVISED}
ledger = [r for r in old if r["key"] not in g.REVISED]
audit = []
for k, overlay in ov.items():
    rec = svc.INDEX[k]
    for field, arms in rec["fields"].items():
        for a, b in itertools.combinations(arms, 2):
            q = dict(field=field, a=a, b=b)
            one, two, meta = svc.design(rec, q)
            out, order, scale, feature, gene = g.calculate(svc, k, rec, one, two, meta)
            ident = hashlib.sha256(json.dumps([47, k, q, one, two]).encode()).hexdigest()[:24]
            np.save(RES / (ident + ".npy"), out, allow_pickle=False)
            overlay["cache"].append({**q, "id": ident, "scale": scale})
            mapped = lib_count = tests = 0
            if gene:
                for lib in compare44.SETS:
                    z, mapped = svc.enrich(out, gene, lib)
                    lib_count += int(bool(z and z["tested"]))
                    if z:
                        tests += z["tested"] * (int(z["up_n"] > 0) + int(z["down_n"] > 0))
            data = links[k]
            row = dict(
                idx=rec["idx"],
                key=k,
                **q,
                n1=meta["n1"],
                n2=meta["n2"],
                paired=meta["paired"],
                missing=meta["missingDonor"],
                scale=scale,
                tested=len(out),
                hits=int((out[:, 8] < 0.05).sum()),
                mapped=mapped,
                ora_libs=lib_count,
                ora_tests=tests,
                project=data["project"],
                assay=data["assay"],
                design=design46.canonical(k, one, two, meta["paired"]),
                unmatched=meta["unmatched"],
                link=data["open"].replace("http://127.0.0.1:8765", ""),
                id=ident,
            )
            assert list(row) == list(ledger[0])
            ledger.append(row)
            print(k, field, a, b, row["n1"], row["n2"], row["tested"], row["hits"], flush=True)
            if k == GS or k == MASH and b != "Baseline":
                continue
            job, direction = origins[k, field if k != MASH else a]
            eq = evidence[job]
            assert len(eq) == len(out)
            am = np.array(
                [
                    [float(eq[feature(int(y[0]))][j]) for j in ("effect", "se", "p", "fdr")]
                    for y in out
                ]
            )
            ar = np.column_stack((out[:, 3] - out[:, 4], out[:, 5], out[:, 7], out[:, 8]))
            err = np.abs(am - ar).max(0)
            print("Max difference", job, err)
            assert np.allclose(am, ar, rtol=1e-8, atol=1e-9), job
            audit.append(
                dict(
                    job=job,
                    n1=meta["n1"],
                    n2=meta["n2"],
                    features=len(out),
                    hits=row["hits"],
                    **dict(
                        zip(("max_delta_effect", "max_delta_se", "max_delta_p", "max_delta_q"), err)
                    ),
                )
            )
assert len(audit) == 5
write(BASE / "benchmarks.tsv", audit)
dump(BASE / "overlay.json", ov)
ledger.sort(key=lambda r: (r["idx"], r["key"], r["field"], r["a"], r["b"]))
write(OUT / "contrasts.tsv", ledger)
dump(OUT / "contrasts.json", ledger)
summary = dict(
    pairs=len(ledger),
    projects=len({r["idx"] for r in ledger}),
    matrices=len({r["key"] for r in ledger}),
    designs=len({r["design"] for r in ledger}),
    tests=sum(r["tested"] for r in ledger),
    paired=sum(r["paired"] for r in ledger),
    unlinked=sum(bool(r["missing"]) for r in ledger),
    ora=sum(bool(r["ora_libs"]) for r in ledger),
)
print(summary)
dump(BASE / "totals.json", summary)
