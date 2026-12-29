"""Build the read-only query reference. Run after sourcing backend/env.sh."""

from collections import defaultdict
from pathlib import Path
import json
import sys

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "ref51"
ROOT = HERE.parents[1]
REL = ROOT / "reference_atlas/release"
S17 = ROOT / "paired_tissues/study/index"
S30 = ROOT / "backend/index"
S47 = ROOT / "matrix_workspace/refs"
sys.path[:0] = [str(REL), str(ROOT / "cellular_landscape")]
from open_atlas import summary
from perstudy import service as study


def read(path):
    return json.loads(path.read_text())


def save(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, separators=(",", ":")))


def cohort(ref):
    # analysis_rows is indexed in absolute archive order. All downstream arrays are
    # indexed exclusively by the 23,031,807 named rows in this array.
    rows = np.load(REL / "analysis_rows.npy")
    assert len(rows) == 23031807 and np.all(np.diff(rows) > 0)
    with summary() as db:
        records = db.execute("""SELECT cluster,name,n,confidence,cell,nucleus
                                FROM analysis_clusters ORDER BY cluster""").fetchall()
        counts = {
            (p, k): n
            for p, k, n in db.execute(
                "SELECT project,cluster,SUM(n) FROM analysis_strata GROUP BY project,cluster"
            )
        }
        blocks = dict(db.execute("SELECT DISTINCT project,block FROM analysis_strata"))
    assert len(records) == 258 and len(counts) == 20392
    assert len(blocks) == 260 and len(set(blocks.values())) == 240
    assert sum(r[4] for r in records) == 18770949 and sum(r[5] for r in records) == 4260858
    keys = {}
    atlas = []
    for j, ((code, name, n, confidence, *_), base) in enumerate(
        zip(records, ref["clusters"], strict=True)
    ):
        assert (base["cluster"], base["subtype"], base["n"]) == (code, name, n)
        atlas.append({k: v for k, v in base.items() if k != "rank"} | {"confidence": confidence})
        keys[code] = j
    info = {}
    with h5py.File(REL / "HiMOHub.h5ad") as f:
        assert list(f["var/symbol"].asstr()[:]) == study._GENES
        xy = f["obsm/X_umap"][:][rows]
        for k in ("cluster", "project", "reference_class", "diagnosis_code", "disease", "donor"):
            ds = f["obs/" + k]
            info[k] = ds["codes"][:][rows], ds["categories"].asstr()[:].tolist()
    assert np.isfinite(xy).all()
    proj, projects = info["project"]
    assert projects == [v["project"] for v in study._STUDIES]
    k, names = info["cluster"]
    cl = np.array([keys.get(a, -1) for a in names], dtype=np.int32)[k]
    assert cl.min() == 0 and np.array_equal(np.bincount(cl), [r[2] for r in records])
    joint = np.bincount(proj.astype("i4") * 258 + cl, minlength=260 * 258).reshape(260, 258)
    assert (joint > 0).sum() == len(counts)
    for (p, c), n in counts.items():
        assert joint[projects.index(p), keys[c]] == n
    # A single deterministic display sample from the same embedding. Within-cluster
    # medians supply fallback anchors for clusters lacking large study strata.
    order = np.argsort(cl, kind="stable")
    rng = np.random.default_rng(5108)
    pts = []
    for i, ix in enumerate(np.split(order, np.cumsum(np.bincount(cl))[:-1])):
        x, y = np.median(xy[ix], axis=0)
        atlas[i].update(x=round(float(x), 5), y=round(float(y), 5))
        pts.extend(
            [
                [round(float(a), 4), round(float(b), 4), i]
                for a, b in xy[rng.choice(ix, size=min(len(ix), 120), replace=False)]
            ]
        )
    save(OUT / "background51.json", {"points": pts})
    print("Named profiles", len(cl), "background", len(pts), flush=True)
    return dict(
        rows=rows,
        xy=xy,
        keys=keys,
        cl=cl,
        info=info,
        joint=joint,
        atlas=atlas,
        blocks=blocks,
        background=len(pts),
    )


def projection(data, ref):
    # Expression aggregates and coordinates use exactly the same project × cluster
    # partition. The multi-omics coordinates are study-specific and never used here.
    labels = read(S30 / "labels.json")
    mapping = {r["label"]: r["key"] for p in study._DISPLAY["projects"] for r in p["subtypes"]}
    c, p, n, cols = [], [], [], []
    for j, (i, kind, name, size) in enumerate(labels):
        if kind != "subtype":
            continue
        code = mapping[name]
        k = data["keys"][code]
        assert size == data["joint"][i, k]
        c.append(k)
        p.append(i)
        n.append(size)
        cols.append(j)
    c, p, n, cols = map(np.asarray, (c, p, n, cols))
    assert len(c) == len(set(zip(c, p))) == 20392 and n.sum() == 23031807
    with np.load(S47 / "verify_aggregate.npz") as old:
        g = old["ix"]
        assert [study._GENES[i] for i in g] == ref["genes"]
        sums, den = old["S"], old["N"]
        assert np.all(den > 0)
    v = np.load(S30 / "data.npy", mmap_mode="r")
    mat = v[g][:, cols, :2].transpose(1, 0, 2)
    assert np.all(mat[:, :, 1] <= n[:, None])
    for t, expected in enumerate((sums, den)):
        tmp = np.zeros_like(expected)
        np.add.at(tmp, c, mat[:, :, t])
        np.testing.assert_allclose(tmp, expected, rtol=1e-7, atol=1e-6)
    mean = (sums / den).astype("f4")
    # For projection use well measured strata with at least 50 profiles. For a
    # missing feature, use the pooled measured cluster mean as a neutral estimate.
    keep = (n >= 50) & ((mat[:, :, 1] >= 0.5 * n[:, None]).mean(axis=1) >= 0.9)
    center = np.divide(
        mat[:, :, 0], mat[:, :, 1], out=mean[c], where=mat[:, :, 1] >= 0.5 * n[:, None]
    )
    proj = data["info"]["project"][0]
    joint = proj.astype("i4") * 258 + data["cl"]
    order = np.argsort(joint, kind="stable")
    edges = np.r_[0, np.cumsum(data["joint"].ravel())]
    co = np.array(
        [
            np.median(data["xy"][order[edges[j] : edges[j + 1]]], axis=0)
            for j in (p * 258 + c)[keep]
        ],
        dtype="f4",
    )
    np.savez_compressed(
        OUT / "centers51.npz", means=mean, local=center[keep], cluster=c[keep], xy=co, study=p[keep]
    )
    print("Study anchors", len(co), "clusters", len(set(c[keep])), flush=True)
    return dict(
        anchors=len(co), anchorClusters=len(set(c[keep])), anchorProfiles=int(n[keep].sum())
    )


def diseases(data, ref):
    names = {d["disease_id"]: d["label"] for d in read(S30 / "catalog.json")["diseases"]}
    programs = {v["name"]: i for i, v in enumerate(ref["programs"])}
    assert {p["name"]: p["genes"] for p in ref["programs"]} == study._SIGNATURES
    assert len(programs) == 85 and sum(len(p["genes"]) for p in ref["programs"]) == 1370
    classes = sorted(set(x["type"] for x in data["atlas"]))
    cls = np.array([classes.index(x["type"]) for x in data["atlas"]])
    assert len(classes) == 33
    inf = data["info"]
    rc, rnames = inf["reference_class"]
    dc, dnames = inf["diagnosis_code"]
    disease, text = inf["disease"]
    donor, donor_names = inf["donor"]
    case = rc == rnames.index("case")
    assert case.sum() == 11129411
    # Avoid mixed source labels, including ones with a single in-scope code.
    valid = case & (dc >= 0) & np.isin(dc, [i for i, d in enumerate(dnames) if d in names])
    valid &= ~np.isin(disease, [i for i, d in enumerate(text) if "||" in d])
    valid &= (donor >= 0) & ~np.isin(donor, [i for i, d in enumerate(donor_names) if not d])
    valid_codes = np.where(valid, dc, -1).astype("i4")
    records = defaultdict(list)
    seen = np.zeros(len(rc), dtype="u1")
    for i, s in enumerate(study._STUDIES):
        root = S17 / str(i)
        ix = np.load(root / "verified.npy")
        assert len(ix) == s["n"] and np.all(np.diff(ix.astype("i8")) > 0)
        assert (inf["project"][0][ix] == i).all()
        seen[ix] += 1
        if not valid[ix].any():
            continue
        with np.load(root / "index.npz") as z:
            grp, person, sub = z["group"], z["unit"], z["subtype"]
        header = read(root / "info.json")
        assert header["project"] == s["project"]
        sub_to_cl = np.array([data["keys"][d["key"]] for d in study.info(i)["fields"]["subtype"]])
        assert np.array_equal(sub_to_cl[sub], data["cl"][ix])
        m, r = s["donors"] + 1, len(sub_to_cl)

        def encode(g, d, j):
            return (g.astype("i8") * m + d + 1) * r + j

        with np.load(root / "programs.npz") as z:
            g, d, k, num, labels, val = (
                z[a] for a in ("group", "unit", "sub", "count", "labels", "sums")
            )
        assert list(labels) == list(study.programs(i))
        assert num.sum() == s["n"]
        if len(labels) < 40:
            continue
        ids = encode(g, d, k)
        idx = np.searchsorted(ids, encode(grp, person, sub))
        assert np.array_equal(ids[idx], encode(grp, person, sub))
        assert np.array_equal(np.bincount(idx), num)
        # Keep a paired tissues stratum only if all rows are donor-linked cases with
        # the same eligible diagnosis. Do not infer codes from project titles.
        low = np.full(len(num), len(dnames), "i4")
        high = np.full(len(num), -1, "i4")
        np.minimum.at(low, idx, valid_codes[ix])
        np.maximum.at(high, idx, valid_codes[ix])
        sel = (low >= 0) & (low == high) & (d >= 0)
        if not sel.any():
            continue
        donor_id = np.full(m, -1, dtype="i4")
        donor_id[person + 1] = donor[ix]
        assert (donor_id[person[valid[ix]] + 1] == donor[ix][valid[ix]]).all()
        combos, inv = np.unique(
            np.column_stack((low, cls[sub_to_cl[k]], donor_id[d + 1]))[sel],
            axis=0,
            return_inverse=True,
        )
        cnt = np.bincount(inv, weights=num[sel]).astype(int)
        expressed = np.zeros((len(cnt), len(labels)), dtype="f8")
        np.add.at(expressed, inv, val[:, sel].T)
        pcols = [programs[f] for f in labels]
        for code, j in np.unique(combos[:, :2], axis=0):
            take = (combos[:, 0] == code) & (combos[:, 1] == j) & (cnt >= 10)
            if take.sum() < 3:
                continue
            avg = np.full(85, np.nan)
            avg[pcols] = np.mean(expressed[take] / cnt[take, None], axis=0)
            block = data["blocks"][s["project"]]
            records[classes[j], dnames[code]].append(
                (block, i, int(cnt[take].sum()), set(combos[take, 2].tolist()), avg)
            )
    assert np.all(seen == 1)

    def available_mean(vals):
        vals = np.asarray(vals)
        count = np.isfinite(vals).sum(axis=0)
        return np.divide(np.nansum(vals, axis=0), count, where=count > 0, out=np.full(85, np.nan))

    results = []
    for (t, code), rows in sorted(records.items()):
        by_block = defaultdict(list)
        for b, i, num, d, avg in rows:
            by_block[b].append(avg)
        v = available_mean([available_mean(x) for x in by_block.values()])
        results.append(
            dict(
                type=t,
                code=code,
                disease=names[code],
                profiles=sum(x[2] for x in rows),
                studies=len(rows),
                sources=len(by_block),
                studyIds=[x[1] for x in rows],
                donors=len(set.union(*(x[3] for x in rows))),
                values=[float(a) if np.isfinite(a) else None for a in v],
            )
        )
    meta = dict(
        caseProfiles=int(case.sum()),
        donorLinkedEligible=int(valid.sum()),
        diseaseTypes=len({v["type"] for v in results}),
        diseases=len({v["code"] for v in results}),
        diseasePairs=len(results),
        diseaseProfiles=sum(v["profiles"] for v in results),
        diseaseStudies=len({i for v in results for i in v["studyIds"]}),
    )
    print(meta, flush=True)
    return results, meta


def main():
    OUT.mkdir(exist_ok=True)
    ref = read(S47 / "reference47.json")
    data = cohort(ref)
    meta = projection(data, ref)
    dis, dm = diseases(data, ref)
    public = dict(
        meta=meta
        | dm
        | dict(
            background=data["background"],
            profiles=23031807,
            cells=18770949,
            nuclei=4260858,
            clusters=258,
            types=33,
            studies=260,
            sources=240,
        ),
        genes=ref["genes"],
        programs=ref["programs"],
        atlas=data["atlas"],
        diseases=dis,
    )
    save(OUT / "reference51.json", public)


if __name__ == "__main__":
    main()
