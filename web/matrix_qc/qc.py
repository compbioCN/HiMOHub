"""Cluster membership and local heterogeneity on the fixed reference atlas analysis rows."""

from env60 import *
from collections import defaultdict
import numpy as np
import multiprocessing as mp

sys.path.insert(0, str(ROOT / "study_models"))
import sc_service30 as sc

atlas = sc.base
selected = np.load(ROOT / "reference_atlas/release/analysis_rows.npy", mmap_mode="r")
units = read(atlas.H / "units.tsv")


def median(x, unit=1):
    y = x[np.isfinite(x)]
    return round(float(np.median(y)) * unit, 4) if len(y) else ""


def run(i):
    d = atlas.info(i)
    here = atlas.path(i)
    with np.load(here / "cell.npz") as f:
        rid = f["row"]
        for u, offset, n in atlas._UNITS[i]:
            a, b = int(units[u]["a"]), int(units[u]["b"])
            assert units[u]["project"] == d["project"] and b - a == n
            assert np.array_equal(rid[offset : offset + n], selected[a:b])
    assert len(rid) == d["n"]
    with np.load(here / "layout.npz") as a:
        local = a["local"].astype("i4")
        lineage = a["lineage"].astype("i4")
    with np.load(sc.W / "clinical_final" / f"{i}.npz") as a:
        sample = a["sample"].astype("i4")
        mt = a["mt"]
    with np.load(sc.W / "qc" / f"{i}.npz") as a:
        donor = sc.donor46(i, a["donor"]).astype("i4")
        ng = a["ng"]
    landmark = np.zeros(len(local), bool)
    landmark[np.load(here / "anchors.npy")] = True
    names = [t["label"] for t in d["fields"]["lineage"]]
    out = []
    detail = []
    sorted_rows = np.argsort(local, kind="stable")
    off = 0
    for j, lab in enumerate(d["fields"]["local"]):
        n = lab["n"]
        ix = sorted_rows[off : off + n]
        off += n
        assert np.all(local[ix] == j)
        code = "L" + str(j + 1)
        x = lineage[ix]
        counts = np.bincount(x, minlength=len(names))
        top, second = (list(np.argsort(-counts, kind="stable")) + [0])[:2]
        assert lab["label"] == code + " · " + names[top]
        refn = int(counts[top])
        p = counts[counts > 0] / n
        m = landmark[ix]
        obj = dict(
            id=i,
            code=code,
            n=n,
            atlas=names[top],
            atlas_n=refn,
            second=names[second] if top != second and counts[second] else "",
            second_n=int(counts[second]) if top != second else 0,
            effective_types=round(float(np.exp(-np.sum(p * np.log(p)))), 4),
            fit_n=int(m.sum()),
            fit_top_n=int((x[m] == top).sum()),
            extended_n=int((~m).sum()),
            extended_top_n=int((x[~m] == top).sum()),
            median_genes=median(ng[ix]),
            median_mt_pct=median(mt[ix], 100),
        )
        for group, vector, abbr in [("sample", sample, "S"), ("donor", donor, "D")]:
            a = vector[ix]
            use = a > 0
            vals, rev = np.unique(a[use], return_inverse=True)
            tab = np.bincount(rev * len(names) + x[use], minlength=len(vals) * len(names)).reshape(
                len(vals), len(names)
            )
            totals = tab.sum(1)
            elig = totals >= 20
            agree = tab[:, top] == tab.max(1)
            mixed = (tab * 10 >= totals[:, None]).sum(1) >= 2
            obj.update(
                {
                    group + "_n": len(vals),
                    group + "_linked": int(use.sum()),
                    group + "_max": int(max(totals, default=0)),
                    group + "_eligible": int(elig.sum()),
                    group + "_agree": int((elig & agree).sum()),
                    group + "_mixed": int((elig & mixed).sum()),
                }
            )
            if obj["second_n"] * 5 > 0 and refn * 5 < n * 4:
                for u in np.flatnonzero(elig):
                    best = int(tab[u].argmax())
                    detail.append(
                        dict(
                            id=i,
                            code=code,
                            group=group,
                            unit=f"HIM{i:03d}-{abbr}{vals[u]:05d}",
                            n=int(totals[u]),
                            top=names[best],
                            top_n=int(tab[u, best]),
                            cluster_leader_n=int(tab[u, top]),
                            cluster_runner_up_n=int(tab[u, second]),
                            multi_10pct=bool(mixed[u]),
                        )
                    )
        out.append(obj)
    assert off == len(local)
    return out, detail


if __name__ == "__main__":
    with mp.get_context("fork").Pool(7) as pool:
        results = pool.map(run, range(260))
    rows = [v for r, _ in results for v in r]
    assert len(rows) == 5210 and sum(r["n"] for r in rows) == len(selected) == 23031807
    assert sum(r["atlas_n"] * 5 < r["n"] * 4 for r in rows) == 671
    assert sum(r["atlas_n"] * 2 < r["n"] for r in rows) == 73
    write(HERE / "audit/qc.tsv", rows)
    write(HERE / "audit/unit_review.tsv", [v for _, data in results for v in data])
    print(
        "Profiles",
        len(selected),
        "clusters",
        len(rows),
        "direct fit",
        sum(r["fit_n"] for r in rows),
    )
