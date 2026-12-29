"""Cross-check all reported strata against the sparse expression and project aggregates."""

from mix import mixed, clusters, sc, np
from score import read, H
from collections import defaultdict, Counter
import json

rows = read(H / "breakdown.tsv")
by = defaultdict(list)
code = lambda r: (int(r["id"]), r["code"])
for r in rows:
    by[code(r)].append(r)
allkeys = {(i, c) for i, t in mixed.items() for c in t}
assert allkeys - set(by) == {(180, "L1"), (180, "L2")}
assert all(clusters[key]["flag"] == "not_testable" for key in allkeys - set(by))
codet = {code(r): r for r in read(H / "codetection.tsv")}
assert allkeys == set(codet)
summary = Counter()
gmap = {g: t for t, g in enumerate(sc.GENES)}
for i in mixed:
    lab = sc.base.info(i)["fields"]
    classes = [x["label"] for x in lab["lineage"]]
    codes = [x["label"].split()[0] for x in lab["local"]]
    with np.load(sc.base.path(i) / "layout.npz") as data:
        cls = data["lineage"]
        local = data["local"]
    with np.load(sc.base.path(i) / "local_agg.npz") as data:
        n, p, s = data["n"], data["p"], data["s"]
    grp = np.full(len(cls), -1, "i4")
    for c in mixed[i]:
        key = i, c
        z = codet[key]
        j = codes.index(c)
        fields = clusters[key]
        expected = set(
            "|".join(
                fields[attr]
                for attr in ["top_markers", "support", "runner_support", "detection_markers"]
            ).split("|")
        ) - {""}
        assert expected == {r["gene"] for r in by[key]} and len(expected) == len(by[key])
        cells = np.flatnonzero(local == j)
        a = classes.index(z["lineage_a"])
        b = classes.index(z["lineage_b"])
        grp[cells] = 2 + 3 * j
        grp[cells[cls[cells] == a]] = 3 * j
        grp[cells[cls[cells] == b]] = 1 + 3 * j
        assert len(cells) == int(z["n"]) == int(fields["n"])
        assert a != b and sorted(np.bincount(cls[cells]), reverse=True)[:2] == [
            int((cls[cells] == t).sum()) for t in (a, b)
        ]
        for kind in ["all", "a", "b"]:
            assert sum(
                int(z[kind + "_" + k]) for k in ("only_a", "only_b", "both", "neither")
            ) == int(z[kind + "_measured"])
        summary["tested_clusters"] += int(int(z["all_measured"]) > 0)
        summary["profiles"] += len(cells)
        summary["joint_panel_measured"] += int(z["all_measured"])
        summary["clusters"] += 1
    genes = sorted(set(gmap[r["gene"]] for c in mixed[i] for r in by[i, c]))
    indexes = {g: k for k, g in enumerate(genes)}
    size = 3 * len(codes)
    count = np.zeros((size, len(genes)), "i8")
    detected = np.zeros_like(count)
    total = np.zeros(count.shape)
    for u, offset, num in sc.base._UNITS[i]:
        folder = sc.base.path(i) / str(u)
        ptr = np.load(folder / "ptr.npy", mmap_mode="r")
        xx = np.load(folder / "value.npy", mmap_mode="r")
        rr = np.load(folder / "row.npy", mmap_mode="r")
        unit = grp[offset : offset + num]
        pop = np.bincount(unit + 1, minlength=size + 1)[1:]
        for t, g in enumerate(genes):
            if not sc.base._COVER[u, g]:
                continue
            count[:, t] += pop
            sl = slice(ptr[g], ptr[g + 1])
            values = xx[sl]
            gr = unit[rr[sl]] + 1
            assert (values > 0).all()
            detected[:, t] += np.bincount(gr, minlength=size + 1)[1:]
            total[:, t] += np.bincount(gr, weights=values, minlength=size + 1)[1:]
    for c in mixed[i]:
        j = codes.index(c)
        slice_all = slice(3 * j, 3 * j + 3)
        for r in by[i, c]:
            g = gmap[r["gene"]]
            t = indexes[g]
            assert count[slice_all, t].sum() == n[g, j] and detected[slice_all, t].sum() == p[g, j]
            assert np.isclose(total[slice_all, t].sum(), s[g, j], atol=0.0001, rtol=1e-5)
            for offset, k in enumerate(["a", "b"]):
                jx = 3 * j + offset
                assert (
                    int(r["tested_" + k]) == count[jx, t]
                    and int(r["detected_" + k]) == detected[jx, t]
                )
                if count[jx, t]:
                    assert (
                        abs(float(r["pct_" + k]) - 100 * detected[jx, t] / count[jx, t]) < 0.000051
                    )
                    assert abs(float(r["mean_" + k]) - total[jx, t] / count[jx, t]) < 0.00000051
                summary["verified_strata"] += 1
            summary["verified_rows"] += 1
print(summary)
(H / "mix_qa.json").write_text(json.dumps(summary, indent=2) + "\n")
