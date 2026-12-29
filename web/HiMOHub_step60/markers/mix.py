"""Describe local marker detection for the leading two mapped lineages of mixed clusters."""

import extract as ex
from extract import np, sc
from score import H, ROOT, anchors, LINE, read, write
from collections import defaultdict

keys = {v: k for k, v in LINE.items()}
clusters = {(int(x["id"]), x["code"]): x for x in read(H / "clusters.tsv")}
mixed = defaultdict(dict)
for x in read(ROOT / "HiMOHub_step58/annotation/cluster_summary.tsv"):
    if int(x["lineage_n"]) / int(x["n"]) < 0.8:
        mixed[int(x["id"])][x["local"].split()[0]] = x


def measured(v):
    y = v[np.isfinite(v)]
    n = len(y)
    det = int((y > 0).sum())
    return (
        n,
        det,
        round(100 * det / n, 4) if n else "",
        round(float(y.mean(dtype="f8")), 6) if n else "",
    )


def project(i):
    with np.load(sc.base.path(i) / "layout.npz") as x:
        local = x["local"]
        cls = x["lineage"]
    with np.load(sc.base.path(i) / "cell.npz") as x:
        ix = x["row"]
    for u, offset, size in sc.base._UNITS[i]:
        a, b = int(ex.units[u]["a"]), int(ex.units[u]["b"])
        assert np.array_equal(ix[offset : offset + size], ex.filtered[a:b])
    labels = [r["label"] for r in sc.base.info(i)["fields"]["lineage"]]
    details = []
    both = []
    gmap = {g: t for t, g in enumerate(sc.GENES)}
    for j, label in enumerate(sc.base.info(i)["fields"]["local"]):
        c = label["label"].split()[0]
        if c not in mixed[i]:
            continue
        src = mixed[i][c]
        row = clusters[i, c]
        cells = np.flatnonzero(local == j)
        counts = np.bincount(cls[cells], minlength=len(labels))
        a, b = sorted(
            range(len(labels)),
            key=lambda k: (-int(counts[k]), labels[k] != src["lineage_top"], labels[k]),
        )[:2]
        assert (
            len(cells) == int(row["n"])
            and counts[a] == int(src["lineage_n"])
            and labels[a] == src["lineage_top"]
            and counts[b] > 0
        )
        aa = cls[cells] == a
        bb = cls[cells] == b
        roles = defaultdict(list)
        for attr, tag in [
            ("top_markers", "top"),
            ("support", "support"),
            ("runner_support", "runner"),
            ("detection_markers", "detection"),
        ]:
            for g in row[attr].split("|"):
                if g:
                    roles[g].append(tag)

        def core(k):
            return sorted(
                g
                for g in anchors[keys[labels[k]]]
                if g in gmap and sc.MAX_FEATURES[i, gmap[g]] == 1
            )

        pa, pb = core(a), core(b)
        assert not set(pa) & set(pb)
        genes = list(dict.fromkeys([*roles, *pa, *pb]))
        v = sc.base.values(i, [gmap[g] for g in genes])[cells, :]
        rem = len(cells) - counts[a] - counts[b]
        for t, (g, r) in enumerate(roles.items()):
            xa, da, ya, ma = measured(v[aa, t])
            xb, db, yb, mb = measured(v[bb, t])
            details.append(
                dict(
                    id=i,
                    code=c,
                    project=src["project"],
                    gene=g,
                    roles="|".join(r),
                    lineage_a=labels[a],
                    n_a=counts[a],
                    tested_a=xa,
                    detected_a=da,
                    pct_a=ya,
                    mean_a=ma,
                    lineage_b=labels[b],
                    n_b=counts[b],
                    tested_b=xb,
                    detected_b=db,
                    pct_b=yb,
                    mean_b=mb,
                    n_other=rem,
                    multi_feature=int(sc.MAX_FEATURES[i, gmap[g]] > 1),
                )
            )

        def state(panel):
            u = v[:, [genes.index(g) for g in panel]]
            return np.isfinite(u).sum(axis=1) >= 3, (u > 0).sum(axis=1) >= 2

        va, ha = state(pa)
        vb, hb = state(pb)
        valid = va & vb
        rec = dict(
            id=i,
            code=c,
            project=src["project"],
            n=len(cells),
            lineage_a=labels[a],
            lineage_b=labels[b],
            anchors_a="|".join(pa),
            anchors_b="|".join(pb),
        )
        for name, sel in [("all", valid), ("a", valid & aa), ("b", valid & bb)]:
            vals = [
                int((sel & status).sum()) for status in [ha & ~hb, hb & ~ha, ha & hb, ~ha & ~hb]
            ]
            assert sum(vals) == int(sel.sum())
            for field, n in zip(
                ["measured", "only_a", "only_b", "both", "neither"], [int(sel.sum()), *vals]
            ):
                rec[name + "_" + field] = n
        both.append(rec)
    return details, both


if __name__ == "__main__":
    out = []
    records = []
    with ex.mp.get_context("fork").Pool(4, maxtasksperchild=20) as pool:
        for d, r in pool.imap(project, sorted(mixed)):
            out += d
            records += r
    assert len(records) == 671
    write("breakdown.tsv", out)
    write("codetection.tsv", records)
    print(len(out), len(records), len({(r["id"], r["code"]) for r in out}))
    print(
        {
            k: sum(r[k] for r in records)
            for k in ("n", "all_measured", "all_only_a", "all_only_b", "all_both", "all_neither")
        }
    )
