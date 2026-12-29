from service_ex31 import *
import collections
from multiprocessing import get_context


def one(i):
    root = D / str(i)
    reg = load(root / "tf.json")
    rank = load(root / "ranks.json")
    lr = load(root / "lr.json")
    scn = np.memmap(
        root / "activity.bin", dtype="f2", mode="r", shape=(len(reg["factors"]), reg["n"])
    )
    assert scn.size == reg["scores"] and scn.nbytes == (root / "activity.bin").stat().st_size
    for j in range(0, len(scn), 12):
        blk = scn[j : j + 12].astype("f")
        assert (
            np.isfinite(blk).all()
            and max(abs(blk.mean(axis=1))) < 0.005
            and max(abs(blk.std(axis=1) - 1)) < 0.005
        )
    sums = collections.Counter()
    keys = set()
    groups = []
    for k in rank:
        vals = lr[k]
        row = {**rank[k], **{v: r for v, r in vals.items() if v not in ["donors", "pathways"]}}
        sums.update(row)
        with np.load(root / f"cci_{k}.npz") as a:
            cnt = a["count"]
            assert int(cnt.sum()) == vals["candidates"] == len(a["p"])
            assert int((a["q"] < 0.05).sum()) == int(a["sig"].sum()) == vals["enriched"]
            keys.update(np.unique(a["ids"]).tolist())
        groups.append(
            dict(
                id=i,
                project=old.study(i)["project"],
                resolution=k,
                **row,
                linked_donors=vals["donors"],
                paths=vals["pathways"],
            )
        )
    pathways = {cellchat()["pairs"][j]["path"] for j in keys}
    n = max([r["donors"] for r in lr.values()])
    label = f"{len(reg['factors']):,} TF maps · {len(pathways):,} signalling pathways"
    return dict(
        id=i,
        project=old.study(i)["project"],
        profiles=reg["n"],
        label=label,
        tf_maps=len(reg["factors"]),
        tf_values=reg["scores"],
        interactions=len(keys),
        paths=len(pathways),
        linked_donors=n,
        **dict(sums),
    ), groups


if __name__ == "__main__":
    os.umask(0o077)
    cellchat()
    with get_context("fork").Pool(8) as p:
        results = p.map(one, range(260))
    rows = [a for a, b in results]
    groups = [u for a, b in results for u in b]

    def write(path, r):
        with open(path, "w") as f:
            w = csv.DictWriter(f, fieldnames=list(r[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(r)

    write("coverage.tsv", rows)
    write("groups.tsv", groups)
    keys = [k for k in rows[0] if k not in ("id", "project", "label")]
    overview = {
        k: sum(r[k] for r in rows)
        for k in keys
        if k not in ("linked_donors", "paths", "interactions")
    }
    overview["studies"] = {k: sum(r[k] > 0 for r in rows) for k in keys}
    overview["minima"] = {k: min(r[k] for r in rows) for k in keys}
    overview["maxima"] = {k: max(r[k] for r in rows) for k in keys}
    assert overview["profiles"] == 23031807
    print(json.dumps(overview, indent=2))
    Path("summary.json").write_text(json.dumps(overview, indent=2))
    Path("coverage.json").write_text(json.dumps({a["id"]: a for a in rows}, ensure_ascii=False))
