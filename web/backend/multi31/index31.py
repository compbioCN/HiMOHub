from base31 import *
from collections import defaultdict, Counter


def prepare(d):
    r = json.loads((d / "info.json").read_text())
    # Do not present companion library summaries as RNA atlas analyses.
    if r["idx"] in (1830, 1836):
        r["unit"] = "companion assay"
    if (
        r["unit"] in ("statistics", "group summaries", "ratios")
        or r["idx"] == 1830
        and r["key"].endswith("test")
    ):
        r.update(variance=[], pc=[], pc_features=0)
    if r["idx"] == 1644:
        r.update(
            notes="The source array includes viral probes. Rows are assay features, not exclusively human gene symbols."
        )
    if r["idx"] == 1854:
        r.update(
            notes="Coverage at passing CpG sites. This track measures sequencing depth, not fractional methylation."
        )
    if r["idx"] == 1576:
        assert "Paneth" not in r["origin"]
    m, n = r["m"], r["n"]
    assert m > 0 and n > 0
    assert r["values"] > 0
    if r["idx"] in (1511, 1531):
        r["unit"] = "probe QC"
    if len(r["variance"]) < 2:
        r.update(variance=[], pc=[], pc_features=0)
    empty = sum(x[0] == 0 for x in r["qc"])
    if empty:
        r["notes"] += " Empty source columns retained and labelled in QC: " + str(empty) + "."
    y = np.load(d / "matrix.npy", mmap_mode="r")
    stats = np.load(d / "stats.npy", mmap_mode="r")
    assert y.shape == (m, n) and stats.shape == (m, 7) and len(r["labels"]) == len(r["qc"]) == n
    assert r["values"] == int(stats[:, 0].sum())
    for q in [0, m // 2, m - 1]:
        if np.isfinite(y[q]).any():
            assert np.isclose(np.nanmean(y[q]), stats[q, 2]) and np.isclose(
                np.nanmedian(y[q]), stats[q, 3]
            )
    if (
        not (d / "ordered.npy").exists()
        or (d / "ordered.npy").stat().st_mtime < (d / "info.json").stat().st_mtime
    ):
        b = (d / "names.txt").read_bytes()
        x = np.flatnonzero(np.frombuffer(b, "u1") == 10) + 1
        assert len(x) == m and x[-1] == len(b)
        np.save(d / "offset.npy", np.r_[0, x])
        score = stats[:, 4] if n > 1 else stats[:, 2]
        if r["key"].endswith("variants"):
            score = -stats[:, 2]
        np.save(d / "ordered.npy", np.argsort(-score, kind="stable").astype("i"))
    return {k: v for k, v in r.items() if k not in ["pc", "labels", "qc", "variance"]}


if __name__ == "__main__":
    f = defaultdict(list)
    with get_context("fork").Pool(10) as p:
        for x in p.imap(prepare, sorted(d.parent for d in OUT.glob("*/info.json"))):
            f[x["idx"]].append(x)
    (P / "matrices.tmp").write_text(json.dumps(f, allow_nan=False))
    (P / "matrices.tmp").replace(P / "matrices.json")
    print(len(f), sum(map(len, f.values())), Counter(R[i]["assay"] for i in f))
