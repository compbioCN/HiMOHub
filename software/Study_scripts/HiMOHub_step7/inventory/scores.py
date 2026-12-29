from jobs import *
import numpy as np

pop = key("projects.tsv", "project")
prog = {r["program"]: r["top30"].split("|") for r in read(R / "atlas/programs.tsv")}
bk = [r["gene"] for r in read(R / "atlas/background.tsv")]
scores = []
audit = []
for pref in ("h5", "mtx"):
    l = list(read(pref + "_libraries.tsv"))
    d = {x["gene"]: int(x["column"]) for x in read(pref + "_genes.tsv")}
    a = np.load(pref + "_counts.npz")["counts"]
    assert a.shape == (len(l), len(d))
    ix = np.array([d[w] for w in bk if w in d])
    cache = {s: np.array([d[g] for g in v if g in d], dtype=int) for s, v in prog.items()}
    for row, x in zip(l, a):
        if row["status"] != "ok":
            continue
        assert (x[x >= 0]).sum() <= ti(row["kept_umi"])
        bg = x[ix]
        bg = np.sort(bg[bg >= 0])
        n = len(bg)
        pre = len(scores)
        if n >= 10000 and ti(row["pass_barcodes"]) >= 100:
            for k, j in cache.items():
                c = x[j]
                c = c[c >= 0]
                if len(c) < 24 or (c > 0).sum() < 15:
                    continue
                r = (
                    50
                    * (np.searchsorted(bg, c, side="left") + np.searchsorted(bg, c, side="right"))
                    / n
                )
                scores.append(
                    dict(
                        file_id=row["file_id"],
                        project=row["project"],
                        program=k,
                        available=len(c),
                        detected=int((c > 0).sum()),
                        mean_percentile=round(float(r.mean()), 5),
                    )
                )
        audit.append(
            dict(
                project=row["project"],
                file_id=row["file_id"],
                format=pref,
                background=n,
                n_programs=len(scores) - pre,
                pass_barcodes=row["pass_barcodes"],
            )
        )
save("library_score_qc.tsv", audit)
save("library_scores.tsv.gz", scores)
print(len(scores), len({r["file_id"] for r in scores}), len({r["project"] for r in scores}))
