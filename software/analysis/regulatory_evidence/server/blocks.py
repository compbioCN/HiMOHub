from pathlib import Path
from multiprocessing import Pool
import csv, json, numpy as np, pandas as pd, gzip, os, subprocess, h5py
from types import SimpleNamespace

root = Path(__file__).resolve().parent
target = root / "intervals"
target.mkdir(exist_ok=True)
s = pd.read_table(
    root.parent / "molecular/intake_files.tsv.gz", low_memory=False, dtype={"idx": str}
)
s = s[~s.kind.isin(["unresolved", "Sparse matrix header"])]
m = pd.read_table(
    root.parents[1] / "source_registry/tables/manifest.tsv", low_memory=False
).set_index("file_id")
s["path"] = s.key.map(m.path)
s["bytes"] = s.key.map(m.expected_bytes)
s = s.sort_values("bytes", ascending=False)
json.dump(
    {r.key: r.path for r in s.itertuples() if r.kind in ["Signal track", "Indexed intervals"]},
    open(target / "tracks.json", "w"),
)


def process(t):
    k = t.key
    kind = t.kind
    if kind in ["Signal track", "Indexed intervals"]:
        return
    d = target / k
    if d.with_suffix(".json").exists():
        return
    p = t.path
    meta = {}
    try:
        if kind == "Genomic intervals":
            out = subprocess.check_output([str(root / "overlaps"), p, str(d) + ".bed"]).decode()
            for line in out.splitlines():
                c, i, n = line.split("\t")
                meta[c] = [int(i), int(n)]
            size = sum(z[1] for z in meta.values())
            if size != int(t.intervals):
                print("Nonpositive or invalid span", k, size, int(t.intervals), flush=True)
        elif kind == "Variant summary":
            z = []
            for a in pd.read_csv(
                p,
                sep="\t",
                chunksize=200000,
                usecols=["chromosome", "base_pair_location", "variant_id", "p_value"],
                low_memory=False,
            ):
                pos = pd.to_numeric(a.base_pair_location, errors="coerce").fillna(-1)
                pv = pd.to_numeric(a.p_value, errors="coerce")
                mask = pv.between(0, 1) & (pos > 0)
                for c, v in a.loc[mask].groupby("chromosome"):
                    chrom = str(c).removesuffix(".0")
                    z.append(
                        (
                            chrom,
                            np.rec.fromarrays(
                                [
                                    pos[v.index].values.astype("u4"),
                                    pv[v.index].values.astype("f8"),
                                    v.variant_id.astype(str).values.astype("S24"),
                                ],
                                names="pos,p,rs",
                            ),
                        )
                    )
            start = 0
            with open(str(d) + ".gwas", "wb") as g:
                for c in sorted({x for x, y in z}):
                    vals = np.concatenate([y for x, y in z if x == c])
                    vals = vals[vals["pos"].argsort()]
                    vals.tofile(g)
                    meta[c] = [start, len(vals)]
                    start += len(vals)
        elif kind == "Endogenous counts":
            m = {}
            ok = False
            with (gzip.open if p.endswith(".gz") else open)(p, "rt", errors="replace") as f:
                for l in f:
                    if "<Code_Summary>" in l:
                        ok = True
                        continue
                    if "</Code_Summary>" in l:
                        break
                    if not ok:
                        continue
                    b = l.strip().split(",")
                    if len(b) >= 4 and b[0].lower().startswith("endogenous") and b[-1].isdigit():
                        m.setdefault(b[1], []).append(float(b[-1]))
            feature = np.array(list(m))
            val = np.array([np.mean(v) for v in m.values()])
            assert len(feature)
        elif kind == "Feature matrix":
            with h5py.File(p, "r") as f:
                m = f["matrix"]
                feature = m["features/name"].asstr()[:].astype("U")
                val = np.zeros(len(feature), dtype=float)
                for j in range(0, len(m["data"]), 2000000):
                    val += np.bincount(
                        m["indices"][j : j + 2000000],
                        weights=m["data"][j : j + 2000000],
                        minlength=len(feature),
                    )
        else:
            raise ValueError(kind)
        if kind in ["Feature matrix", "Endogenous counts"]:
            k2 = t.idx + "_" + k[:16]
            h = root / "probes"
            arr = dict(
                feature=feature,
                n=np.ones(len(val), "u4"),
                mean=val,
                minimum=val,
                maximum=val,
                sd_population=np.zeros_like(val),
            )
            # A feature sum is one aggregate, not a distribution of per-cell abundances.
            np.savez_compressed(h / (k2 + ".npz"), **arr)
            info = dict(
                idx=int(t.idx),
                assay=t.assay,
                project=t.project,
                source=t.source,
                features=len(val),
                key=k2,
                file_id=k,
                kind=kind,
                measurement="Submitted endogenous signal"
                if kind == "Endogenous counts"
                else "Feature sum over submitted barcodes",
                method="One aggregate per feature. No cell-specific inference.",
            )
            (h / (k2 + ".json")).write_text(json.dumps(info))
            meta = {"rows": len(val)}
        assert meta
        d.with_suffix(".json").write_text(json.dumps(meta))
    except Exception as e:
        print("Failed", t.idx, t.key, type(e).__name__, str(e)[:120], flush=True)


if __name__ == "__main__":
    with Pool(7) as pool:
        for i, _ in enumerate(
            pool.imap_unordered(process, [SimpleNamespace(**r) for r in s.to_dict("records")])
        ):
            if i % 200 == 0:
                print(i, flush=True)
    print("finished", flush=True)
