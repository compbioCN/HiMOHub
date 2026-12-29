import sys, json, hashlib, math, re
from functools import lru_cache
from pathlib import Path
import numpy as np
import version15 as v

W = Path(__file__).resolve().parents[1]
R = W / "server"
C = R / "cache"
T = R / "intervals"
sys.path.insert(0, str(W / "molecular/lib"))
import pyBigWig

index = json.loads((C / "all.json").read_text())
tracks = json.loads((T / "tracks.json").read_text())
supp = {r["key"]: r for rr in json.loads((R / "extras.json").read_text()).values() for r in rr}


@lru_cache(128)
def get(k):
    return np.load(C / (k + ".npy"), mmap_mode="r", allow_pickle=False)


def examples(h):
    x = get(h + ".labels")
    return [str(a) for a in x[:5] if str(a).strip()]


def feat(idx, args):
    groups = index.get(idx, {})
    sample = list(dict.fromkeys(a for h in list(groups)[:3] for a in examples(h)))[:8]
    symbols = list(
        dict.fromkeys(a.strip().upper() for a in re.split("[,;\n]", args.get("q", "")) if a.strip())
    ) or [a.upper() for a in sample[:1]]
    if len(symbols) > 10 or any(len(s) > 240 for s in symbols):
        raise ValueError("Enter up to ten labels, separated by commas.")
    rows = []
    seen = set()
    labels = {t["key"]: t for t in v.clinical().get(idx, []) if "file_id" in t}
    for h, keys in groups.items():
        if not keys:
            continue
        x = get(h + ".keys")
        for s in symbols:
            a, b = [int(x.searchsorted(s.encode(), side)) for side in ("left", "right")]
            if a >= b:
                continue
            seen.add(s)
            if len(rows) + (b - a) * len(keys) > 15000:
                raise ValueError(
                    "Too many matching rows. Search a single, more specific identifier."
                )
            ids = get(h + ".loc")[a:b]
            names = get(h + ".labels")[ids]
            for key in keys:
                r = labels[key]
                z = np.load(C / (key + ".npy"), mmap_mode="r")
                for label, j, m in zip(names, ids, z[ids]):
                    vals = {k: m[k].item() if np.isfinite(m[k]) else None for k in m.dtype.names}
                    rows.append(
                        dict(
                            feature=str(label),
                            row=int(j) + 1,
                            source=r["source"],
                            measurement=r.get("measurement", r["kind"]),
                            **vals,
                        )
                    )
    return dict(
        idx=int(idx),
        examples=sample,
        q=", ".join(symbols),
        missing=[s for s in symbols if s not in seen],
        rows=rows,
    )


def track(idx, args):
    key = args.get("key", "")
    r = next(
        (
            z
            for z in v.clinical().get(idx, [])
            if z.get("key") == key and re.fullmatch("[a-f0-9]{64}", key)
        ),
        None,
    )
    if not r:
        raise ValueError("Please choose a listed track.")
    kind = r["kind"]
    gwas = kind == "Variant summary"
    if key in tracks:
        with pyBigWig.open(tracks[key]) as f:
            meta = {k: [0, x] for k, x in f.chroms().items()}
    elif kind in ("Genomic intervals", "Variant summary"):
        meta = json.loads((T / (key + ".json")).read_text())
    else:
        raise ValueError("Not a region track")
    default = next((k for k in ["chr1", "1", "1.0"] if k in meta), next(iter(meta)))
    chrom = args.get("chr") or default
    if chrom not in meta:
        raise ValueError("Select a listed chromosome.")
    i, n = meta[chrom]
    i = int(i)
    n = int(n)
    if gwas:
        raw = np.memmap(
            T / (key + ".gwas"), dtype=[("pos", "u4"), ("p", "f8"), ("rs", "S24")], mode="r"
        )[i : i + n]
        starts = raw["pos"]
    elif key not in tracks:
        raw = np.memmap(T / (key + ".bed"), dtype="u4", mode="r")
        starts = raw[i : i + n]
        ends = raw[i + n : i + 2 * n]
    if key in tracks:
        with pyBigWig.open(tracks[key]) as f:
            lo = 0
            hi = n
            if not args.get("start"):
                # Search windows only on the selected chromosome.
                for j in range(0, min(20000000, n), 1000000):
                    if f.isBigWig():
                        if f.stats(chrom, j, min(n, j + 1000000), nBins=1)[0] is not None:
                            lo = j
                            break
                    elif f.entries(chrom, j, min(n, j + 1000000), withString=False):
                        lo = j
                        break
    else:
        lo = int(starts[0])
        hi = int(starts[-1]) + 100001
    a = int(args.get("start") or lo)
    b = int(args.get("end") or min(hi, a + 1000000))
    if a < 0 or b <= a or b - a > 1000000 or b > 2**32 - 1 or (key in tracks and b > n):
        raise ValueError("Use a window of 1 to 1,000,000 bases within the chromosome.")
    edges = np.linspace(a, b, min(40, b - a) + 1, dtype="int64").tolist()

    def counts(x, y):
        return int(starts.searchsorted(y) - ends.searchsorted(x, "right"))

    rows = []
    fd = pyBigWig.open(tracks[key]) if key in tracks else None
    try:
        for x, y in zip(edges, edges[1:]):
            row = dict(chr=chrom, start=x, end=y, source=r["source"])
            if gwas:
                d = raw[starts.searchsorted(x) : starts.searchsorted(y)]
                row["count"] = len(d)
                if len(d):
                    g = d[d["p"].argmin()]
                    row.update(
                        position=int(g["pos"]),
                        variant=g["rs"].decode(errors="replace"),
                        p=float(g["p"]),
                    )
            elif fd:
                if fd.isBigWig():
                    z = fd.stats(chrom, x, y, type="mean", exact=True)[0]
                    row["mean"] = z if z is not None and math.isfinite(z) else None
                else:
                    row["count"] = len(fd.entries(chrom, x, y, withString=False) or [])
            else:
                row["count"] = counts(x, y)
            rows.append(row)
    finally:
        if fd:
            fd.close()
    return dict(rows=rows, chromosomes=list(meta), chr=chrom, start=a, end=b, kind=kind)


@lru_cache(maxsize=1)
def source_programs():
    # Share the same immutable aggregate rows as S76. No source-level IDs are exposed.
    paper = json.loads((R / "paper/S76.json").read_text())
    atlas = paper["Source27_atlas"]
    data = {}
    for row in atlas:
        data.setdefault(row["program"], []).append(row)
    tests = {}
    for row in paper["Source27_contrasts"]:
        if row["split"] == "Held out" and row["model"] == "Equal":
            tests.setdefault(row["program"], []).append(row)
    return data, tests, paper["Source27_subtypes"]


def run(args):
    if args.get("view") == "sources27":
        atlas, tests, clusters = source_programs()
        name = args.get("program", "S100 response")
        if name not in atlas:
            raise ValueError("Unknown program")
        subtypes = [
            dict(
                tissue=r["tissue"],
                modality=r["modality"],
                lineage=r["lineage"],
                name=r["name"],
                share=r[name],
            )
            for r in clusters
            if (r.get(name) or 0) > 0
        ]
        return dict(
            figure="S76",
            table="Source27_atlas",
            program=name,
            rows=atlas[name],
            subtypes=subtypes,
            contrasts=tests.get(name, []),
        )
    if args.get("view") == "paper":
        name = args.get("fig", "")
        if not re.fullmatch("(?:F[1-8]|S4[0-9]|S5[0-9]|S6[0-9]|S7[0-9])", name):
            raise ValueError("Unknown figure")
        return json.loads((R / "paper" / (name + ".json")).read_text())
    if args.get("view") == "signature":
        return signature(args)
    if args.get("view") == "enrich":
        m = args["model"]
        v.de.getmodel(args, v.de.project(args, v.de.getdata()))
        return json.loads(
            (R / "enrichment" / (hashlib.sha256(m.encode()).hexdigest() + ".json")).read_text()
        )
    idx = str(int(args["idx"]))
    return track(idx, args) if args.get("view") == "track" else feat(idx, args)


def signature(args):
    from perstudy import service as sc

    i = int(args["id"])
    g = args.get("group", "lineage")
    info = sc.query(dict(view="info", id=i))
    if g not in info["fields"]:
        raise ValueError("Choose a study grouping.")
    names = sc.parse(args)
    if len(names) < 2:
        raise ValueError("Enter two to eight distinct genes.")
    labs = [r["label"] for r in info["fields"][g]]
    k = len(labs)
    with np.load(sc.path(i) / "layout.npz") as d:
        c = d[g]
    v = sc.values(i, names)
    ok = np.isfinite(v).all(axis=1)
    if not ok.any():
        raise ValueError("No profiles with all requested features measured.")
    vals = v[ok].astype("f8")
    c = c[ok]

    def sumby(a):
        return np.bincount(c, weights=a, minlength=k)

    denom = sumby(np.ones(len(vals)))
    norm = denom.clip(1)
    means = np.array([sumby(col) for col in vals.T]) / norm
    z = vals.mean(axis=1)
    mu = sumby(z) / norm
    sd = np.maximum(0, sumby(z * z) / norm - mu * mu) ** 0.5
    a, b = vals[:, :2].T
    a0 = a - means[0, c]
    b0 = b - means[1, c]
    scale = np.sqrt(sumby(a0 * a0) * sumby(b0 * b0))
    cross = sumby(a0 * b0)
    pos = 100 * sumby((a > 0) & (b > 0)) / norm
    genes = [sc._GENES[j] for j in names]
    rows = [
        dict(
            label=lab,
            n=int(denom[j]),
            mean=float(mu[j]),
            sd=float(sd[j]),
            both=float(pos[j]),
            r=float(np.clip(cross[j] / scale[j], -1, 1))
            if scale[j] > 1e-10 and denom[j] >= 3
            else None,
            **{"m" + str(k): float(z) for k, z in enumerate(means[:, j])},
        )
        for j, lab in enumerate(labs)
        if denom[j]
    ]
    return dict(rows=sorted(rows, key=lambda r: -r["mean"]), genes=genes, n=len(vals))
