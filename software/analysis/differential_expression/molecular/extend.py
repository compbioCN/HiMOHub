import sys, os, gzip, re, csv, json, struct
from pathlib import Path
from multiprocessing import get_context
from types import SimpleNamespace
import pandas as pd, numpy as np, h5py

D = Path(__file__).resolve().parent
H = D.parent
sys.path.insert(0, str(D / "lib"))
import pyBigWig

cache = D / "extra"
cache.mkdir(exist_ok=True)


def stream(p, n):
    return gzip.open(p, "rt", errors="replace") if n.endswith(".gz") else open(p, errors="replace")


def process(r):
    name = r.name.lower()
    path = r.path
    dest = cache / (str(r.idx) + "_" + r.file_id + ".json")
    if dest.exists():
        return
    info = dict(
        idx=r.idx, assay=r.assay, source=r.name, key=r.file_id, project=r.project, kind="unresolved"
    )

    def score(kind, **kwargs):
        info.update(kind=kind, **kwargs)

    try:
        if not os.path.isfile(path):
            raise ValueError("File unavailable")
        if re.search(r"\.(bw|bigwig|bb|bigbed)$", name):
            with pyBigWig.open(path) as f, open(path, "rb") as fp:

                def offset(i):
                    fp.seek(i)
                    return struct.unpack("<Q", fp.read(8))[0]

                if f.isBigWig():
                    nn = f.header()["nBasesCovered"]
                    a = f.chroms()
                    off = offset(44)
                    if off:
                        fp.seek(off)
                        nc, vmin, vmax, ss, ss2 = struct.unpack("<Qdddd", fp.read(40))
                        assert nn == nc
                        score(
                            "Signal track",
                            chromosomes=len(a),
                            bases=nn,
                            coverage=100 * nn / sum(a.values()),
                            mean=ss / nn if nn else None,
                            sd=np.sqrt(max(0, ss2 / nn - (ss / nn) ** 2)) if nn else None,
                        )
                elif f.isBigBed():
                    score(
                        "Indexed intervals",
                        chromosomes=len(f.chroms()),
                        intervals=offset(offset(16)),
                        bases=f.header()["nBasesCovered"],
                    )
        elif (
            re.search(r"\.(bed|narrowpeak|broadpeak|gappedpeak)(.gz)?$", name)
            or r.role == "peaks_genomic_features"
            and name.endswith(".gz")
        ):
            total = 0
            chrom = set()
            spans = 0
            bad = 0
            with stream(path, name) as f:
                for row in f:
                    if row.startswith(("track", "browser", "#")):
                        continue
                    a = row.split(None, 3)
                    if (
                        len(a) < 3
                        or not (a[1].isdigit() and a[2].isdigit())
                        or int(a[2]) < int(a[1])
                    ):
                        bad += 1
                    else:
                        total += 1
                        spans += int(a[2]) - int(a[1])
                        chrom.add(a[0])
                    if bad > 200 and not total:
                        break
            if total and bad <= max(1, 0.01 * total) and len(chrom) < 5000:
                score(
                    "Genomic intervals",
                    intervals=total,
                    chromosomes=len(chrom),
                    mean_span=spans / total,
                    excluded=bad,
                )
        else:
            extra(r, score)
        txt = json.dumps(info, ensure_ascii=False, allow_nan=False)
    except Exception as err:
        info.update(kind="unresolved", reason="Source format or contents could not be verified")
        print(r.idx, r.name, type(err).__name__, str(err)[:90], flush=True)
        txt = json.dumps(
            {k: info[k] for k in ["idx", "assay", "source", "key", "project", "kind", "reason"]},
            ensure_ascii=False,
        )
    temp = dest.with_suffix(".part")
    temp.write_text(txt)
    temp.replace(dest)


def publish():
    allrows = [json.loads(d.read_text()) for d in sorted(cache.glob("*.json"))]
    df = pd.DataFrame(allrows)
    df.to_csv(D / "intake_files.tsv.gz", sep="\t", index=False)
    solid = df[~df.kind.isin(["unresolved", "Sparse matrix header"])]
    print(
        "quantitative",
        len(solid),
        solid.idx.nunique(),
        solid.groupby("assay").idx.nunique().to_dict(),
        flush=True,
    )
    print(df.kind.value_counts().to_dict(), flush=True)
    d = {}
    for v in allrows:
        if v["kind"] == "unresolved":
            continue
        d.setdefault(str(v["idx"]), []).append(v)
    f = D / "intake.new"
    f.write_text(json.dumps(d, ensure_ascii=False))
    f.replace(D / "intake.json")


def extra(r, score):
    name = r.name.lower()
    path = r.path
    if name.endswith((".h5", ".hdf5")):
        with h5py.File(path, "r") as f:
            if "matrix/indptr" in f and "matrix/features/name" in f:
                m = f["matrix"]
                dims = m["shape"][:]
                pos = m["indptr"][:]
                assert len(pos) == dims[1] + 1 and pos[-1] == len(m["data"])
                counts = np.zeros(int(dims[0]), float)
                for j in range(0, len(m["data"]), 2000000):
                    ids = m["indices"][j : j + 2000000]
                    v = m["data"][j : j + 2000000]
                    counts += np.bincount(ids, weights=v, minlength=len(counts))
                tags = m["features/name"].asstr()[:]
                top = [
                    f"{tags[j]} ({counts[j]:.4g})"
                    for j in np.argsort(-counts)[:10]
                    if counts[j] > 0
                ]
                score(
                    "Feature matrix",
                    features=int(dims[0]),
                    barcodes=int(dims[1]),
                    median_nonzero=float(np.median(np.diff(pos))),
                    top=" | ".join(top),
                )
    elif r.assay == "GWAS" and name.endswith(".gz"):
        ct = nr = 0
        best = 2
        loc = None
        for t in pd.read_csv(
            path,
            sep="\t",
            usecols=lambda h: h in ["p_value", "variant_id", "rsid"],
            chunksize=150000,
            compression="gzip",
            low_memory=False,
        ):
            ps = pd.to_numeric(t.p_value, errors="coerce")
            ps = ps[ps.between(0, 1)]
            if not len(ps):
                continue
            nr += len(ps)
            ct += int((ps < 5e-8).sum())
            if ps.min() < best:
                k = ps.idxmin()
                loc = str(t.loc[k].get("rsid", t.loc[k].get("variant_id", "")))[:60]
                best = float(ps.min())
        if nr:
            score("Variant summary", tested=nr, below_5e8=ct, lead=loc, minimum_p=best)
    elif name.endswith((".mtx", ".mtx.gz")):
        with stream(path, name) as f:
            assert "matrix coordinate" in f.readline().lower()
            shape = next(t for t in f if not t.startswith("%"))
            nf, nb, nn = map(int, shape.split())
            score("Sparse matrix header", rows=nf, columns=nb, nonzero=nn)
    elif name.endswith((".rcc", ".rcc.gz", ".dcc", ".dcc.gz")):
        with stream(path, name) as f:
            vals = []
            labels = []
            ok = False
            for line in f:
                if "<Code_Summary>" in line:
                    ok = True
                    continue
                if "</Code_Summary>" in line:
                    break
                if not ok:
                    continue
                a = line.rstrip().split(",")
                if len(a) >= 4 and a[0].lower().startswith("endogenous") and a[-1].isdigit():
                    vals.append(int(a[-1]))
                    labels.append(a[1])
            if vals:
                score(
                    "Endogenous counts",
                    features=len(vals),
                    median=float(np.median(vals)),
                    nonzero=sum(k > 0 for k in vals),
                    top=" | ".join(labels[k] for k in np.argsort(-np.array(vals))[:10]),
                )


if __name__ == "__main__":
    if "--report" not in sys.argv:
        s = pd.read_table(H / "release/Study_directory.tsv")
        f = pd.read_table(H.parent / "source_registry/tables/manifest.tsv")
        z = f.merge(
            s[s.access.eq("registration") & s.assay.ne("sc/snRNA")],
            left_on="projects",
            right_on="project",
        )
        z = (
            z[(z.category == "result") & ~z.name.str.contains("series_matrix")]
            .drop_duplicates(["idx", "file_id"])
            .sort_values("expected_bytes")
        )
        jobs = [SimpleNamespace(**j) for j in z.to_dict("records")]
        with get_context("fork").Pool(5) as p:
            for n, _ in enumerate(p.imap_unordered(process, jobs, chunksize=2)):
                if n % 1500 == 1499:
                    print(n + 1, "/", len(jobs), flush=True)
                    publish()
    publish()
