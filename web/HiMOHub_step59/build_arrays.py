"""Generate a per-sample median per gene while preserving source feature order in a second file."""

from pathlib import Path
import json, csv, sys, gzip, hashlib, warnings, multiprocessing as mp, time
from collections import defaultdict
from functools import lru_cache
import numpy as np
from scipy import linalg

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BK = ROOT / "HiMOHub_step30/bulk31"
S = BK / "sources"
D = BK / "data"
M = HERE / "maps"
OUT = HERE / "data"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(BK))
import core


def load(path):
    return json.loads(path.read_text())


def save(path, data):
    tmp = path.with_suffix(".writing")
    tmp.write_text(json.dumps(data, allow_nan=False, ensure_ascii=False, separators=(",", ":")))
    tmp.replace(path)


def catalog():
    with (ROOT / "HiMOHub_step48/portal/release/matrices.tsv").open() as f:
        return {
            r["key"]: r for r in csv.DictReader(f, delimiter="\t") if r["assay"] == "Microarray"
        }


def overrides():
    return load(M / "index.json") if (M / "index.json").is_file() else {}


def labelmap(k, ids, genes, path):
    if not path:
        return genes
    f = M / path
    with gzip.open(f, "rt") if f.suffix == ".gz" else f.open() as stream:
        names, new = zip(*(line.rstrip("\r\n").split("\t") for line in stream))
    if tuple(ids) != names:
        raise ValueError("Probe order changed " + k)
    return list(new)


@lru_cache(1)
def signatures():
    return load(BK / "terms.json")[:135]


def score(x, names):
    # Preserve eligibility, gene standardization and completeness thresholds from build31.score.
    pos = {s: j for j, s in enumerate(names)}
    need = sorted({g for _, _, panel in signatures() for g in panel if g in pos})
    if not need:
        return [], np.empty((0, x.shape[1]), dtype="f4")
    z = x[[pos[g] for g in need]].astype("f4")
    sd = np.nanstd(z, axis=1, ddof=1)
    idx = {s: j for j, s in enumerate(need) if np.isfinite(sd[j]) and sd[j] > 1e-7}
    z = (z - np.nanmean(z, axis=1)[:, None]) / np.maximum(1e-7, sd[:, None])
    records, rows = [], []
    for h, (lib, name, panel) in enumerate(signatures()):
        used = [g for g in panel if g in idx]
        if len(used) < max(3, 0.2 * len(panel)):
            continue
        v = z[[idx[g] for g in used]]
        row = np.nanmean(v, axis=0)
        row[np.isfinite(v).sum(0) < 0.5 * len(used)] = np.nan
        if np.isfinite(row).sum() < 2:
            continue
        records.append(dict(term=h, name=name, library=lib, genes=used, total=len(panel)))
        rows.append(row)
    return records, np.array(rows, dtype="f4").reshape(len(rows), x.shape[1])


def qc(k, x):
    """Repeat build31's QC for the GSE77361 log-transformed matrix."""
    mean = np.nanmean(x, axis=1)
    sd = np.nanstd(x, axis=1, ddof=1)
    n = np.isfinite(x).sum(1)
    np.save(OUT / (k + ".stat.npy"), np.column_stack((mean, sd, n)))
    valid = np.flatnonzero(np.isfinite(x).sum(0) >= min(max(3, 0.3 * len(x)), len(x)))
    ix = np.flatnonzero((n >= max(0.8 * len(valid), 2)) & np.isfinite(sd) & (sd > 1e-7))
    top = ix[np.argsort(sd[ix])[::-1][:2000]]
    z = (x[top][:, valid] - mean[top, None]) / sd[top, None]
    z[~np.isfinite(z)] = 0
    gram = z.T @ z
    eig, basis = linalg.eigh(gram, subset_by_index=[max(0, len(valid) - 10), len(valid) - 1])
    keep = eig[::-1] > 1e-9
    eig, basis = eig[::-1][keep], basis[:, ::-1][:, keep]
    loading = z @ basis / np.sqrt(eig)
    sign = np.sign(loading[np.argmax(abs(loading), axis=0), np.arange(len(eig))])
    np.savez(OUT / (k + ".pca.npz"), rows=top, loading=(loading * sign).astype("f4"))
    coords = np.full((x.shape[1], len(eig)), None, dtype=object)
    coords[valid] = np.round(basis * np.sqrt(eig) * sign, 6)
    save(
        OUT / (k + ".qc.json"),
        dict(
            pcs=(100 * eig / np.trace(gram)).tolist(),
            pca_features=len(top),
            pca_columns=len(valid),
            pc=coords.tolist(),
        ),
    )


def one(job):
    k, row, override = job
    src = BK.parent / "sc30/bulk" if k in core.models else S
    files = [
        src / (k + ".genes" if k in core.models else k + ".txt"),
        src / (k + ".npy"),
        D / (k + ".json"),
    ]
    if override:
        files.append(M / override)
    version = 4 if k in core.models or k == "m1431_61768d71e580" else 3
    key = hashlib.sha256(
        str([(str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in files] + [version]).encode()
    ).hexdigest()
    dest = OUT / (k + ".json")
    if dest.exists():
        old = load(dest)
        if old["fingerprint"] == key:
            return old
    m = load(D / (k + ".json"))
    x, ids, original = core.matrix(k)
    genes = labelmap(k, ids, original, override)
    if m["transformed"]:
        x = np.load(D / (k + ".npy"), mmap_mode="r")
    assert x.shape == (len(ids), int(row["n"])) and len(ids) == int(row["m"]) == len(genes)
    gs = defaultdict(list)
    for j, g in enumerate(genes):
        if g:
            gs[g].append(j)
    names = list(gs) if k in core.models else sorted(gs)
    rev = genes != original
    unit = m["units"]
    if k == "m900_f552924bf89b":
        unit = "log₂ RMA"
    if k == "m1431_61768d71e580":
        unit = "log₂(intensity + 1)"
    summary = dict(
        idx=int(row["idx"]),
        project=row["project"],
        key=k,
        n=x.shape[1],
        platform=m["platform"],
        units=unit,
        features=len(ids),
        mapped_probes=sum(map(len, gs.values())),
        mapped_genes=len(names),
        original_genes=m["mapped_genes"],
        multi_probe_genes=sum(len(v) > 1 for v in gs.values()),
        revised=rev,
        model=k in core.models,
        fingerprint=key,
    )
    if rev:
        with gzip.open(OUT / (k + ".symbols.gz"), "wt", compresslevel=2) as f:
            f.write("".join(g + "\n" for g in genes))
    if names:
        if k == "m1431_61768d71e580":
            x = np.log2(1.0 + np.asarray(x, dtype=float))
            qc(k, x)
        mat = np.lib.format.open_memmap(
            OUT / (k + ".npy"), mode="w+", dtype="f8", shape=(len(names), x.shape[1])
        )
        by_n = defaultdict(list)
        for i, name in enumerate(names):
            by_n[len(gs[name])].append(i)
        for size, positions in by_n.items():
            step = max(1, 1200000 // (size * x.shape[1]))
            for start in range(0, len(positions), step):
                sel = positions[start : start + step]
                ix = np.asarray([gs[names[j]] for j in sel], dtype=int)
                if size == 1:
                    mat[sel] = x[ix[:, 0]]
                else:
                    mat[sel] = np.nanmedian(np.asarray(x[ix], dtype="f8"), axis=1)
        mat.flush()
        with gzip.open(OUT / (k + ".genes.gz"), "wt", compresslevel=2) as fp:
            for g in names:
                fp.write(g + "\t" + "|".join(ids[j] for j in gs[g]) + "\n")
        var = np.load((OUT if k == "m1431_61768d71e580" else D) / (k + ".stat.npy"), mmap_mode="r")[
            :, 1
        ]
        pool = [
            genes[j] for j in np.argsort(-var) if genes[j] and np.isfinite(var[j]) and var[j] > 0
        ]
        main = ["S100A8", "CXCL8", "LYZ", "STAT1", "B2M", "GAPDH", "ACTB"]
        if k == "m900_f552924bf89b":
            main = ["XIST", "FSD2", "SLCO4A1", "PPIAP46", "STAT1", "S100A8", "ACTB"]
        summary["example"] = list(
            dict.fromkeys([v for v in main if v in gs] + pool[:50] + names[:8])
        )[:7]
        if rev or k == "m1431_61768d71e580":
            records, a = score(mat, names)
            np.save(OUT / (k + ".score.npy"), a)
            save(OUT / (k + ".score.json"), records)
            summary.update(scores=len(records), recomputed=True)
    summary.setdefault("scores", len(m["scores"]) if names else 0)
    save(dest, summary)
    return summary


if __name__ == "__main__":
    warnings.simplefilter("ignore", RuntimeWarning)
    start = time.time()
    reg = catalog()
    new = overrides()
    assert not set(new) - reg.keys()
    args = sorted(
        [(k, v, new.get(k)) for k, v in reg.items()], key=lambda x: -int(x[1]["m"]) * int(x[1]["n"])
    )
    data = {}
    with mp.get_context("fork").Pool(10, maxtasksperchild=32) as p:
        for i, v in enumerate(p.imap_unordered(one, args), 1):
            data[v["key"]] = v
            if not i % 100:
                print(i, "matrices", round(time.time() - start, 2), "s", flush=True)
    assert len(data) == 1014
    save(HERE / "arrays.json", {k: data[k] for k in reg})
    print(
        "Mapped matrices",
        sum(v["mapped_genes"] > 0 for v in data.values()),
        "revised",
        sum(v["revised"] for v in data.values()),
    )
