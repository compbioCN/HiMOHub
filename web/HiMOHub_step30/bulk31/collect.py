"""Recover original study-local measurements from public expression files."""

from pathlib import Path
import sys, os, csv, json, re, inspect, time, collections, warnings
import pandas as pd, numpy as np
import multiprocessing as mp

W = Path(__file__).resolve().parent
A = W.parents[1]
T = A / "HiMOHub_phase1/tables"
P = A / "HiMOHub_step14/omics"
S = W / "sources"
S.mkdir(exist_ok=True)
os.umask(0o077)
sys.path.insert(0, str(P))
import profiles14 as std
import profiles_supp14 as sup


def read(x):
    return pd.read_table(x, keep_default_na=False, dtype=str)


reg = {
    r["idx"]: r
    for r in json.loads((W.parent / "index/catalog.json").read_text())["rows"]
    if r["assay"] in ("Microarray", "Bulk RNA")
}
f = read(T / "manifest.tsv")
f = (
    f.assign(project=f.projects.str.split("|", regex=False))
    .explode("project")
    .merge(pd.DataFrame(reg.values())[["idx", "project", "assay"]], on="project")
)
f = f[f.category == "result"]
f.expected_bytes = f.expected_bytes.astype("int64")
meta = {
    v["source_file_id"]: v
    for v in json.loads((P / "profiles.json").read_text())
    if v["assay"] in ("Bulk RNA", "Microarray")
}


def summary(x, g, s):
    z = inspect.currentframe().f_back.f_locals
    names = z["labs"] if "labs" in z else z["t"].columns[1:]
    return x, np.asarray(g), np.asarray(s), list(names)


def dump(r, p, platform, n, scale, label, source):
    x, g, s, labs = p
    assert x.shape == (len(g), n) and n == len(labs)
    good = np.isfinite(x).any(axis=1)
    x = x[good]
    g = g[good]
    s = s[good]
    if len(x) < 5:
        raise ValueError("few_features")
    if len(set(g)) != len(g):
        raise ValueError("duplicate_keys")
    assert np.isfinite(x).sum() > 0 and not np.isinf(x).any() and np.nanmax(abs(x)) < 1e30
    assert len(set(labs)) == len(labs)
    for v in g:
        if not re.fullmatch(r"[^=@+\s][^\t\r\n@]{0,150}", v) or re.match(
            r"(?i)^(GSM[0-9]+|[ESD]RR[0-9]+|donor[ _-]?[0-9]+|patient[ _-]?[0-9]+)$", v
        ):
            raise ValueError("feature_id")
    if r.file_id in meta:
        ref = meta[r.file_id]
        assert ref["rows"] == len(x) and ref["samples"] == n and ref["project"] == r.project
        with np.load(P / "cache" / (ref["key"] + ".npz")) as z:
            old = z["feature"]
            ids = pd.Index(g).get_indexer([v.decode() for v in old])
            assert (ids >= 0).all()
            assert np.allclose(np.nanmean(x, 1)[ids], z["mean"], rtol=1e-6, atol=1e-7)
            assert np.array_equal(np.isfinite(x).sum(1)[ids], z["samples"])
    key = "m" + str(r.idx) + "_" + r.file_id[:12]
    # Labels in private input documents never appear in client responses.
    np.save(S / (key + ".npy"), x.astype("f4"))
    (S / (key + ".txt")).write_text("".join(a + "\t" + b + "\n" for a, b in zip(g, s)))
    d = dict(
        key=key,
        idx=int(r.idx),
        project=r.project,
        assay=r.assay,
        platform=platform,
        scale=scale,
        label=label,
        source=source,
        file=r.file_id,
        samples=labs,
        n=n,
        rows=len(x),
        mapped=int(np.sum(s != "")),
        prior=meta.get(r.file_id, {}).get("key"),
    )
    (S / (key + ".json")).write_text(json.dumps(d))
    return key


def setup():
    std.maps = sup.maps = std.dictionary14()
    std.summarize = sup.summarize = summary
    std.publish = sup.publish = dump
    a = pd.read_table(
        T / "geo_samples.tsv.gz",
        usecols=["project", "sample_id", "title", "organism"],
        dtype=str,
        keep_default_na=False,
    )
    sup.mixed = set(a[~a.organism.str.lower().eq("homo sapiens")].project)
    sup.lookup = {k: set(u.sample_id) | set(u.title) for k, u in a.groupby("project")}


def one(row):
    k = "m" + str(row["idx"]) + "_" + row["file_id"][:12]
    if (S / (k + ".json")).exists():
        return (k, "existing")
    r = type("Input", (), row)
    try:
        if "series_matrix" in r.name or "raw_counts_GRCh38" in r.name:
            key = std.std_file(r)
        else:
            key = sup.infer(r)
        return (key, "ok")
    except Exception as e:
        return (
            k,
            type(e).__name__
            + "_"
            + str(e)[:60].replace("\t", " ").replace("\n", " ")
            + "_"
            + str(e.__traceback__.tb_next.tb_lineno)
            if e.__traceback__.tb_next
            else type(e).__name__,
        )


def tasks():
    standard = f.name.str.contains("series_matrix|raw_counts_GRCh38.*NCBI.tsv.gz", case=False)
    used = f.loc[standard, "project"]
    others = (
        ~f.project.isin(used)
        & f.name.str.contains(
            r"\.(?:tsv|csv|txt|tab|tabular|g026|processed_matrix|gct)(?:.gz)?$", case=False
        )
        & ~f.name.str.contains(
            r"dif[f]?[-_ ]?(?:ex|gene)|fold[-_ ]?change|\bDEG|methyl|comparison|^RG_|_DE_|statistical|cluster|\.bcMatrix|cellbarcode|_barcodes|_markers|deconvol|_metadata|\.ann\.|^GSM",
            case=False,
        )
        & f.expected_bytes.between(250, 600000000)
    )
    return (
        f[(standard | f.file_id.isin(meta) | others) & ~f.name.str.contains("GPL13534")]
        .sort_values("expected_bytes", ascending=False)
        .to_dict("records")
    )


if __name__ == "__main__":
    setup()
    rows = tasks()
    print("Candidates", len(rows), time.asctime(), flush=True)
    with (
        mp.get_context("fork").Pool(int(sys.argv[1]), maxtasksperchild=32) as pool,
        (W / "collect.tsv").open("w") as out,
    ):
        for i, (k, status) in enumerate(pool.imap_unordered(one, rows)):
            print(k, status, sep="\t", file=out, flush=True)
            if i % 40 == 0:
                print(i, time.asctime(), flush=True)
