from rescue import *
import csv, warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)


def run(item):
    r = SimpleNamespace(**item)
    try:
        key = str(r.idx) + "_" + r.file_id[:16]
        if r.idx == 1976 and "Unnormalized" in r.name:
            return
        with gzip.open(r.path, "rt") as fp:
            head = fp.readline().rstrip("\r\n")
            first = fp.readline().rstrip("\r\n")
            sep = "\t" if "\t" in first else ","
            h = [q.strip() for q in next(csv.reader([head], delimiter=sep))]
            z = next(csv.reader([first], delimiter=sep))
            if len(z) == len(h) + 1:
                h.insert(0, "row")
            assert len(z) == len(h), "inconsistent columns"
            probe = next(i for i, s in enumerate(z[:3]) if re.match("^cg[0-9]{7,10}", s))
            if r.idx == 1918:
                probe = 1
            if r.idx in [1857, 1898, 1976]:
                cols = [i for i, s in enumerate(h) if s.lower().endswith("avg_beta")]
            elif r.idx == 1852:
                cols = list(range(1, len(h), 2))
                assert all(h[j] == h[j + 1] and z[j + 1].startswith("p") for j in cols)
            elif r.idx == 1918:
                cols = list(range(2, len(h)))
            else:
                cols = [
                    i
                    for i, s in enumerate(h)
                    if i > probe
                    and not re.search(
                        "detection|detected|pval|detp|signal|annotation|sig$", s, re.I
                    )
                ]
                assert len(cols) * 2 == len(h) - 1 - probe, (len(cols), len(h), probe)
            assert cols and len(set(h[i] for i in cols)) == len(cols)
        arrays = []
        for q in pd.read_csv(
            r.path,
            sep=sep,
            header=None,
            skiprows=1,
            names=list(range(len(h))),
            usecols=[probe] + cols,
            na_values=[" ", "  ", "null", "na", "NA", "NAN", "-"],
            chunksize=8000,
            low_memory=False,
        ):
            q = q[q[probe].astype(str).str.fullmatch("cg[0-9]{7,10}(_[A-Za-z0-9]+)?", na=False)]
            if not len(q):
                continue
            x = q[cols].to_numpy(dtype=float)
            if np.nanmin(x) < 0 or np.nanmax(x) > 1:
                raise ValueError("range outside 0-1")
            k = np.isfinite(x).sum(axis=1)
            ok = k > 0
            arrays.append(
                (
                    q[probe][ok].to_numpy(),
                    k[ok],
                    np.nanmean(x, axis=1)[ok],
                    np.nanmin(x, axis=1)[ok],
                    np.nanmax(x, axis=1)[ok],
                    np.nanstd(x, axis=1)[ok],
                )
            )
        obj = {
            k: np.concatenate([t[j] for t in arrays])
            for j, k in enumerate(["feature", "n", "mean", "minimum", "maximum", "sd_population"])
        }
        obj["feature"] = obj["feature"].astype("U")
        n = len(obj["n"])
        assert n > 1000 and obj["mean"].std() > 1e-5 and obj["n"].max() <= len(cols)
        info = dict(
            idx=int(r.idx),
            assay=r.assay,
            project=r.project,
            source=r.name,
            features=n,
            columns=len(cols),
            observed=int(obj["n"].sum()),
            key=key,
            file_id=r.file_id,
            kind="CpG beta values"
            if "beta" in r.name.lower() or "beta" in head.lower()
            else "CpG values [0, 1]",
            measurement="Submitted CpG probe measurements",
            method="Finite values across submitted sample columns. Probe labels retained. Detection p-values, annotation, and raw channel intensities excluded. No case assignment.",
        )
        np.savez_compressed(D / (key + ".npz"), **obj)
        (D / (key + ".json")).write_text(json.dumps(info))
        print("OK", r.idx, n, len(cols), flush=True)
    except Exception as ex:
        print("SKIP", r.idx, r.name, type(ex).__name__, str(ex)[:70], flush=True)


def human(projects):
    d = pd.read_table(W.parent / "HiMOHub_step14/release/Study_directory.tsv")
    a = pd.read_table(W.parent / "HiMOHub_phase1/tables/manifest.tsv")
    a = a.assign(project=a.projects.str.split("|", regex=False)).explode("project")
    a = a.merge(d[["idx", "assay", "project"]], on="project")
    valid = []
    for i, t in a[a.idx.isin(projects)].groupby("idx"):
        for r in t[t.name.str.contains("series_matrix")].itertuples():
            with gzip.open(r.path, "rt", errors="replace") as f:
                org = next(
                    (
                        set(ln.strip().split("\t")[1:])
                        for ln in f
                        if ln.startswith("!Sample_organism_ch1")
                    ),
                    set(),
                )
                assert org == {'"Homo sapiens"'}, i
            valid.append(i)
    return a[a.idx.isin(valid) & ~a.name.str.contains("series_matrix")].sort_values(
        "expected_bytes"
    )


if __name__ == "__main__":
    items = human(
        [
            1852,
            1853,
            1857,
            1864,
            1871,
            1872,
            1876,
            1878,
            1895,
            1897,
            1898,
            1901,
            1908,
            1912,
            1918,
            1922,
            1976,
        ]
    )
    with Pool(6) as p:
        p.map(run, items.to_dict("records"), chunksize=1)
