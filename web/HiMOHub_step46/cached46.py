"""Read the fixed contrast universe. Subsets and custom groups retain the live test service."""

from contrasts import folder, svc, compare44
import numpy as np, json, gzip


def run(d, download):
    k, r = svc.source(d)
    view = d.get("view", "groups")
    if view not in ("compare", "enrich") or d.get("rows") or download and view != "compare":
        return svc.execute(d, download)
    f = d.get("field", "")
    a = d.get("a", "")
    b = d.get("b", "")
    if f not in r["fields"]:
        return svc.execute(d, download)
    _, __, meta = svc.design(r, d)
    loc = folder(k, f, a, b)
    reverse = not (loc / "info.json").exists()
    if reverse:
        loc = folder(k, f, b, a)
    if not (loc / "info.json").exists():
        return svc.execute(d, download)
    info = json.loads((loc / "info.json").read_text())
    if not info["tested"]:
        raise ValueError(
            "No feature has enough complete observations and positive variance in this comparison."
        )
    ora = None
    if not download:
        lib = d.get("library", "bp")
        if lib not in compare44.SETS:
            raise ValueError("Unknown gene set library.")
        if info["mapped"] >= 5:
            with gzip.open(loc / (lib + ".json.gz"), "rt") as fp:
                ora = json.load(fp)
            if reverse:
                for suffix in ("", "_n"):
                    ora["up" + suffix], ora["down" + suffix] = (
                        ora["down" + suffix],
                        ora["up" + suffix],
                    )
        if view == "enrich":
            return ora
    x, feature, gene, scale = svc.open_matrix(k, r)
    out = np.load(loc / "results.npy", mmap_mode="r", allow_pickle=False)
    order = np.load(loc / "order.npy", mmap_mode="r", allow_pickle=False)

    def rows(ix):
        for row in svc.display_rows(out, ix, feature, gene):
            if reverse:
                row["na"], row["nb"] = row["nb"], row["na"]
                row["a"], row["b"] = row["b"], row["a"]
                row["effect"] = row["a"] - row["b"]
                row["lo"], row["hi"] = -row["hi"], -row["lo"]
            yield row

    if download:
        header = [
            "compare_by",
            "group1",
            "group2",
            "scale",
            "test",
            "row",
            "feature",
            "gene",
            "n1",
            "n2",
            "mean1",
            "mean2",
            "difference",
            "ci_low",
            "ci_high",
            "p",
            "bh_q",
        ]
        vals = (
            [f, a, b, scale, "Paired t" if meta["paired"] else "Welch t", *row.values()]
            for row in rows(order)
        )
        return (
            "HiMOHub_" + k + "_comparison.tsv",
            "text/tab-separated-values; charset=utf-8",
            svc.bulk.export(header, vals),
        )
    ix = (
        order
        if len(out) <= 25000
        else np.r_[order[:3000], order[np.linspace(3000, len(out) - 1, 5000, dtype=int)]]
    )
    return dict(
        summary=meta,
        unit=scale,
        total=len(out),
        requested=len(x),
        hits=info["hits"],
        tally=svc.threshold63.register(
            out, ix, key=k, params=d, feature=feature, gene=gene, reverse=reverse, source_n=len(x)
        ),
        rows=list(rows(ix)),
        ora=ora,
        mapped=info["mapped"],
        precomputed=True,
    )


def query(d):
    with svc.LOCK:
        return run(d, False)


def download(d):
    with svc.LOCK:
        return run(d, True)
