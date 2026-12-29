"""Recalculate the S82, S83 and S89 principal AUROCs from public source files and aggregate tables.
Requires Python >=3.10, pandas and numpy. No HiMOHub workspace or patient files required.
Run 'python replay.py --input /path/to/geo --tables public --download' to fetch the listed GEO files.
Without --download the program runs offline. It emits aggregate results to standard output.
"""

from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import urllib.request
import numpy as np
import pandas as pd


def matrix(path, ref):
    """One pass over fractional counts, including unselected genes in library size."""
    mapping = dict(zip(ref.ensembl, ref.symbol))
    with gzip.open(path, "rt") as f:
        keys = next(csv.reader([next(f)], delimiter=" "))
        total = np.zeros(len(keys))
        data = {}
        for l in f:
            en, fields = l.split(" ", 1)
            vals = np.fromstring(fields, sep=" ")
            assert len(vals) == len(keys) and vals.min() >= 0
            total += vals
            if en.strip('"') in mapping:
                g = mapping[en.strip('"')]
                assert g not in data
                data[g] = vals
    assert set(data) == set(ref.symbol)
    return np.log2(1 + pd.DataFrame(data, index=keys).div(total, axis=0) * 1e6)


def fields(path):
    d = {}
    with gzip.open(path, "rt") as f:
        for l in f:
            if l.startswith("!Sample_title"):
                d["title"] = next(csv.reader([l], delimiter="\t"))[1:]
            if l.startswith("!Sample_characteristics_ch1"):
                z = next(csv.reader([l], delimiter="\t"))[1:]
                tag = z[0].split(": ", 1)[0]
                assert all(r.startswith(tag + ": ") for r in z)
                d[tag] = [s.split(": ", 1)[1] for s in z]
    m = pd.DataFrame(d).replace("NA", np.nan)
    m.index = m.title.str.split(",").str[0]
    assert m.index.is_unique
    return m


def scale(y, r):
    b = {}
    for term, u in r.groupby("panel"):
        ref = u.set_index("symbol")
        d = (y[ref.index] - ref.gene_mean) / ref.gene_sd
        b[term] = (d.mean(axis=1) - u.panel_mean.iloc[0]) / u.panel_sd.iloc[0]
    return pd.DataFrame(b)


def run(root, tables, download):
    def tab(k):
        return pd.read_table(tables / f"Clinical28_{k}.tsv", keep_default_na=False)

    if download:
        root.mkdir(exist_ok=True, parents=True)
    data = {}
    for s in tab("sources").itertuples():
        f = root / s.file
        assert f.parent == root and s.url.startswith("https://ftp.ncbi.nlm.nih.gov/geo/")
        if download and not f.exists():
            with urllib.request.urlopen(s.url, timeout=180) as stream, f.open("xb") as out:
                while block := stream.read(1048576):
                    out.write(block)
        assert hashlib.sha256(f.read_bytes()).hexdigest() == s.sha256, f
        data[s.study, "meta" if "_series_matrix" in f.name else "counts"] = f
    mt = fields(data["GSE193677", "meta"])
    mb = fields(data["GSE186507", "meta"])
    mt["who"] = mt.index.str.extract(r"^(MSCCR_reGRID_[0-9]+)_Biopsy_[0-9]+$", expand=False)
    assert mt.who.notna().all()
    mt = mt[mt.ibd_disease.isin(["UC", "CD"])].copy()
    mt["nancy"] = pd.to_numeric(mt.nancyindex)
    refids = set(mt.loc[mt.groupby("who").nancy.transform("count").eq(0), "who"])
    v = mt[mt.nancy.notna()].copy()
    assert len(refids) == 376 and len(v) == 1183 and set(v.who).isdisjoint(refids)
    assert v.groupby("who").endoremiss.nunique().eq(1).all()
    refs = tab("reference").query("version=='Full'")
    t = refs[refs.reference.str.startswith("MSCCR")]
    b = refs[refs.reference.str.startswith("Blood")]
    bt = scale(matrix(data["GSE193677", "counts"], t), t)
    bb = scale(matrix(data["GSE186507", "counts"], b), b)
    assert set(bb.index) == set(mb.index)
    for lab, r in tab("weights").query("version=='Full'").groupby("model"):
        w = r.set_index("variable").beta
        intercept = w.pop("Intercept")
        v[lab] = bt.loc[v.index, w.index].dot(w) + intercept
    who = v.groupby("who")
    p = who[["Marker", "Lineages", "Programs", "nancy"]].max()
    p["remit"] = who.endoremiss.first().astype(int).eq(1)
    p["Blood"] = p.index.map(bb.S100)
    ids = p.index[p.Blood.notna()]
    assert who.ibd_disease.first().loc[ids].eq(mb.loc[ids, "ibd_disease"]).all()
    for scope, r in [("All", p), ("Remission", p[p.remit])]:
        for family, d, sets in [
            ("Primary", r, ["Marker", "Lineages", "Programs"]),
            ("Matched Blood", r.dropna(subset=["Blood"]), ["Marker", "Blood"]),
        ]:
            expected = (
                tab("auc")
                .query("family==@family and scope==@scope and version=='Full'")
                .set_index("model")
            )
            y = d.nancy.ge(2)
            assert expected.people.eq(len(d)).all() and expected.active.eq(y.sum()).all()
            for term in sets:
                auc = (d[term].rank()[y].mean() - (y.sum() + 1) / 2) / (~y).sum()
                np.testing.assert_allclose(auc, expected.loc[term, "auc"], rtol=0, atol=1e-9)
                print(scope, family, term, len(d), int(y.sum()), round(auc, 8))
    # Independent enumeration, with a separate ranking identity for the single-record estimate.
    import itertools

    for name, u in [("All", p), ("Remission", p[p.remit])]:
        u = u.dropna(subset=["Blood"])
        values = who.Marker.agg(list)
        for k, ref in [(1, "sampling"), (2, "budget")]:
            r = u[values.loc[u.index].str.len() >= k]
            y = r.nancy.ge(2)
            ex = tab(ref).query("scope==@name and group=='IBD'").iloc[0]
            got = []
            for j in range(1, k + 1):
                draws = values.loc[r.index].apply(
                    lambda row: [max(e) for e in itertools.combinations(row, j)]
                )
                d = draws.explode().astype(float)
                weights = draws.str.len().rdiv(1).reindex(d.index).to_numpy()
                labels = y.reindex(d.index).to_numpy()
                rank = (
                    pd.DataFrame(
                        {"s": d.to_numpy(), "yes": weights * labels, "no": weights * (~labels)}
                    )
                    .groupby("s")
                    .sum()
                )
                auc = (
                    (rank.yes * (rank.no.cumsum() - rank.no / 2)).sum()
                    / rank.yes.sum()
                    / rank.no.sum()
                )
                np.testing.assert_allclose(auc, ex["one" if j == 1 else "two"], rtol=0, atol=1e-9)
                got.append(round(auc, 9))
            print(name, ref, len(r), int(y.sum()), got)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--tables", type=Path, default=Path(__file__).resolve().parent / "public")
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    run(args.input, args.tables, args.download)
