"""Publish only complete model families. Rebuild the searchable gene index for every model."""

from aggregate67 import *
from scipy import stats
from collections import defaultdict


def catalog():
    lines = read(D / "classes.json")
    abundance = read(D / "abundance.json")
    assert not read(D / "checks.json")
    primary = read(D27 / "catalog.json")
    projects = primary["projects"]
    for c in CAT.values():
        if SRC[c["key"]] in (42, 46):
            projects[str(c["id"])]["contrasts"].append(c)
    names = {k: v["project"] for k, v in projects.items()}
    assert len(names) == 260
    for k, p in projects.items():
        for c in p["contrasts"]:
            cid = c["key"]
            index = labelmap(int(k))
            keep = []
            for m in c["models"]:
                cluster = m["cluster"]
                if cluster in index and len(index[cluster][2]) > 1:
                    continue
                m["label"] = index[cluster][1] if cluster in index else lines[cluster]
                keep.append(m)
            c["models"] = keep
    refit = set()
    with (D / "summary.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            c = next(c for c in projects[r["id"]]["contrasts"] if c["key"] == r["cid"])
            a, b, n, h, v = (int(r[t]) for t in ("n_case", "n_ref", "genes", "hits", "profiles"))
            assert (
                0 <= h <= n
                and n > 0
                and a <= c["n_case"]
                and b <= c["n_ref"]
                and v <= c["profiles"]
            )
            refit.add(r["key"])
            c["models"].append(
                dict(
                    key=r["key"],
                    cluster=r["cluster"],
                    label=r["label"],
                    level="subtype",
                    n_case=a,
                    n_ref=b,
                    n_donors=a if c["paired"] else a + b,
                    genes=n,
                    hits=h,
                    profiles=v,
                    small=min(a, b) < 5,
                    adjustment=r["adjustment"],
                )
            )
    out = {}
    cases = []
    models = []
    for k, p in projects.items():
        pr = p["contrasts"]
        for c in pr:
            cid = c["key"]
            mm = c["models"]
            aa = abundance[cid]
            assert len({(m["level"], m["label"]) for m in mm}) == len(mm)
            mm.sort(
                key=lambda u: (
                    {"all": 0, "class": 1, "subtype": 2}[u["level"]],
                    -u["n_donors"],
                    u["label"],
                )
            )
            c["prop_n"] = len(aa)
            c["prop_hits"] = sum(v["q"] < 0.05 for v in aa)
            cases.append(c)
            models += mm
        out[k] = dict(
            id=int(k),
            project=p["project"],
            contrasts=pr,
            models=sum(len(c["models"]) for c in pr),
            genes=sum(m["genes"] for c in pr for m in c["models"]),
            proportions=sum(c["prop_n"] for c in pr),
        )
    assert len(cases) == 131 and len(models) == len({m["key"] for m in models}) == 2399
    status = dict(
        comparisons=len(cases),
        models=len(models),
        gene_projects=sum(bool(r["models"]) for r in out.values()),
        proportion_projects=sum(bool(r["proportions"]) for r in out.values()),
        gene_tests=sum(x["genes"] for x in models),
        gene_hits=sum(x["hits"] for x in models),
        proportion_tests=sum(c["prop_n"] for c in cases),
        proportion_hits=sum(c["prop_hits"] for c in cases),
    )
    print(status, flush=True)
    (D / "catalog.json").write_text(
        json.dumps(dict(status=status, projects=out, abundance=abundance), allow_nan=False)
    )
    (D / "refit_keys.json").write_text(json.dumps(sorted(refit)))
    return out, refit


def rows(d):
    key, path, n, h = d
    z = pd.read_table(
        path,
        quoting=csv.QUOTE_NONE,
        keep_default_na=False,
        dtype={"gene": str},
        float_precision="round_trip",
    )
    assert len(z) == n and z.gene.is_unique, (key, n, len(z))
    val = z[["logFC", "CI.L", "CI.R", "P.Value", "adj.P.Val"]].to_numpy(dtype="d")
    assert np.isfinite(val).all() and int((val[:, 4] < 0.05).sum()) == h
    assert np.allclose(
        stats.false_discovery_control(val[:, 3]), val[:, 4], rtol=1e-8, atol=1e-250
    ), key
    gene = core.get_indexer(z.gene.str.upper()).astype("i4")
    assert gene.min() >= 0
    return gene, val


if __name__ == "__main__":
    os.umask(0o077)
    out, refit = catalog()
    files = []
    keys = []
    for project in out.values():
        for c in project["contrasts"]:
            for m in c["models"]:
                root = (
                    D / "tests"
                    if m["key"] in refit
                    else {
                        9: G / "models",
                        27: D27 / "tests",
                        42: D42.parent / "newde/tests",
                        46: D46 / "tests",
                    }[SRC[c["key"]]]
                )
                path = root / (m["key"] + ".de.tsv.gz")
                assert path.is_file(), path
                files.append((m["key"], path, m["genes"], m["hits"]))
                keys.append(m["key"])
    core = pd.Index(sorted(set(str(x).upper() for x in orig.genes)))
    size = sum(t[2] for t in files)
    code = np.empty(size, "i4")
    idx = np.empty(size, "i4")
    vals = np.empty((size, 5), "d")
    with multiprocessing.get_context("fork").Pool(10) as pool:
        offset = 0
        for j, (genes, values) in enumerate(pool.imap(rows, files)):
            s = slice(offset, offset + len(genes))
            code[s] = genes
            idx[s] = j
            vals[s] = values
            offset += len(genes)
            if j % 250 == 0:
                print(j, offset, flush=True)
    assert offset == size
    order = np.argsort(code, kind="stable")
    start = np.r_[0, np.bincount(code, minlength=len(core)).cumsum()]
    (D / "genes.json").write_text(json.dumps(dict(zip(core, range(len(core))))))
    (D / "keys.json").write_text(json.dumps(keys))
    for k, a in [("offset", start), ("index", idx[order]), ("values", vals[order])]:
        np.save(D / k, a)
    print("gene index", len(keys), size, flush=True)
