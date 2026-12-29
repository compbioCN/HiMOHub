"""Check aggregated sc/sn count tables and refit PD SLC2A3 from persisted counts."""

from pathlib import Path
import os, csv, gzip, itertools, json, subprocess
from collections import Counter, defaultdict
import numpy as np
from scipy.stats import t, false_discovery_control as bh
from scipy.sparse import load_npz

if not __debug__:
    raise RuntimeError("Use normal Python mode")
os.chdir(Path(__file__).resolve().parents[1])
P = Path("analysis")


def read(p):
    with (gzip.open if str(p).endswith(".gz") else open)(p, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def design(rows, adj):
    x = [np.ones(len(rows)), np.array([r["arm"] == "case" for r in rows], float)]
    if adj != "none":
        for col in adj.split("+"):
            a = np.array([r[col] for r in rows])
            if len(set(a)) == 1:
                continue
            if col == "age":
                x.append(a.astype(float) - a.astype(float).mean())
            else:
                x.extend([a == v for v in sorted(set(a))[1:]])
    return np.stack(x, axis=1)


def check(x, y, k):
    a = np.array(x, float)
    b = np.array(y, float)
    d = float(np.max(np.abs(a - b)))
    assert d < 1e-7, (k, d, x, y)
    errors[k] = max(errors[k], d)


def fits(rows, x, name):
    for f in ("p", "fdr"):
        assert all(bool(r["p"]) == bool(r[f]) for r in rows)
    use = [r for r in rows if r["p"]]
    if use:
        check(bh([float(r["p"]) for r in use]), [r["fdr"] for r in use], name)


def counts(d):
    return dict(
        donor_keys=len(d),
        donors_pass=sum(x[2] >= 100 for x in d),
        eligible=sum(x[1] for x in d),
        qc_cells=sum(x[2] for x in d),
        cells_after_donor_filter=sum(x[2] for x in d if x[2] >= 100),
    )


errors = defaultdict(float)
n = Counter()
ks = {}
dups = 0
summ = list(read(P / "summary.tsv"))
comp = list(read(P / "composition.tsv"))
tests = list(read(P / "tests.tsv"))
metadata = json.loads(Path("logs/sc_summary.json").read_text())
markers = {(r["job"], r["lineage"], r["feature"]): r for r in read(P / "markers.tsv")}
report = {
    "scope": "Independent check of persisted donor-level counts, cross-file totals, composition HC3, within-lineage BH and direction. Same R statistical engine for targeted refit, no H5 reread."
}
pd_results = []
pd_comp = []
for summary in summ:
    job = summary["job"]
    path = P / job
    qc = list(read(path / "qc.tsv"))
    s = list(read(path / "pseudobulk.tsv"))
    fine = list(read(path / "cell_types.tsv"))
    dc = {r["donor"]: r for r in qc}
    assert len(dc) == len(qc) == int(summary["donors"])
    assert all(r["arm"] in ("case", "control") for r in qc)
    for a in ("case", "control"):
        group = [r for r in qc if r["arm"] == a]
        passed = [r for r in group if int(r["kept"]) >= 100]
        assert [len(group), len(passed), sum(int(r["kept"]) for r in passed)] == [
            int(summary[a + "_" + v]) for v in ("input", "pass", "cells")
        ]
    for k in ("eligible", "after_doublet", "kept"):
        assert sum(int(i[k]) for i in qc) == int(summary[k])
    for r in qc:
        key = (summary["file_id"], r["donor"])
        v = (r["arm"], int(r["eligible"]), int(r["kept"]), summary["suspension"])
        if key in ks:
            assert v == ks[key] and v[0] == "control"
            dups += 1
        ks[key] = v
    mat = load_npz(path / "counts.npz")
    assert (
        mat.shape == (len(s), int(summary["genes"]))
        and np.all(mat.data >= 0)
        and np.all(mat.data == np.round(mat.data))
    )
    assert np.array_equal(mat.sum(axis=1).A1, [int(r["umi"]) for r in s])
    assert int(mat.sum()) == int(summary["total_umi"])
    fs = Counter()
    bs = Counter()
    grouped = Counter()
    for r in fine:
        assert r["arm"] == dc[r["donor"]]["arm"]
        fs[r["donor"], r["cell_type"]] += int(r["kept"])
        grouped[r["donor"], r["lineage"]] += int(r["kept"])
    for r in s:
        assert r["arm"] == dc[r["donor"]]["arm"]
        bs[r["donor"], r["lineage"]] += int(r["cells"])
    assert len(bs) == len(s) and bs == grouped
    assert all(sum(v for (k, a), v in bs.items() if k == r["donor"]) == int(r["kept"]) for r in qc)
    for variant in ["main"] + ({"PD_gum": ["v3"], "RA_blood": ["depth"]}.get(job, [])):
        name = job if variant == "main" else job + "_" + variant
        group = "main" if variant == "main" else "sensitivity"
        donors = [
            r
            for r in qc
            if int(r["kept"]) >= 100
            and (variant != "v3" or r["chemistry"] == "10x 3' v3")
            and (variant != "depth" or float(r["median_umi"]) >= 500)
        ]
        ids = {r["donor"] for r in donors}
        adj = "study+sex" if variant == "v3" else summary["adjust"]
        X = design(donors, adj)
        g = X[:, 1] == 1
        A = np.linalg.pinv(X)
        for level, data in [("broad", bs), ("fine", fs)]:
            rows = [r for r in comp if r["job"] == name and r["scope"] == level]
            fits(rows, X, "composition_BH")
            ys = []
            for row in rows:
                assert (g.sum(), (~g).sum()) == (int(row["n1"]), int(row["n0"]))
                y = np.array(
                    [100 * data[r["donor"], row["cell_type"]] / int(r["kept"]) for r in donors]
                )
                ys.append(y)
                check(
                    [y[g].mean(), y[~g].mean()], [row["mean1"], row["mean0"]], "composition_means"
                )
                if row["status"] == "ok":
                    b = A @ y
                    err = (y - X @ b) / (1 - (X @ A).diagonal())
                    se = np.linalg.norm(A[1] * err)
                    df = len(y) - X.shape[1]
                    ci = t.ppf(0.975, df) * se
                    val = [b[1], se, b[1] - ci, b[1] + ci, 2 * t.sf(abs(b[1] / se), df)]
                    check(
                        val, [row[k] for k in ["effect", "se", "lo", "hi", "p"]], "composition_HC3"
                    )
                    n["hc3"] += 1
                if (
                    job == "PD_gum"
                    and level == "broad"
                    and row["lineage"] in ("Neutrophil", "Epithelial", "Mural", "Fibroblast")
                ):
                    pd_comp.append(
                        {
                            k: row[k]
                            for k in [
                                "job",
                                "lineage",
                                "n1",
                                "n0",
                                "mean1",
                                "mean0",
                                "effect",
                                "p",
                                "fdr",
                            ]
                        }
                    )
            check(np.sum(ys, 0), 100, "composition_total")
        trs = {r["lineage"]: r for r in tests if r["job"] == name}
        n[group + "_skipped"] += sum(x["status"] != "ok" for x in trs.values())
        n[group + "_tested"] += sum(x["status"] == "ok" for x in trs.values())
        inputs = {}
        for lin, r in trs.items():
            ii = [
                i
                for i, z in enumerate(s)
                if z["donor"] in ids
                and z["lineage"] == lin
                and int(z["umi"]) >= 10000
                and int(z["cells"]) >= 20
            ]
            inputs[lin] = ii
            for a, code in [("case", "1"), ("control", "0")]:
                subset = [s[i] for i in ii if s[i]["arm"] == a]
                assert len(subset) == int(r["n" + code]) and sum(
                    int(x["cells"]) for x in subset
                ) == int(r["cells" + code])
        seen = set()
        for lin, it in itertools.groupby(
            read(path / f"{variant}_evidence.tsv.gz"), lambda r: r["lineage"]
        ):
            rows = list(it)
            r = trs[lin]
            assert lin not in seen and len(rows) == len({m["feature"] for m in rows}) == int(
                r["n_test"]
            )
            seen.add(lin)
            n[group + "_de"] += len(rows)
            a = np.array([[m[k] for k in ("p", "fdr", "effect", "lo", "hi")] for m in rows], float)
            check(bh(a[:, 0]), a[:, 1], "gene_BH")
            assert ((a[:, 3] <= a[:, 2]) & (a[:, 2] <= a[:, 4])).all()
            assert (int(r["n_up"]), int(r["n_down"])) == (
                ((a[:, 2] > 0) & (a[:, 1] < 0.05)).sum(),
                ((a[:, 2] < 0) & (a[:, 1] < 0.05)).sum(),
            )
            if job == "PD_gum":
                for m in rows:
                    if m["symbol"] == "SLC2A3":
                        assert markers[name, lin, m["feature"]] == m
                        pd_results.append(
                            {k: m[k] for k in ("job", "lineage", "n1", "n0", "effect", "p", "fdr")}
                        )
        assert seen == {k for k, r in trs.items() if r["status"] == "ok"}
        if job == "PD_gum":
            feats = [r["ensembl"] for r in read(path / "features.tsv.gz")]
            for lin in ("Neutrophil", "Fibroblast", "Epithelial", "Mural"):
                ix = inputs[lin]
                xx = design([s[i] for i in ix], adj)
                target = markers.get((name, lin, "ENSG00000059804"))
                if not target:
                    continue
                assert feats.count(target["feature"]) == 1
                payload = mat[ix].toarray().astype("<i4").tobytes() + xx.astype("<f8").tobytes()
                rcode = f"""suppressPackageStartupMessages({{library(edgeR);library(limma)}})
con=file('stdin','rb'); k={len(ix)}; gg={len(feats)}
y=matrix(readBin(con,'integer',n=k*gg),gg,k)
X=matrix(readBin(con,'double',n={xx.size}),nrow=k,byrow=TRUE)
sel=filterByExpr(y,group=X[,2]); j=match({feats.index(target["feature"]) + 1},which(sel))
d=calcNormFactors(DGEList(counts=y[sel,,drop=FALSE]))
fit=eBayes(lmFit(voom(d,X,plot=FALSE),X),robust=TRUE)
options(digits=15)
cat(fit$coefficients[j,2],fit$p.value[j,2],p.adjust(fit$p.value[,2],'BH')[j])
"""
                out = subprocess.check_output(["Rscript", "--vanilla", "-e", rcode], input=payload)
                check(
                    np.fromstring(out.decode(), sep=" "),
                    [target[k] for k in ("effect", "p", "fdr")],
                    "SLC2A3_refit",
                )
                n["SLC2A3_refits"] += 1
    print(job, n["main_de"], flush=True)
for mode in ["cell", "nucleus", "all"]:
    vals = [v for v in ks.values() if mode == "all" or v[3] == mode]
    stat = counts(vals)
    for k, v in stat.items():
        assert (metadata if mode == "all" else metadata[mode])[k] == v
    report[mode] = stat
for g in ["main", "sensitivity"]:
    for k, v in metadata[g].items():
        assert n[g + "_" + k] == v
report.update(
    status="PASS",
    n_jobs=len(summ),
    n_files=len({x["file_id"] for x in summ}),
    duplicate_reference_uses=dups,
    checks=dict(n),
    max_abs_error=dict(errors),
    PD_gum_SLC2A3=pd_results,
    PD_gum_percentages=pd_comp,
)
Path("logs/independent_sc.json").write_text(json.dumps(report, indent=2) + "\n")
print(n, errors)
