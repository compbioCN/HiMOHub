"""Cross-modal localization on matched CosMx fields. Run from the Step 30 Python environment."""

from pathlib import Path
import json
from itertools import product
import hashlib
import numpy as np
import pandas as pd
from scipy import sparse, spatial, stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REF = ROOT / "HiMOHub_step47/refs/reference47.json"
SP = ROOT / "HiMOHub_step30/spatial30/data"
IF = ROOT / "HiMOHub_step46/spatial/download"
PROGS = json.loads(REF.read_text())["programs"]
STUDIES = ["GSE234713", "GSE283625", "GSE314158"]
PROJECTS = dict(zip(STUDIES, ["GSM7473682", "COL-01", "SKN-01"]))
panel = {p: set(np.load(SP / k / "genes.npy")) for p, k in PROJECTS.items()}
common = set.intersection(*panel.values())
A = "Interferon response"
B = "S100 inflammatory response"
C = "S100A8 and S100A9"
D = "Remaining S100 program genes"
E = "S100 minus interferon"
F = "S100A8 and S100A9 minus remaining genes"
W = {r["name"]: dict(zip(r["genes"], r["weights"])) for r in PROGS if r["name"] in [A, B]}
genes = sorted((set(W[A]) | set(W[B])) & common)
assert len(genes) == 22 and len(common) == 849
W[C] = {g: W[B][g] for g in ["S100A8", "S100A9"]}
W[D] = {g: v for g, v in W[B].items() if g not in W[C]}


def save(df, name):
    df.to_csv(HERE / (name + ".tsv"), index=False, sep="\t", float_format="%.10g", na_rep="NA")


def z(x):
    s = np.std(x, axis=0)
    return (x - np.mean(x, axis=0)) / np.where(s > 1e-12, s, 1)


def residual(x, c):
    return x - c @ np.linalg.lstsq(c, x, rcond=1.0e-10)[0]


def coverage():
    rows = []
    for p, assay in panel.items():
        for pr in PROGS:
            g = set(pr["genes"])
            rows.append(
                dict(
                    project=p,
                    program=pr["name"],
                    size=len(g),
                    measured=len(g & assay),
                    shared=len(g & common),
                    rna_genes="|".join(sorted(g & assay)),
                    common_genes="|".join(sorted(g & common)),
                    fluorescence="CD45|PanCK|" + ("CD68" if p == STUDIES[2] else "CD3"),
                    specific_protein_genes="|".join(
                        sorted(g & ({"PTPRC", "CD68"} if p == STUDIES[2] else {"PTPRC"}))
                    ),
                )
            )
    save(pd.DataFrame(rows), "coverage")
    save(
        pd.DataFrame(
            [
                {"gene": g, "program": name, "weight": W[name][g]}
                for name in [A, B]
                for g in genes
                if g in W[name]
            ]
        ),
        "genes",
    )
    (HERE / "reference_sha256.txt").write_text(
        hashlib.sha256(REF.read_bytes()).hexdigest() + "  HiMOHub_step47/refs/reference47.json\n"
    )


def read_section(k, orig, p, targets=genes):
    folder = SP / k
    mp = np.load(folder / "map.npz")
    g = np.load(folder / "genes.npy")
    assert len(set(g)) == len(g) and set(g) == panel[p]
    block = mp["block"]
    fovs = np.sort(orig.fov.unique())
    assert np.array_equal(np.unique(block), np.arange(len(fovs)))
    arr = mp["xy"]
    q = pd.DataFrame({"fov": fovs[block], "x_px": arr[:, 0], "y_px": arr[:, 1], "section": k})
    csc = sparse.csc_matrix(
        tuple(np.load(folder / (j + ".npy"), mmap_mode="r") for j in ["data", "ind", "ptr"]),
        shape=(len(arr), len(g)),
    )
    q["depth"] = csc[:, np.isin(g, list(common))].sum(axis=1).A1
    q["all_depth"] = mp["depth"]
    q[targets] = csc[:, [list(g).index(h) for h in targets]].toarray()
    return q


def joint(p, protein, src, files, targets=genes):
    matched = []
    alln = 0
    for rec in src[src.project == p].itertuples():
        path = files[rec.filename]
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == rec.sha256
        cols = ["fov", rec.x, rec.y, "Area", "Mean.DAPI", "Mean.CD45"]
        if p == STUDIES[1]:
            cols += ["sample"]
        if p == STUDIES[2]:
            cols += ["qcCellsPassed", "qcFlagsFOV"]
        raw = pd.read_csv(path, usecols=cols).rename(columns={rec.x: "x_px", rec.y: "y_px"})
        sub = protein[protein.filename == rec.filename]
        key = ["fov", "x_px", "y_px"]
        sub = sub.merge(raw, on=key, how="left", validate="1:1", suffixes=("", "_audit"))
        assert (sub["Mean.CD45"] == sub["Mean.CD45_audit"]).all()
        if p == STUDIES[1]:
            steps = [
                (f"COL-{i + 1:02d}", a) for i, (_, a) in enumerate(raw.groupby("sample", sort=True))
            ]
        elif p == STUDIES[2]:
            steps = [("SKN-01", raw)]
        else:
            steps = [(rec.filename.split("_")[0], raw)]
        for k, a in steps:
            r = read_section(k, a, p, targets)
            d = sub.merge(r, on=key, how="inner", validate="1:1")
            print(p, k, len(a), len(r), len(d), flush=True)
            assert len(d) > 0.95 * min(len(r), len(sub))
            if p == STUDIES[1]:
                assert d["sample"].eq(a["sample"].iloc[0]).all()
            alln += len(r)
            matched.append(d)
    df = pd.concat(matched, ignore_index=True)
    assert not df.duplicated(["id", "cell"]).any()
    return df, alln


def field(m, extra, gates):
    n = len(m)
    p = m.project.iloc[0]
    xy = m[["x_px", "y_px"]].to_numpy()
    dist, nn = spatial.cKDTree(xy).query(xy, k=25)
    assert (nn[:, 0] == np.arange(n)).all()
    x, y = z(xy).T
    U = m[genes].to_numpy()
    v = m.depth.to_numpy(float)
    # common library size does not include genes absent from any panel
    log = np.log1p(1000 * U / v[:, None])
    res = []
    markers = ["CD45", "PanCK", "CD68" if p == STUDIES[2] else "CD3"]
    P = z(np.log1p(m[["Mean." + t for t in markers]].to_numpy()))
    design = np.column_stack(
        [
            np.ones(n),
            z(
                np.column_stack(
                    [
                        x,
                        y,
                        x * x,
                        y * y,
                        x * y,
                        np.log1p(dist[:, 6]),
                        np.log(v),
                        np.log1p(m.Area),
                        np.log1p(m["Mean.DAPI"]),
                    ]
                )
            ),
        ]
    )
    for layer in ["same cell", "near minus distant"]:
        if layer == "same cell":
            response = P
            adjust = design
        else:
            response = P[nn[:, 1:7]].mean(1) - P[nn[:, 19:25]].mean(1)
            adjust = np.column_stack([design, P])
        Y = residual(np.column_stack([response[:, 0] - response[:, 1], response]), adjust)
        # Reuse same orthogonal projection for an equal-weight check.
        G = residual(log, adjust)
        if layer == "same cell":
            import check

            key = (p, m.id.iloc[0], m.record.iloc[0], m.group_code.iloc[0])
            idx = np.array([int(g in W[B]) for g in genes])
            extra.extend(
                check.sensitivity(key, G, U, idx, design, v, Y[:, 0], genes, W, z, residual, E, F)
            )
            gates.extend(check.counts(key, P, U, genes, W[D]))
        for method in ["reference", "equal weights"]:
            w = np.array([[t.get(g, 0) for t in W.values()] for g in genes])
            if method == "equal weights":
                w = (w > 0) * 1.0
            X = G @ (w / w.sum(axis=0))
            vals = z(X).T @ z(Y) / n
            vals[np.std(X, axis=0) < 1.0e-12, :] = np.nan
            vals[:, np.std(Y, axis=0) < 1.0e-12] = np.nan
            vals = np.vstack([vals, vals[1] - vals[0], vals[2] - vals[3]])
            for i, pr in enumerate([A, B, C, D, E, F]):
                for j, name in enumerate(["CD45 minus PanCK"] + markers):
                    res.append(
                        (
                            p,
                            m.id.iloc[0],
                            m.record.iloc[0],
                            m.group_code.iloc[0],
                            n,
                            method,
                            layer,
                            pr,
                            name,
                            vals[i, j],
                        )
                    )
    return res


def infer(v):
    n = len(v)
    assert n <= 9 and n >= 2
    signs = np.array(list(product([-1, 1], repeat=n)))
    u = v.mean()
    step = stats.sem(v) * stats.t.ppf(0.975, n - 1)
    return pd.Series(
        dict(
            n=n,
            effect=u,
            lo=u - step,
            hi=u + step,
            p=np.mean(np.abs(signs @ v) >= abs(v.sum()) - 1.0e-12),
            positive=(v > 0).sum(),
        )
    )


def summarize(df):
    keys = ["project", "weights", "layer", "program", "target"]
    specimens = df.groupby(keys + ["record", "group_code"], as_index=False).agg(
        fields=("r", "count"), r=("r", "mean")
    )
    units = specimens.groupby(keys + ["record"], as_index=False).agg(
        specimens=("r", "count"), r=("r", "mean")
    )
    save(specimens, "specimens")
    save(units, "units")
    paired = (
        specimens[specimens.project == STUDIES[2]]
        .pivot(index=keys + ["record"], columns="group_code", values="r")
        .reset_index()
    )
    paired["r"] = paired.LS - paired.NL
    paired = paired[keys + ["record", "r"]]
    out = []
    for df0, analysis in [(units, "overall"), (paired, "skin LS minus NL")]:
        t = (
            df0.dropna(subset=["r"])
            .groupby(keys)["r"]
            .apply(lambda x: infer(x.to_numpy()))
            .unstack()
            .reset_index()
        )
        t["analysis"] = analysis
        t["family"] = np.where(t.target == "CD45 minus PanCK", "compartment", "channel")
        out.append(t)
    out = pd.concat(out, ignore_index=True)
    out["q"] = out.groupby(["analysis", "weights", "family"]).p.transform(
        stats.false_discovery_control
    )
    save(out, "summary")


def main():
    coverage()
    manifest = pd.read_table(ROOT / "HiMOHub_phase1/tables/manifest.tsv")
    files = {
        Path(t.path).name: t.path
        for t in manifest.itertuples()
        if t.projects in ["GEO/" + p for p in STUDIES]
    }
    protein = pd.read_table(IF / "cells.tsv.gz").merge(
        pd.read_table(IF / "fields.tsv")[["id", "filename"]].drop_duplicates(),
        on="id",
        how="left",
        validate="m:1",
    )
    src = pd.read_table(IF / "sources.tsv")
    rows = []
    counts = []
    extra = []
    gates = []
    linkage = []
    qc_rows = []
    qc_gates = []
    for p, a in protein.groupby("project", sort=True):
        df, n = joint(p, a, src, files)
        dep = df[df.depth >= 10]
        used = dep[dep.groupby("id").id.transform("size") >= 50]
        keys = ["project", "id", "record", "group_code", "fov"]
        t = (
            pd.concat(
                [
                    d.groupby(keys).size().rename(nm)
                    for d, nm in [
                        (a, "fluorescence"),
                        (df, "exact"),
                        (dep, "depth_ok"),
                        (used, "used"),
                    ]
                ],
                axis=1,
            )
            .fillna(0)
            .astype(int)
        )
        linkage.append(t.reset_index())
        assert used.groupby("id").record.nunique().eq(1).all()
        if p == STUDIES[2]:
            qc = used[used.qcCellsPassed & (used.qcFlagsFOV == "Pass")]
            for _, g in qc.groupby("id", sort=True):
                if len(g) >= 50:
                    qc_rows.extend(field(g, [], qc_gates))
        counts.append(
            dict(
                project=p,
                n_genes=len(panel[p]),
                common_genes=len(common),
                fluorescence_cells=len(a),
                rna_cells=n,
                matched=len(df),
                used=len(used),
                n_fields=used.id.nunique(),
                specimens=len(used[["record", "group_code"]].drop_duplicates()),
                units=used.record.nunique(),
            )
        )
        print(counts[-1], flush=True)
        for _, g in used.groupby("id", sort=True):
            rows.extend(field(g, extra, gates))
    save(pd.DataFrame(counts), "linkage")
    save(pd.concat(linkage, ignore_index=True), "field_linkage")
    names = [
        "project",
        "id",
        "record",
        "group_code",
        "cells",
        "weights",
        "layer",
        "program",
        "target",
        "r",
    ]
    df = pd.DataFrame(rows, columns=names)
    assert df.r.notna().all() and len(df) == sum(d["n_fields"] for d in counts) * 96
    qc = pd.DataFrame(qc_rows, columns=names)
    keep = qc[
        (qc.weights == "reference") & (qc.layer == "same cell") & (qc.target == "CD45 minus PanCK")
    ]
    save(keep, "skin_qc")
    save(df, "fields")
    summarize(df)
    import check

    check.summarize(extra, gates, save, infer)
    check.allocation(qc_gates, save, infer, "skin_qc_")


if __name__ == "__main__":
    main()
