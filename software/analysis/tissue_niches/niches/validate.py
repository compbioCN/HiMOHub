from visium import *
import scipy.sparse as sp
from scipy import stats as st
from response import contrast


def generate():
    rows = []
    scope = []
    for fn in sorted(A.glob("*.npz")):
        o = dict(np.load(fn))
        meta = {k: o[k].item() for k in ["src", "study", "group", "dx", "donor", "sec"]}
        old = np.load(R / "regulatory_evidence/spatial/intermediate" / fn.name)
        assert all(np.array_equal(old[k], o[k]) for k in meta.keys() | {"row", "col", "umi", "det"})
        xy = np.c_[o["col"], np.sqrt(3) * o["row"]] * 0.5
        t = cKDTree(xy)
        N = t.sparse_distance_matrix(t, 3.01, output_type="coo_matrix")
        a, b, v = N.row, N.col, N.data

        def data(mask):
            X = sp.csr_matrix((np.ones(mask.sum()), (a[mask], b[mask])), shape=(len(xy), len(xy)))
            um = X @ o["umi"]
            ns = X.sum(1).A1
            zz = np.log1p(10000 * (X @ o["counts"]) / np.maximum(um, 1)[:, None])
            assert np.isfinite(zz).all()
            vals = pd.DataFrame(
                {k: zz[:, [g.index(h) for h in item.split()]].mean(1) for k, item in Panels.items()}
            )
            return (
                vals,
                ns,
                np.c_[np.log(np.maximum(um, 1)), np.log(np.maximum(X @ o["det"], 1)), ns],
            )

        x, _, qc = data(v == 0)
        y, ny, qy = data((v > 0) & (v <= 1.01))
        w, nw, qw = data((v >= 2.5) & (v <= 3.01))
        i = (ny >= 3) & (nw >= 4)
        if i.sum() < 35:
            continue
        C = pd.DataFrame(z(x.loc[i].values), columns=x.columns)
        sites = ["T", "Myeloid"]
        if min((x.loc[i, k] > 0).sum() for k in sites) < 5:
            continue
        for name, vals, q0 in [("First", y, qy), ("Third", w, qw)]:
            d = np.c_[
                np.ones(i.sum()),
                qc[i, :2],
                q0[i],
                C.Epithelial,
                C.Fibroblast,
                vals.loc[i, ["Epithelial", "Fibroblast"]],
                C["T"] + C.Myeloid,
            ]
            targets = ["Homing", "Remodel", "IFN", "S100", "C1Q", "CXCL"]
            nums = np.array([(vals.loc[i, h] > 0).sum() for h in targets])
            scores = fit(np.c_[C["T"] - C.Myeloid, vals.loc[i, targets]], d)
            if scores[:, 0].std() < 0.01:
                continue
            res = {}
            for j, kind in enumerate(targets):
                if nums[j] < 5 or scores[:, j + 1].std() < 0.01:
                    continue
                r = scores[:, 0] @ scores[:, j + 1] / i.sum()
                res[kind] = np.arctanh(np.clip(r, -0.999, 0.999))
            if "Homing" in res and "Remodel" in res:
                res["Preference"] = res["Homing"] - res["Remodel"]
            if "IFN" in res and "S100" in res:
                res["Bias"] = res["IFN"] - res["S100"]
            for k, f in res.items():
                rows.append(dict(**meta, zone=name, program=k, fisher=f))
        scope.append(dict(**meta, spots=len(i), included=i.sum()))
    a = pd.DataFrame(rows)
    a.to_pickle(T / "visium.pkl")
    x = pd.DataFrame(scope)
    save(
        x.groupby(["src", "study", "group"])
        .agg(
            samples=("donor", "nunique"),
            sections=("sec", "nunique"),
            spots=("spots", "sum"),
            eligible=("included", "sum"),
        )
        .reset_index(),
        "Transfer_scope",
    )
    save(
        pd.DataFrame(
            [(k, g) for k, v in Panels.items() for g in v.split()], columns=["program", "gene"]
        ),
        "Transfer_genes",
    )


def run():
    a = pd.read_pickle(T / "visium.pkl")
    a = a[a.group.isin(["lesion", "disease"])]
    ix = ["src", "study", "donor", "zone", "program"]
    s = a.groupby(ix).fisher.mean().reset_index()
    keys = ["src", "zone", "program"]
    means = s.groupby(keys).agg(fisher=("fisher", "mean"), n=("donor", "nunique")).reset_index()
    m = (
        means.pivot(index=["src", "program"], columns="zone", values="fisher")
        .reset_index()
        .dropna()
    )
    m["drop"] = m.First - m.Third
    x = contrast(s, keys, None, "fisher", "Transfer_sites")
    print(
        x[x.zone.eq("First") & x.program.isin(["Homing", "Preference", "Bias", "Remodel"])]
        .round(5)
        .to_string(index=False)
    )
    m = m.melt(id_vars=["src", "program"], var_name="zone", value_name="fisher")
    y = contrast(m, ["zone", "program"], None, "fisher", "Transfer_combined")
    print(y.sort_values("p").round(5).to_string(index=False))


if __name__ == "__main__":
    generate()
    run()
