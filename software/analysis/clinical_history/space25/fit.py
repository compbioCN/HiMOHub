from seg import *

subtypes = {
    "C1Q Mac": "Myeloid",
    "Resident T": "T cells",
    "Effector T": "T cells",
    "CXCR3 T": "T cells",
    "IgG plasma": "Plasma",
    "S100 myeloid": "Myeloid",
    "Integrin T": "T cells",
    "CCR2 myeloid": "Myeloid",
}


def encode(groups):
    return pd.get_dummies(pd.Series(groups), drop_first=True, dtype=float).values


def compute():
    rows = []
    inventory = []
    coverage = []
    for file in sorted(Q.glob("graph*.pkl")):
        rec, f, xy, depth, region, a, N, r, dist, m, t = pd.read_pickle(file)
        inventory.append(rec)
        print(rec["i"], rec["organ"], len(a))
        if len(a) < 50:
            continue
        # Fractions out of all neighbors except the center, fluorescence in source-specimen SD.
        y = t.to_numpy(dtype=float)
        nm = t.columns.tolist()
        scale = np.array([1 if k.endswith("protein") else 100 for k in nm])

        def band(l, h):
            return y[N[:, l:h]].mean(1) * scale

        local = band(0, 12)
        outer = band(24, 60)
        middle = band(12, 24)
        near = band(0, 6)
        shell = band(6, 12)
        denom = (near + shell + 2 * middle + 6 * outer) / 10
        I = lambda k: nm.index(k)
        # Remove field or biopsy, renal compartment, center depth and two local density terms.
        depth0 = np.log1p(depth[a])
        dg = np.log(dist[:, 11])
        dn = np.log(dist[:, 59])
        radius = np.log(r)
        x0 = np.column_stack(
            [np.ones(len(a)), encode(f[a]), encode(region[a]), depth0, depth0**2, dg, dn, radius]
        )
        inter = np.c_[
            local[:, I("Endothelium")],
            outer[:, I("Endothelium")],
            local[:, I("Epithelium")],
            outer[:, I("Epithelium")],
        ]
        regional = np.stack([denom[:, I(k)] for k in primary], axis=1)
        outcomes = {
            "Inner": local,
            "Outer": outer,
            "Gap": local - outer,
            "Middle": middle - outer,
            "Immediate": near - outer,
            "Intermediate": shell - outer,
        }
        n = np.array([(m[k] > 0).sum() for k in m])
        ok = np.minimum(n, len(a) - n) >= 20
        for k, count, valid in zip(m.columns, n, ok):
            coverage.append(
                [rec["organ"], rec["group"], rec["dx"], rec["i"], len(a), k, count, valid]
            )
        for name, x in [
            ("Field", x0),
            ("Composition", np.c_[x0, inter]),
            ("Regional", np.c_[x0, inter, regional]),
        ]:
            contrasts = m.loc[:, ok].gt(0).astype(float)
            c = contrasts.values
            if c.shape[1] < 1:
                continue
            z = c - x @ np.linalg.lstsq(x, c, rcond=None)[0]
            den = (z * z).sum(0)
            assert den.min() > 1e-5
            z = (z / den).T
            # Also test the state-specific component of the gap holding parent fractions constant.
            for cols, delta in outcomes.items():
                if name != "Field" and cols != "Gap":
                    continue
                b = z @ delta
                for j, key in enumerate(contrasts.columns):
                    for h, partner in enumerate(nm):
                        if partner in ["Epithelium", "Endothelium"]:
                            continue
                        kind = (
                            "Lineage"
                            if partner in primary
                            else "Protein"
                            if partner.endswith("protein")
                            else "Subtype"
                        )
                        if kind != "Protein" and t[partner].sum() < 20:
                            continue
                        rows.append(
                            [
                                rec["organ"],
                                rec["group"],
                                rec["i"],
                                name,
                                key,
                                kind,
                                partner,
                                cols,
                                len(a),
                                int(c[:, j].sum()),
                                b[j, h],
                            ]
                        )
            if name == "Composition":
                for partner, parent in subtypes.items():
                    if partner not in t or t[partner].sum() < 20:
                        continue
                    B = np.c_[x, local[:, I(parent)], outer[:, I(parent)]]
                    Z = c - B @ np.linalg.lstsq(B, c, rcond=None)[0]
                    b = Z.T @ (local - outer)[:, I(partner)] / (Z * Z).sum(0)
                    for j, key in enumerate(contrasts.columns):
                        rows.append(
                            [
                                rec["organ"],
                                rec["group"],
                                rec["i"],
                                "Parent",
                                key,
                                "Subtype",
                                partner,
                                "Gap",
                                len(a),
                                int(c[:, j].sum()),
                                b[j],
                            ]
                        )
        # Independent contribution of adhesion and chemokine RNA after accounting for other endothelial markers.
        names = [k for k in ["ICAM1", "VCAM1", "Chemokine", "CCL2", "CXCL12"] if k in contrasts]
        if names:
            u = contrasts[names].values
            z = u - x0 @ np.linalg.lstsq(x0, u, rcond=None)[0]
            b = np.linalg.lstsq(z, local - outer, rcond=None)[0]
            for j, key in enumerate(names):
                for h, k in enumerate(nm):
                    if k in primary or k.endswith("protein"):
                        rows.append(
                            [
                                rec["organ"],
                                rec["group"],
                                rec["i"],
                                "Joint",
                                key,
                                "Lineage" if k in primary else "Protein",
                                k,
                                "Gap",
                                len(a),
                                int(u[:, j].sum()),
                                b[j, h],
                            ]
                        )
    out = pd.DataFrame(
        rows, columns="organ group idx model marker panel partner band centers marked beta".split()
    )
    out.to_pickle(Q / "estimates.pkl")
    pd.DataFrame(inventory).to_pickle(Q / "samples.pkl")
    c = pd.DataFrame(
        coverage, columns="organ group dx idx centers marker positive eligible".split()
    )
    c.to_pickle(Q / "coverage.pkl")


def report():
    s = pd.read_pickle(Q / "samples.pkl")
    c = pd.read_pickle(Q / "coverage.pkl")
    save(
        s.groupby(["organ", "group", "dx"])
        .agg(
            units=("i", "size"),
            cells=("n", "sum"),
            endothelial=("ec_total", "sum"),
            centers=("centers", "sum"),
        )
        .reset_index(),
        "scope",
    )
    save(
        c.groupby(["organ", "group", "marker"])
        .agg(
            units=("idx", "size"),
            centers=("centers", "sum"),
            positive=("positive", "sum"),
            eligible=("eligible", "sum"),
        )
        .reset_index(),
        "markers",
    )
    t = pd.read_pickle(Q / "estimates.pkl")
    rows = []
    cols = "organ group model marker panel partner band".split()
    for key, y in t.groupby(cols):
        if len(y) < 5 or y.beta.std() < 1e-8:
            continue
        rows.append([*key, y.centers.sum(), y.marked.sum(), *test(y.beta)])
    x = pd.DataFrame(rows, columns=cols + "centers marked units higher beta lo hi p".split())
    x["assay"] = np.where(x.marker.isin(combos), "Common", "Extended")
    a = save(x, "niches", ["group", "model", "panel", "band", "assay"])
    h = a.query('group=="Disease" and assay=="Common" and panel!="Protein"')
    shared = []
    for k, z in h.groupby(["model", "marker", "panel", "partner", "band"]):
        if len(z) != 2:
            continue
        a0, b0 = z.set_index("organ").loc[["Colon", "Kidney"]].itertuples()
        assert a0.Index == "Colon"
        p = max(a0.p, b0.p) if a0.beta * b0.beta > 0 else 1.0
        shared.append(
            [*k, a0.units, a0.beta, a0.lo, a0.hi, a0.p, b0.units, b0.beta, b0.lo, b0.hi, b0.p, p]
        )
    u = save(
        pd.DataFrame(
            shared,
            columns="model marker panel partner band colon_n colon_delta colon_lo colon_hi colon_p kidney_n kidney_delta kidney_lo kidney_hi kidney_p p".split(),
        ),
        "shared",
        ["model", "panel", "band"],
    )
    print(u.query("band=='Gap' and q<.05").round(4).to_string(index=False))
    print(
        a.query("band=='Gap' and model=='Field' and q<.05 and group=='Disease'")
        .sort_values("p")
        .head(25)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    compute()
    report()
