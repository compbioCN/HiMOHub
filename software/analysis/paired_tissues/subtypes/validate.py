from trial import *
import json


def audit():
    d = matrix()
    weights = read(P / "weights.tsv").set_index("feature")
    assert not set(sum(mo.values(), [])) & set(sum(mk.values(), []))
    U = weights.loc[groups, "loading"].values
    V = weights.loc[list(mo), "loading"].values
    reduced = [k for k in features if k not in ["Treg", "MAIT-like"]]
    assert not set(sum([panels[k] for k in reduced], [])) & set(mk["Treg"] + mk["MAIT-like"])
    A = np.zeros((len(reduced), len(reduced)))
    B = np.zeros((len(reduced), 2))
    for k, (x, y, z, b) in d.items():
        if k in hold:
            continue
        t = normalize(z)[reduced].values
        l = scalar(np.c_[x @ U, y @ V])
        A += t.T @ t / (len(x) - 1)
        B += t.T @ l / (len(x) - 1)
    W = np.linalg.solve(A + 9 * np.eye(len(A)), B)
    save(pd.DataFrame(W, columns=["rna_T", "rna_M"]).assign(feature=reduced), "reduced")
    a = pd.read_pickle("array88884.pkl")
    tr = a.batch.eq("ILLUMINATE-1")
    z = proxy(a, a[tr].index)
    records = []

    def norm(q, stage):
        f = q[tr]
        records.extend(dict(step=stage, feature=k, mean=f[k].mean(), sd=f[k].std()) for k in f)
        return (q - f.mean()) / f.std().replace(0, 1)

    gene = norm(a[[k for k in genes if k in a]], "RNA")
    val = score(gene, {k: panels[k] for k in features})
    balance = norm((val.Treg - val["MAIT-like"]).to_frame("Balance"), "T ratio")
    feat = norm(val, "Panel")
    both = norm(
        pd.DataFrame(
            feat.values @ weights.loc[features, ["rna_T", "rna_M"]].values, columns=["T", "M"]
        ),
        "Side",
    )
    joint = norm(both.mean(axis=1).to_frame("Joint"), "Axis")
    assert np.allclose(joint.Joint, z.Joint)
    save(records, "calibration")
    sides = norm(pd.DataFrame(feat[reduced].values @ W, columns=["T", "M"]), "reduced")
    z["reduced"] = norm(sides.mean(axis=1).to_frame("reduced"), "reduced axis")
    z["Balance"] = balance.Balance
    z = z[
        z.adna_at_baseline.str.endswith(("Positive", "Negative"))
        & z.c3base.isin(["N", "L", "H"])
        & z.c4base.isin(["N", "L", "H"])
    ].copy()
    z["case"] = (
        z.adna_at_baseline.str.endswith("Positive") & ((z.c3base == "L") | (z.c4base == "L"))
    ).astype(int)
    out = []
    for j, (_, b) in enumerate(z.groupby("batch")):
        b = b.copy()
        b["age"] = pd.to_numeric(b.age_at_baseline)
        b["race"] = b.race.where(b.race.isin(["white", "afr_amer", "amer_ind_ak_native"]), "other")
        c = pd.get_dummies(b[["age", "sex", "race"]], drop_first=True, dtype=float)
        f = sm.GLM(
            b.case,
            sm.add_constant(c.join(b[["reduced", "Balance"]])),
            family=sm.families.Binomial(),
        ).fit(cov_type="HC3")
        for k in ["reduced", "Balance"]:
            out.append(
                dict(
                    trial=j + 1,
                    n=len(b),
                    model=k,
                    odds_ratio=np.exp(f.params[k]),
                    lo=np.exp(f.conf_int().loc[k, 0]),
                    hi=np.exp(f.conf_int().loc[k, 1]),
                    p=f.pvalues[k],
                )
            )
    print(save(out, "disjoint", True).to_string(index=False))
    # Aggregate rank tests. Separately check outlier-dependent gut correlations.
    rows = []
    for k, q in pd.read_pickle("points.pkl").groupby("cohort"):
        for left, right in [("T", "Myeloid"), ("Joint", "proxy")]:
            r, p = st.spearmanr(q[left], q[right])
            rows.append(dict(cohort=k, X=left, Y=right, n=len(q), rho=r, p=p))
    save(rows, "ranks", True)
    f = read(P / "frozen.tsv")
    assert f.groupby("trial").n.sum().tolist() == [873, 879]
    assert f.groupby("trial").active.sum().tolist() == [292, 292]
    assert np.array_equal(
        read(P / "scope.tsv").groupby("position").persons.sum().values, [135, 265]
    )
    for j in P.glob("*.tsv"):
        assert j.stat().st_size < 2 * 10**6 and j.stem.isascii()
        assert not set(read(j)) & {
            "donor",
            "sample",
            "sid",
            "person",
            "sample_id",
            "donor_id",
            "subject_id",
        }
    assert not json.loads((H / "checks.json").read_text())["issues"]
    print("Tables", len(list(P.glob("*.tsv"))))


if __name__ == "__main__":
    audit()
