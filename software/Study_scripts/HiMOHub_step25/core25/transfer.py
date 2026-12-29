from paired import *


def survey():
    v = pd.read_pickle(Q / "atlas.pkl").join(
        pd.read_table(O / "Vessel25_atlas_scan.tsv").set_index("project").id, on="project"
    )
    assert not v.modality.eq("").any()
    out = []
    pooled = []
    for (proj, i, mod, sub), m in v.groupby(["project", "id", "modality", "subset"]):
        if i == 68:
            continue
        for measure in ["Pan-immune", "Myeloid", "Plasma", "IgG", "IL1B", "Treg"]:
            denom = {"IL1B": "Myeloid", "IgG": "Plasma", "Treg": "T cells"}.get(measure, "Total")
            z = m[(m[denom] >= 20) & (m.treatment != "Post")].copy()
            z[measure] = 100 * z[measure] / z[denom]
            cols = ["Adhesion", "Junctions", "Rolling", "Arrest", "CXCL9/10", "Gap"]
            t = z.groupby("who")[cols + [measure]].mean().dropna()
            if len(t) < 8 or (t[measure] > 0).sum() < 4:
                continue
            label = z.groupby("who").arm.apply(lambda w: w.mode().iat[0]).loc[t.index]
            controls = pd.get_dummies(label, dtype=float, drop_first=True)
            for c in cols:
                if (t[c] != 0).sum() < 4:
                    continue
                for method, ctrl in [("Rank", None), ("Group-adjusted", controls)]:
                    h = corr(t[c].rank(), t[measure].rank(), ctrl)
                    if not h:
                        continue
                    out.append(
                        dict(
                            project=proj,
                            project_number=i,
                            tissue=z.tissue.mode().iat[0] or "Multiple",
                            tech=mod,
                            subset=sub,
                            program=c,
                            measure=measure,
                            people=len(t),
                            model=method,
                            **h,
                        )
                    )
    q = save(out, "atlas_studies", ["subset", "model"])
    for (sub, tech, model, prog, meas), a in q.groupby(
        ["subset", "tech", "model", "program", "measure"]
    ):
        for scope0, z in [
            ("All", a),
            ("Excluding integrated atlases", a[~a.project_number.isin([6, 41, 35, 44])]),
        ]:
            if len(z) < 4:
                continue
            pooled.append(
                dict(
                    scope=scope0,
                    tech=tech,
                    subset=sub,
                    model=model,
                    program=prog,
                    measure=meas,
                    people=z.people.sum(),
                    studies=len(z),
                    positive=(z.beta > 0).sum(),
                    **fisher(z.beta),
                )
            )
    r = save(pooled, "atlas_summary", ["scope", "tech", "model", "subset"])
    print(
        r.query(
            'scope=="All" and model=="Group-adjusted" and program in ["Adhesion","Rolling","Gap"]'
        )
        .round(3)
        .to_string(index=False)
    )


def test():
    # Separate heavy-chain calls require 3 Ig reads and 80% IgG as in V24.
    o, p = pd.read_pickle(W / "core24/private/link.pkl")
    d, a, b = pd.read_pickle(Q / "cells.pkl")["282122"]
    t = pd.read_pickle(W / "cells23/private/scores282122.pkl")[1]["Parent"]
    g = t["IgG dominant"].loc[p.key_end].to_numpy() - t["IgG dominant"].loc[p.key].to_numpy()
    w = d.merge(
        p[["donor", "site"]].assign(heavy=g), on=["donor", "site"], how="left", validate="1:1"
    )
    assert d[["donor", "site"]].equals(w[["donor", "site"]])
    z = b - a
    z["Heavy IgG"] = w.heavy
    rows = []
    dat = {}
    for ec in ["All EC", "CA4", "Venous"]:
        for name in [
            "Adhesion",
            "Junctions",
            "Rolling",
            "Arrest",
            "CXCL9/10",
            "Junctions vs adhesion",
        ]:
            x = ec + " | " + name
            for target in ["Heavy IgG", "IgG", "IL1B", "Myeloid", "Treg"]:
                tmp = z[[x, target]].dropna()
                s = d.loc[tmp.index]
                u = tmp.groupby(s.donor).mean()
                dat[ec, name, target] = u
                for model in ["Rank", "Paired", "Within person", "Starting values"]:
                    if model in ["Rank", "Paired", "Starting values"]:
                        if model == "Starting values" and target == "Heavy IgG":
                            continue
                        v = u.rank() if model == "Rank" else u
                        ctrl = (
                            a.loc[tmp.index, [x, target]].groupby(s.donor).mean()
                            if model == "Starting values"
                            else None
                        )
                        r = corr(v[x], v[target], ctrl)
                        n = len(u)
                        if r is None:
                            continue
                    else:
                        use = s[s.groupby("donor").site.transform("size") >= 2]
                        if use.donor.nunique() < 8:
                            continue
                        j = tmp.loc[use.index]
                        j = j - j.groupby(use.donor).transform("mean")
                        q = j / j.std()
                        reg = sm.WLS(
                            q[target],
                            q[[x]],
                            weights=1 / use.groupby("donor").site.transform("size"),
                        ).fit(cov_type="cluster", cov_kwds={"groups": use.donor}, use_t=True)
                        r = dict(
                            beta=reg.params.iloc[0],
                            lo=reg.conf_int().iloc[0, 0],
                            hi=reg.conf_int().iloc[0, 1],
                            p=reg.pvalues.iloc[0],
                        )
                        n = use.donor.nunique()
                    rows.append(
                        dict(
                            subset=ec,
                            program=name,
                            measure=target,
                            model=model,
                            people=n,
                            sites=len(use) if model == "Within person" else len(tmp),
                            **r,
                        )
                    )
    pd.to_pickle(dat, Q / "links.pkl")
    h = save(rows, "atlas_local", ["model"])
    print(
        h.query("subset=='CA4' and measure in ['Heavy IgG','IgG'] and program=='Adhesion'")
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    survey()
    test()
