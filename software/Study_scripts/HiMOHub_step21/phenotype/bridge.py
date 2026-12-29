from clinical import *

# Exploratory dissection of the two same-direction, multiplicity-corrected family hits.
fam1 = "Immunoglobulin"
fam2 = "IL4I1 / IDO1"
parts = {"Ig chains": [g for g in pan[fam1] if g.startswith("IGH") or g == "JCHAIN"]}
parts["Other members"] = [g for g in pan[fam1] if g not in parts["Ig chains"]]
parts["Full family"] = pan[fam1]
parts["IL4I1 / IDO1"] = pan[fam2]
assert len(set(pan[fam1] + pan[fam2])) == 36


def split(x, study):
    x = z(x).dropna(axis=1)
    a = {}
    coverage = []
    for k, gl in parts.items():
        feat = x.columns.intersection(gl)
        coverage.append([study, k, len(feat), len(gl), "|".join(sorted(feat))])
        if len(feat) >= max(4, 2 * len(gl) / 3):
            a[k] = z(x[feat].mean(axis=1))
    return pd.DataFrame(a), coverage


def check_ibd():
    m, y = pd.read_pickle(Q / "IBD.pkl")
    a = pd.read_pickle(Q / "gut_scores.pkl")
    e = []
    covinfo = []
    for dx, h in m.groupby("dx"):
        b, c = split(y.loc[h.index], dx)
        e.append(b)
        covinfo += c
    e = pd.concat(e).sort_index()
    assert np.allclose(e["IL4I1 / IDO1"], a[fam2]) and np.allclose(e["Full family"], a[fam1])
    for k in e:
        a[k] = e[k]
    hist = []
    for grp, x in [
        ("All", a),
        ("CD", a[a.uc == 0]),
        ("UC", a[a.uc == 1]),
        ("Same visit", a[a.groupby("visit_key").pid.transform("size") > 1]),
    ]:
        t = x.copy()
        cv = [
            k for k in ["age", "female", "ileal", "uc", "resected", "Berlin"] if t[k].nunique() > 1
        ] + marker
        if grp == "Same visit":
            cv = [
                k for k in ["ileal", "resected"] if t.groupby("visit_key")[k].nunique().max() > 1
            ] + marker
            adj = ["injury", *cv, *parts]
            t[adj] = t[adj].astype(float) - t.groupby("visit_key")[adj].transform("mean")
        w = 1 / t.groupby("pid").pid.transform("size")
        for model in ["Separate", "Partition"]:
            for keys in (
                [[k] for k in parts] if model == "Separate" else [["Ig chains", "Other members"]]
            ):
                for s in fit(t, "injury", keys, cv, cluster="pid", weights=w):
                    hist.append(dict(scope=grp, model=model, **s))
    v = pd.DataFrame(hist)
    v["q"] = v.groupby("model").p.transform(st.false_discovery_control)
    print(v.round(3).to_string(index=False))
    out(v, "Family_dissection")
    return covinfo


def clinical_ext(covinfo):
    a = pd.read_pickle(Q / "scores.pkl")
    c = pd.read_pickle(W / "expression/private/clinical.pkl").loc[a.index]
    y = pd.read_pickle(W / "expression/private/genes.pkl").loc[a.index]
    rows = []
    single = []
    for k, ys, cv in [
        ("206285", ["healing", "remission"], ["active"]),
        ("112366", ["response"], ["active"]),
        ("92415", ["response"], ["active"]),
        ("14580", ["response"], []),
        ("112366", ["ses_cd", "villi"], []),
        ("92415", ["mayo"], []),
    ]:
        n = "GSE" + k
        t = c[c.project.str.endswith(n)].copy()
        q, cover = split(y.loc[t.index], n)
        covinfo += cover
        t = t.join(a.loc[t.index, marker]).join(q)
        for outcome in ys:
            bn = outcome in ["healing", "remission", "response"]
            if not bn:
                t[outcome] = z(t[outcome])
            for key in q:
                for mod, adjust in [("Total", cv), ("Conditional", cv + marker)]:
                    s = fit(t, outcome, [key], adjust, linear=not bn)[0]
                    s.pop("people")
                    rows.append(
                        dict(
                            study=n,
                            model=mod,
                            endpoint=outcome,
                            kind="follow-up" if bn else "baseline",
                            **s,
                        )
                    )
            if k == "206285":
                for key in marker:
                    u = t.dropna(subset=marker + [outcome]).copy()
                    u["interaction"] = u.active * u[key]
                    s = fit(u, outcome, ["interaction"], marker + ["active"], linear=False)[0]
                    s.pop("people")
                    single.append(dict(endpoint=outcome, predictor=key, **s))
    out(
        pd.DataFrame(covinfo, columns=["study", "signature", "available", "target", "genes"]),
        "Partition_coverage",
    )
    v = pd.DataFrame(rows)
    v["q"] = v.groupby(["kind", "model"]).p.transform(st.false_discovery_control)
    print(v.query("q<.12").round(3).to_string(index=False))
    out(v, "External_families")
    w = pd.DataFrame(single)
    w["q"] = st.false_discovery_control(w.p)
    out(w, "Drug_interaction")
    print(w.round(3).to_string(index=False))


if __name__ == "__main__":
    clinical_ext(check_ibd())
