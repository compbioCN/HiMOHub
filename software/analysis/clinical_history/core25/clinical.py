from paired import *
import json


def work():
    a = pd.read_table(O / "Vessel25_studies.tsv").query('arm=="Active" and model=="Paired"')
    g = a.set_index(["study", "people", "vascular", "immune"]).beta
    co = []

    def add(typ, p, q, u, v):
        y = pd.concat([u, v], axis=1, join="inner")
        z = np.arctanh(y.iloc[:, 0]) - np.arctanh(y.iloc[:, 1])
        co.append(
            dict(
                family=typ,
                measure=p,
                contrast=q,
                people=y.index.get_level_values("people").to_numpy().sum(),
                studies=len(y),
                positive=(z > 0).sum(),
                first_r=np.tanh(np.arctanh(y.iloc[:, 0]).mean()),
                second_r=np.tanh(np.arctanh(y.iloc[:, 1]).mean()),
                **summary(z),
            )
        )

    for i in immune:
        y = g.xs(i, level="immune").unstack()
        for u, v in [("Adhesion", "Junctions"), ("Arrest", "Rolling"), ("Adhesion", "Endothelium")]:
            add("Vascular", i, u + " minus " + v, y[u], y[v])
    for k in ("Vascular vs adhesion", "Adhesion", "Junctions", "Arrest", "CXCL9/10"):
        y = g.xs(k, level="vascular").unstack()
        for u, v in [
            ("Myeloid", "Plasma"),
            ("Myeloid", "T cells"),
            ("Cytotoxic", "Plasma"),
            ("T cells", "B cells"),
        ]:
            add("Immune", k, u + " minus " + v, y[u].dropna(), y[v].dropna())
    t = save(co, "differences", "family")
    print(t.loc[t.q < 0.05].round(4).to_string(index=False))
    arms, info, allv = pd.read_pickle(Q / "paired.pkl")
    meta = pd.read_pickle(W / "follow/private/meta.pkl")
    scores = [
        "Vascular vs adhesion",
        "Adhesion",
        "Junctions",
        "Arrest",
        "CXCL9/10",
        "Pan-immune",
        "Cytotoxic",
        "Myeloid",
        "Plasma",
        "Interferon",
        "T cells",
    ]
    measured = {
        "198520": "DAS28",
        "172188": "DAS28",
        "45867": "DAS28",
        "92415": "Mayo",
        "112366": "Ileal SES-CD",
        "139179": "Local SES-CD",
    }
    rows = []
    keep = {}
    for (k, arm), (x, y) in info.items():
        if arm != "Active":
            continue
        a, b, t, drug = arms[k, arm]
        out = {}
        if k in measured:
            out[measured[k]] = (y.severity - x.severity).groupby("who").mean()
        if k == "198520":
            out["Synovial inflammation"] = (y.inflam - x.inflam).groupby("who").mean()
        if k in ["117239", "69967", "193128", "112366"]:
            m = meta[meta.project == "GEO/GSE" + k].set_index("sample_id")
            s = pd.DataFrame(
                [
                    {j.split(": ", 1)[0]: j.split(": ", 1)[1] for j in json.loads(l) if ": " in j}
                    for l in m.characteristics_json
                ],
                index=m.index,
            )
            field = {
                "117239": "pasi",
                "69967": "improvementpasiatw12",
                "193128": "pasi_percent_change (week12-week0)",
                "112366": "ileummvilli_length",
            }[k]
            v = allv[k].copy()
            v["score"] = pd.to_numeric(s[field], errors="coerce")
            z0, z1 = pair(k, v, int(tag(k)["visit"][1:]))
            if k in ["117239", "112366"]:
                dy = z1.score - z0.score
            if k == "112366":
                out["Microvillus length"] = dy.groupby("who").mean()
            if k == "117239":
                out["PASI"] = dy.groupby("who").mean()
            if k == "69967":
                out["PASI improvement"] = z1.score.groupby("who").mean()
            if k == "193128":
                out["PASI improvement"] = z1.score.groupby("who").mean()
        for endpoint, dx0 in out.items():
            delta = -dx0 if endpoint in ("PASI improvement", "Microvillus length") else dx0
            group = (
                "Tissue"
                if endpoint in ("Microvillus length", "Synovial inflammation")
                else "Activity"
            )
            if k == "139179":
                matching = (y.severity - x.severity).dropna().index
                t = (y.loc[matching, t.columns] - x.loc[matching, t.columns]).groupby("who").mean()
            u = t.join(delta.rename("endpoint")).dropna()
            if len(u) < 6:
                continue
            keep[k, endpoint] = u
            for score in scores:
                r = corr(u[score].rank(), u.endpoint.rank())
                rows.append(
                    dict(**tag(k), outcome=endpoint, family=group, score=score, people=len(u), **r)
                )
    pd.to_pickle(keep, Q / "endpoints.pkl")
    c = save(rows, "clinical", "family")
    print(
        c.pivot_table(index=["study", "outcome", "people"], columns="score", values="beta")
        .round(2)
        .to_string()
    )
    rows = []
    for k, w in c[c.family == "Activity"].groupby("score"):
        for organ, v in [("All", w), *w.groupby("tissue")]:
            if len(v) < 3:
                continue
            rows.append(
                dict(
                    score=k,
                    tissue=organ,
                    people=v.people.sum(),
                    studies=len(v),
                    positive=(v.beta > 0).sum(),
                    **fisher(v.beta),
                )
            )
    print(
        save(rows, "clinical_pool", "tissue").query("tissue=='All'").round(4).to_string(index=False)
    )


if __name__ == "__main__":
    work()
