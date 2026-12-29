"""Direct comparisons using identical genes for each assay."""

from transfer import *


def run():
    sg, _, genes, skin = pd.read_pickle(W / "epith26/private/pairs.pkl")
    d, _, g, _ = pd.read_pickle(W / "history25/private/joint.pkl")
    meta = pd.read_pickle(W / "air26/private/scores.pkl")[0].query("study=='GSE4302'")
    y = pd.read_pickle(W / "air26/private/GSE4302.pkl")[1].loc[meta.index]
    r = y[meta.state.isin(["Healthy", "Baseline"])]
    common0 = set(genes) & set(g) & set(y.columns[(r.std() > 0.05) & y.notna().all()])
    I = {
        "Gland": panels["Gland"],
        "Defense": sg.loc["Epidermal defense", "genes"].split("|"),
        "Basal": "KRT5 KRT15 KRT19".split(),
        "Reactive": [i for i in panels["Keratin response"] if i != "KRT7"],
        "Type 2": ["CLCA1", "POSTN", "SERPINB2"],
    }
    I = {k: sorted(set(v) & common0) for k, v in I.items()}
    assert all(len(v) > 1 for v in I.values())
    u = (y - r.mean()) / r.std()
    h = d[(d.visit == "Index") & d.prior.notna() & d.score.eq(0)].copy()
    h["region"] = h.study + ":" + h.site
    saved = []
    w = []
    sets = {k: ([k], []) for k in I}
    for a, b in combinations(I, 2):
        sets[a + " minus " + b] = ([a], [b])
    for key, (p, n) in sets.items():

        def score(x):
            return x[I[p[0]]].mean(axis=1) - (x[I[n[0]]].mean(axis=1) if n else 0.0)

        h["ss"] = score(h)
        t = estimate(h, "ss", "prior", ["ind"])
        k = skinfit([score(v["Follow-up"]) for (_, arm), v in skin.items() if arm == "Active"])
        f = welch(score(u[meta.state == "Fluticasone"]), score(u[meta.state == "Healthy"]))
        for org, s in [("Gut", t), ("Skin", k), ("Airway", f)]:
            saved.append(
                dict(
                    tissue=org,
                    family="Direct" if n else "Panel",
                    marker=key,
                    positive="|".join(I[p[0]]),
                    subtract="|".join(I[n[0]]) if n else "none",
                    **s,
                )
            )
    print(
        save(saved, "cross_panels", "family")
        .query("q<.1")
        .iloc[:, [0, 2, 7, 8, 9, 11]]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
