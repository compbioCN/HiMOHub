"""Within-person differences from the nearest available reference. Triple-matched complete samples only."""

from measure import *

b, pr, pb, per, n, z = load("278330")
bowel = pd.read_pickle(Q / "paired.pkl")["282122"]
results = []
save = {}
for kind, skin in [("Expression", pb), ("Fraction", pr)]:
    if kind == "Expression":
        terms = [
            "T Residency",
            "T T17",
            "T IFN",
            "T Effector",
            "MonoMac Chemokine",
            "MonoMac IFN",
            "Fibroblast IFN",
            "Fibroblast Inflammatory",
            "Epithelial Barrier",
            "Plasma IgG",
        ]
    else:
        terms = [
            "T",
            "Cytotoxic T",
            "Regulatory T",
            "MonoMac",
            "Inflammatory fibroblast",
            "C1Q macrophages",
            "IgG plasma",
        ]
    meta, x0, x1, dx = bowel[kind]
    for term in terms + (["Residency minus T17"] if kind == "Expression" else []):

        def val(t):
            return t[term] if term in t else t["T Residency"] - t["T T17"]

        w = b.join(val(skin).rename("v")).pivot(
            index="donor", columns=["treatment", "state"], values="v"
        )
        a = pd.DataFrame(
            {"baseline": w["Pre", "I"], "follow": w["Post", "I"], "ref": w["Pre", "N"]}
        ).dropna()
        t = (
            meta.assign(baseline=val(x0), follow=val(x1))
            .dropna()
            .groupby(["donor", "arm"])[["baseline", "follow"]]
            .mean()
        )
        c = t.xs("IN", level=1).join(t.xs("NN", level=1).follow.rename("ref")).dropna()
        for code, ref, h in [
            ("278330", "Baseline nonlesional skin", a),
            ("282122", "Follow-up consistently uninvolved gut", c),
        ]:
            if len(h) < 5:
                continue
            save[code, term] = h
            for lhs, rhs in [("baseline", "ref"), ("follow", "ref"), ("follow", "baseline")]:
                d = h[lhs] - h[rhs]
                if d.std() < 1e-10:
                    continue
                results.append(
                    [
                        code,
                        ref,
                        kind,
                        term,
                        len(d),
                        lhs,
                        rhs,
                        h[lhs].mean(),
                        h[rhs].mean(),
                        *test(d),
                    ]
                )
s = adjust(
    pd.DataFrame(
        results,
        columns="study reference measure signal people lhs rhs lhs_mean rhs_mean beta lo hi p".split(),
    ),
    ["study", "lhs", "rhs"],
)
export(s, "reference")
pd.to_pickle(save, Q / "reference.pkl")
print(
    s.query("lhs=='follow' and rhs=='ref' and (study=='278330' or q<.05)")
    .round(3)
    .to_string(index=False)
)
