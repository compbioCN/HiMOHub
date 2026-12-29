"""Separate control, CD-uninflamed and CD-inflamed. De-duplicate the overlapping cases."""

from transfer import *

data = group(read("atlas/scores.tsv.gz"), "contrast", "program")
source = {
    (z["contrast"], z["donor"]): z["clinical"] for z in read("reference/sc_secondary_units.tsv.gz")
}
covar = {
    (j, i["donor"]): i
    for j in ("CD_ibdverse", "CD_activity", "CD_ileum")
    for i in read(locate(j) / "pseudobulk.tsv")
}
out = []
raw = []
for k in G:
    if k.startswith("BM"):
        continue
    for sub, j, adj in [("A", "CD_ileum", "sex"), ("B", "CD_ibdverse", "agebin+sex")]:
        a = data[j, k]
        if not a:
            continue
        if sub == "B":
            assert {x["donor"]: x["score"] for x in a if x["arm"] == "case"} == {
                x["donor"]: x["score"] for x in data["CD_activity", k] if x["arm"] == "case"
            }
            a = a + [x for x in data["CD_activity", k] if x["arm"] == "control"]
        assert len({x["donor"] for x in a}) == len(a)
        for x in a:
            x["state"] = (
                "normal"
                if x["arm"] == "control" and x["contrast"] != "CD_activity"
                else "inflamed"
                if x["contrast"] == "CD_ibdverse"
                else source[x["contrast"], x["donor"]]
            )
            raw.append(
                dict(program=k, subset=sub, donor=x["donor"], state=x["state"], score=x["score"])
            )
        for g1, g0 in [
            ("uninflamed", "normal"),
            ("inflamed", "normal"),
            ("inflamed", "uninflamed"),
        ]:
            v = [x for x in a if x["state"] in [g1, g0]]
            m = [
                dict(
                    covar[x["contrast"], x["donor"]],
                    arm="case" if x["state"] == g1 else "control",
                    cells=x["cells"],
                    retained=round(int(x["cells"]) / float(x["fraction"])),
                )
                for x in v
            ]
            A1, Z, case, frac = design({"adjust": adj}, m, np.array([float(x["umi"]) for x in v]))
            y = np.array([float(x["score"]) for x in v])
            t0 = fit(A1)
            ts = fit(Z)
            if t0 is None:
                continue
            stat = t0(y)
            if min(sum(case), sum(~case)) < 5:
                continue
            out.append(
                dict(
                    program=k,
                    subset=sub,
                    group1=g1,
                    group0=g0,
                    n1=sum(case),
                    n0=sum(~case),
                    **stat,
                    adjusted_beta=ts(y)["beta"] if ts else "",
                    adjust=adj,
                )
            )
adjust(out)
save("atlas/ileum_states.tsv", out)
save("atlas/state_scores.tsv.gz", raw)
