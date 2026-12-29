"""Assemble clinical contrasts. Contributions on linear CP10k, patient as unit."""

from linear import *
from scipy import stats as st


def write(k, v):
    v.to_csv(O / ("Origin25_" + k + ".tsv"), sep="\t", index=False, float_format="%.10g")


def setup(c):
    y, m, tech = pd.read_pickle(Q / (c + ".pkl"))
    accession = "GSE" + c if c != "8322" else "E-MTAB-8322"

    def case(organ, title, base, end, labels, pair=True):
        z = labels.dropna().copy()
        assert z.donor.ne("").all() and (z.visit.isin([0, 1])).all()
        if pair:
            verdict = z.groupby(["donor", "site"]).visit.transform("nunique")
            z = z[verdict == 2].copy()
        else:
            assert z.groupby("donor").visit.nunique().eq(1).all()
        assert z.groupby(["donor", "visit", "site"]).visit.size().gt(0).all()
        if c == "296117":
            x = y.merge(z, on=["donor", "phase"], validate="m:1")
        else:
            x = y.merge(z, on="unit", validate="m:1")
        x = (
            x.groupby(["donor", "site", "visit", "cluster"])[genes + ["profiles"]]
            .sum(min_count=1)
            .reset_index()
        )
        assert x.groupby(["donor", "site", "visit"]).profiles.sum().min() > 0
        return [accession, organ, "Paired" if pair else "Independent", title], x, [tech, base, end]

    if c == "282122":
        obs, d = pd.read_pickle(W / "core24/private/link.pkl")
        for state in ["IN", "II", "NN"]:
            z = d[d.history == state].copy()
            labels = pd.concat(
                [
                    z[["donor", "site", k]].rename(columns={k: "unit"}).assign(visit=j)
                    for j, k in enumerate(["unit", "unit_end"])
                ]
            )
            yield case(
                "Gut",
                "IBD " + state,
                "Inflamed" if state[0] == "I" else "Noninflamed",
                "Noninflamed" if state[1] == "N" else "Inflamed",
                labels,
            )
    elif c == "296117":
        assert y.groupby("donor").drug.nunique().eq(1).all() and y.groupby(
            "drug"
        ).donor.nunique().to_dict() == {"Adalimumab": 5, "Tofacitinib": 4}
        labels = y[["donor", "phase"]].drop_duplicates().assign(site="Fluid")
        labels["visit"] = labels.phase.map({"baseline": 0, "post": 1})
        yield case("Synovial fluid", "RA fluid", "Treatment naive", "After therapy", labels)
    elif c == "8322":
        s = m["method"].map(lambda h: h["source_label"])
        assert m["method"].map(lambda h: h["donor"]).is_unique
        lab = pd.DataFrame(
            dict(
                unit=m.index,
                site="Membrane",
                donor=m["method"].map(lambda h: h["donor"]),
                visit=s.map({"normal": 0, "rheumatoid arthritis": 1}),
            )
        )
        yield case("Synovium", "RA synovium", "Control", "RA, mixed states", lab, False)
    else:
        t = m.title
        z = m.characteristics_json

        def col(k):
            return z.str.extract(k + ': (.*?)"')[0]

        def meta(d, v):
            assert not d.isna().any()
            return pd.DataFrame(dict(unit=m.index, site="One", donor=d, visit=v))

        if c == "278330":
            assert (t.str.contains("_LS") == z.str.contains("tissue type: LS")).all()
            lab = meta(t.str.split("_").str[0], t.str.contains("_post").astype(int))
            yield case("Skin", "PsO week 28", "Lesional", "Week 28", lab[t.str.contains("_LS")])
        if c == "228421":
            for day in [3, 14]:
                lab = meta(
                    t.str.split("-").str[0],
                    col("disease state").map(
                        {
                            "Baseline Lesional Psoriasis Skin": 0,
                            f"Day {day} Lesional Psoriasis Skin": 1,
                        }
                    ),
                )
                yield case("Skin", f"PsO day {day}", "Lesional", f"Day {day}", lab)
        if c == "209635":
            for arm, k in [("TOFA", "TOFA"), ("PBO", "placebo")]:
                lab = meta(col("individual"), col("time").map({arm + "-Bsl": 0, arm + "-W6": 1}))
                yield case("Skin", "SSc " + k, "Baseline", "Week 6", lab)
        if c == "302339":
            d = col("subject identity")
            # The same identifier was mistyped for COPD8 LUL. Check independent clinical fields.
            h = d.isin(["cood8", "copd8"])
            assert set(col("lab id")[h]) == {"COPD8 LLL", "COPD 8 LUL"}
            assert all(col(k)[h].nunique() == 1 for k in ["age", "Sex", "fev1", "gold", "packyear"])
            lab = meta(
                d.replace("cood8", "copd8"),
                col("subject group").map(
                    {
                        "patients with no history of COPD": 0,
                        "patients with emphysematous COPD": 1,
                        "patients with nonemphysematous COPD": 1,
                    }
                ),
            )
            assert lab.visit.notna().all()
            yield case("Lung", "COPD", "No COPD history", "COPD", lab, False)
        if c == "303481":
            assert (
                t.is_unique
                and (t.str.startswith("Control") == col("subject status").eq("control")).all()
            )
            yield case(
                "Kidney",
                "ANCA-GN",
                "Control",
                "ANCA-GN",
                meta(t, (~t.str.startswith("Control")).astype(int)),
                False,
            )
