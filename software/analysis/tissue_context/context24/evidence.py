from models import *


def read(k):
    return pd.read_table(O / ("Context24_" + k + ".tsv"))


def combine():
    d = read("effects")
    key = ["subtype", "kind", "signal"]
    ref = d[d.contrast.eq("Paired IN") & d.kind.ne("Set")][key + ["people", "beta", "q"]].rename(
        columns={"beta": "change", "q": "q_change"}
    )
    for a, prefix in [
        ("Follow IN vs II", "vs_active"),
        ("Follow IN vs NN", "vs_quiet"),
        ("Change IN vs II", "trajectory"),
    ]:
        v = d[d.contrast.eq(a)][key + ["beta", "q"]].rename(
            columns={"beta": prefix, "q": "q_" + prefix}
        )
        ref = ref.merge(v, on=key, how="left", validate="1:1")
    v = read("depth")[key + ["beta", "q"]].rename(columns={"beta": "matched", "q": "q_matched"})
    ref = ref.merge(v, on=key, how="left", validate="1:1")
    v = read("risk").rename(columns={"gene": "signal"})
    ref = ref.merge(
        v[["subtype", "signal", "trait", "H4", "context"]],
        how="left",
        on=["subtype", "signal"],
        validate="m:1",
    )
    t = read("methyl")
    for region in ["TSS", "body_other"]:
        for typ in ["Follow", "Change"]:
            z = t[(t.scope == "All") & (t.region == region) & (t.contrast == typ)].copy()
            k = "CpG_" + region + "_" + typ.lower()
            z = z.rename(columns={"beta": k, "q": "q_" + k})
            ref["match"] = ref.subtype.where(ref.kind == "TF", "All")
            ref = ref.merge(
                z[key + [k, "q_" + k]].rename(columns={"subtype": "match"}),
                on=["kind", "signal", "match"],
                how="left",
                validate="m:1",
            ).drop(columns="match")
    save(ref.sort_values(["q_change", "q_matched"]), "evidence")
    print(
        ref.query("q_change<0.05 and q_matched<0.05")[
            key + ["change", "q_change", "matched", "q_matched"]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    combine()
