from records import *
from h5 import col, h5py


def improve():
    Q = catalog()
    path = "core/donor_strata.tsv.gz"
    tab = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    both = (set(tab[tab.arm == "case"].donor) & set(tab[tab.arm == "control"].donor)) - {""}
    new = []
    srcs = {}
    upd = []
    for f, k in O.items():
        seq = next(
            (
                v
                for x, v in {
                    "2a4992": ["subject.diseaseGroup"],
                    "6083fd": ["donor_disease", "sample_category"],
                    "7f23ac": ["author_inflammation_status"],
                    "6b73b1": ["author_inflammation_status"],
                    "ae9020": ["Control"],
                    "ba84f8": ["Control"],
                }.items()
                if f.startswith(x)
            ),
            None,
        )
        if seq:
            with h5py.File(Path(".cache", f), "r", locking=False) as h:
                srcs[f] = [col(h["obs"], a, int(k["n"])).values for a in seq]
    for c in Q:
        u = c["unit"]
        f = c["file_id"]
        b = f[:6]
        p = fixed / (u + ".pkl")
        df = pd.read_pickle(p)
        old = df.arm.astype(object).to_numpy()
        arm = old.copy()
        control = old == "control"
        arm[control & df.donor.isin(both).values] = "same_donor_reference"
        if f in srcs:
            j = df.row.values
            z = srcs[f]
            st = z[0][j]
            df["source_context"] = st
            if b in ["7f23ac", "6b73b1"]:
                df["inflammation"] = st
            if b == "2a4992":
                arm[st == "ACPA+ At-risk (ARI)"] = "at_risk"
            if b == "6083fd":
                df["inflammation"] = z[1][j]
                arm[control & ~np.isin(st, ["control", "organ_donor"])] = "disease_reference"
                arm[control & (st == "cancer")] = "adjacent_cancer_reference"
            if b in ["ae9020", "ba84f8"]:
                arm[control & (st != "1.0")] = "reference_uncertain"
        else:
            df["source_context"] = pd.Categorical.from_codes(np.zeros(len(df), "i1"), [""])
        df["reference_class"] = pd.Categorical(arm)
        df.to_pickle(p)
        t = (
            df.groupby(
                ["donor", "arm", "reference_class", "tissue", "mode", "diagnosis_code"],
                observed=True,
                dropna=False,
            )
            .size()
            .reset_index(name="n")
        )
        t["unit"] = u
        t["project"] = c["project"]
        t["block"] = c["block"]
        t["source"] = c["source"]
        t["scale"] = c["scale"]
        new.append(t)
    d = pd.concat(new, ignore_index=True)
    assert d.n.sum() == sum(int(c["final"]) for c in Q)
    d.to_csv("core/clinical.tsv.gz", sep="\t", index=False)
    print("same donor", len(both))
    print(d.groupby("reference_class").n.sum())
    print("case donor", d[(d.donor != "") & (d.reference_class == "case")].donor.nunique())
    print("control donor", d[(d.donor != "") & (d.reference_class == "control")].donor.nunique())
    print("donor total", d[d.donor != ""].donor.nunique())
    print(pd.crosstab(d["mode"], d.reference_class, values=d.n, aggfunc="sum").to_string())


if __name__ == "__main__":
    improve()
