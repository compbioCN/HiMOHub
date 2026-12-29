from pathlib import Path
import numpy as np, pandas as pd, gzip
from scipy import stats as st
import statsmodels.api as sm

D = Path(__file__).resolve().parent
R = D.parents[1]
S17 = R / "paired_tissues"
S18 = R / "clinical_validation"
S14 = R / "multiomics/response"
Q = D / "private"
PUB = D / "public"


def read(f):
    return pd.read_table(f)


def export(t, name):
    x = pd.DataFrame(t).copy()
    assert not {"subject", "patient", "sample", "id", "donor", "donor_id", "sample_id"} & set(x)
    x.to_csv(PUB / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")
    return x


A = ["CXCL9", "CXCL10", "S100A12", "CXCL8"]
cohorts = {
    "PsO": ("Psoriasis", "14509", {"0": 0, "1": 1, "12": 12}, 9, 60),
    "Stable": ("Stable COPD", "148877", {"D-07": -7, "D001": 1, "D007": 7, "D015": 15}, 5, 28),
    "Acute": (
        "Acute COPD",
        "148871",
        {"SCREENING": 0, "V3 DAY 12": 12, "V4 DAY 28": 28, "V6 DAY 84": 84},
        6,
        44,
    ),
}
genes = {
    k: t.genes.split("|")
    for k, t in read(S18 / "therapy/public/genes.tsv")
    .query("cohort=='PsO'")
    .set_index("panel")
    .iterrows()
}
disjoint = ["Early", "S100clean", "Effector"]
panels = ["Four"] + disjoint
assert all(not set(genes[x]) & set(A) for x in disjoint)


def z(x, r=None):
    if r is None:
        r = x
    return (x - r.mean()) / r.std(ddof=0)


def score(x, base):
    return z(
        z(x[A].astype(float), base[A].astype(float)).mean(axis=1),
        z(base[A].astype(float)).mean(axis=1),
    )


def pct(t):
    return (t.rank() - 0.5) / len(t)


def prep():
    local, store, _ = pd.read_pickle(S17 / "paired/local/scores.pkl")
    raw = pd.read_pickle(R / "regulatory_evidence/paired/inputs.pkl")
    other = pd.read_pickle(S18 / "therapy/private.pkl")
    meta = pd.read_pickle(Q / "metadata.pkl")
    panel = {}
    lock = {}
    base_table = []
    for cohort, (n, k, times, count, size) in cohorts.items():
        saved = local[n]
        b, l = raw[k, next(iter(times))]
        assert b.index.equals(l.index) and saved.index.equals(l.index) and l.index.is_unique
        df = pd.DataFrame({"blood": score(b, b), "local": score(l, l)})
        assert np.allclose(df.blood, saved.b) and np.allclose(df.local, saved.l)
        df["rp"] = pct(df.local)
        df["bp"] = pct(df.blood)
        df["gap"] = df.rp - df.bp
        df["high"] = df.rp >= 2 / 3
        df["low"] = df.bp < 0.5
        df["flag"] = (df.high & df.low).astype(int)
        df["stratum"] = np.select([df.flag == 1, df.high, df.low], ["HL", "HU", "LL"], "LU")
        df["excess"] = saved.extra
        assert (df.flag.sum(), len(df)) == (count, size)
        assert np.all(df.flag == (saved.low & saved.high))
        if cohort == "PsO":
            df["arm"] = saved.arm
        else:
            g = meta[meta.project.eq("GEO/GSE" + k)]
            assert g.groupby("donor_id").treatment_raw.nunique().max() == 1
            df["arm"] = (
                g.drop_duplicates("donor_id")
                .set_index("donor_id")
                .treatment_raw.map(
                    {
                        "All NEMI": 1,
                        "GSK2269557": 1,
                        "Placebo": 0,
                        "All Placebo": 0,
                        "No Treatment": -1,
                    }
                )
            )
        assert df.arm.notna().all()
        df["gapSD"] = z(df.gap)
        df["excessSD"] = z(df.excess)
        lock[cohort] = df
        base_table.append(
            dict(
                cohort=cohort,
                n=len(df),
                high_low=df.flag.sum(),
                high_upper=(df.high & ~df.low).sum(),
                lower_low=(~df.high & df.low).sum(),
                lower_upper=(~df.high & ~df.low).sum(),
                active_or_Ada=df.arm.eq(1).sum(),
                other_or_Ust=df.arm.eq(0).sum(),
                untreated=df.arm.eq(-1).sum(),
                gap_sd=df.gap.std(ddof=0),
                corr=df.local.corr(df.blood),
            )
        )
        for t, w in list(times.items())[1:]:
            b1, l1 = raw[k, t]
            ids = b.index.intersection(b1.index)
            d = df.loc[ids].copy()
            assert b1.index.equals(l1.index) and b1.index.is_unique and d.arm.ge(0).all()
            local1 = score(l1, l)
            blood1 = score(b1, b)
            published = store[n, t][0]
            assert np.allclose(local1, published.l) and np.allclose(blood1, published.b)
            d["follow_local"] = local1
            d["follow_blood"] = blood1
            d["retained_high"] = local1 >= df.local[df.high].min()
            d["high_visit"] = pct(local1) >= 2 / 3
            d["repeat_flag"] = d.high_visit & (pct(blood1) < 0.5)
            a0, u0, a1, u1 = [h.set_axis(ids) for h in other[cohort, w]]
            if cohort == "PsO":
                assert np.allclose(d.arm, u0.Drug) and np.allclose(saved.pasi.loc[ids], u0.PASI)
                d["PASI0"] = u0.PASI
                d["PASI"] = u1.PASI
                d["PASI75"] = (u1.PASI <= u0.PASI * 0.25).astype(int)
            else:
                assert np.allclose(u0.Four * np.sqrt(len(df) / (len(df) - 1)), d.local)
            for key in panels:
                d[key + "0"] = u0[key]
                d[key] = u1[key]
                d["blood_" + key + "0"] = a0[key]
                d["blood_" + key] = a1[key]
            assert d.notna().all().all()
            panel[cohort, w] = d
    print(export(base_table, "baseline").to_string(index=False))
    pd.to_pickle((lock, panel), Q / "paired.pkl")


if __name__ == "__main__":
    prep()
