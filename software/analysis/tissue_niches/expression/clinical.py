"""Link study-level outcomes from public GEO sample annotations. Only the field dictionary is shared."""

from matrix import *
import json, re

s = pd.read_pickle(Q / "scores.pkl")
m = rd(R / "source_registry/tables/geo_samples.tsv.gz").rename(columns={"sample_id": "subject"})
u = s.iloc[:, :8].merge(m, on=["project", "subject"], how="left", validate="1:1")
u.to_pickle(Q / "labels.pkl")
assert u.subject.equals(s.subject)
items = [dict(v.split(": ", 1) for v in json.loads(b) if ": " in v) for b in u.characteristics_json]
t = pd.DataFrame(items)
d = s[["project", "arm", "subject"]].copy()
d["donor"] = u.donor_id.fillna("")
d.loc[d.project.eq("GEO/GSE76925"), "donor"] = t["ID"]
d["linked"] = d.donor.notna() & d.donor.ne("")
assert not d[d.linked].duplicated(["project", "donor"]).any()
print(d.groupby(["linked", "arm"]).size())
rows = []


def add(k, field, raw, desc="", fn=None):
    mask = d.project.eq("GEO/GSE" + str(k)) & d.arm.eq("case")
    if not any(h.startswith(raw) for h in t):
        print(raw, "not found", list(t.loc[mask].dropna(axis=1, how="all").columns))
    col = next(h for h in t if h == raw) if raw in t else next(h for h in t if h.startswith(raw))
    x = t.loc[mask, col]
    v = pd.to_numeric(x, errors="coerce") if fn is None else x.map(fn)
    if field not in d:
        d[field] = pd.Series(
            index=d.index, dtype=v.dtype if pd.api.types.is_numeric_dtype(v) else "object"
        )
    d.loc[mask, field] = v
    assert v.notna().any(), (k, field, col, x.value_counts())
    rows.append(
        (
            f"GSE{k}",
            field,
            col,
            desc or col,
            len(x),
            v.notna().sum(),
            v.isna().sum(),
            v.nunique(),
            (v == 1).sum() if set(v.dropna()) == {0, 1} else None,
        )
    )


def biny(k, new, raw, desc):
    add(k, new, raw, desc, {"Yes": 1.0, "Y": 1.0, "No": 0.0, "N": 0.0})


def drug(k, raw, tx, week):
    add(k, "active", raw, "1 active, 0 placebo", tx)
    add(k, "drug", raw, "Submitted treatment arm", lambda s: s)
    mask = d.project.eq("GEO/GSE" + str(k)) & d.arm.eq("case")
    d.loc[mask, "week"] = week
    for i in range(-2, 0):
        r = list(rows[i])
        r[3] += f", response at week {week}"
        rows[i] = tuple(r)


drug(
    206285,
    "treatment",
    lambda s: 0 if s == "Placebo IV" else 1 if s.startswith("Ustekinumab") else np.nan,
    8,
)
biny(206285, "healing", "mucosal healing at week 8", "Week 8 mucosal healing, 1 yes")
biny(206285, "remission", "clinical remission at week 8", "Week 8 clinical remission, 1 yes")
drug(112366, "treatment_induction", {"Ust": 1.0, "Pbo": 0.0}, 8)
biny(112366, "response", "i-wk8 response", "Induction week 8 response, 1 yes")
add(112366, "ses_cd", "ileum ses-cd score", "Baseline ileal SES-CD")
add(112366, "villi", "ileummvilli_length", "Baseline villus length (submitted units)")
add(
    112366,
    "ileal",
    "gi involvement",
    "1 if ileal involvement reported",
    {"Ileum and colon": 1.0, "Ileum only": 1.0, "Colon only": 0.0},
)
drug(92415, "treatment", {"golimumab": 1.0, "Placebo": 0.0}, 6)
biny(92415, "response", "wk6response", "Week 6 response, 1 yes")
add(92415, "mayo", "mayo score", "Baseline Mayo score")
biny(14580, "response", "response to infliximab", "Infliximab response, 1 yes, time unspecified")
add(
    114527,
    "response",
    "group",
    "Glucocorticoid response, 1 good, 0 poor, time unspecified",
    lambda s: 1.0 if "good response" in s else 0.0 if "poor response" in s else np.nan,
)
for k, name in [(14580, "Infliximab"), (114527, "Glucocorticoid")]:
    mask = d.project.eq("GEO/GSE" + str(k)) & d.arm.eq("case")
    d.loc[mask, "active"] = 1.0
    d.loc[mask, "drug"] = name
for k, params in [
    (
        76925,
        {
            "fev1": "fev1.pp",
            "ratio": "fev1fvc",
            "laa": "laa950",
            "perc15": "perc15",
            "pi10": "pi10",
            "packyears": "packyears",
        },
    ),
    (
        119136,
        {
            "bvas": "bvas",
            "vdi": "vdi",
            "pga": "pga (physician",
            "flares": "flares (",
            "steroids": "steroids_daily_pred_mg",
            "batch": "batch",
        },
    ),
    (48452, {"fibrosis": "fibrosis", "inflammation": "inflammation", "nas": "nas", "fat": "fat"}),
    (
        89632,
        {
            "fibrosis": "fibrosis (stage)",
            "inflammation": "lobular inflammation (severity)",
            "nas": "nafld activity score",
            "fat": "steatosis (%)",
            "ballooning": "ballooning (intensity)",
            "alt": "alanine transaminase",
            "ast": "aspartate transaminase",
        },
    ),
]:
    for field, col in params.items():
        add(k, field, col)
add(
    119136,
    "nasal_active",
    "disease_activity (",
    "1 active nasal inflammation, 0 inactive or never",
    {"Active": 1.0, "Inactive": 0.0, "Never": 0.0},
)
add(119136, "severe", "severity (", "1 severe GPA vs 0 limited", {"Severe": 1.0, "Limited": 0.0})
add(
    147878,
    "severe",
    "disease status",
    "1 severe asthma vs 0 mild/moderate",
    {"severe asthma": 1.0, "mild/moderate asthma": 0.0},
)
add(66407, "inflamed", "inflammation", "1 yes, 0 non", {"yes": 1.0, "non": 0.0})
for raw, cols in [
    ("age", ["age", "age (y)"]),
    ("bmi", ["bmi", "body mass index (kg/m2)"]),
    ("female", ["Sex", "gender", "sex"]),
]:
    vals = t[[c for c in cols if c in t]].bfill(axis=1).iloc[:, 0]
    d[raw] = (
        vals.str.lower().map({"male": 0.0, "female": 1.0, "m": 0.0, "f": 1.0})
        if raw == "female"
        else pd.to_numeric(vals, errors="coerce")
    )
for c in [
    "week",
    "active",
    "drug",
    "response",
    "remission",
    "healing",
    "ses_cd",
    "villi",
    "mayo",
    "fev1",
    "bvas",
    "fibrosis",
]:
    print(c, d[c].notna().sum())
d.to_pickle(Q / "clinical.pkl")
out(
    pd.DataFrame(
        rows, columns="study field original definition n available missing levels positives".split()
    ),
    "Clinical_dictionary",
)
