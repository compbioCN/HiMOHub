from query import *
from math import isclose

c = db(root / "bulk_contrasts.sqlite")


def one(q):
    return c.execute(q).fetchone()[0]


t = []


def test(k, description, result):
    assert result, (k, description)
    t.append(dict(test=k, expected=description, result="PASS"))


def ask(*a, **kw):
    o = query(*a, **kw)
    json.dumps(o, allow_nan=False)
    return o["evidence"]


test(
    "manifest",
    "Every database source table matches its fingerprint",
    all(hashs(Path(r["file"])) == r["sha256"] for r in c.execute("select * from catalog")),
)
test(
    "table rows",
    "Every source row accounted for",
    all(
        one("select count(*) from " + r["table_name"]) == r["rows"]
        for r in c.execute("select * from catalog")
    ),
)
test(
    "R check",
    "All program models verified independently",
    int(next(rd("report/independent_R.tsv"))["tests"])
    == one("select count(*) from comparison_effect"),
)
test(
    "mapping",
    "All unmodified array coefficients agree",
    one("select max(max_diff) from atlas_replay where changed=0 and assay='array'") < 1e-7,
)
test(
    "control reuse",
    "Linked sources treated as one",
    one("select count(distinct block) from atlas_contrasts where idx in ('105','106','107')") == 1,
)
test(
    "strata",
    "No Oral system in training",
    one("select count(*) from atlas_strata where split='train' and disease_id like '08.%'") == 0,
)
test(
    "leakage",
    "One contrast per cross-validation block",
    one("select count(*)-count(distinct block) from atlas_strata") == 0,
)
test(
    "program",
    "Both study types retained",
    set(r["design"] for r in ask("program", "IFN")["atlas_meta"]) == {"case_ref", "local"},
)
test(
    "中文",
    "牙周炎 maps to 08.01",
    ask("disease", "牙周炎")["atlas_disease"][0]["disease_id"] == "08.01",
)
test(
    "ROBO2",
    "Trace three sources",
    len(ask("gene", "robo2")["bridge_models"]) >= 3
    and ask("gene", "ROBO2")["bridge_all"][0]["q_all"] < 0.05,
)
test(
    "SLC22A5",
    "P4HA2 at the same locus",
    any(r["gene"] == "P4HA2" for r in ask("gene", "SLC22A5")["genetic_alternatives"]),
)
test(
    "LAPTM5",
    "MAC and Mono data retrievable",
    any(r["cell"] == "MAC_and_Mono" for r in ask("gene", "LAPTM5")["bridge_renal_bridge"]),
)
test(
    "STAT1",
    "Ileal replication",
    any(r["q"] < 0.05 for r in ask("gene", "STAT1")["cells_gut_plus_other"]),
)
test(
    "CLU",
    "Explicit gingivitis comparator",
    len(ask("gene", "CLU")["bridge_saliva_specificity"]) >= 2,
)
test(
    "placebo",
    "Both corrected values <.05",
    any(
        r["q"] < 0.05 and r["perm_q"] < 0.05
        for r in ask("treatment", "GEO/GSE201827", program="IFN")["therapy_controlled"]
    ),
)
test(
    "empty",
    "Unknown gene returns no role",
    query("gene", "ZZZNOTAGENE12345")["state"] == "no_eligible_records",
)
test(
    "bound values",
    "Punctuation is literal",
    query("gene", "missing' OR 1=1 --")["state"] == "no_eligible_records",
)
test(
    "direction",
    "UC cytotoxic interaction remains exploratory",
    all(r["q"] >= 0.05 for r in ask("disease", "02.02")["atlas_tissue"]),
)
test(
    "source",
    "GSE177044 plate adjustment",
    ask("contrast", "406")["comparison_effect"][0]["covariates"] == "batch",
)
kw = dict(site="Skin", program="IFN")
a = ask("recompute", "06.01", **kw)
b = ask("recompute", "06.01", omit="GSE121212", **kw)
expected = one(
    "select effect from atlas_meta where disease_id='06.01'and design='case_ref'and compartment='Skin'and program='IFN'"
)
test(
    "reproduce",
    "All-source pooled estimate",
    isclose(a["rerun"][0]["effect"], expected, abs_tol=1e-9),
)
test(
    "exclude",
    "Source removal changes K and effect",
    a["rerun"][0]["k"] == b["rerun"][0]["k"] + 1
    and not isclose(a["rerun"][0]["effect"], b["rerun"][0]["effect"]),
)
test(
    "insufficient",
    "One study cannot support pooling",
    query("recompute", "02.02", site="Blood", program="MHCII", omit="GSE177044")["state"]
    == "too_few_sources",
)
test(
    "within-person",
    "60 individuals at 2 visits and 9 panels",
    one("select count(distinct token) from atlas_skin_blood") == 60
    and one("select count(*) from atlas_skin_blood") == 1080,
)
save("report/test_cases.tsv", t)
save(
    "report/recompute.tsv",
    [dict(excluded=l, **x["rerun"][0]) for l, x in [("none", a), ("GSE121212", b)]],
)
print(len(t), "tests", b["rerun"])
