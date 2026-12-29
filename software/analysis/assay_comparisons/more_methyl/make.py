from lib import *

registry = {x["project"]: x for x in read("staged.tsv")}
st = []
rows = []
done = set()
record = []


def add(
    n,
    dx,
    site,
    c,
    t,
    sel=lambda z, v: True,
    group=lambda z, v: z["disease_raw"],
    pair=lambda z, v: "",
    batch=lambda z, v: "",
    scale="beta",
    tag="",
    chip=lambda z, v: "",
    well=lambda z, v: "",
    allow_duplicate_titles=False,
):
    p = "GSE" + str(n)
    a = lst(n)
    fid = a[0]["file_id"]
    src = registry["GEO/" + p]
    assert src["file_id"] == fid
    nm = p + "_" + a[0]["platform"] + ("_" + tag if tag else "")
    assert p not in prior and nm not in done
    m = []
    tt = []
    donor = []
    for r in a:
        v = meta(r)
        g = group(r, v)
        if not sel(r, v) or g not in (c, t):
            continue
        sex = r["sex"] or {"1": "M", "2": "F"}.get(v.get("sex (1 - male, 2 - female)"), "")
        age = r["age_raw"].rstrip("y")
        age = age if re.fullmatch("[0-9.]+", age) else ""
        m.append(
            [
                nm,
                p,
                fid,
                dx,
                site,
                scale,
                r["sample_id"],
                int(g == c),
                c,
                t,
                sex,
                age,
                batch(r, v),
                chip(r, v),
                well(r, v),
                pair(r, v),
            ]
        )
        tt.append(r["title"])
        donor.append(r["donor_id"])
    if any(x[-1] for x in m):
        pairs = {x[-1] for x in m if x[7]} & {x[-1] for x in m if not x[7]}
        assert "" not in pairs and len(pairs) > 3
        m = [x for x in m if x[-1] in pairs]
        assert len(m) == 2 * len(pairs)
    else:
        if not allow_duplicate_titles:
            assert len(tt) == len(set(tt)), nm
        if all(donor):
            assert len(set(donor)) == len(donor), nm
    g = Counter(x[7] for x in m)
    assert min(g[1], g[0]) >= 3, nm
    assert len(m) == len(set(x[6] for x in m))
    print(nm, g[1], g[0], flush=True)
    done.add(nm)
    if src not in st:
        st.append(src)
    rows.extend(m)


add(200376, "01.09", "peripheral blood", "psoriatic arthritis", "normal", tag="PsA")
add(200376, "06.01", "peripheral blood", "psoriasis vulgaris", "normal", tag="PsO")
add(
    135905,
    "02.01",
    "ileal biopsy",
    "Crohn's disease",
    "non-IBD control",
    lambda z, v: v["baseline vs follow-up"] == "BL",
)
add(87095, "01.01", "CD19+ B cells", "Rheumatoid Arthritis", "Healthy Control")
add(
    40576,
    "03.01",
    "PBMC",
    "atopic asthma",
    "nonatopic control",
    group=lambda z, v: {"TRUE": "atopic asthma", "FALSE": "nonatopic control"}[v["asthma"]],
    scale="logit_signal",
)
add(
    151017,
    "04.01",
    "BAL BS",
    "MS",
    "H",
    lambda z, v: z["title"].startswith("BS_"),
    batch=lambda z, v: v["smoking_status"],
    tag="BS",
)
add(
    63704,
    "03.02",
    "lung",
    "COPD GOLD1-3",
    "healthy",
    group=lambda z, v: "COPD GOLD1-3"
    if z["disease_raw"] in ("GOLD_1", "GOLD_2", "GOLD_3")
    else z["disease_raw"],
)
add(146116, "01.04", "monocyte", "pSS", "normal", lambda z, v: z["sex"] == "F")
add(123003, "01.02", "CD8+ T cell", "lupus", "healthy")
add(72364, "07.01", "CD4+ T cell", "affected", "normal")
add(148000, "03.01", "sputum", "Asthma", "Healthy", tag="asthma")
add(148000, "03.02", "sputum", "COPD", "Healthy", tag="COPD")
add(
    182608,
    "05.02",
    "PBMC at ECMO initiation",
    "Acute myocarditis",
    "Acute myocardial infarction",
    lambda z, v: v["time"] == "0hr",
)
add(
    48325,
    "02.06",
    "liver",
    "NASH",
    "NORMAL",
    lambda z, v: v["bariatric surgery (1 - before surgery, 2 - after)"] != "2",
)
add(61258, "02.06", "liver", "NASH", "Control", group=lambda z, v: v["diseasestatus"])
for a in ("Epithelium", "Leukocytes"):
    add(
        84743,
        "02.09",
        "duodenum " + a,
        "Celiac Disease",
        "Non-celiac disease",
        lambda z, v: v.get("cell type") == a,
        tag=a,
    )
for a, b in [
    ("Monocytes", "CD14"),
    ("B-cells", "CD19"),
    ("CD4+ T-cells", "CD4"),
    ("Granulocytes", "GR"),
]:
    add(
        110607,
        "01.02",
        a,
        "Systemic lupus erythematosus (SLE)",
        "Co-twin",
        lambda z, v: v["cell type"] == a,
        pair=lambda z, v: re.match("[0-9]+", z["title"])[0],
        tag=b,
    )
if Path("more.py").exists():
    exec(Path("more.py").read_text())
write(
    "design.tsv",
    "contrast project file_id disease_id tissue scale sample arm case_label ref_label sex age batch chip well pair",
    rows,
)
write(
    "inputs.tsv",
    "file_id project name probes sha256",
    ([x["file_id"], x["project"], x["name"], "", x["sha256"]] for x in st),
)
