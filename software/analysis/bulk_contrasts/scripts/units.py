from shared import *

D = {x["disease_id"]: x for x in rd(T / "diseases.tsv")}
save("atlas/disease.tsv", D.values())
R = {x["idx"]: x for x in rd("atlas/plan.tsv")}
M = defaultdict(list)
for x in rd(tmp / "units.tsv"):
    M[x["idx"]].append(x)
needed = {
    (R[k]["project"], x["sample"]): x
    for k in M
    if R[k]["origin"] != "assay_comparisons" and R[k]["covariates"] != "none"
    for x in M[k]
}
meta = {
    (x["project"], x["sample_id"]): x
    for x in csv.DictReader(gzip.open(T / "geo_samples.tsv.gz", "rt"), delimiter="\t")
    if (x["project"], x["sample_id"]) in needed
}
for k, a in R.items():
    if a["origin"] == "assay_comparisons" or a["covariates"] == "none":
        continue
    g = a["project"].split("GSE")[-1]
    for i, z in enumerate(M[k]):
        x = meta[a["project"], z["sample"]]
        q = dict(j.split(": ", 1) for j in json.loads(x["characteristics_json"]) if ": " in j)
        if "sex" in a["covariates"]:
            z["sex"] = (
                x["sex"]
                if g not in ("130955", "73754")
                else (
                    q["Sex"][0]
                    if g == "73754"
                    else {"0": "F", "1": "M"}[q["sex (0 = female, 1 = male)"]]
                )
            )
        if "age" in a["covariates"]:
            z["age"] = q["age (yr)"] if g == "73754" else x["age_raw"].split()[0]
        if "packyears" in a["covariates"]:
            z["packyears"] = q["packyears"]
        if g == "185263":
            z["center"] = q["collection location"]
        if g == "97165":
            z["pair"] = x["donor_id"]
        if a["covariates"] == "pair" and a["origin"] == "bulk3b":
            h = int(a["n1"])
            assert z["arm"] == ("case" if i < h else "control")
            z["pair"] = str(i % h + 1)
original = {x["project"]: x["block_id"] for x in rd(S / "bulk/reuse_blocks.tsv")}
for a in rd(P2 / "design/analyses.tsv"):
    k = a["job"]
    site = a["model"] == "site"
    if a["model"] not in ("cross", "skin", "airway", "site", "oral"):
        continue
    flags = {x["sample_id"]: x["review"] for x in rd(P2 / "results" / k / "sample_qc.tsv")}
    for x in rd(P2 / "design/samples.tsv"):
        if x["job"] != k or x["arm"] == "gingivitis":
            continue
        M[k].append(
            dict(
                idx=k,
                sample=x["sample_id"],
                col=x["col_1based"],
                arm=x["arm"],
                pair=x["subject"] if site else "",
                age=x["age"],
                sex=x["sex"],
                batch=x["batch"],
                center="",
                packyears="",
                flag=int(flags[x["sample_id"]] not in ("", "0", "FALSE")),
            )
        )
    n = Counter(z["arm"] for z in M[k])
    b = original.get(a["project"], a["project"])
    R[k] = dict(
        idx=k,
        contrast=k + ("__affected_reference" if site else "__case_control"),
        project=a["project"],
        disease_id=a["disease"],
        tissue=a["tissue"],
        role=a["role"],
        block_id="PD_pair" if site else b,
        source_block=b,
        group1="affected" if site else "case",
        group0="unaffected site" if site else "control",
        n1=n["case"],
        n0=n["control"],
        unit=a["unit"],
        platform=a["technology"],
        assay="array" if a["technology"].startswith("GPL") else "counts",
        covariates={
            "skin": "sex",
            "site": "pair",
            "cross": "none",
            "airway": "age+sex",
            "oral": "age+sex+batch",
        }[a["model"]],
        origin="discovery_cohort",
        source_id=k,
    )
# conservative connected sources including repeated accessions, declared links and GSM reuse
roots = {}


def root0(a):
    if a not in roots:
        roots[a] = a
    if roots[a] != a:
        roots[a] = root0(roots[a])
    return roots[a]


def link(a, b):
    a, b = root0(a), root0(b)
    roots[max(a, b)] = min(a, b)


for k, r in R.items():
    u = r["project"]
    for b in [r["block_id"], r["source_block"]]:
        if b:
            link(u, "b" + b)
    for x in M[k]:
        link(u, "s" + x["sample"])
    for c in r["covariates"].split("+"):
        if c != "none":
            assert all(x[c] != "" for x in M[k]), (k, c)
        if c == "sex":
            assert set(x[c] for x in M[k]) == {"M", "F"}, k
        if c == "pair" and not k.startswith("PD_"):
            assert (
                len({(x[c], x["arm"]) for x in M[k]}) == len(M[k]) == 2 * len({x[c] for x in M[k]})
            ), k
link("GEO/GSE182740", "GEO/GSE78097")  # six declared reanalyses of the same controls
comp = {}
for line in """Blood|whole blood|blood|peripheral blood|peripheral whole blood|pediatric blood
PBMC|pbmc
Leukocytes|white blood cells|blood leukocytes|peripheral leukocytes
Skin|skin|lesional skin|skin whole tissue
Synovium|synovium|synovial membrane
Colon|colon|colon biopsy|colon mucosa|colonic biopsy|colonic mucosa|ascending colon|sigmoideum
Ileum|ileum|terminal ileum
Rectum|rectum
Gingiva|gingiva|subgingival periodontal tissue
Intestine_unspecified|intestinal biopsy|intestinal mucosa|intestinal tissue|intestine
Airway_epithelium|epithelial brushing|bronchial epithelium|bronchial epithelia|bronchial brushing|small airway|large airway epithelium|central airway|peripheral airway
Bronchus|bronchi|bronchial tissue|bronchial biopsy|endobronchial biopsy
Nose|nasal brushing|nasal epithelial cells|nasal epithelia|nasal epithelium|nasal scrape
Lung|lung
Muscle|muscle|skeletal muscle
Myocardium|heart|left ventricular wall
Glomerulus|renal glomeruli|kidney glom
Tubulointerstitium|kidney tubulointerstitium|renal tubulointerstitium
Kidney|kidney|kidney biopsy
Endometrium|endometrium|endometrial tissue
Liver|liver
Pulp|dental pulp
Oral_mucosa|oral mucosa
Salivary|salivary gland|minor salivary gland|labial salivary gland
Stomach|gastric biopsy|gastric mucosa
Subcutaneous_fat|subcutaneous adipose
White_matter|white matter|brain white matter
Cortex|cortex|frontal cortex|parietal cortex
Artery_plaque|atherosclerotic plaque
Sputum|sputum|induced sputum
Bladder|bladder biopsy""".splitlines():
    name, *terms = line.split("|")
    for a in terms:
        comp[a] = name
ref = set(
    "healthy|control|normal|NC|adult control|control AA|control EA|control WT|control endometrium|control smokers|control cortex|control white matter|current smokers without COPD|disease free, fertile|disease free, infertile|healthy co-twin|healthy control|healthy control of SLE cohort|neurologically normal|non-IBD|non-SS|non-asthma|non-asthmatic|non-diabetic|non-CD|non-pSS|non-endometriosis|non-obese|non-COPD|pediatric normal|lean healthy|nonallergic nonasthmatic|healthy day 1|Tibetan control|healthy, EBV positive|healthy, EBV negative|skin control|normal pulp|healthy dental pulp|kidney control|non-allergic|non-allergic control|uninfected healthy|living donor|nonfailing|sedentary healthy|healthy smoker|healthy nonsmoker|smoker without COPD|asthma=0|rhinitis=0".split(
        "|"
    )
)
fields = "idx contrast origin source_id project disease_id tissue role group1 group0 unit covariates assay platform".split()
out = []
for k, r in R.items():
    u = r["group0"]
    d = (
        "case_ref"
        if u in ref
        else "local"
        if u in ("noninflamed", "adjacent intact", "unaffected site", "uninvolved")
        or "nonlesion" in u
        else "other"
    )
    if r["role"] in ["sensitivity", "disease_comparator", "anatomic_comparator"]:
        d = "secondary"
    t = comp.get(r["tissue"].lower().replace("_", " "), "unpooled")
    o = {x: r[x] for x in fields}
    o.update(
        disease=D[r["disease_id"]]["disease"],
        block=dig(root0(r["project"])),
        compartment=t,
        design=d,
        n_input=len(M[k]),
    )
    out.append(o)
save("atlas/design.tsv", out)
save(tmp / "sample.tsv", [x for k in M for x in M[k]])
print(len(out), Counter((x["design"], x["compartment"] == "unpooled") for x in out))
