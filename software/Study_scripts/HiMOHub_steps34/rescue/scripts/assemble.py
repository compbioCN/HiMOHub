from design import *
import gzip, math, json

nmok = "PMC7275086__AQP4"
kok = "PMC8418087__KO"


def result(key):
    with gzip.open("work/" + key + ".de.tsv.gz", "rt") as f:
        data = list(csv.DictReader(f, delimiter="\t"))
    assert len(data) == len(set(z["feature"] for z in data))
    assert all(
        d["contrast"] == key
        and 0 <= float(d["p"]) <= 1
        and 0 <= float(d["fdr"]) <= 1
        and float(d["lo"]) <= float(d["effect"]) <= float(d["hi"])
        for d in data
    )
    return data


def summary(key, d):
    if key.startswith("PMC7275086"):
        row = read("work/" + key + ".info.tsv")[0]
        row.update(disease="视神经脊髓炎谱系疾病", filename=nmo, sha256=origin(nmo)["sha256"], q="")
    elif key.startswith("PMC8418087"):
        f = "Table_2.xlsx"
        row = dict(
            contrast=key,
            project="PMC/PMC8418087",
            disease_id="08.08",
            tissue="saliva",
            role="tissue_check" if key == kok else "sensitivity",
            block_id="block_PMC8418087",
            group1="chronic erythematous candidiasis",
            group0="healthy",
            n1=12,
            n0=12,
            unit="donor",
            platform="shotgun metagenomics",
            assay="microbiome_KO",
            transform="log2 CLR; zero replacement factor " + ("0.5" if key == kok else "0.1"),
            covariates="age",
            notes="All female. Metagenomic function, not host RNA. DA22 and DA32 post-treatment excluded.",
            file_id=digest(Path("sources") / f),
            disease="口腔念珠菌病",
            filename=f,
            sha256=digest(Path("sources") / f),
        )
    else:
        flag = key.endswith("A")
        row = dict(
            contrast=key,
            project="PMC/PMC9786753",
            disease_id="08.08",
            tissue="unstimulated saliva" if flag else "stimulated saliva",
            role="proxy",
            block_id="block_PMC9786753",
            group1="Candida test positive",
            group0="study controls incl. low positives",
            n1=25,
            n0=19 if flag else 20,
            unit="donor",
            platform="CE-TOFMS",
            assay="saliva_metabolites",
            transform="Cliff's delta",
            covariates="none",
            notes="Detection proxy only. No clinical disease adjudication. Same participant pool in both collections.",
            file_id=origin(oc)["file_id"],
            disease="口腔念珠菌病",
            filename=oc,
            sha256=origin(oc)["sha256"],
        )
    if not key.startswith("PMC7275086"):
        row.update(
            n_test=len(d),
            n_mapped=0,
            n_up=sum(float(z["fdr"]) < 0.05 and float(z["effect"]) > 0 for z in d),
            n_down=sum(float(z["fdr"]) < 0.05 and float(z["effect"]) < 0 for z in d),
            n_panel=0,
        )
    assert int(row["n_test"]) == len(d)
    return {k: row.get(k, "") for k in read("../bulk/summary.tsv")[0]}


report = {}
for prefix, keys in [
    ("", [nmok, kok]),
    ("proxy_", ["PMC9786753__A", "PMC9786753__B"]),
    (
        "sensitivity_",
        [nmok + "_without_qc_flags", "PMC7275086__Ritux", "PMC7275086__Other", kok + "_p01"],
    ),
]:
    groups = []
    with gzip.open(prefix + "evidence.tsv.gz", "wt") as f:
        for i, k in enumerate(keys):
            d = result(k)
            s = summary(k, d)
            groups.append(s)
            if i == 0:
                w = csv.DictWriter(f, fieldnames=list(d[0]), delimiter="\t", lineterminator="\n")
                w.writeheader()
            w.writerows(d)
            report[k] = dict(
                n_test=len(d),
                n_sig=sum(float(x["fdr"]) < 0.05 for x in d),
                min_fdr=min(float(x["fdr"]) for x in d),
            )
    write(prefix + "summary.tsv", groups)
print(json.dumps(report, indent=2))
