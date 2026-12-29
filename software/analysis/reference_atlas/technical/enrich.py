from context import *

SD = defaultdict(set)
for p, ident in sdrfs.items():
    with open(cache / ident) as h:
        a = csv.reader(h, delimiter="\t")
        keys = next(a)
        for vals in a:
            by = dict(zip(keys, vals))
            for col, x in zip(keys, vals):
                if col == "Derived Array Data File" and x:
                    SD[p, x].add(
                        tuple(
                            by.get("Characteristics[" + q + "]", "")
                            for q in ("individual", "disease", "organism part")
                        )
                    )


def enhance(f, old):
    r = rows[f]
    p = primary(r)
    g = gsm(f)
    x = r["name"]
    t, q = v.get(g, ("", {}))
    d = old.copy()
    z = None
    arm = ""
    tissue = ""
    rule = ""
    pool = False
    diag = ""
    if p == "GEO/GSE271188":
        d["sample_type"] = "biospecimen"
    if p.startswith("ArrayExpress") and len(SD[p, x]) == 1:
        z, diag, tissue = next(iter(SD[p, x]))
        if not z:
            return d
        arm = "control" if diag == "normal" else "case" if diag and diag != "bone fracture" else ""
        rule = "SDRF all Derived Array Data File columns matched"
    elif p == "GEO/GSE233844":
        diag = q["group assignment"]
        z = t
        arm = "control" if diag == "Control" else "case"
        tissue = "PBMC"
        rule = "GSM patient and group assignment"
    elif p == "GEO/GSE194078":
        diag = q["disease"]
        z = q["patient id"]
        arm = "control" if diag == "Normal" else "case"
        tissue = q["tissue"]
        rule = "GSM patient id, paired PBMC and CSF"
    elif p == "GEO/GSE214088":
        z = q.get("individual")
        arm = "control" if "Normal" in x else "case"
        tissue = "skin"
        rule = "GSM individual and source series, matched split sort"
    elif p == "GEO/GSE244515":
        z = x.split("_")[1]
        arm = "control" if z.startswith("H") else "case"
        rule = "GSM subject status and source code in study_atlas GEO"
    elif p == "GEO/GSE159354":
        diag = q["disease"]
        z = t.split()[1]
        arm = "control" if diag == "Control" else "case"
        rule = "GSM subject and sorted fractions collapsed"
    elif p == "GEO/GSE168191":
        a = re.search("Donor [0-9]+", t)
        if a:
            z = a[0]
            rule = "GSM donor number, collapse lung replicates"
    elif p == "GEO/GSE342773":
        a = re.search(r"donor ([^()]+)\)", t)
        if a and "," not in a[1]:
            z = a[1]
            rule = "GSM donor, visceral adipose"
            tissue = "visceral adipose tissue"
    elif p == "GEO/GSE253568":
        z = t.split(", ")[-1]
        rule = "GSM subject with cohort"
        tissue = "PBMC"
        arm = "control" if "Healthy" in z else "case" if "SjD" in z else ""
    elif p == "GEO/GSE278330":
        a = re.match("Psoriasis[0-9]+", t)
        if a:
            z = a[0]
            arm = "case"
            rule = "GSM patient code across treatment and skin sites"
    elif p == "GEO/GSE329991":
        a = re.search("patient (CM[0-9]+)", t)
        if a:
            z = a[1]
            rule = "GSM patient code, ICI myocarditis"
            arm = "case"
    elif p == "GEO/GSE207633":
        a = re.search("patient with ID ([0-9]+)", t)
        if a:
            z = a[1]
            rule = "GSM patient ID"
    elif p == "GEO/GSE163314":
        a = re.search("Patient ([0-9]+)", t)
        if a:
            z = a[1]
            rule = "GSM patient ID across colon and blood"
    elif p == "GEO/GSE303481":
        a = re.search("Patient (\\d+)", t)
        if a:
            z = a[1]
            rule = "GSM patient number"
    elif p == "GEO/GSE298578":
        a = re.search("(?:donor|Donor) [0-9]+", t)
        if a:
            z = t
            rule = "GSM donor and disease code"
    elif p == "GEO/GSE260461":
        tissue = "superior parietal gyrus"
        rule = "GSM label, no unique donor ID"
    elif p == "GEO/GSE163633" and "_OM" in x:
        arm = "case"
        rule = "GSM OM donor, inflammation arm"
    elif p == "GEO/GSE302339" and "no history of COPD" in q.get("subject group", ""):
        arm = "control"
        rule = "GSM explicit comparator"
    elif p == "GEO/GSE354519" and (a := re.search(r"_(RA|OA)(\d+)B_GEX", x)):
        z = a[1] + a[2]
        rule = "curated study_atlas synovial B suffix subject"
        arm = "case"
        tissue = "synovium"
    elif p == "GEO/GSE270667" and "Tissue" in t:
        z = t.split(",")[0]
        rule = "curated lung tissue donor"
    elif p == "GEO/GSE247264" and (a := re.search(r"_(CD\d+)_", x)):
        z = a[1]
        rule = "paired sorted CD libraries"
        arm = "case"
    elif p.startswith("HCA/2b81ecc4-") and (
        a := re.search(r"_([CE]\d+)_(EcP|EuE|EcO|Ctrl|EcPA2?)_", x)
    ):
        z = a[1]
        arm = "control" if a[2] == "Ctrl" else "case"
        rule = "HCA specimen and subject codes"
        tissue = {
            "EcP": "peritoneum",
            "EuE": "endometrium",
            "EcO": "ovary",
            "Ctrl": "endometrium",
            "EcPA": "adjacent peritoneum",
            "EcPA2": "adjacent peritoneum",
        }[a[2]]
    elif p in ("GEO/GSE277791", "GEO/GSE226427", "GEO/GSE248695"):
        pool = True
        rule = "GSM pooled or multiplexed"
    if z and d.get("pooling") != "pooled or cohort":
        d["donor"] = code(p, z)
        d["pooling"] = "subject identified"
    if arm:
        d["arm"] = arm
    if diag:
        d["source_label"] = diag
    if tissue:
        d["tissue"] = tissue
    if pool:
        d["pooling"] = "pooled or cohort"
        d["donor"] = ""
        d["arm"] = ""
    if rule:
        d["clinical_evidence"] = rule
    return d


def revise(f):
    dest = out / f
    meta = json.loads((dest / "meta.json").read_text())
    old = meta["method"]
    d = enhance(f, old)
    if old == d:
        return False
    meta.update(method=d, tissue=d["tissue"])
    if any(d[k] != old[k] for k in ("donor", "arm", "tissue")):
        with (
            gzip.open(dest / "obs.tsv.gz", "rt") as a,
            gzip.open(dest / "tmp_obs.tsv.gz", "wt", compresslevel=1) as b,
        ):
            cols = a.readline()
            assert cols.startswith("row\tdonor\tarm\tlabel\ttissue\tmode")
            b.write(cols)
            for l in a:
                x = l.rstrip("\n").split("\t")
                x[1] = d["donor"]
                x[2] = d["arm"]
                x[4] = d["tissue"]
                b.write("\t".join(x) + "\n")
        os.replace(dest / "tmp_obs.tsv.gz", dest / "obs.tsv.gz")
    (dest / "tmp_meta.json").write_text(json.dumps(meta, indent=1) + "\n")
    os.replace(dest / "tmp_meta.json", dest / "meta.json")
    with open("changed.txt", "a") as h:
        print(f, file=h)
    return True


if __name__ == "__main__":
    with ProcessPoolExecutor(5, mp_context=multiprocessing.get_context("fork")) as pool:
        print(
            sum(
                pool.map(
                    revise,
                    [f for f in rows if (out / f / "READY").exists() and not reason(f)],
                    chunksize=8,
                )
            )
        )
