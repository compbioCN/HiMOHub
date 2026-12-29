from dedup import *
from sdrf import sdrfs
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor, as_completed
import traceback, multiprocessing

ex = key("exclusions.tsv")
aliases = defaultdict(list)
for f, x in ex.items():
    if x["reason"] == "paired_filtered":
        aliases[x["representative"]].append(f)
sdrf = defaultdict(list)
for p, id in sdrfs.items():
    for x in read(cache / id):
        sdrf[p, x["Derived Array Data File"]].append(x)


def code(p, d):
    if not d or re.search("^(unknown|na|n/a|none|pooled|.*[,;|+].*)$", d, re.I):
        return ""
    return hashlib.sha256((p + "\t" + d).encode()).hexdigest()[:20]


def gearecords(p):
    a = list(read(cache / extra))
    ids = []
    bound = []
    for x in read(h7 / "additional_cells/member_offsets.tsv"):
        r = a[int(x["sdrf_row"])]
        bound.append(int(x["stop_exclusive"]))
        condition = r["Factor Value[disease]"]
        assert condition in ("systemic sclerosis", "healthy")
        ids.append(
            [
                code(p, r["Characteristics[isolate]"]),
                "control" if condition == "healthy" else "case",
                "",
                "PBMC",
                "cell",
            ]
        )
    return lambda j: ids[bisect_right(bound, j)]


def annotate(f):
    v = rows[f]
    p = primary(v)
    m, why = mode(f)
    tissue = ""
    donor = ""
    arm = ""
    source = ""
    g = gsm(f)
    pooled = False
    kind = "biospecimen"
    condition = ""
    if aliases[f]:
        a = aliases[f][0]
        if not g:
            g = gsm(a)
        if m == "unknown":
            m, why = mode(a)
            why = "raw counterpart " + why
    t = gs.get((p, g), {})
    spec, protocol, study = evi.get(g, ("", "", ""))
    if t and t["organism"] != "Homo sapiens":
        raise ValueError("source is not human")
    if t and t["group_label"] == "other_neoplasm":
        raise ValueError("tumour sample")
    if m == "unknown" and p in ("GEO/GSE345981", "GEO/GSE301689"):
        m = "cell"
        why = "CITE-seq"
    if p == "GEO/GSE152999":
        kind = "organoid or cultured"
    if re.search(r"organoid|iPSC[- ]derived|cell line|cultured fibroblast", spec, re.I):
        kind = "organoid or cultured"
    pooled = bool(
        re.search(
            r"pool(?:ed|ing)?[ _-]*\d*|mixed donors|multiple (?:patients|individuals|subjects|donors)|\d+ (?:patients|subjects|donors)",
            spec + " " + v["name"],
            re.I,
        )
    )
    if t:
        source = "GSM"
        tissue = t["tissue"]
        condition = t["disease_raw"]
        donor = t["donor_code"] if t["donor_field"] != "title:patient" else ""
        if t["group_label"] == "case" or p == "GEO/GSE260461" and condition == "AD":
            arm = "case"
        if t["group_label"] == "healthy_label" or condition.lower() in (
            "control",
            "healthy",
            "normal",
            "ctrl",
            "healthy control",
            "healthy donor",
            "hc",
            "non-ibd control",
            "normal control",
            "healthy controls",
        ):
            arm = "control"
        if p == "GEO/GSE212837":
            found = re.search("human(NASH|CTRL)_([0-9]+)", v["name"], re.I)
            if found:
                donor = code(p, found[1].upper() + found[2])
                source = "GSM + patient series, collapse repeat runs"
        if p == "GEO/GSE307297" and condition in ("RA-ILD patient", "Control"):
            donor = code(p, "_".join(v["name"].split("_")[1:3]))
            source = "GSM + curated RA_ILD_lung_mix subject key"
        if p == "GEO/GSE138266":
            a = re.match(r"(MS\d+)_", spec)
            if a:
                donor = code(p, a[1])
                source = "GSM + paired CSF/PBMC subject key"
        if p == "GEO/GSE196150":
            a = re.match(r"RA *(\d+)\b", spec)
            if a:
                donor = code(p, a[1])
                source = "GSM + paired RA subject key"
    if p.startswith("ArrayExpress"):
        vals = sdrf[p, v["name"]]
        entries = {
            (
                x.get("Characteristics[individual]", ""),
                x.get("Characteristics[disease]", ""),
                x.get("Characteristics[organism part]", ""),
                x.get("Characteristics[10x technology]", ""),
            )
            for x in vals
        }
        if len(entries) == 1:
            subject, condition, tissue, tech = entries.pop()
            source = "matched SDRF"
            donor = code(p, subject)
            if "carcinoma" in condition:
                raise ValueError("tumour sample")
            arm = (
                "control"
                if condition == "normal"
                else "case"
                if condition not in ("", "bone fracture")
                else ""
            )
            if tech:
                m = {"snRNAseq": "nucleus", "scRNAseq": "cell"}[tech]
                why = "SDRF 10x technology"
        elif len(entries) > 1:
            pooled = True
    if pooled:
        donor = ""
        arm = ""
    if p == "DDBJ GEA/E-GEAD-872":
        tissue = "PBMC"
        source = "SDRF per zip member"
    if p == "GEO/GSE136831":
        tissue = "lung"
        source = "cohort, no sample labels"
        pooled = True
    if p == "HCA/8d566d35-d8d3-4975-a351-be5e25e9b2ea":
        pooled = True
        tissue = "nasal mucosa"
    if p == "HCA/7f351a4c-d24c-4fcd-9040-f79071b097d0":
        tissue = "skin"
    if p == "HCA/daf9d982-7ce6-43f6-ab51-272577290606":
        tissue = "lung"
    if not tissue and len({a["tissue"] for a in J[p]}) == 1 and not t:
        tissue = J[p][0]["tissue"]
    if m not in ("cell", "nucleus", "unknown"):
        raise ValueError("assay ambiguous")
    if raw(f) and not Path("ambient/" + f + ".npz").exists():
        raise ValueError("no valid ambient profile")
    if m == "nucleus" and not why:
        raise ValueError("suspension unresolved")
    if not m:
        m = "unknown"
    d = dict(
        mode=m,
        donor=donor,
        arm=arm,
        tissue=tissue,
        filtered="filtered" in v["name"].lower(),
        raw=raw(f),
        mode_evidence=why,
        clinical_evidence=source,
        pooling="pooled or cohort"
        if pooled
        else "unresolved"
        if not donor
        else "subject identified",
        sample_type=kind,
        source_label=condition,
        gsm=g,
    )
    if p == "DDBJ GEA/E-GEAD-872":
        d["rowmeta"] = gearecords(p)
    return d


def pub(f):
    try:
        if (out / f / "READY").exists() and not (here / "REDO").exists():
            return f, "existing", 0
        d = annotate(f)
        before = (out / f / "READY").exists()
        if before:
            (out / f / "READY").unlink()
        n = emit(f, d)
        if before:
            with open("changed.txt", "a") as h:
                print(f, file=h)
        return f, "ok", n
    except Exception as e:
        return f, "failed", traceback.format_exc()[-310:]


if __name__ == "__main__":
    with (
        ProcessPoolExecutor(4, mp_context=multiprocessing.get_context("fork")) as pool,
        open("publish.jsonl", "a") as h,
    ):
        targets = [f for f in rows if f not in ex and (out / f / "CHECKED").exists()]
        for i, t in enumerate(
            as_completed(
                pool.submit(pub, f)
                for f in sorted(targets, key=lambda f: -int(rows[f]["retained"]))
            )
        ):
            r = t.result()
            print(json.dumps(r), file=h, flush=True)
            if r[1] == "failed":
                print(r, flush=True)
            if i % 125 == 0:
                print(i, len(targets), time.asctime(), flush=True)
