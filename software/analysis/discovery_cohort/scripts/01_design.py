from pathlib import Path
import os, csv, sqlite3, json, re, hashlib, gzip, collections

R = Path(__file__).resolve().parents[1]
D = R / "design"
E = R / "evidence"
cache = Path(os.environ.get("HIMO_CACHE", R / "work"))
cache.mkdir(exist_ok=True, parents=True)
path = Path(
    os.getenv("HIMO_REGISTRY", R.parent / "source_registry" / "source_registry.sqlite")
).resolve()
db = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
db.row_factory = sqlite3.Row


def query(q, *args):
    return [dict(x) for x in db.execute(q, args)]


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, items):
    with (D / (name + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(items[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(items)


def ID(proj, s):
    return "s_" + hashlib.sha256((proj + "\n" + s).encode()).hexdigest()[:24]


def groups(p):
    return query("select * from geo_samples where project=? order by sample_id", p)


def attrs(x):
    return dict(v.split(": ", 1) for v in json.loads(x["characteristics_json"]) if ": " in v)


specs = []
members = []
inputs = {}
track = []


def setup(job, proj, disease, tissue, typ, mode, role, fn, rows, expected):
    p = ("GEO/" if proj.startswith("GSE") else "ArrayExpress/") + proj
    if not fn:
        fn = proj + "_series_matrix.txt.gz"
    (src,) = query(
        "select distinct file_id,review_path,actual_bytes,disposition from v_project_files where project=? and name=?",
        p,
        fn,
    )
    assert src["disposition"] == "screened"
    sp = Path(src["review_path"])
    assert sp.is_absolute() and sp.stat().st_size == src["actual_bytes"]
    inputs.setdefault(src["file_id"], dict(path=sp, name=fn))
    assert len(rows) == len({x["sample_id"] for x in rows}) == len({x["column"] for x in rows})
    if expected:
        assert collections.Counter(r["arm"] for r in rows) == expected, (
            job,
            collections.Counter(r["arm"] for r in rows),
        )
    n = len(set(r["subject"] for r in rows))
    if mode in ("cross", "airway", "oral", "skin"):
        assert n == len(rows)
    for x in rows:
        x.update(job=job, file_id=src["file_id"], project=p)
    members.extend(rows)
    specs.append(
        dict(
            job=job,
            project=p,
            disease=disease,
            tissue=tissue,
            technology=typ,
            model=mode,
            role=role,
            n_input=len(rows),
            n_units=n,
            unit="sample" if any(r["basis"] in ("sample", "specimen") for r in rows) else "subject",
            file_id=src["file_id"],
            filename=fn,
        )
    )
    print(job, len(rows), n, flush=True)


def row(r, arm, code=None, basis=None, column=None):
    s = r["sample_id"]
    did = code or r["donor_id"]
    sub = ID(r["project"], did or s)
    return dict(
        job="",
        project="",
        file_id="",
        sample_id=s,
        subject=sub,
        basis=basis or ("donor" if did else "sample"),
        column=column or s,
        col_1based="",
        arm=arm,
        time="",
        treatment="",
        response="",
        sex=r["sex"] or "",
        age=r["age_raw"] or "",
        batch="",
        pasi="",
        mayo="",
        das28="",
        same_joint="",
    )


for job, k, dx, t, typ, mode, role, counts in [
    ("UC_colon", "GSE206285", "02.02", "colon", "GPL13158", "cross", "discovery", (550, 18)),
    (
        "RA_synovium",
        "GSE77298",
        "01.01",
        "synovium",
        "GPL570_linear",
        "cross",
        "discovery",
        (16, 7),
    ),
    ("PSO_lesion", "GSE268958", "06.01", "lesional_skin", "ENSEMBL", "skin", "discovery", (35, 19)),
    ("UC_baseline", "GSE92415", "02.02", "colon", "GPL13158", "cross", "context", (87, 21)),
    ("CD_rectum", "GSE207022", "02.01", "rectum", "GPL13158", "cross", "context", (125, 23)),
    ("HS_blood", "GSE79149", "06.06", "whole_blood", "GPL13158", "cross", "context", (16, 10)),
    ("PSO_blood", "GSE55201", "06.01", "whole_blood", "GPL570", "cross", "context", (44, 30)),
    (
        "ASTH_central",
        "GSE64913",
        "03.01",
        "central_airway",
        "GPL570",
        "airway",
        "context",
        (13, 23),
    ),
    (
        "ASTH_peripheral",
        "GSE64913",
        "03.01",
        "peripheral_airway",
        "GPL570",
        "airway",
        "context",
        (15, 19),
    ),
]:
    rows = []
    fn = ""
    for v in groups("GEO/" + k):
        a = attrs(v)
        col = None
        if v["group_label"] not in ("case", "healthy_label"):
            continue
        case = v["group_label"] == "case"
        if case:
            assert v["disease_id"] == dx
        if typ.startswith("GPL"):
            assert v["platform"] == typ.split("_")[0]
        if k == "GSE92415" and case and v["time_raw"] != "Week 0":
            continue
        if k == "GSE268958":
            if case and (a["tissue"] != "Lesional skin" or a["timepoint"] != "BL"):
                continue
            if not case:
                assert a["timepoint"] == "Control"
            col = v["title"].split(",")[0]
            fn = k + "_raw_counts.tsv.gz"
        if k == "GSE55201" and case and a["sample group"] != "Psoriasis Baseline":
            continue
        if k == "GSE64913" and a["cell type"].lower().split()[0] != t.split("_")[0]:
            continue
        x = row(v, "case" if case else "control", column=col)
        if k == "GSE92415" and case:
            x["treatment"] = v["treatment"]
            x["time"] = "0"
        rows.append(x)
    setup(job, k, dx, t, typ, mode, role, fn, rows, dict(zip(["case", "control"], counts)))
allvis = query("select * from paired_visits order by project,subject_key,time")
joint = {x["subject_key"]: x["same_joint"] for x in read(E / "ra_site_checks.tsv")}
repl = read(E / "replication_visits.tsv")
for job, fn, dx, typ, mode, role, n in [
    (
        "RA_tx",
        "GSE198520_Raw_gene_count_matrix.txt.gz",
        "01.01",
        "SYMBOL",
        "ra",
        "longitudinal",
        92,
    ),
    ("UC_tx", "GSE92415_series_matrix.txt.gz", "02.02", "GPL13158", "uc", "longitudinal", 130),
    ("PSO_tx_skin", "Skin_raw_counts_d.txt", "06.01", "ESTIMATE", "ps", "longitudinal", 180),
    ("PSO_tx_blood", "Blood_raw_counts_d.txt", "06.01", "ESTIMATE", "ps", "longitudinal", 180),
    ("PSO_tx_repeat", "Skin_raw_counts_r.txt", "06.01", "ESTIMATE", "ps", "replication", 153),
]:
    rows = []
    for v in allvis + repl:
        if v["matrix_file"] != fn:
            continue
        proj = v["project"]
        t = v["tissue"]
        x = dict(
            job="",
            project=proj,
            file_id=v["file_id"],
            sample_id=v["sample_id"],
            subject=v["subject_key"],
            basis="paired",
            column=v["matrix_column"],
            col_1based=v["data_col_1based"],
            arm=v["treatment"],
            sex="",
            age="",
            batch="",
            same_joint=joint.get(v["subject_key"], ""),
        )
        x.update(
            {
                k: v[k] if v[k] is not None else ""
                for k in ["time", "treatment", "response", "pasi", "mayo", "das28"]
            }
        )
        rows.append(x)
    assert len(rows) == n
    setup(job, proj.split("/")[1], dx, t, typ, mode, role, fn, rows, None)
for job, k, typ, mode, fn, expected in [
    (
        "PD_RNA",
        "GSE173078",
        "SYMBOL",
        "oral",
        "GSE173078_rnaseq_raw_counts.txt.gz",
        {"case": 12, "control": 12, "gingivitis": 12},
    ),
    (
        "PD_RNA_2",
        "GSE223924",
        "SYMBOL",
        "cross",
        "GSE223924_raw_count.csv.gz",
        {"case": 10, "control": 10},
    ),
    ("PD_sites", "GSE16134", "GPL570", "site", "", None),
    ("PD_replace", "GSE10334", "GPL570", "site", "", None),
]:
    rows = []
    for v in groups("GEO/" + k):
        if mode == "site":
            assert v["group_label"] in ("reference_site", "affected_site") and v["donor_id"]
            x = row(v, "case" if v["group_label"] == "affected_site" else "control")
        elif mode == "oral":
            a = attrs(v)
            c = v["title_code_candidate"]
            assert c and c.startswith("AC")
            x = row(
                v,
                {"Healthy": "control", "Periodontitis": "case", "Gingivitis": "gingivitis"}[
                    a["phenotype"]
                ],
                code=c,
                basis="specimen",
                column=c,
            )
            x.update(batch=a["batch"], age=a["age"], sex=a["Sex"])
        else:
            c = re.search(r"\[([A-Z]+[0-9]+)\]", v["title"])[1]
            if c.startswith("PI"):
                continue
            assert c.startswith(("PT", "H"))
            x = row(
                v, "case" if c.startswith("PT") else "control", code=c, basis="specimen", column=c
            )
        rows.append(x)
    if mode == "site":
        keys = {r["subject"] for r in rows if r["arm"] == "case"} & {
            r["subject"] for r in rows if r["arm"] == "control"
        }
        assert len(keys) == (69 if k == "GSE16134" else 64)
        rows = [x for x in rows if x["subject"] in keys]
    setup(
        job,
        k,
        "08.01",
        "gingiva",
        typ,
        mode,
        "sensitivity" if job == "PD_replace" else "held_out",
        fn,
        rows,
        expected,
    )
assert len({r["job"] for r in specs}) == len(specs)
assert all(x["pasi"] != "" for x in members if x["job"].startswith("PSO_tx_"))
assert (
    sum(float(x["pasi"]) == 0 for x in members if x["job"] in ("PSO_tx_skin", "PSO_tx_blood")) == 12
)
write("analyses", specs)
for fid, o in inputs.items():
    sp = o["path"]
    fn = o["name"]
    series = "series_matrix" in fn
    hrows = [r for r in members if r["file_id"] == fid]
    with (gzip.open if sp.name.endswith(".gz") else open)(
        sp, "rt", encoding="utf-8-sig", newline=""
    ) as f:
        if series:
            for line in f:
                if line.startswith("!series_matrix_table_begin"):
                    break
            else:
                raise RuntimeError("matrix header missing")
        delim = "," if "csv" in fn else " " if fn.startswith("GSE268958") else "\t"
        it = csv.reader(f, delimiter=delim, skipinitialspace=(delim == " "))
        h = next(it)
        if fn.startswith(("GSE268958", "GSE173078", "Skin_", "Blood_")):
            h.insert(0, "")
        assert len(set(h[1:])) == len(h) - 1 and all(h[1:])
        index = {z: i for i, z in enumerate(h[1:], 1)}
        for r in hrows:
            pos = index[r["column"]] + 1
            if r["col_1based"]:
                assert int(r["col_1based"]) == pos
            r["col_1based"] = pos
        cols = sorted(set(r["col_1based"] - 1 for r in hrows))
        n = 0
        with (cache / (fid + ".tsv")).open("w") as out:
            out.write("feature\t" + "\t".join(h[i] for i in cols) + "\n")
            for line in it:
                if not line:
                    continue
                if line[0] == "!series_matrix_table_end":
                    break
                assert len(line) == len(h) and line[0].strip(), (fn, n, len(line), len(h))
                out.write(line[0].strip() + "\t" + "\t".join(line[i] for i in cols) + "\n")
                n += 1
            assert n > 0
    with sp.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    track.append(
        dict(
            file_id=fid,
            filename=fn,
            n_features=n,
            source_columns=len(h) - 1,
            selected_columns=len(cols),
            sha256=sha,
        )
    )
    print("read", fn, n, len(cols), flush=True)
write("sources", track)
write("samples", members)
(ref,) = query("select review_path from v_assets where modality='基因注释'")
with gzip.open(ref["review_path"], "rt") as ip:
    ann = [
        {k: r[k] for k in ("GeneID", "Symbol", "EnsemblGeneID")}
        for r in csv.DictReader(ip, delimiter="\t")
        if r["Status"] == "active" and r["Symbol"]
    ]
write("gene_reference", ann)
print("ready", len(specs), len(track), len(members))
