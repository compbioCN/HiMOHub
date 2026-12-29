from archive_db import *
import math, datetime as dt
from collections import Counter, defaultdict

meta = []
sources = []
observe = {}


def register(
    k,
    r,
    key,
    mod,
    tis,
    desc,
    unit,
    n1,
    n0,
    nt,
    sig,
    scale,
    tier,
    role="supplement",
    block="",
    note="",
):
    project = r["project"]
    assert key and (k, key) not in observe
    if project.startswith("GSE"):
        project = "GEO/" + project
    z = dict(
        id=len(meta) + 1,
        batch=k,
        contrast=key,
        project=project,
        disease_id=r["disease_id"],
        tissue=tis,
        modality=mod,
        comparison=desc,
        unit=unit,
        n1=n1,
        n0=n0,
        scale=scale,
        tier=tier,
        role=role,
        block=block,
        tests=int(nt),
        significant=int(sig),
        notes=note,
    )
    meta.append(z)
    observe[k, key] = z


def groups(r):
    return r["group1"] + " vs " + r["group0"]


def build():
    for k, p in [("bulk", "bulk/"), ("rescue", "rescue/"), ("proxy", "rescue/proxy_")]:
        for r in rows(p + "summary.tsv"):
            m = r["assay"]
            m = "bulk_RNA" if m in ("counts", "normalized") else m
            register(
                k,
                r,
                r["contrast"],
                m,
                r["tissue"],
                groups(r),
                r["unit"],
                r["n1"],
                r["n0"],
                r["n_test"],
                int(r["n_up"]) + int(r["n_down"]),
                r["transform"],
                r["role"],
                "proxy" if k == "proxy" else "supplement",
                r["block_id"],
                r["notes"],
            )
        sources.append((k, p + "evidence.tsv.gz"))
    for k, p in [("protein", "protein/summary.tsv"), ("protein2", "protein/extra_summary.tsv")]:
        for r in rows(p):
            role = "technical" if r["unit"] in ["run", "source_column"] else "supplement"
            register(
                k,
                r,
                r["contrast"],
                r["modality"],
                r["tissue"],
                groups(r),
                r["unit"],
                r["n1"],
                r["n0"],
                r["tested"],
                r["q05"],
                r["scale"],
                r["method"] + "/" + r["adjust"],
                role,
                note=r["notes"],
            )
        sources.append((k, "protein/" + ("evidence.tsv.gz" if k == "protein" else "extra.tsv.gz")))
    for k in ["extended"]:
        for r in rows(k + "/summary.tsv"):
            register(
                k,
                r,
                r["job"],
                r["modality"],
                r["tissue"],
                r["contrast"],
                r["entity"],
                r["n_case"],
                r["n_control"],
                r["n_features"],
                r["n_fdr05"],
                r["unit"],
                r["tier"],
                note=r["note"],
            )
        sources.append((k, k + "/evidence.tsv.gz"))
    for k in ["spatial", "metabolite"]:
        aux = {x["contrast"]: x for x in rows("spatial/contrasts.tsv")}
        m = {}
        for r in rows(k + "/evidence.tsv.gz"):
            m.setdefault(r["contrast"], r)
        for r in rows(k + "/summary.tsv"):
            t = r["contrast"]
            j = m[t]
            register(
                k,
                r,
                t,
                r["modality"],
                j["tissue"],
                r["direction"] if k == "metabolite" else aux.get(t, {}).get("description", t),
                r["unit"],
                r["n1"],
                r["n0"],
                r["n_tests"],
                r["n_BH05"],
                j["scale"],
                r["grade"],
                "recheck" if k == "metabolite" else "supplement",
            )
        sources.append((k, k + "/evidence.tsv.gz"))
    p = "repair/sensitivity/analysis/ENDO_snRNAseq_uterus/"
    r = next(rows(p + "main_tests.tsv"))
    register(
        "repair",
        dict(project="ArrayExpress/E-MTAB-14039", disease_id="07.05"),
        r["job"],
        "snRNA",
        "endometrium",
        "endometriosis vs normal",
        "subject",
        r["n1"],
        r["n0"],
        r["n_test"],
        int(r["n_up"]) + int(r["n_down"]),
        "log2FC",
        "cycle_adjusted",
        "replacement",
        note="All captured nuclei. Original and updated models share participants.",
    )
    sources.append(("repair", p + "main_evidence.tsv.gz"))
    for k in ("methyl", "more_methyl"):
        if "insert" not in sys.argv and not Path(k + "/summary.tsv").exists():
            continue
        old = {r["contrast"] for r in rows(F / "methyl/summary.tsv")}
        for r in rows(k + "/summary.tsv"):
            mode = "expanded_panel" if r["contrast"] in old else "supplement"
            register(
                k,
                r,
                r["contrast"],
                "DNA_methylation",
                r["tissue"],
                r["case_label"] + " vs " + r["ref_label"],
                "pair" if r["adjust"] == "pair" else "sample",
                r["n1"],
                r["n0"],
                r["tested"],
                r["q05"],
                r["scale"],
                r["adjust"],
                mode,
                note="Autosomal 450K reference subset. Model-level BH.",
            )
    write("report/models.tsv", meta)


def staging():
    tmp = Path(os.environ["SC_CACHE"]) / "measurement.tsv"
    cnt = Counter()
    sig = Counter()
    with tmp.open("w") as o:
        o.write("id\tgene\tfeature\teffect\tse\tlo\thi\tp\tfdr\tn1\tn0\n")
        for k, f in sources:
            print(k, flush=True)
            with gzip.open(f, "rt") as q:
                h = next(q).strip().split("\t")
                j = h.index("job" if k in ["repair", "extended"] else "contrast")
                col = [
                    h.index(c)
                    for c in (
                        ("symbol" if "symbol" in h else "gene"),
                        "feature",
                        "effect",
                        "se",
                        "lo",
                        "hi",
                        "p",
                        "fdr",
                    )
                ]
                for ln in q:
                    bits = ln.rstrip("\n").split("\t")
                    assert len(bits) == len(h), (k, bits[:2])
                    r = observe[k, bits[j]]
                    u = r["id"]
                    n1, n0 = r["n1"], r["n0"]
                    if k in ("protein", "protein2"):
                        n1, n0 = bits[3:5]
                    if k == "extended":
                        n1, n0 = bits[8:10]
                    vals = [bits[i] for i in col]
                    assert (
                        0 <= float(vals[-2]) <= 1
                        and 0 <= float(vals[-1]) <= 1
                        and math.isfinite(float(vals[2]))
                    ), (k, u, vals)
                    cnt[u] += 1
                    sig[u] += float(vals[-1]) < 0.05
                    o.write("\t".join([str(u), *vals, n1, n0]) + "\n")
    bad = [
        (r["batch"], r["contrast"], cnt[r["id"]], r["tests"], sig[r["id"]], r["significant"])
        for r in meta
        if r["modality"] != "DNA_methylation"
        and (cnt[r["id"]] != r["tests"] or sig[r["id"]] != r["significant"])
    ]
    print("check", bad[:8])
    assert not bad


def insert():
    tmp = Path(os.environ["SC_CACHE"]) / "measurement.tsv"
    c = sqlite3.connect(out)
    if not c.execute("SELECT count(*) FROM sqlite_master WHERE name='comparison'").fetchone()[0]:
        c.execute(
            "create table comparison(id INTEGER PRIMARY KEY,batch TEXT,contrast TEXT,project TEXT,disease_id TEXT,tissue TEXT,modality TEXT,comparison TEXT,unit TEXT,n1 INTEGER,n0 INTEGER,scale TEXT,tier TEXT,role TEXT,block TEXT,tests INTEGER,significant INTEGER,notes TEXT,UNIQUE(batch,contrast))"
        )
        c.executemany(
            "insert into comparison values(" + ",".join("?" * 18) + ")",
            [list(r.values()) for r in meta],
        )
    c.commit()
    assert len(meta) == c.execute("select count(*)from comparison").fetchone()[0]
    if c.execute("select 1 from sqlite_master where name='measurement'").fetchone():
        assert c.execute("select count(*)from measurement").fetchone()[0] == 0
    c.close()
    batch(
        r"""CREATE TABLE IF NOT EXISTS measurement(id INT,gene TEXT,feature TEXT,effect REAL,se REAL,lo REAL,hi REAL,p REAL,fdr REAL,n1 INTEGER,n0 INTEGER);
.mode ascii
.separator "\t" "\n"
"""
        + imp(str(tmp), "measurement")
        + """
CREATE INDEX by_gene ON measurement(gene);
CREATE INDEX by_comparison ON measurement(id);
CREATE INDEX by_feature ON measurement(feature);
CREATE VIEW evidence AS SELECT m.gene,m.feature,c.*,m.effect,m.se,m.lo,m.hi,m.p,m.fdr,m.n1 AS available_n1,m.n0 AS available_n0 FROM measurement m JOIN comparison c USING(id);
CREATE VIEW methyl_evidence AS SELECT m.probe,c.*,m.effect,m.se,m.p,m.fdr FROM methyl_test m JOIN comparison c ON m.comparison=c.contrast AND c.modality='DNA_methylation';
"""
    )


if __name__ == "__main__":
    build()
    if "stage" in sys.argv:
        staging()
    if "insert" in sys.argv:
        insert()
