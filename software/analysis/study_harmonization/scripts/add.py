from base import *
from collections import Counter
import shutil, math


def sql(x):
    return con.execute(x)


def table(t, p, floatcols="", intcols="", append=False):
    it = rows(p)
    first = next(it, None)
    if not first:
        return
    keys = list(first)

    def kind(k):
        return "REAL" if k in floatcols.split() else "INTEGER" if k in intcols.split() else "TEXT"

    def quote(k):
        return '"' + k.replace('"', '""') + '"'

    if not append:
        sql("CREATE TABLE " + t + "(" + ",".join(quote(k) + " " + kind(k) for k in keys) + ")")
    elif set(keys) != {x[1] for x in sql("pragma table_info(" + t + ")")}:
        raise ValueError((t, keys))
    statement = (
        "INSERT INTO "
        + t
        + " ("
        + ",".join(map(quote, keys))
        + ") VALUES ("
        + ",".join("?" * len(keys))
        + ")"
    )

    def values(it):
        for row in it:
            assert None not in row, row
            yield [None if row[k] == "" else row[k] for k in keys]

    con.executemany(statement, values([first]))
    con.executemany(statement, values(it))


def add(
    cat,
    contrast,
    project,
    dx,
    tissue,
    mode,
    unit,
    n,
    m,
    scale,
    role,
    fid,
    notes,
    lineage=None,
    k1=None,
    k0=None,
):
    key = cat, contrast, lineage
    if key not in idx:
        cur = con.execute(
            "INSERT INTO comparison VALUES(NULL," + ",".join("?" * 16) + ")",
            (
                cat,
                contrast,
                project,
                dx,
                tissue,
                mode,
                unit,
                n,
                m,
                scale,
                role,
                fid,
                notes,
                lineage,
                k1,
                k0,
            ),
        )
        idx[key] = cur.lastrowid
        con.execute("INSERT INTO batch_key VALUES (?,?)", (cur.lastrowid, "study_harmonization"))
    return idx[key]


def put(g):
    con.executemany("INSERT INTO measurement VALUES (?,?,?,?,?,?,?,?,?)", g)


def load(p):
    with gzip.open(p, "rt") as f:
        it = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(it)
        yield from it


def single(path):
    fine = path == "fine"
    base = Path(path)
    f = base / "analysis"
    if not fine:
        for t, file in [
            ("sc_summary", "summary"),
            ("sc_tests", "tests"),
            ("composition", "composition"),
            ("state", "state"),
        ]:
            table(t, f / (file + ".tsv"), append=True)
        data = {r["job"]: r for r in rows(f / "summary.tsv")}
        tests = rows(f / "tests.tsv")
    else:
        data = {r["job"]: r for r in rows(base / "design.tsv")}
        tests = rows(base / "tests.tsv")
        table("subtypes", "fine/subtypes.tsv", "", "n_cells")
        table("fine_tests", "fine/tests.tsv", "", "n1 n0 n_test cells1 cells0 n_up n_down")
        table(
            "fine_composition",
            "fine/composition.tsv",
            "mean1 mean0 effect se lo hi p fdr global_bh",
            "n1 n0",
        )
    k = {}
    expected = 0
    for t in tests:
        if t["status"] != "ok":
            continue
        j = t["job"]
        r = data[j]
        l = t["lineage"]
        adj = t["adjust"]
        mode = "snRNA" if r["suspension"] == "nucleus" else "scRNA"
        role = (
            "subtype_reanalysis"
            if fine
            else "mixed_only"
            if l in ("All_captured", "Myeloid_mixed", "Immune_aggregate")
            else "paired"
            if adj == "paired"
            else "exploratory"
        )
        notes = " / ".join([r["case_label"], r["selection"], adj])
        if fine:
            notes += " / same specimens as broad cell class. Author subtype label"
        if role == "mixed_only":
            notes += " / heterogeneous population"
        k[j, l] = add(
            "fine" if fine else "single",
            j,
            r["source"],
            r["disease_id"],
            r["tissue"],
            mode,
            "donor_pair" if adj == "paired" else "donor",
            t["n1"],
            t["n0"],
            "log2_pseudobulk_effect",
            role,
            r["file_id"],
            notes,
            l,
            t["cells1"],
            t["cells0"],
        )
        expected += int(t["n_test"])
    n = con.total_changes
    for j in data:
        p = f / j / "main_evidence.tsv.gz"
        if p.is_file():
            put((k[a, l], feature, g or None, *x[:6]) for a, l, feature, g, *x in load(p))
    assert con.total_changes - n == expected, (path, con.total_changes - n, expected)
    print(path, expected, flush=True)


def multi(name):
    root = Path(name)

    def dat():
        for (
            g,
            f,
            m,
            pr,
            dx,
            d,
            ti,
            label,
            u,
            n1,
            n0,
            ef,
            se,
            lo,
            hi,
            p,
            q,
            scale,
            grade,
            fid,
        ) in load(root / "evidence.tsv.gz"):
            k = add("multi", label, pr, dx, ti, m, u, n1, n0, scale, grade, fid, d + " / " + label)
            yield k, f, g or None, ef, se or None, lo, hi, p, q

    put(dat())
    if name in ("multi", "multi/synovium"):
        sql(
            """CREATE TEMP TABLE IF NOT EXISTS multi_final AS SELECT * FROM multi_summary WHERE 0"""
        )
        sql("delete from multi_final")
        con.executemany(
            "insert into multi_final values(?,?,?,?,?,?,?,?)",
            (
                [
                    r[k]
                    for k in (
                        "modality",
                        "disease_id",
                        "contrast",
                        "n1",
                        "n0",
                        "n_tests",
                        "n_BH05",
                        "n_genes",
                    )
                ]
                for r in rows(root / "summary.tsv")
            ),
        )
        sql("insert into multi_summary select * from multi_final")


def methyl():
    table("methyl_screen", "methyl/summary.tsv", "", "n1 n0 tested q05 genes")
    table("cpg_pair", "methyl/gingiva.tsv", "GSE173081_signal GSE267170_beta p bh")
    k = {}
    for r in rows("methyl/summary.tsv"):
        if r["project"] == "GSE173081":
            continue
        z = r["contrast"]
        k[z] = add(
            "methyl",
            z,
            "GEO/" + r["project"],
            r["disease_id"],
            r["tissue"],
            "DNA_methylation",
            "sample",
            r["n1"],
            r["n0"],
            r["scale"],
            "targeted_panel",
            r["file_id"],
            r["case_label"]
            + " vs "
            + r["ref_label"]
            + " / "
            + r["adjust"]
            + " / candidate CpGs only",
        )
    put((k[z], f, g, *a[:6]) for z, f, g, reg, *a in load("methyl/evidence.tsv.gz") if z in k)


def bulk():
    table(
        "bulk_final",
        "bulk/contrasts.tsv",
        "score se lo hi p q min_median_r max_r",
        "n1 n0 n_test n_up n_down n_mapped n_panel",
    )
    sql("ALTER TABLE bulk_registry RENAME TO earlier_registry")
    table("bulk_registry", "bulk/registry.tsv", "", "n_contrasts n_leads n_files")
    old = sql("select sql from sqlite_master where name='bulk_scores'").fetchone()[0]
    sql("DROP VIEW bulk_scores")
    sql(
        old
        + " UNION ALL SELECT contrast,project,disease_id,tissue,role,unit,n1,n0,score,se,lo,hi,p,q,n_panel,file_id,'study_harmonization' FROM bulk_final"
    )
    k = {}
    expected = 0
    for r in rows("bulk/contrasts.tsv"):
        z = r["contrast"]
        k[z] = add(
            "bulk_final",
            z,
            r["project"],
            r["disease_id"],
            r["tissue"],
            "array" if r["assay"] == "array" else "bulk_RNA",
            r["unit"],
            r["n1"],
            r["n0"],
            (
                "source_units"
                if r["transform"] == "source_units"
                else "source_log"
                if r["transform"] == "source_log"
                else "log2_effect"
            ),
            r["role"],
            r["file_id"],
            " / ".join(
                [r["group1"] + " vs " + r["group0"], r["covariates"], r["notes"], r["block_id"]]
            ),
        )
        expected += int(r["n_test"])
    n = con.total_changes
    put((k[a], f, g or None, *x[:6]) for a, f, g, *x in load("bulk/evidence.tsv.gz"))
    assert expected == con.total_changes - n


def boot():
    single("geo")
    single("fine")
    multi("multi")
    multi("multi/synovium")
    methyl()
    table(
        "ibd_check",
        "ibd/consistent.tsv",
        "discovery replication p bh",
        "discovery_n1 discovery_n0 replication_n1 replication_n0",
    )
    table("sensitivity", "ibd/sensitivity.tsv", "effect lo hi p bh_within_sensitivity", "n1 n0")
    table(
        "spatial_niche",
        "multi/location.tsv.gz",
        "near_center near_ref delta",
        "k n_fov n_center n_ref",
    )
    table("protein_flow", "multi/protein_flow.tsv.gz", "partial_r p fdr", "n df")
    table("coloc", "genetics/coloc.tsv.gz", "h3 h4 qtl_p gwas_p", "nsnps candidate")
    table("pqtl", "genetics/pqtl.tsv.gz", "p reported_fdr", "direction")
    table("eqtl_clumps", "genetics/eqtl_index.tsv.gz")
    for name in ("coloc", "pqtl", "eqtl_clumps"):
        sql(f"create index {name}_idx on {name}(gene collate nocase)")


def connect(file):
    global idx, con
    idx = {}
    con = sqlite3.connect(file)
    con.executescript(
        "PRAGMA foreign_keys=ON; PRAGMA cache_size=-320000; PRAGMA temp_store=MEMORY;PRAGMA user_version=5;"
    )


def init(fn):
    shutil.copyfile(B / "HiMOHub_atlas.sqlite", fn)
    connect(fn)
    with con:
        sql("DROP INDEX gene_idx")
        sql("DROP INDEX study_idx")
        boot()
    con.close()


if __name__ == "__main__":
    init(Path(os.environ["SC_CACHE"]) / "boot.sqlite")
