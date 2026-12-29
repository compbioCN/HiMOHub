"""Build an indexed release, retaining immutable links to input files."""

import os, sys, sqlite3, hashlib, json
import pandas as pd
from pathlib import Path
from contextlib import closing

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
os.chdir(HERE)
sys.path.insert(0, str(ROOT / "HiMOHub_step8/release"))
from open_atlas import summary


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    target = HERE / "release"
    target.mkdir(exist_ok=True)
    with closing(sqlite3.connect(target / "evidence.tmp")) as sql:
        manifest = []

        def add(name, src, index, transform=lambda d: d):
            orig = (ROOT / src).resolve()
            data = transform(
                pd.read_csv(orig, sep="\t", dtype={"disease_id": str, "疾病编号": str})
            )
            data.to_sql(name, sql, if_exists="replace", index=False)
            sql.execute("create index ix_" + name + " on " + name + " (" + index + ")")
            manifest.append(
                dict(
                    name=name, records=len(data), path=str(orig.relative_to(ROOT)), sha256=sha(orig)
                )
            )

        for name, idx in [
            ("contexts", "idx"),
            ("coverage", "module,project"),
            ("effects", "module,project"),
            ("weights", "gene"),
            ("tests", "module"),
            ("qpcr", "gene"),
        ]:
            add(name, HERE / "bulk" / (name + ".tsv"), idx)

        def regs(d):
            d.columns = [
                "project",
                "assay",
                "disease_id",
                "diagnosis",
                "tasks",
                "status",
                "matches",
                "history",
                "notes",
                "source_block",
                "title",
                "url",
            ]
            return d

        add("registry", "HiMOHub_step9_design/blueprint/audit/projects.tsv", "project", regs)
        add("spatial", "HiMOHub_steps34/spatial/LN_glomerulus.tsv", "gene")
        add("protein", "HiMOHub_step9_design/ibdome_serum.tsv", "assay")
        add(
            "pairs",
            "HiMOHub_step7/therapy/models.tsv",
            "model",
            lambda d: d[
                d.role.isin(["active", "placebo"]) & d.modality.isin(["bulk_RNA", "array"])
            ].copy(),
        )
        with closing(summary()) as s:
            cl = pd.read_sql(
                "select cluster,n,cell,nucleus,lineage,name,markers,projects,blocks,top_project,top_project_fraction from analysis_clusters",
                s,
            )
            assert (len(cl), cl.lineage.nunique(), cl.cell.sum(), cl.nucleus.sum()) == (
                258,
                33,
                18770949,
                4260858,
            )
            cl.to_csv(target / "clusters.tsv", sep="\t", index=False)
        add("clusters", target / "clusters.tsv", "lineage")
        info = pd.DataFrame(manifest)
        info.to_sql("provenance", sql, index=False, if_exists="replace")
        info.to_csv(target / "provenance.tsv", sep="\t", index=False)
        ver = sha(target / "provenance.tsv")
        sql.execute("drop table if exists version")
        sql.execute("create table version(digest text)")
        sql.execute("insert into version values(?)", (ver,))
        print(info[["name", "records"]])
        print(ver)
        assert sql.execute("pragma quick_check").fetchone()[0] == "ok"
        sql.commit()
    os.replace(target / "evidence.tmp", target / "evidence.sqlite")


if __name__ == "__main__":
    main()
