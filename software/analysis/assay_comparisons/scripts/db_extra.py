from base import *
import re

c = sqlite3.connect("assay_comparisons.sqlite")
tbs = {
    "diseases": "report/diseases.tsv",
    "first_comparison": "report/coverage.tsv",
    "bulk_registry": "bulk/registry.tsv",
    "space_registry": "spatial/registry.tsv",
    "extended_registry": "extended/registry.tsv",
    "protein_registry": "protein/registry.tsv",
    "meth_registry": "methyl/registry.tsv",
    "metabolite_registry": "metabolite/registry.tsv",
    "source_pair": "integration/design.tsv",
    "replication": "integration/bulk.tsv.gz",
    "shared": "integration/organ_sensitivity.tsv.gz",
    "candidate": "integration/candidates.tsv",
    "rna_methyl": "integration/rna_methyl.tsv.gz",
    "kidney": "integration/kidney.tsv",
    "heldout": "integration/heldout.tsv",
    "serum": "integration/serum.tsv",
    "cell_support": "integration/cell_support.tsv",
    "lead_QC": "genetics/lead_audit.tsv",
    "metabolite_robust": "metabolite/evidence.tsv.gz",
    "secondary_ITS": "rescue/secondary_diversity.tsv",
}
num = set(
    "id n n1 n0 q fdr effect p inverse shared up down measured direction p_meth p_rna meth1 meth2 n_probes rna_direction organ_support direction_match bulk xenium dsp p_dsp p_xenium p_bulk strict_xenium strict_p robust same_variant genes tests tested source_q adjusted protein protein_q q05 features candidate p1 p2 q1 q2 effect1 effect2 n_test q_organs organs outside_gut q_outside_gut significant".split()
)
for k, v in tbs.items():
    cols = list(next(rows(v)))
    assert all(re.fullmatch("[A-Za-z0-9_]+", f) for f in cols), cols
    typ = [
        "REAL" if x in num or x.startswith("omit_") or x.endswith("_q") else "TEXT" for x in cols
    ]
    c.execute(
        'CREATE TABLE "' + k + '"(' + ",".join('"' + x + '" ' + t for x, t in zip(cols, typ)) + ")"
    )
    c.executemany(
        'INSERT INTO "' + k + '" VALUES(' + ",".join(["?"] * len(cols)) + ")",
        ([r[t] or None for t in cols] for r in rows(v)),
    )
    if "gene" in cols:
        c.execute("CREATE INDEX ix_" + k + ' ON "' + k + '"(gene)')
c.execute("CREATE TABLE resource(key TEXT PRIMARY KEY,value TEXT)")
c.executemany(
    "INSERT INTO resource VALUES(?,?)",
    [
        ("version", "20261218_assay_comparisons"),
        ("prior", "study_harmonization_20261218"),
        ("scope", "Supplement, sensitivity analyses and selected research comparisons"),
        ("complete_archive", "false"),
    ],
)
c.commit()
print("added", len(tbs))
c.close()
