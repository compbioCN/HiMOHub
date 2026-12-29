from shared import *

c, s = atlases()
sourceid = {
    r["contrast"]: r["id"]
    for r in c.execute("select * from comparison where category like 'bulk%'")
}
newid = {r["contrast"]: r["id"] for r in s.execute("select * from comparison where batch='bulk'")}
z = []
samples = []
blocks = {r["project"]: r["block_id"] for r in rd(S / "bulk/reuse_blocks.tsv")}
used = set()
for i, (kind, r) in enumerate(cons(), 1):
    key = r["contrast"]
    uid = str(i)
    r.update(
        idx=uid,
        origin=kind,
        source_id=(newid if kind == "assay_comparisons" else sourceid)[key],
        source_block=blocks.get(r["project"], r["block_id"]),
    )
    z.append(r)
    used.add(r["project"])
t = {r["contrast"]: r for r in z}
for batch, p in source.items():
    qc = (
        {(r["contrast"], r["sample_id"]): r for r in rd(p / "sample_qc.tsv")}
        if (p / "sample_qc.tsv").exists()
        else {}
    )
    for x in rd(p / ("all_design_members.tsv" if batch == "assay_comparisons" else "membership.tsv")):
        k = x["contrast"]
        i = x["sample_id"]
        if k not in t:
            continue
        v = qc.get((k, i), {})
        samples.append(
            dict(
                idx=t[k]["idx"],
                sample=i,
                col=x["col"],
                arm=x["arm"],
                pair=x.get("pair") or v.get("pair", ""),
                age=x.get("age", ""),
                sex=x.get("sex", ""),
                batch=x.get("batch") or v.get("batch", ""),
                packyears=x.get("packyears", ""),
                center="",
                flag=v.get("flag", ""),
            )
        )
print(len(z), len(samples), Counter(k for x in z for k in x if k not in z[0]))
save("atlas/plan.tsv", z)
save(tmp / "units.tsv", samples)
genes = (
    {r["gene"] for r in rd(S / "integration/candidates.tsv")}
    | {r["gene"] for r in rd(S / "integration/kidney.tsv") if float(r["q"]) < 0.05}
    | {t for r in rd("scripts/programs.tsv") for t in r["symbols"].split()}
    | {r["symbol"] for r in rd(P2 / "design/frozen_panel.tsv")}
)
save("atlas/readout.tsv", (dict(gene=g) for g in sorted(genes)))
print("maps", len(genes))
