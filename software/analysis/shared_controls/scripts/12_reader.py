from atlasio import *

c = sqlite3.connect((ROOT / "HiMOHub_atlas.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
c.row_factory = sqlite3.Row
genes = [
    r[0]
    for r in c.execute(
        "select symbol from panel union select symbol from v_cross_disease where joint_significant=1 union select gene from saliva_screen where bh20<0.05 order by 1"
    )
]
data = {}
for g in genes:
    data[g] = [
        list(r)
        for r in c.execute(
            """select e.disease_name,e.modality,e.tissue,e.lineage,e.contrast,e.project,e.unit,e.n1,e.n0,e.effect,e.lo,e.hi,e.fdr,e.scale,e.role,e.feature,e.notes,r.effect,r.fdr,r.n1,r.n0,e.batch
 from evidence e left join composition r on e.category='single' and r.job=e.contrast and r.lineage=e.lineage and r.scope='broad'
 where e.gene=? order by CASE WHEN e.disease_id='08.01' THEN 0 ELSE 1 END, case e.modality when 'scRNA' then 0 when 'MS_LFQ' then 1 when 'MS_SRM' then 2 else 3 end,e.modality,e.disease_id,e.project,e.contrast,e.lineage,e.feature""",
            (g,),
        )
    ]
assert len(data["SLC2A3"]) > 20
tmpl = Path("scripts/reader.html").read_text()
dest = Path("report/HiMOHub_候选证据.html")
dest.write_text(
    tmpl.replace(
        "__DATA__",
        json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False).replace(
            "<", r"\u003c"
        ),
    )
)
print(len(data), "genes", sum(map(len, data.values())), "records")
