from common import *

ids = {int(r) for r in Path("scripts/all.txt").read_text().split()}
proj = defaultdict(list)
for r in q(
    "select * from geo_samples where project in (select project from bulk_projects) order by sample_id"
):
    if r["project"] in remain:
        proj[r["project"]].append(r)
out = []
for p, r in remain.items():
    if not p.startswith("GEO/"):
        continue
    g = gn(p)
    ss = proj[p]
    v = bps[p]
    d = {
        k: dict(Counter(x[k] for x in ss if x[k]))
        for k in [
            "source_name",
            "tissue_raw",
            "disease_raw",
            "treatment_raw",
            "time_raw",
            "donor_id",
            "sex",
            "organism",
        ]
    }
    extra = defaultdict(Counter)
    for x in ss:
        for part in json.loads(x["characteristics_json"]):
            if ": " in part:
                k, u = part.split(": ", 1)
                extra[k][u] += 1
    out.append(
        dict(
            g=g,
            prev=r["status"],
            dx=r["disease_ids"],
            staged=int(g in ids),
            annotation=int(r["platforms"] in avail),
            filename=v["best_name"] or "",
            platform=r["platforms"],
            scale=v["best_scale_hint"] or "",
            n=len(ss),
            shared=sum(x["sample_id"] in legacy_samples for x in ss),
            t=v["title"],
            titles=";".join(x["title"] for x in ss),
            **{k: json.dumps(u) for k, u in d.items()},
            fields=json.dumps(extra),
        )
    )
write("profiles.tsv", out)
