from audit import *
from collections import Counter

g = get_geo()
groups = json.load(open("groups.json"))
out = []
for ss, dt in groups.items():
    i = int(ss)
    proj = info(i)["project"]
    a = p / "HiMOHub_step30/sc30"
    d = np.load(a / f"qc/{i}.npz")["donor"]
    e = np.load(a / f"clinical_final/{i}.npz")["sample"]
    if d.max() == 0:
        continue
    for ct, f in dt.items():
        v = np.load(ss + ".npz")[ct]
        linked = [set(d[v == j]) - {0} for j in range(1, len(f["labels"]))]
        c = Counter(x for y in linked for x in y)
        dob = len(set(d) - {0})
        miss = int(((v > 0) & (d == 0)).sum())
        conflict = sum(k > 1 for k in c.values())
        rows = []
        dk = defaultdict(set)
        kd = defaultdict(set)
        pooling = set()
        matches = Counter()
        diffs = []
        for u in allunits[i]:
            gs = link(u, g)
            if not gs:
                continue
            j = int(u["local"])
            r = slice(j, j + int(u["keep"]))
            if not v[j]:
                continue
            usr = " ".join([gs["donor_field"], gs["donor_id"]]).strip()
            if usr and d[j] > 0:
                dk[usr].add(int(d[j]))
                kd[int(d[j])].add(usr)
            if len(np.unique(d[r])) > 1:
                diffs.append(gs["sample_id"])
            matches[gs["donor_field"]] += 1
            pooling.add(meta(u).get("method", {}).get("pooling", ""))
            rows.append(
                (gs["sample_id"], gs["title"], gs["donor_field"], gs["donor_id"], d[j], e[j], v[j])
            )
        out.append(
            dict(
                id=i,
                project=proj,
                field=ct,
                donors=dob,
                n_donor_per_group=" | ".join(
                    f"{k}={len(v)}" for k, v in zip(f["labels"][1:], linked)
                ),
                across_levels=conflict,
                profiles_not_linked=miss,
                geo_groups=str(dict(matches)),
                gsm_to_donor=len(dk),
                donor_to_gsm_tag=len(kd),
                inconsistent_links=sum(len(v) > 1 for v in dk.values())
                + sum(len(v) > 1 for v in kd.values()),
                pooling=",".join(pooling),
            )
        )
save("donor_checks.tsv", out)
