"""Show within-arm distributions and identification bounds without inventing participant pairs."""

from common import *
from collections import Counter, defaultdict
import numpy as np


def table(prefix):
    p = select("MTBLS524", prefix + "_MTBLS524")
    return list(csv.reader(p.open(), delimiter="\t"))


a, s, m = map(table, "asm")
spec = {row[14]: row[15] for row in s[1:]}
assay = {row[0]: row[-1] for row in a[1:]}
idx = [i for i, x in enumerate(m[0]) if x in spec]
assert len(spec) == len(assay) == len(idx) == len(a) - 1 == len(s) - 1 == 58 and set(spec) == set(
    assay
)
assert all(
    v == next(t["name"] for t in datasets if t["name"].startswith("m_MTBLS524"))
    for v in assay.values()
)
assert all(not row[i].strip() for i in idx for row in m[1:])
with open("MTBLS524.json", "w") as f:
    json.dump(
        dict(
            sample_keys_match_assay_and_maf=True,
            sample_groups=Counter(spec.values()),
            features=len(m) - 1,
            labels=len(set(x[4] for x in m[1:])),
            empty_abundance_cells=len(idx) * (len(m) - 1),
            finite=0,
            decision="annotation_only",
        ),
        f,
        indent=2,
    )
groups = defaultdict(dict)
for r in read("samples.tsv.gz"):
    groups[r["file_id"]][r["sample_key"]] = r["source_group"]
rows = []
bounds = []
profiles = []
modes = []
for r in read("assays.tsv"):
    k = r["project"].split("/")[-1]
    fid = r["file_id"]
    if k not in ("ST001121", "ST004138"):
        continue
    entry = select(k, r["file"])
    mode = next(
        (v.split("\t")[-1] for v in entry.read_text().splitlines() if v.startswith("MS:ION_MODE")),
        "",
    )
    x = np.load("input/" + fid[:16] + ".npz")
    keys = x["feature_keys"]
    X = x["values"]
    sids = x["sample_keys"]
    labels = np.array([groups[fid][u] for u in sids])
    groupdict = {u.split("Treatment:")[-1]: np.flatnonzero(labels == u) for u in set(labels)}
    for g in sorted(groupdict):
        ii = groupdict[g]
        q = X[:, ii]
        profiles.append(
            dict(
                project=r["project"],
                file_id=fid,
                source_group=g,
                mode=mode,
                n_samples=len(ii),
                n_features=len(q),
                n_measured=np.isfinite(q).any(1).sum(),
                n_nonzero=(q > 0).any(1).sum(),
                n_missing=int(np.isnan(q).sum()),
            )
        )
        for feat, u in zip(keys, q):
            z = u[np.isfinite(u)]
            stats = (
                dict(
                    q25=np.quantile(z, 0.25),
                    median=np.median(z),
                    q75=np.quantile(z, 0.75),
                    mean=z.mean(),
                )
                if len(z)
                else {}
            )
            rows.append(
                dict(
                    project=r["project"],
                    file_id=fid,
                    feature_key=feat,
                    source_group=g,
                    source_unit=r["raw_unit"],
                    mode=mode,
                    n_samples=len(ii),
                    n_finite=len(z),
                    n_zero=sum(z == 0),
                    **stats,
                )
            )
    if k == "ST004138":
        assert (X > 0).all()
        modes.append(groups[fid])
        before = X[:, groupdict["pre-4-week cholestyramine"]]
        after = X[:, groupdict["post-4-week cholestyramine"]]
        n = after.shape[1]
        assert before.shape[1] == 49 and n == 45
        for feat, v, w in zip(keys, before, after):
            row = dict(
                project=r["project"],
                file_id=fid,
                feature_key=feat,
                source_unit=r["raw_unit"],
                mode=mode,
                n_baseline=len(v),
                n_followup=n,
            )
            for scale, f in [("native", np.asarray), ("log2", np.log2)]:
                z = np.sort(f(v))
                dest = f(w).mean()
                lo = dest - z[-n:].mean()
                hi = dest - z[:n].mean()
                ref = dest - z.mean()
                assert lo <= ref + 1e-10 and ref <= hi + 1e-10
                row.update(
                    {
                        scale + "_lower": lo,
                        scale + "_upper": hi,
                        scale + "_unpaired": ref,
                        scale + "_direction": "higher"
                        if lo > 0
                        else "lower"
                        if hi < 0
                        else "undetermined",
                    }
                )
            bounds.append(row)
assert len(modes) == 2 and modes[0] == modes[1]
write("description.tsv.gz", rows)
write("bounds.tsv.gz", bounds)
write("groups.tsv", profiles)
print("ST004138 feature rows", len(bounds), Counter(r["log2_direction"] for r in bounds))
print(
    "Same sign both scales",
    sum(
        r["log2_direction"] != "undetermined" and r["log2_direction"] == r["native_direction"]
        for r in bounds
    ),
)
