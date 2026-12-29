"""Require agreement between the two ileal projects AND at least one non-intestinal tissue."""

from cc import *
from genome import registry, get_one, collapse

con = db()
rr = registry(con)
main = [r for r in rr if r["main"] and r["organ"] != "gut"]
byjob = {(r["contrast"], r["lineage"]): r for r in rr}
targets = []
for l in sorted({r["lineage"] for r in main}):
    if any((j, l) not in byjob for j in ("CD_ibdverse", "CD_ileum")):
        continue
    rs = [byjob[j, l] for j in ("CD_ibdverse", "CD_ileum")] + [r for r in main if r["lineage"] == l]
    assert len(set(r["project"] for r in rs)) == len(rs)
    data = [get_one(con, r["id"]) for r in rs]
    keep = defaultdict(list)
    for g in set(data[0]) & set(data[1]):
        ix = tuple(i for i in range(2, len(data)) if g in data[i])
        if ix:
            keep[ix].append(g)
    for ix, gs in keep.items():
        gs.sort()
        order = [0, 1, *ix]
        x = np.array([[data[j][g][:3] for g in gs] for j in order])
        signs = x[:, :, 0] > 0
        p = x[:, :, 2]
        one = np.stack(
            [np.where(signs, p / 2, 1 - p / 2), np.where(~signs, p / 2, 1 - p / 2)], axis=1
        )
        orgs = [rs[j]["organ"] for j in ix]
        other = collapse(one[2:], orgs)
        p_ileum = one[:2].max(0)
        p_other = np.minimum(1, len(other) * other.min(0))
        both = np.maximum(p_ileum, p_other)
        sgn = np.argmin(both, axis=0)
        for i, g in enumerate(gs):
            k = sgn[i]
            best = sorted(set(orgs))[np.argmin(other[:, k, i])]
            j = min(
                (v for v in ix if rs[v]["organ"] == best), key=lambda v: one[order.index(v), k, i]
            )
            targets.append(
                dict(
                    gene=g,
                    lineage=l,
                    focus=label(g),
                    direction=1 - 2 * int(k),
                    ileum1=rs[0]["id"],
                    ileum2=rs[1]["id"],
                    effect1=x[0, i, 0],
                    effect2=x[1, i, 0],
                    other_model=rs[j]["id"],
                    other_site=best,
                    other_contrast=rs[j]["contrast"],
                    effect_other=data[j][g][0],
                    n_other_sites=len(other),
                    n_other_projects=len(ix),
                    p_ileum=p_ileum[k, i],
                    p_other=p_other[k, i],
                    p=min(1.0, 2 * both[k, i]),
                )
            )
adjust(targets)
adjust(targets, "p", "holm", "holm")
targets.sort(key=lambda r: r["p"])
write("gut_plus_other.tsv.gz", targets)
write("gut_plus_focus.tsv", [r for r in targets if r["focus"]])
for subset in (targets, [r for r in targets if r["gene"] in GEN]):
    print(
        len(subset),
        len({r["gene"] for r in subset}),
        sum(v["q"] < 0.05 for v in subset),
        len(set(r["gene"] for r in subset if r["q"] < 0.05)),
        sum(r["holm"] < 0.05 for r in subset),
        Counter(r["other_site"] for r in subset if r["q"] < 0.05),
    )
