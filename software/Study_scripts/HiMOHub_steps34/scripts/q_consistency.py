from base import *
import tarfile, math, itertools

g = Path("genetics")
sel = list(rows(g / "source_index.tsv"))
assert len(sel) == 795 and all(x["status"] == "CRC_pass" for x in sel)
index = {(r["archive"], r["number"]): r for r in rows(g / "lead_index.tsv")}
labels = {(r["archive"], r["number"]): r for r in sel}


def name(r):
    return r["archive"], r["term"], r["context"]


def key(x):
    return x["archive"], x["number"]


pull = {name(r) for r in index.values()}
pending = collections.defaultdict(dict)
for pair, it in itertools.groupby(rows(g / "qtl.tsv.gz"), key):
    ref = labels[pair]
    if ref["kind"] == "independent" or name(ref) not in pull:
        continue
    t = pending[name(ref)]
    for x in it:
        assert x["ensembl"] not in t
        t[x["ensembl"]] = (x["variant"], float(x["nominal"]), float(x["effect"]))
matches = []
for pair, it in itertools.groupby(rows(g / "lead.tsv.gz"), key):
    ref = index[pair]
    t = pending[name(ref)]
    n = found = agree = p_ag = ef_ag = 0
    for x in it:
        n += 1
        if x["ensembl"] not in t:
            continue
        found += 1
        v, p, e = t[x["ensembl"]]
        agree += v == x["variant"]
        p_ag += math.isclose(p, float(x["p"]), rel_tol=0.0001, abs_tol=1e-300)
        ef_ag += v == x["variant"] and math.isclose(
            e, float(x["effect"]), rel_tol=0.0001, abs_tol=1e-12
        )
    matches.append(
        dict(
            archive=pair[0],
            number=pair[1],
            term=ref["term"],
            tested=n,
            matched=found,
            same_variant=agree,
            same_p=p_ag,
            same_variant_effect=ef_ag,
        )
    )
write(g / "lead_audit.tsv", matches)
print("member crosscheck", {k: sum(r[k] for r in matches) for k in list(matches[0])[3:]})
print("index", len(sel), len(matches))
