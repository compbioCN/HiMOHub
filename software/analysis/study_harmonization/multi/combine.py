from hlib import *
from collections import Counter, defaultdict

groups = ("sp", "met", "prot", "extra")


def gather(suffix):
    return [z for k in groups for z in read(local(k + suffix))]


def emit(p, r):
    head = list(r[0])
    assert all(list(x) == head and None not in x.values() for x in r)
    write(p, " ".join(head), (x.values() for x in r))


ev = gather("_evidence.tsv.gz")
de = gather("_contrasts.tsv")
un = [z for k in groups if k != "sp" for z in read(local(k + "_units.tsv"))]
fam = defaultdict(list)
assert " ".join(ev[0]) == fields
for x in ev:
    assert x["disease"] == dx[x["disease_id"]], (x["disease"], dx[x["disease_id"]])
    fam[x["contrast"]].append(x)
assert len(fam) == len(de)
su = []
for k in de:
    ct = k["contrast"]
    a = fam[ct]
    g = len(set(x["gene"] for x in a) - {""})
    assert len(a) == len(set(x["feature"] for x in a)) == int(k["n_test"])
    assert all(
        x["project"] == k["project"] and x["file_id"] == source[k["source_key"]]["file_id"]
        for x in a
    )
    z = a[0]
    su.append(
        [
            z["modality"],
            z["disease_id"],
            ct,
            z["n1"],
            z["n0"],
            len(a),
            sum(float(x["fdr"]) < 0.05 for x in a),
            g,
            z["project"],
            z["unit"],
            z["grade"],
        ]
    )
emit("evidence.tsv.gz", ev)
emit("contrasts.tsv", de)
emit("model_units.tsv.gz", un)
write(
    "summary.tsv",
    "modality disease_id contrast n1 n0 n_tests n_BH05 n_genes project unit grade",
    su,
)
print(
    len(ev),
    len(de),
    len(set(x["project"] for x in ev)),
    len(set(x["disease_id"] for x in ev)),
    sum(float(x["fdr"]) < 0.05 for x in ev),
)
print(Counter(x["modality"] for x in ev))
print(Counter(x["modality"] for x in ev if x["gene"]))
