from source import *
from collections import Counter
import re

ens = {}
total = Counter()
for f in sorted(Path("meta").glob("*.map.tsv")):
    tmp = {}
    for d in read(f):
        a, b = [s.split(".")[0] if s.startswith("ENSG") else s for s in d.values()]
        if a.startswith("ENSG") and not b.startswith("ENSG") and b:
            tmp[a] = b
    ens.update(tmp)
    total.update(set(tmp.values()))
q = sorted(set(ens.values()))
print(len(ens), len(q), len(list(Path("meta").glob("*.map.tsv"))))
save(
    "core/genes.tsv",
    (
        dict(
            gene=a,
            common=int(
                total[a] >= 12
                and re.match("^[A-Z][A-Z0-9-]*$", a) != None
                and not re.match(
                    "^(MT-|RP[LS]|AC[0-9]|AL[0-9]|LINC|MIR|IG[HKL]|TR[ABDG][JV]|HLA-)", a
                )
            ),
        )
        for a in q
    ),
)
save("core/ensembl.tsv", (dict(id=a, gene=b) for a, b in sorted(ens.items())))
