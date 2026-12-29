"""Extract all archived CD intestinal contrasts, including no result, without selecting by direction."""

from common import *

out = []
for pack in [A, B, F, D]:
    root = pack / "bulk"
    with gzip.open(root / "evidence.tsv.gz", "rb") as f:
        names = next(f).decode().strip().split("\t")
        y = {}
        for line in f:
            if b"\tROBO2\t" not in line:
                continue
            d = dict(zip(names, line.decode().rstrip("\n").split("\t")))
            if d["symbol"] != "ROBO2":
                continue
            assert d["contrast"] not in y
            y[d["contrast"]] = d
    for r in read(root / "contrasts.tsv"):
        if r["disease_id"] != "02.01" or not re.search(
            "ile|gut|intest|colon|rect|mucosa|bowel|duoden|jejun", r["tissue"], re.I
        ):
            continue
        rec = {
            k: r[k]
            for k in [
                "contrast",
                "tissue",
                "role",
                "group1",
                "group0",
                "n1",
                "n0",
                "unit",
                "platform",
                "assay",
                "transform",
                "block_id",
                "notes",
            ]
        }
        out.append(
            dict(
                archive=pack.name,
                status="estimated" if r["contrast"] in y else "not_in_tested_table",
                **{**rec, **y.get(r["contrast"], {})},
            )
        )
save("external_screen.tsv", out)
print(len(out))
