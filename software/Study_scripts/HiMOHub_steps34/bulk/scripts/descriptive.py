"""Two groups with repeated observations that lack independent controls or pairing keys."""

from common import *

pan = {x["symbol"]: int(x["direction"]) for x in read(p2 / "design/frozen_panel.tsv")}
genes = read(p2 / "design/gene_reference.tsv")
cnt = Counter(x["Symbol"] for x in genes)
gene = {x["GeneID"]: x["Symbol"] for x in genes if cnt[x["Symbol"]] == 1}
out = []
info = []
for g in [271586, 57253]:
    s = {x["sample_id"]: x for x in samples(g)}
    with gzip.open(work / f"{g}.gz", "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        h = next(reader)[1:]
        assert len(h) == len(s) and set(h) == set(s)
        total = np.zeros(len(h))
        values = {}
        for v in reader:
            y = np.asarray(v[1:], float)
            assert np.isfinite(y).all() and y.min() >= 0
            total += y
            sy = gene.get(v[0]) if g == 57253 else v[0]
            if sy in pan:
                assert sy not in values
                values[sy] = y
        for k, sid in enumerate(h):
            x = s[sid]
            if g == 271586:
                group = "NMOSD"
                unit = "FPKM"
                time = x["title"].split("_")[0]
                person = "unresolved"
            else:
                if "NLRC4" not in x["disease_raw"] and x["disease_raw"] != "Healthy":
                    continue
                group = "NLRC4-MAS" if "NLRC4" in x["disease_raw"] else "healthy"
                unit = "CPM"
                time = next(
                    (
                        v.split(": ")[-1]
                        for v in json.loads(x["characteristics_json"])
                        if v.startswith("timepoint: ")
                    ),
                    "",
                )
                person = "single_case" if group == "NLRC4-MAS" else "control_id_not_reported"
            info.append(
                dict(
                    project="GEO/GSE" + str(g),
                    sample_id=sid,
                    title=x["title"],
                    group=group,
                    order_label=time,
                    person=person,
                    genes=len(values),
                )
            )
            for sy, y in sorted(values.items()):
                out.append(
                    dict(
                        project="GEO/GSE" + str(g),
                        sample_id=sid,
                        group=group,
                        symbol=sy,
                        unit=unit,
                        value=y[k] if g == 271586 else y[k] * 1e6 / total[k],
                    )
                )
write("descriptive_samples.tsv", info)
write("descriptive_panel.tsv", out)
print("descriptive", len(out), Counter(r["group"] for r in info))
