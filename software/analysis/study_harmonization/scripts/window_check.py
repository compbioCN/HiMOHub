"""Re-read two GWAS formats with a separate Python implementation, no static bins."""

from base import *
import math

m = {x["file_id"]: x for x in rows(T / "manifest.tsv") if x["source"] == "GWAS Catalog"}
a = list(rows("genetics/trait.tsv"))
report = []
for fmt in ["hm_chrom", "chromosome"]:
    t = min(
        (x for x in a if x["scan"] == "ok" and x["format"] == fmt and int(x["windows"]) > 5),
        key=lambda x: int(x["rows"]),
    )
    x = m[t["file_id"]]
    win = collections.defaultdict(list)
    values = {}
    for line in open("genetics/windows.txt"):
        c, l, h, g = line.strip().split()
        win[c].append((int(l), int(h), g))
    seen = 0
    with gzip.open(x["path"], "rt") as f:
        for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            seen += 1
            c = row[fmt]
            p = row["hm_pos" if fmt == "hm_chrom" else "base_pair_location"]
            if c == "X":
                c = "23"
            if not p.isnumeric() or c not in win:
                continue
            pos = int(p)
            for l, h, g in win[c]:
                if l <= pos <= h:
                    try:
                        q = float(row["p_value"])
                    except ValueError:
                        continue
                    if not 0 <= q <= 1:
                        continue
                    a0 = values.setdefault(g, [0, 0, 2, None])
                    a0[0] += 1
                    a0[1] += int(q < 5e-8)
                    if q < a0[2]:
                        a0[2:] = [q, pos]
    v = [v for v in rows("genetics/gwas.tsv.gz") if v["project"] == t["project"]]
    assert seen == int(t["rows"]) and len(v) == len(values)
    for z in v:
        n, h, q, p = values[z["gene"]]
        assert (
            n == int(z["n_variant_rows"])
            and h == int(z["rows_below_5e8"])
            and math.isclose(q, float(z["p_min"]), rel_tol=1e-13)
            and p == int(z["position"])
        )
    report.append(
        dict(project=t["project"], rows=seen, format=fmt, windows=len(values), status="PASS")
    )
print(report)
Path("logs/window_check.json").write_text(json.dumps(report, indent=2))
