from common import *

old_expr = list(cx.execute("select gene,rep_up,rep_down from candidate"))
traits = {
    "01.01": "RA",
    "02.01": "CD",
    "02.02": "UC",
    "06.01": "PsO",
    "08.01": "PD",
    "01.02": "SLE",
    "07.02": "LN",
}
keys = {}
for gene, pos, neg in old_expr:
    for k in ("01.01", "02.01", "02.02", "06.01", "08.01"):
        tr = traits[k]
        keys[gene, k] = (
            "up"
            if tr in (pos or "").split("|")
            else "down"
            if tr in (neg or "").split("|")
            else "no_replication_call"
        )
for gene in g2:
    keys[gene, "07.02"] = (
        "up"
        if cx.execute("select bulk from kidney where gene=?", (gene,)).fetchone()[0] > 0
        else "down"
    )
    keys[gene, "01.02"] = "separate_trait"
windows = defaultdict(list)
cl = defaultdict(list)
same = defaultdict(set)
for row in read("gwas.tsv.gz"):
    if row["source"] != "legacy":
        windows[row["gene"], row["disease_id"]].append(row)
for row in read("trait_support.tsv.gz"):
    if row["trait"] in ("CD", "UC"):
        cl[row["gene"], "02.01" if row["trait"] == "CD" else "02.02"].append(row)
for row in read("exact_variant.tsv"):
    same[row["gene"], row["disease_id"]].add(row["rs"])
items = []
for k in sorted(keys):
    w = windows[k]
    co = cl[k]
    pos = [v for v in w if float(v["p_min"]) < 5e-8]
    top = min(w, key=lambda v: float(v["p_min"]), default={})
    pp = max(co, key=lambda r: float(r["best_h4"]), default={})
    items.append(
        [
            *k,
            traits[k[1]],
            keys[k],
            len(w),
            len(pos),
            sum(
                1
                for r in pos
                if not (r["chr"] == "6" and 25000000 <= int(r["position"]) <= 34000000)
            ),
            top.get("project"),
            top.get("p_min"),
            sum(int(r["tested"]) for r in co),
            sum(int(r["pp80"]) for r in co),
            sum(int(r["n_strict"]) for r in co),
            pp.get("best_h4"),
            pp.get("best_context"),
            "|".join(sorted(same[k])),
        ]
    )
write(
    "matched_trait.tsv",
    "gene disease_id trait expression_call rescan_windows positive_windows non_MHC_positive best_project min_GWAS_p coloc_tests pp80 strict_support max_h4 best_context shared_variant",
    items,
)
print(
    "rows",
    len(items),
    "same disease window",
    sum(r[3] in ("up", "down") and r[5] > 0 for r in items),
)
