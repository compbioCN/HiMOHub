"""Reconcile frozen and new programs; avoid counting rows twice."""

from common import *


def get(typ, k):
    x = list(rows(M / typ / (k + ".tsv")))
    for z in x:
        z["family"] = typ
    return x


def both(k):
    return get("frozen", k) + get("expanded", k)


a = get("frozen", "models")
b = get("expanded", "models")
for z in a + b:
    z.pop("family")
assert a == b and len(a) == 295
save("models.tsv", a)
model = {z["model"]: z for z in a}
assert len(model) == 295
p = both("projection")
r = both("spatial_effects")
m = both("skin_moran")
g = both("genetic_programs")
e = both("genetic_enrichment")
ra = both("ra_olink")
assert len(p) == len(model) * len(g) and len(set(x["program"] for x in g)) == len(g)
assert len(set((x["model"], x["program"]) for x in p)) == len(p)
adjust(r, "p", "q_all")
adjust(m, "p", "q_all")
adjust(e, "p", "q_all")
adjust(ra, "p", "q_all")
for layer, tbl in group(p, "layer").items():
    adjust(tbl, "pc3", "pc3_q_all")
    adjust(tbl, "pc3_partial", "partial_q_all")
    adjust(tbl, "nominal_overrep", "overrep_q_all")
for k, table in [
    ("genetic_enrichment", e),
    ("genetic_programs", g),
    ("spatial_effects", r),
    ("ra_olink", ra),
    ("projection", p),
    ("skin_moran", m),
    ("colocalized", both("colocalized")),
]:
    save(k + ".tsv", table)
summary = []


def sig(x, k):
    return x[k] != "" and float(x[k]) < 0.05


for z in g:
    k = z["program"]
    t = [v for v in p if v["program"] == k]
    fx = [v for v in r if v["program"] == k]
    a = dict(
        program=k,
        family=z["family"],
        spatial_models=len(fx),
        spatial_q05=sum(sig(x, "q_all") for x in fx),
        spatial_sources="|".join(sorted(set(x["project"] for x in fx if sig(x, "q_all")))),
    )
    for layer in ("protein", "methyl", "spatial"):
        u = [v for v in t if v["layer"] == layer and model[v["model"]]["eligible_class"] == "1"]
        assert u
        a.update(
            {
                layer + "_max_genes": max(int(y["n_mapped"]) for y in u),
                layer + "_adequate": sum(int(y["eligible"]) for y in u),
                layer + "_tested_partial": sum(y["pc3_partial"] != "" for y in u),
                layer + "_pc3": sum(sig(y, "pc3_q_all") for y in u),
                layer + "_partial_pc3": sum(sig(y, "partial_q_all") for y in u),
                layer + "_pc3_low_background": sum(
                    sig(y, "pc3_q_all") and model[y["model"]]["high_global_fraction"] == "0"
                    for y in u
                ),
            }
        )
    a.update(
        {
            k: z[k]
            for k in (
                "eQTL_test",
                "eQTL_sig",
                "interact_sig",
                "pQTL_pgen_sig",
                "GWAS_rescan_test",
                "GWAS_rescan_sig",
                "coloc_test",
                "coloc_80",
                "coloc_strict",
                "coloc_strict_genes",
                "distinct_strict_leads",
                "n_ambiguous_genes",
            )
        }
    )
    summary.append(a)
save("summary.tsv", summary)
counts = {}
for typ in ("frozen", "expanded", "total"):
    sel = lambda a: [x for x in a if typ == "total" or x["family"] == typ]
    fx = sel(r)
    pr = sel(p)
    ge = sel(g)
    skin = sel(m)
    counts[typ] = dict(
        programs=len(ge),
        spatial_models=len(group(fx, "model")),
        spatial_programs=len(group(fx, "program")),
        spatial_comparisons=len(fx),
        spatial_q05=sum(sig(x, "q_all") for x in fx),
        spatial_projects=len(group(fx, "project")),
        spot_programs=len(group(skin, "program")),
        skin_tests=len(skin),
        coloc_genes=len(set("|".join(x["coloc_strict_genes"] for x in ge).split("|")) - {""}),
        coloc_programs=sum(int(x["coloc_strict"]) > 0 for x in ge),
        coloc_overrep=sum(sig(x, "q_all") for x in sel(e)),
        ra_tests=len(sel(ra)),
        ra_q05=sum(sig(x, "q_all") for x in sel(ra)),
    )
    for l, tbl in group(pr, "layer").items():
        counts[typ][l] = dict(
            n_models=len(group(tbl, "model")),
            n_eligible_models=len(
                set(x["model"] for x in tbl if model[x["model"]]["eligible_class"] == "1")
            ),
            n_projections=len(tbl),
            n_adequate=sum(int(x["eligible"]) for x in tbl),
            pc3_q05=sum(sig(x, "pc3_q_all") for x in tbl),
            pc3_q05_broad=sum(
                sig(x, "pc3_q_all") and model[x["model"]]["high_global_fraction"] == "1"
                for x in tbl
            ),
            partial_eligible=sum(x["pc3_partial"] != "" for x in tbl),
            partial_pc3_q05=sum(sig(x, "partial_q_all") for x in tbl),
        )
# Check per-person scores and nominal vs pooled correction.
scores = defaultdict(list)
for typ in ["frozen", "expanded"]:
    for v in rows(M / typ / "spatial_scores.tsv.gz"):
        scores[v["model"], v["program"]].append(v)
assert len(scores) == len(r)
for z in r:
    v = scores[z["model"], z["program"]]
    q = group(v, "arm")
    assert len(v) == len({(x["source_unit"], x["arm"]) for x in v})
    for i in "01":
        assert np.isclose(np.mean([float(x["score"]) for x in q[i]]), float(z["mean" + i]))
    if z["method"] == "paired_t":
        c = {x["source_unit"]: float(x["score"]) for x in q["1"]}
        v = [c[x["source_unit"]] - float(x["score"]) for x in q["0"]]
        assert np.isclose(np.mean(v), float(z["beta"])) and sum(x > 0 for x in v) == int(
            z["positive_pairs"]
        )
counts["status"] = "PASS"
Path("audit.json").write_text(json.dumps(counts, indent=2) + "\n")
print(counts["total"])
