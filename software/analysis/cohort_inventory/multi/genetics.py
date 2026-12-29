from common import *

gen = S / "genetic"
genes = {z["gene"]: z for z in rows(gen / "gene.tsv") if z["gene"]}
fields = [
    "base_test",
    "base_q05",
    "base_q_min",
    "interaction_test",
    "interaction_q05",
    "interaction_q_min",
    "coloc_test",
    "h4_max",
    "pp80",
    "strict_support",
    "protein_rows",
    "pgen_q05",
    "ibd_cis_index",
    "windows_all",
    "rescan_windows",
    "rescan_p5e8",
    "min_p_rescan",
    "diseases_rescan",
]
write(
    "genetic_genes",
    [
        dict(gene=g, available=int(g in genes), **{k: genes.get(g, {}).get(k, "") for k in fields})
        for g in sorted(G)
    ],
)
pp = [r for r in rows(gen / "coloc80.tsv.gz") if r["gene"]]
alts = defaultdict(set)
for r in pp:
    alts[r["trait"], r["gwas_lead"]].add(r["gene"])
detail = []
for r in pp:
    if r["gene"] in G:
        extra = sorted(alts[r["trait"], r["gwas_lead"]] - {r["gene"]})
        detail.append(
            dict(
                **{
                    k: r[k]
                    for k in [
                        "gene",
                        "ensembl",
                        "model",
                        "trait",
                        "disease_id",
                        "context",
                        "term",
                        "tissue_code",
                        "cell_class",
                        "cell_label",
                        "h3",
                        "h4",
                        "gwas_p",
                        "gwas_lead",
                        "qtl_lead",
                        "eqtl_adjusted",
                        "strict_support",
                    ]
                },
                other_pp80_same_lead="|".join(extra),
            )
        )
write("colocalized", detail)


def hits(ss0):
    return {s["gene"] for s in ss0}


genetic = []
for k, gs in programs.items():
    d = [r for r in detail if r["gene"] in gs and r["strict_support"] == "1"]
    lead = {z["gwas_lead"] for z in d}
    q = dict(program=k, n_genes=len(gs))
    for label, field in [
        ("eQTL_test", "base_test"),
        ("eQTL_sig", "base_q05"),
        ("interact_test", "interaction_test"),
        ("interact_sig", "interaction_q05"),
        ("pQTL_list", "protein_rows"),
        ("pQTL_pgen_sig", "pgen_q05"),
        ("IBD_cis_pQTL_index", "ibd_cis_index"),
        ("GWAS_rescan_test", "rescan_windows"),
        ("GWAS_rescan_sig", "rescan_p5e8"),
        ("coloc_test", "coloc_test"),
        ("coloc_80", "pp80"),
        ("coloc_strict", "strict_support"),
    ]:
        v = [g for g in gs if g in genes and float(genes[g][field] or 0) > 0]
        q[label] = len(v)
        if label in [
            "coloc_strict",
            "coloc_80",
            "interact_sig",
            "pQTL_pgen_sig",
            "GWAS_rescan_sig",
            "IBD_cis_pQTL_index",
        ]:
            q[label + "_genes"] = "|".join(v)
    assert hits(d) == set(q["coloc_strict_genes"].split("|")) - {""}, k
    q["distinct_strict_leads"] = len(lead)
    q["n_ambiguous_genes"] = len(hits([r for r in d if r["other_pp80_same_lead"]]))
    genetic.append(q)
write("genetic_programs", genetic)
# Condition on coverage (# tested contexts within trait). Exploratory gene set comparison.
tr = defaultdict(lambda: defaultdict(Counter))
for z in rows(gen / "trait_support.tsv.gz"):
    if not z["gene"]:
        continue
    d = tr[z["trait"]][z["gene"]]
    for col in ["tested", "pp80", "n_strict"]:
        d[col] += int(z[col])
out = []
for dx, pool in tr.items():
    bins = {k: int(np.log2(r["tested"])) for k, r in pool.items()}
    N = Counter(bins.values())
    K = Counter(v for k, v in bins.items() if pool[k]["n_strict"] > 0)
    for program, gs in programs.items():
        a = [k for k in gs if k in pool]
        obs = [k for k in a if pool[k]["n_strict"] > 0]
        pmf = np.array([1.0])
        for j, n in Counter(bins[k] for k in a).items():
            pmf = np.convolve(pmf, hypergeom.pmf(np.arange(n + 1), N[j], K[j], n))
        assert abs(pmf.sum() - 1) < 1e-7
        out.append(
            dict(
                trait=dx,
                program=program,
                n_tested=len(a),
                n_strict=len(obs),
                strict_genes="|".join(sorted(obs)),
                expected=np.dot(pmf, np.arange(len(pmf))),
                p=min(1.0, pmf[len(obs) :].sum()) if len(a) >= 10 else "",
            )
        )
adjust(out)
write("genetic_enrichment", out)
print(
    "genes",
    len(G),
    "strict",
    len({r["gene"] for r in detail if r["strict_support"] == "1"}),
    "enrichment",
    sum(a["q"] != "" and a["q"] < 0.05 for a in out),
)
