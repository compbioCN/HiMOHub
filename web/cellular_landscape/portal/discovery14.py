"""Read-only query handlers. Recompute the diagnosis-level sign test from the public results."""

import re, json, numpy as np
from scipy.stats import binomtest
from engine import answer, records, R

dx = {
    i["disease_id"]: i["label"]
    for i in json.loads((R.parent / "explorer/registry.json").read_text())["codes"]
}


def take(name, **filters):
    return [r for r in records("r14_" + name) if all(r[k] == v for k, v in filters.items())]


def respond(q):
    t = q.strip().lower()
    if t.startswith("gene ") or t.startswith("recur "):
        return
    if ("cytotoxic" in t or "细胞毒" in t) and any(
        u in t for u in ["blood", "local", "tissue", "血", "病灶", "ileum", "回肠"]
    ):
        name = "Cytotoxic lymphocyte activity"
        base = take("joint", program=name, axis="Load")[0]
        skip = re.search(r"(?:omit|exclude|去掉|排除)\s*(\d{2}\.\d{2})", t)
        rows = take("sites", program=name, axis="Load")
        if skip:
            if skip[1] not in [r["dx"] for r in rows]:
                raise ValueError("Disease not represented in the paired diagnosis analysis.")
            rows = [r for r in rows if r["dx"] != skip[1]]
        vals = np.array([[float(r[k]) for k in ("Blood", "Local", "delta")] for r in rows])
        n = len(vals)
        k = int(np.sum(vals[:, 2] > 0))
        p = binomtest(k, n).pvalue
        b, l, d = vals.mean(axis=0)
        note = "Equal weight per diagnosis. Two-sided sign test recomputed across diagnoses. "
        if skip:
            note += "Exploratory exclusion of " + dx[skip[1]] + "."
        else:
            note += f"Original screen across {base['sources']} sources and {int(base['n']):,} observations. Adjusted permutation q = {float(base['q_permutation']):.4g}."
        return answer(
            "Blood and local tissue",
            f"IFN + S100 vs cytotoxicity. Mean r = {b:.3f} in blood and {l:.3f} in tissue. Tissue correlations were higher in {k} of {n} diseases (P = {p:.4g}).",
            [dict(diagnosis=dx[r["dx"]], **r) for r in rows],
            src=["F9", "S15"],
            links=["r14_joint", "r14_sites"],
            note=note,
        )
    if "il1r2" in t and any(
        u in t for u in ["track", "ile", "mnp", "血", "肠", "blood", "cell", "单核", "program"]
    ):
        entry = take("track", feature="IL1R2-associated myeloid response", cluster="MonoMac")[0]
        r = take("gene", gene="IL1R2", subset="MonoMac")[0]
        return answer(
            "Paired compartments",
            f"In {r['n']} donors with Crohn’s disease, blood–ileum partial r was {float(entry['r']):.3f} in monocytes and macrophages and {float(entry['total_r']):.3f} across all cells (difference q = {float(entry['q']):.4g}).",
            [
                dict(level="Matched 29-gene score", **entry),
                dict(level="IL1R2 vs remaining 28 genes", **r),
            ],
            src=["IBDverse", "S15"],
            links=["r14_track", "r14_gene"],
            note=f"IL1R2 alone gave r = {float(r['r_gene']):.3f}. The other genes together gave r = {float(r['r_others']):.3f}.",
        )
    if "chi3l2" in t and any(
        u in t for u in ["pasi", "疗", "blood", "skin", "响应", "银屑", "治", "response"]
    ):
        entries = take("gap", layer="member", feature="CHI3L2", week="12")
        r = entries[0]
        z = take("validation", feature="CHI3L2")[0]
        m = take("program_validation", feature="CHI3L2-associated response")[0]
        extra = take("medication", feature="CHI3L2", project="GEO/GSE201827")
        return answer(
            "Treatment response",
            f"Paired skin and blood changes in CHI3L2 differed in their association with PASI improvement (difference in rank correlation {float(r['effect']):.3f}, n = {r['n']}, q = {float(r['q']):.3g}).",
            [
                dict(test="Skin minus blood vs PASI change", **r),
                dict(test="PASI75, gene", **z),
                dict(test="PASI75, program", **m),
            ]
            + [dict(test="Week 12 change vs placebo, rank percentile", **u) for u in extra],
            src=["E-MTAB-14509", "GSE117239", "GSE201827", "S17"],
            links=["r14_gap", "r14_validation", "r14_program_validation", "r14_medication"],
            note=f"GSE117239 supports the gene (q = {float(z['q']):.3g}). The whole program had q = {float(m['q']):.3g}.",
        )
    if ("myeloid" in t or "髓系" in t) and ("epithel" in t or "上皮" in t):
        rows = take("cross", left="MonoMac", right="Epithelial") + take(
            "cross", left="Epithelial", right="MonoMac"
        )
        row = min(rows, key=lambda r: float(r["q"]))
        return answer(
            "Cross-lineage associations",
            f"Vascular inflammatory response and immediate early inflammatory response track together (r = {float(row['r']):.3f}, q = {float(row['q']):.3g}) across {row['sources']} sources and {row['n']} donor records.",
            rows,
            src=["F10", "S16"],
            links=["r14_cross"],
            note="Shared genes were removed before scoring the two lineages. All eligible pairs are included below.",
        )
    if ("subtypes" in t and "patient" in t) or "患者分型" in t or "离散分型" in t:
        rows = take("models", setting="Blood donors", contrast="vs_t")
        return answer(
            "Phenotypes",
            "A continuous inflammatory axis was more portable across the five blood cohorts.",
            rows,
            src=["S15"],
            links=["r14_models"],
            note="Held-out log density differences compare mixtures to a unimodal t model.",
        )
