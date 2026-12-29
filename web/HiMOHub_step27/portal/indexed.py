"""Precomputed, platform-aware lookups. Never open an individual profile on request."""

from engine import *
import numpy as np

A = P / "explorer"
groups = csvread(A / "groups.tsv")
genes = [r["gene"] for r in csvread(A / "genes.tsv")]
bygene = {g.upper(): i for i, g in enumerate(genes)}
M, N, D = [np.load(A / (k + ".npy"), mmap_mode="r") for k in ["mean", "measured", "detected"]]
assert M.shape == N.shape == D.shape == (len(genes), len(groups))
assert (
    sum(int(g["profiles"]) for g in groups if g["cluster"])
    == sum(int(g["profiles"]) for g in groups if g["project"])
    == 23031807
)
labels = {r["cluster"]: r for r in records("atlas")}


def query(x):
    symbols = list(dict.fromkeys(g.upper() for g in re.split(r"[,\s]+", x.get("gene", "")) if g))
    if not 1 <= len(symbols) <= 8:
        raise ValueError("Enter one to eight gene symbols")
    for s in symbols:
        if s not in bygene:
            raise ValueError("Unknown symbol: " + s)
    level = x.get("level", "project")
    if level not in ("project", "cluster"):
        raise ValueError("Level must be project or cluster")
    idx = []
    for i, r in enumerate(groups):
        if not r[level] or x.get("project") and x["project"] != r["project"]:
            continue
        cl = labels[r["cluster"]] if r["cluster"] else r
        if x.get("lineage") and x["lineage"] != cl["lineage"]:
            continue
        idx.append(i)
    out = []
    for gene in symbols:
        j = bygene[gene]
        for i in idx:
            r = groups[i]
            cl = labels.get(r["cluster"], r)
            n = int(N[j, i])
            d = int(D[j, i])
            out.append(
                dict(
                    gene=genes[j],
                    project=r["project"],
                    lineage=cl["lineage"],
                    cluster=r["cluster"],
                    name=cl.get("name", ""),
                    profiles=int(r["profiles"]),
                    measured=n,
                    detected=d,
                    mean=round(float(M[j, i]), 7) if n else None,
                    percent=round(100 * d / n, 4) if n else None,
                )
            )
    return out


def search(x):
    key = x.strip().upper()
    return [g for g in genes if g.upper().startswith(key)][:15] if key else []


def assistant(q):
    text = q.strip().casefold().rstrip("?？。")
    if text in (
        "pan inflammation",
        "pan-inflammatory programs",
        "泛炎症核心程序",
        "跨疾病炎症程序",
    ):
        key = "pan_tissue"
        rows = [z for z in records(key) if z["pan_q"] and float(z["pan_q"]) < 0.05]
        return answer(
            key,
            f"{len(rows)} programs increase across at least three disease systems and two anatomical compartments.",
            rows,
            links=[key],
            note="Source-level replication in bulk tissue. Cell-type-specific tests are reported separately.",
        )
    if text in ("coordinated programs", "多细胞协同程序", "哪些细胞类型协同变化"):
        key = "early_arms"
        rows = records(key)
        r = next(z for z in rows if z["covariates"] == "Stress and IFN")
        return answer(
            key,
            f"Immediate early inflammatory response in epithelium, monocytes/macrophages and T cells. Same-arm minus cross-arm correlation {float(r['delta']):.3f} in {r['sources']} sources ({r['n']} donor records). BH q = {float(r['q']):.3g}.",
            rows,
            links=[key, "triplets"],
            note="Exploratory analysis of functional gene groups in gut and lung. Source-level paired mean difference.",
        )
    if text in ("patient axes", "患者分型", "炎症分子分型"):
        key = "external_axes"
        return answer(
            key,
            "Three continuous axes explain 71.8% of adjusted variation in 162 lupus cases. Mixtures of two to four groups did not improve average fit in 147 cases from four other diseases.",
            records(key),
            links=[key, "axes", "mixtures"],
            note="Transferred scores, tested in additional lineages or compartments. See Figure 9.",
        )
    if text in ("serum proteins", "血清蛋白验证"):
        key = "mucosa_axes"
        u = records(key)
        rows = [
            x
            for x in u
            if x["axis"] == "Interferon response and cell cycle" and float(x["q"]) < 0.05
        ]
        return answer(
            key,
            f"{len(rows)} associations for the interferon and cell cycle axis at BH q < 0.05.",
            rows,
            links=[key],
            note="IBDome. Tissue projection and serum signals in 118 Crohn and 68 ulcerative colitis cases. Combined across diagnoses.",
        )
    key = "source_votes"
    if text.startswith(("program ", "程序 ")) or text in {
        r["name"].casefold() for r in records("families")
    }:
        q = re.sub(r"^(program|程序) +", "", text)
        use = [
            r for r in records("families") if q in (r["name"].casefold(), r["signature"].casefold())
        ]
        if not use:
            use = [r for r in records("families") if q.upper() in r["genes"].split("|")]
        if not use:
            return answer(key, status="no_match", links=[key])
        if len(use) > 1:
            return answer(key, f"{len(use)} programs contain {q.upper()}.", use, links=["families"])
        name = use[0]["name"]
        rows = [z for z in records(key) if z["name"] == name]
        t = next(a for a in records("pan_tissue") if a["name"] == name)
        return answer(
            key,
            name
            + " · "
            + str(len(rows))
            + " consensus genes · "
            + rows[0]["sources"]
            + " source groups. Leading genes include "
            + ", ".join(r["gene"] for r in rows[:6])
            + ".",
            rows,
            links=[key, "pan_tissue"],
            note=(
                "Bulk tissue replication in "
                + str(t["replicated_increases"])
                + " diagnosis and site combinations with higher scores. Cross-system q = "
                + format(float(t["pan_q"]), ".3g")
                + "."
                if t["pan_q"]
                else "Cross-system test unavailable."
            ),
        )
    drop = bool(re.search("omit largest|drop largest|去掉最大|删除最大|排除最大", text))
    if re.fullmatch(
        r"(?:ifn coupling|ifn 协同|干扰素协同)(?:\s*(?:omit largest|drop largest|去掉最大(?:来源|队列)?|删除最大(?:来源|队列)?|排除最大(?:来源|队列)?))?",
        text,
    ):
        A = records("ifn_subsets")
        skip = max(A, key=lambda r: int(r["n_original"]))["source"] if drop else None
        sets = {}
        pvals = []
        for mode in ["parent", "excluded"]:
            for model in ["baseline", "adjusted"]:
                group = [
                    r
                    for r in A
                    if r["mode"] == mode and r["model"] == model and r["source"] != skip
                ]
                prob = sorted(
                    float(r["pval"]) / 2 if float(r["r"]) > 0 else 1 - float(r["pval"]) / 2
                    for r in group
                )
                prob = min(1, 2 * (len(group) - 1) * min(prob[1], 1 - prob[-2]))
                pvals.append(prob)
                sets[(mode, model)] = group
        g = sets["excluded", "adjusted"]
        n = sum(int(r["n"]) for r in g)
        adj = false_discovery_control(pvals)
        note = "PF004 in monocytes/macrophages and T cells after removing the two IFIT1+ subtypes and adjusting for their original shares. Two-source directional partial conjunction with BH over four models."
        if skip:
            note += " Omitted " + next(r["project"] for r in A if r["source"] == skip) + "."
        val = f"{len(g)} sources · {n} donor codes · median partial r = {statistics.median(float(r['r']) for r in g):.3f} · P = {pvals[-1]:.3g} · BH q = {adj[-1]:.3g}"
        return answer(
            "IFN coupling",
            val,
            g,
            src=[r["project"] for r in g],
            links=["ifn_subsets", "ifn_composition"],
            note=note,
        )
    gene = re.fullmatch(r"(?:gut sites |肠道部位\s*)([a-z0-9.+-]{1,40})", text)
    if gene:
        sym = gene[1].upper()
        g = [r for r in records("ibd_sources") if r["family"] == sym]
        vs = [r for r in records("ibd_direction") if r["family"] == sym and float(r["q"]) < 0.05]
        if not g:
            return answer("Gut sites", status="no_site_model", note="Try gut sites CA2.")
        note = "Opposing-site BH q values cover 17 gene and diagnosis combinations. Effects are source means in SD units. The two regions may involve different cohorts."
        val = (
            " · ".join(
                f"{r['dx']} colon {float(r['mean_Colon']):+.3f}, ileum {float(r['mean_Ileum']):+.3f}, BH q = {float(r['q']):.3g}"
                for r in vs
            )
            or "No significant opposing-site comparison"
        )
        return answer(
            "Gut sites", sym + " · " + val, g, links=["ibd_sources", "ibd_direction"], note=note
        )
