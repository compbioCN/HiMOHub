"""Directional recurrence and heterogeneity in the same cell lineage."""

from cc import *

# Project choice is made once per disease and lineage, before any lookup of gene effects.
organs = {
    "blood": "RA_blood SLE_blood JDM_blood MAFLD_WBC ERA_blood MS_B",
    "lung": "COPD_lung IPF_lung_geo COPD_lung_geo COPD_bronchi CF_lavage",
    "gut": "CD_ibdverse CD_ileum CD_child UC_sigmoid CD_sigmoid",
    "skin": "AD_skin PSO_skin PSO_skin_CITE AD_skin_CITE",
    "salivary": "SS_gland",
    "gingiva": "PD_gum",
    "liver": "MASH_liver",
}
organ = {j: k for k, v in organs.items() for j in v.split()}
# Avoid sharing GSE136831 controls between IPF and COPD, and avoid sorted/fraction-enriched samples.
reserve = {
    "COPD_lung_geo": "shared GSE136831 controls with IPF; COPD confirmation only",
    "PSO_skin_CITE": "shared CITE controls, mixed therapies",
    "AD_skin_CITE": "shared CITE controls, mixed therapies",
    "CD_sigmoid": "shares controls with UC_sigmoid; outside main ileum target",
    "MS_B": "B-cell enriched library",
    "ERA_blood": "small early RA, separate comparison only",
    "COPD_bronchi": "airway rather than parenchymal tissue",
    "CD_child": "pediatric cohort; separate comparison only",
}


def registry(con):
    rr = []
    seen = set()
    comp = {
        (r["job"], r["lineage"]): r
        for r in con.execute("select * from composition where scope='broad'")
    }
    for x in con.execute(
        """select * from comparison where category='single' order by min(n1,n0) desc,n1+n0 desc,contrast,lineage"""
    ):
        j = x["contrast"]
        l = x["lineage"]
        key = (x["disease_id"], l)
        c = comp.get((j, l))
        if l.startswith(("All_captured", "Immune_aggregate", "Myeloid_mixed", "Other")):
            why = "mixed or unresolved lineage"
        elif x["role"] in ("sensitivity", "paired", "within_disease", "comorbidity", "neuro"):
            why = "alternate or incompatible comparison: " + x["role"]
        elif j in reserve:
            why = reserve[j]
        elif j not in organ:
            why = "nonstandard comparator, sorted group or incompatible specimen"
        elif key in seen:
            why = "alternate source for same disease and lineage"
        elif min(x["n1"], x["n0"]) < 5:
            why = "fewer than five units in one arm"
        else:
            why = "primary"
            seen.add(key)
        r = dict(x)
        r.update(organ=organ.get(j, ""), selection=why, main=int(why == "primary"))
        r.update(
            {
                "fraction_" + k: c[k] if c else ""
                for k in ("n1", "n0", "effect", "lo", "hi", "p", "fdr", "status")
            }
        )
        rr.append(r)
    assert len(rr) == 323 and sum(r["main"] for r in rr) == len(seen)
    projects = defaultdict(set)
    for r in rr:
        if r["main"]:
            projects[r["project"]].add(r["disease_id"])
    assert all(len(v) == 1 for v in projects.values())
    return rr


def directional(v, rank=2):
    # For each direction, (m-r+1) times the r-th smallest component p. Double for the choice of direction.
    if len(v) < rank:
        return "", 0
    vals = np.partition(v, rank - 1, axis=0)[rank - 1] * 2 * (len(v) - rank + 1)
    return np.minimum(1, vals.min(axis=0)), np.where(vals[0] <= vals[1], 1, -1)


def collapse(p, g):
    # Bonferroni within each organ or body system. Group assignments fixed by design.
    return np.array(
        [
            np.minimum(1, len(j) * p[j].min(axis=0))
            for j in ([i for i, t in enumerate(g) if t == k] for k in sorted(set(g)))
        ]
    )


def summary_stats(design, eff, se, p):
    n, m = eff.shape
    y = np.where(eff > 0, p / 2, 1 - p / 2)
    v = np.stack([y, np.where(eff < 0, p / 2, 1 - p / 2)], axis=1)
    org = [r["organ"] for r in design]
    sysid = [r["disease_id"][:2] for r in design]
    p2, sg = directional(v)
    out = {
        "direction": sg,
        "p": p2,
        "aligned": (eff * sg > 0).sum(0),
        "nominal_aligned": ((eff * sg > 0) & (p < 0.05)).sum(0),
    }
    for name, u, rank in [
        ("tissue", collapse(v, org), 2),
        ("three_tissues", collapse(v, org), 3),
        ("system", collapse(v, sysid), 2),
        ("outside_gut", collapse(v, org)[[k != "gut" for k in sorted(set(org))]], 2),
        ("outside_blood", collapse(v, org)[[k != "blood" for k in sorted(set(org))]], 2),
    ]:
        a, b = directional(u, rank)
        out["p_" + name] = a
        out["dir_" + name] = b
    w = 1 / se**2
    mu = (eff * w).sum(0) / w.sum(0)
    Q = ((eff - mu) ** 2 * w).sum(0)
    out["heterogeneity_p"] = chi2.sf(Q, n - 1)
    out["I2_pct"] = np.maximum(0, 1 - (n - 1) / np.maximum(Q, 1e-18)) * 100
    if 1 < len(set(org)) < len(org):
        # Q-between is descriptive: diagnosis, site and laboratory often change together.
        q_between = np.zeros_like(mu)
        for site in set(org):
            use = np.array(org) == site
            wn = w[use].sum(0)
            mn = (eff[use] * w[use]).sum(0) / wn
            q_between += wn * (mn - mu) ** 2
        out["between_sites_p"] = chi2.sf(q_between, len(set(org)) - 1)
    else:
        out["between_sites_p"] = ""
    return out


def correct(rows):
    for col in [
        "p",
        "p_tissue",
        "p_three_tissues",
        "p_system",
        "p_outside_gut",
        "p_outside_blood",
        "heterogeneity_p",
        "between_sites_p",
    ]:
        adjust(rows, col, col.replace("p_", "q_", 1) if col.startswith("p_") else col[:-1] + "q")
    adjust(rows, "p_tissue", "holm_tissue", "holm")


def design_keys(rs):
    return dict(
        n_disease=len(rs),
        n_tissue=len({r["organ"] for r in rs}),
        n_system=len({r["disease_id"][:2] for r in rs}),
        models="|".join(str(r["id"]) for r in rs),
    )


def get_one(con, mid):
    dbrows = list(
        con.execute(
            'select gene,effect,se,p,fdr,lo,hi from measurement where id=? and gene is not null and gene!=""',
            (mid,),
        )
    )
    counts = Counter(x[0] for x in dbrows)
    return {
        x[0]: tuple(x[1:]) for x in dbrows if counts[x[0]] == 1 and x[2] is not None and x[2] > 0
    }


def compute(lin, models, dbrows):
    allgenes = sorted(set.union(*(set(dbrows[r["id"]]) for r in models)))
    groups = defaultdict(list)
    for g in allgenes:
        ix = tuple(i for i, r in enumerate(models) if g in dbrows[r["id"]])
        if len(ix) >= 2:
            groups[ix].append(g)
    result = []
    for ix, gs in groups.items():
        design = [models[i] for i in ix]
        info = design_keys(design)
        dat = np.array([[dbrows[r["id"]][g] for g in gs] for r in design], float)
        e, se, p = dat[:, :, 0], dat[:, :, 1], dat[:, :, 2]
        out = summary_stats(design, e, se, p)
        rank = (np.where(e * out["direction"] > 0, p / 2, 1 - p / 2)).argsort(axis=0)
        for i, g in enumerate(gs):
            result.append(
                dict(
                    gene=g,
                    lineage=lin,
                    **info,
                    **{k: (v[i] if isinstance(v, np.ndarray) else v) for k, v in out.items()},
                    first=design[rank[0, i]]["contrast"],
                    second=design[rank[1, i]]["contrast"],
                )
            )
    print(lin, len(models), len(allgenes), len(result), flush=True)
    return result


def cross_project(rr, byjob, dbrows):
    out = []
    pairs = [
        ("CD_ibdverse", "CD_ileum", "ileum"),
        ("COPD_lung", "COPD_lung_geo", "lung"),
        ("RA_blood", "ERA_blood", "blood"),
        ("AD_skin", "AD_skin_CITE", "skin"),
        ("PSO_skin", "PSO_skin_CITE", "skin"),
    ]
    for a, b, site in pairs:
        for l in sorted(set(byjob[a]) & set(byjob[b])):
            i = byjob[a][l]["id"]
            j = byjob[b][l]["id"]
            u, v = dbrows[i], dbrows[j]
            assert byjob[a][l]["project"] != byjob[b][l]["project"]
            for g in sorted(set(u) & set(v)):
                e, s, p, q, *_ = u[g]
                f, t, r, h, *_ = v[g]
                out.append(
                    dict(
                        gene=g,
                        lineage=l,
                        disease_id=byjob[a][l]["disease_id"],
                        site=site,
                        first=a,
                        second=b,
                        id1=i,
                        id2=j,
                        n_min=min(byjob[x][l][n] for x in [a, b] for n in ("n1", "n0")),
                        effect1=e,
                        effect2=f,
                        p1=p,
                        p2=r,
                        fdr1=q,
                        fdr2=h,
                        p=max(p, r) if e * f > 0 else 1.0,
                    )
                )
    adjust(out)
    write("same_disease.tsv.gz", out)
    return out


def run():
    con = db()
    rr = registry(con)
    write("registry.tsv", rr)
    rel = [r for r in rr if r["contrast"] in organ and not r["lineage"].startswith("Other")]
    dbrows = {r["id"]: get_one(con, r["id"]) for r in rel}
    genes = set(GEN) | set(REN) | set(itertools.chain.from_iterable(PAN.values()))
    main = [r for r in rel if r["main"]]
    results = []
    obs = []
    focus = []
    byjob = defaultdict(dict)
    for r in rel:
        byjob[r["contrast"]][r["lineage"]] = r
        for g in sorted(genes):
            o = dbrows[r["id"]].get(g)
            obs.append(
                dict(
                    gene=g,
                    focus=label(g),
                    **{
                        k: r[k]
                        for k in (
                            "id",
                            "main",
                            "contrast",
                            "project",
                            "disease_id",
                            "tissue",
                            "organ",
                            "lineage",
                            "n1",
                            "n0",
                            "cells1",
                            "cells0",
                        )
                    },
                    tested=int(o is not None),
                    **dict(zip(("effect", "se", "p", "fdr", "lo", "hi"), o or [""] * 6)),
                    **{k: v for k, v in r.items() if k.startswith("fraction_")},
                )
            )
    write("local.tsv.gz", obs)
    for l in sorted(set(r["lineage"] for r in main)):
        mm = [r for r in main if r["lineage"] == l]
        if len(mm) < 2:
            continue
        results.extend(compute(l, mm, dbrows))
    correct(results)
    results.sort(key=lambda r: r["p"])
    write("genome.tsv.gz", results)
    focus = [
        dict(x, focus=label(x["gene"]), expected=GEN.get(x["gene"], REN.get(x["gene"], "")))
        for x in results
        if x["gene"] in genes
    ]
    write("focus.tsv", focus)
    pairs = cross_project(rr, byjob, dbrows)
    write(
        "same_disease_focus.tsv",
        [dict(x, focus=label(x["gene"])) for x in pairs if x["gene"] in genes],
    )
    info = dict(
        primary=len(main),
        projects=len({r["project"] for r in main}),
        diseases=len({r["disease_id"] for r in main}),
        organs=Counter(r["organ"] for r in main),
        by_lineage=Counter(r["lineage"] for r in main),
        same_disease_tests=len(pairs),
        same_disease_q05=sum(r["q"] < 0.05 for r in pairs),
    )
    for key, look in [("genome", None), ("candidates", GEN), ("kidney", REN)]:
        rows = [r for r in results if look is None or r["gene"] in look]
        info[key] = dict(tests=len(rows), genes=len(set(r["gene"] for r in rows)))
        for col in (
            "q",
            "q_tissue",
            "holm_tissue",
            "q_three_tissues",
            "q_system",
            "q_outside_gut",
            "q_outside_blood",
            "heterogeneity_q",
            "between_sites_q",
        ):
            sig = [r for r in rows if r[col] != "" and r[col] < 0.05]
            info[key][col] = [
                sum(r[col] != "" for r in rows),
                len(sig),
                len({r["gene"] for r in sig}),
            ]
    savejson("logs/genome.json", info)
    print(info)


if __name__ == "__main__":
    run()
