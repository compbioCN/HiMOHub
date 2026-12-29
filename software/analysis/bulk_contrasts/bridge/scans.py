"""Connect expression, spatial and protein models without pooling effect scales."""

from bc import *
from functools import lru_cache

new = {
    r["contrast"]: r for r in rows(D / "report/models.tsv") if r["batch"] in ("spatial", "protein")
}
catalog = {}
maps = []
raw = defaultdict(list)
for r in rows(D / "spatial/evidence.tsv.gz"):
    if r["contrast"].startswith(("GSE310162_", "GSE318039_")):
        raw[r["contrast"]].append(r)
for r in rows(D / "protein/evidence.tsv.gz"):
    if r["contrast"] in ("IBDome_CD_nonIBD", "IBDome_UC_nonIBD"):
        raw[r["contrast"]].append(r)
som = {
    r["feature"]: r
    for r in rows(B / "multi/somascan_annotation.tsv")
    if r["project"] == "GSE317366"
}
plasma = {r["assay_id"]: r for r in rows(A / "multi/protein_annotation.tsv")}
# Reference symbols from prior gene dictionary. Derive IBDome joins from exact accession or exact symbols.
ref = {r["Symbol"] for r in rows(root / "discovery_cohort/design/gene_reference.tsv") if r["Symbol"]}
access = defaultdict(set)
for r in som.values():
    if r["gene"]:
        access[r["uniprot"]].add(r["gene"])
for r in plasma.values():
    if r["gene"]:
        access[r["uniprot_id"]].add(r["gene"])
for dx in ("CD", "UC"):
    for r in raw["IBDome_" + dx + "_nonIBD"]:
        assay, uid, name = r["feature"].split("|")
        options = access[uid]
        sym = name if name in ref else ""
        if len(options) == 1 and (not sym or sym in options):
            sym = next(iter(options))
            rule = "exact UniProt in study annotations"
        elif not options and sym:
            rule = "exact study symbol only"
        else:
            sym = ""
            rule = "needs review"
        maps.append(
            dict(
                dx=dx,
                assay=assay,
                uniprot=uid,
                label=name,
                gene=sym,
                reference="|".join(sorted(options)),
                rule=rule,
                effect=r["effect"],
                p=r["p"],
                fdr=r["fdr"],
            )
        )
        r["gene"] = sym
write("serum_identity.tsv", maps)


@lru_cache(None)
def fetch(mid):
    if isinstance(mid, int):
        rec = dict(ex("select * from comparison where id=?", (mid,)).fetchone())
        rr = [
            dict(v)
            for v in ex(
                "select * from measurement where id=? and gene is not null and gene!=''", (mid,)
            )
        ]
        mid = "P" + str(mid)
        for v in rr:
            v["n1"] = rec["n1"]
            v["n0"] = rec["n0"]
    else:
        rec = dict(new[mid])
        rr = [r for r in raw[mid] if r["gene"]]
        mid = "S" + rec["id"]
    tx = {v["gene"]: v for v in rr}
    freq = Counter(u["gene"] for u in rr)
    tx = {g: r for g, r in tx.items() if freq[g] == 1 and g}
    catalog[mid] = dict(
        key=mid,
        **{
            k: rec.get(k, "")
            for k in (
                "contrast",
                "project",
                "disease_id",
                "tissue",
                "lineage",
                "modality",
                "unit",
                "scale",
                "n1",
                "n0",
                "notes",
            )
        },
        n_mapped=len(rr),
        n_unique=len(tx),
    )
    out = {}
    for g, v in tx.items():
        out[g] = dict(
            model=mid,
            gene=g,
            feature=v["feature"],
            n1=v["n1"],
            n0=v["n0"],
            effect=float(v["effect"]),
            p=float(v["p"]),
            fdr=float(v["fdr"]),
        )
    return mid, out


cells = defaultdict(dict)
for r in ex("select * from comparison where category='single'"):
    cells[r["contrast"]][r["lineage"]] = r["id"]


def analysis():
    tests = []
    registry = []
    focus = {}
    details = {}

    def model(family, jobs, reason, one=None, signs=None, preserve_uid=False):
        for l in sorted(set.intersection(*(set(cells[j]) for j in jobs))) if jobs else ("none",):
            if l.startswith(("Other", "Immune_aggregate", "All_captured")):
                continue
            extras = (
                one[l]
                if isinstance(one, dict) and l in one
                else None
                if isinstance(one, dict)
                else one
            )
            if not extras:
                continue
            sources = [cells[j][l] for j in jobs] + list(extras)
            rec = [fetch(z) for z in sources]
            ids = "|".join(r[0] for r in rec)
            genes = set.intersection(*(set(r[1]) for r in rec))
            sign = np.array(signs or [1] * len(rec))
            nskip = 0
            levels = []
            labels = defaultdict(int)
            for g in sorted(genes):
                dat = [v[1][g] for v in rec]
                if preserve_uid:
                    uid1 = som[dat[0]["feature"]]["uniprot"]
                    uid2 = dat[1]["feature"].split("|")[1]
                    if not uid1 or uid1 != uid2:
                        nskip += 1
                        continue
                e = [v["effect"] for v in dat]
                p = [v["p"] for v in dat]
                sg = np.sign(e) * sign
                direction = int(sg[0]) if all(sg == sg[0]) else 0
                row = dict(
                    family=family,
                    lineage=l,
                    gene=g,
                    focus=lab(g),
                    models=ids,
                    features="|".join(str(q["feature"]).replace("|", "/") for q in dat),
                    effects="|".join(map(str, e)),
                    p_raw="|".join(map(str, p)),
                    q_raw="|".join(str(v["fdr"]) for v in dat),
                    direction=direction,
                    p=max(p) if direction else 1.0,
                )
                tests.append(row)
                levels.append(row)
                for v in dat:
                    if g in targets:
                        details[v["model"], g] = v
            registry.append(
                dict(
                    family=family,
                    lineage=l,
                    models=ids,
                    orientation="|".join(map(str, sign)),
                    n_common=len(genes),
                    uid_rejected=nskip,
                    n_tests=len(levels),
                    n_consistent=sum(v["direction"] != 0 for v in levels),
                    limitations=reason,
                )
            )

    # Only comparisons with the stated direction. Comparison families are prespecified for this screen.
    model(
        "CD_dual_serum",
        [],
        "Pediatric SomaScan and separate IBDome serum Olink. CD/UC share controls within platform.",
        [429, "IBDome_CD_nonIBD"],
        preserve_uid=True,
    )
    model(
        "UC_dual_serum",
        [],
        "Pediatric SomaScan and separate IBDome serum Olink. CD/UC share controls within platform.",
        [430, "IBDome_UC_nonIBD"],
        preserve_uid=True,
    )
    model(
        "CD_ileum_serum_olink",
        ["CD_ibdverse", "CD_ileum"],
        "Two ileal RNA projects and IBDome serum. No same-person claim.",
        ["IBDome_CD_nonIBD"],
    )
    model(
        "CD_ileum_serum_soma",
        ["CD_ibdverse", "CD_ileum"],
        "Ileal RNA plus pediatric serum aptamers. Diagnosis does not match age.",
        [429],
    )
    model(
        "CD_ileum_colon_spatial",
        ["CD_ibdverse", "CD_ileum"],
        "CosMx colon vs ileal RNA. Myeloid and epithelial categories differ, n=3+3 spatial specimens.",
        {"Epithelial": [690], "MonoMac": [693], "T": [696], "Plasma": [691]},
    )
    model(
        "RA_blood_plasma",
        ["RA_blood"],
        "Early RA Olink vs general RA circulating cells. Allen source may overlap related early RA projects.",
        [236],
    )
    model(
        "COPD_lung_spatial",
        ["COPD_lung", "COPD_lung_geo"],
        "Two cell projects plus two spatial lung sources. GSE310162 only specimen clusters. Coverage may differ.",
        ["GSE310162_COPD_vs_Normal_All", "GSE318039_COPD_vs_healthy_donor_All"],
    )
    model(
        "SS_gland_immune_region",
        ["SS_gland"],
        "Disease contrast vs within-SS estimated immune-rich gradient. Shared expression and cell fractions can contribute.",
        [689],
    )
    model(
        "AD_skin_paired",
        ["AD_paired"],
        "Within-person lesional vs nonlesional comparisons in both projects. Spatial n=4 pairs.",
        [238],
    )
    model(
        "PD_gingiva_cell_bulk",
        ["PD_gum"],
        "Gingiva case-control in two bulk cohorts and one cell project.",
        [30, 32],
    )
    model(
        "PD_gingiva_cell_bulk_site",
        ["PD_gum"],
        "As above plus 69 paired affected vs reference sites, not healthy people. This reuses the preceding three sources.",
        [30, 32, 33],
    )
    model(
        "PD_RNA_saliva",
        [],
        "Gingival RNA vs two saliva SRM phenotypes with shared controls.",
        [30, 32, 437, 438],
    )
    model(
        "PD_cell_saliva",
        ["PD_gum"],
        "Gingival cells vs saliva SRM phenotypes with shared controls. No cell of secretion inferred.",
        [437, 438],
    )
    for fam in sorted({v["family"] for v in tests}):
        adjust([v for v in tests if v["family"] == fam])
    adjust(tests, "p", "q_all")
    where = defaultdict(list)
    for v in tests:
        where[v["family"], v["lineage"]].append(v)
    for r in registry:
        w = where[r["family"], r["lineage"]]
        r.update(
            n_q05=sum(v["q"] < 0.05 for v in w),
            n_global05=sum(v["q_all"] < 0.05 for v in w),
            n_focus115=sum(v["gene"] in refs for v in w),
            n_candidate_hits=sum(v["q"] < 0.05 and v["gene"] in refs for v in w),
        )
    for j in [30, 31, 32, 33, 235, 435, 436, 437, 438, 439]:
        if j == 235:
            continue
        _, val = fetch(j)
        for g in set(val) & targets:
            details[val[g]["model"], g] = val[g]
    tests.sort(key=lambda r: r["p"])
    write("all.tsv.gz", tests)
    write("focus.tsv", [r for r in tests if r["focus"]])
    write("summary.tsv", registry)
    write("targets.tsv", [dict(v, focus=lab(v["gene"])) for k, v in sorted(details.items())])
    write("models.tsv", [catalog[k] for k in sorted(catalog)])
    print(
        len(tests),
        Counter(v["family"] for v in tests if v["q"] < 0.05),
        Counter(v["family"] for v in tests if v["q_all"] < 0.05),
    )
    print(
        "target hits",
        [
            (v["family"], v["gene"], v["lineage"])
            for v in tests
            if v["gene"] in refs and v["q"] < 0.05
        ][:30],
    )


if __name__ == "__main__":
    analysis()
