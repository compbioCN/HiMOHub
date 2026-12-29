from cc import *

meta = {}


def sig(v, k):
    return bool(v.get(k)) and float(v[k]) < 0.05


def check_bh(items, p="p", q="q"):
    a = [float(v[p]) for v in items if v[p] != ""]
    b = [float(v[q]) for v in items if v[p] != ""]
    idx = np.argsort(a)
    m = len(idx)
    val = np.asarray(a)[idx] * m / np.arange(1, m + 1)
    ref = np.minimum.accumulate(val[::-1])[::-1]
    np.testing.assert_allclose(ref, np.array(b)[idx], atol=1e-10, rtol=1e-7)
    return [m, sum(v < 0.05 for v in b)]


reg = {r["id"]: r for r in read("registry.tsv") if int(r["main"])}
assert len(reg) == 78
for x in reg.values():
    assert (
        min(map(int, (x["n0"], x["n1"]))) >= 5
        and x["unit"] == "donor"
        and x["role"] != "sensitivity"
    )
assert len(set((r["disease_id"], r["lineage"]) for r in reg.values())) == len(reg)
assert len(set((r["project"], r["lineage"]) for r in reg.values())) == len(reg)
genes = set(GEN) | set(REN)
focus = {(r["gene"], r["lineage"]): r for r in read("focus.tsv")}
local = {(r["gene"], r["id"]): r for r in read("local.tsv.gz") if r["main"] == "1"}
assert len(local) == len(reg) * len(set(itertools.chain.from_iterable(PAN.values())) | genes)
# Independent signed P reconstruction for all focus features.
for (g, l), v in focus.items():
    ks = v["models"].split("|")
    pair = []
    assert len(ks) == len(set(reg[k]["disease_id"] for k in ks)) == int(v["n_disease"])
    for sign in [1, -1]:
        pools = defaultdict(list)
        for k in ks:
            z = local[g, k]
            assert z["lineage"] == l
            half = float(z["p"]) / 2
            pools[z["organ"]].append(half if float(z["effect"]) * sign > 0 else 1 - half)
        if len(pools) > 1:
            vals = sorted(min(1, min(u) * len(u)) for u in pools.values())
            pair.append(min(1, 2 * (len(vals) - 1) * vals[1]))
    if pair:
        assert abs(min(pair) - float(v["p_tissue"])) < 1e-10
    else:
        assert v["p_tissue"] == ""
meta["focus_signed_p_recomputed"] = len(focus)
for f in ("genome.tsv.gz", "programs.tsv", "donor_recurrence.tsv"):
    data = list(read(f))
    stats = {}
    for col in ("", "_tissue", "_system", "_three_tissues", "_outside_gut", "_outside_blood"):
        stats[col or "disease"] = check_bh(data, "p" + col, "q" + col)
    if f != "genome.tsv.gz":
        for col in ("conditional", "deletion"):
            stats[col] = check_bh(data, col + "_p_tissue", col + "_q_tissue")
    meta[f] = stats
    del data
for f in ("same_disease.tsv.gz", "gut_plus_other.tsv.gz"):
    data = list(read(f))
    meta[f] = check_bh(data)
    del data
for f, key in [
    ("interactions.tsv.gz", "kind"),
    ("renal_rna.tsv.gz", "run"),
    ("renal_composition.tsv", "run"),
]:
    by = defaultdict(list)
    for v in read(f):
        by[v[key]].append(v)
        if f.startswith("inter"):
            assert abs(float(v["effect"]) - float(v["effect1"]) + float(v["effect2"])) < 1e-8
    meta[f] = {k: check_bh(a) for k, a in by.items()}
    del by
for z in read("renal_decomposition.tsv"):
    assert (
        abs(
            float(z["delta"])
            - sum(float(z[k]) for k in ("fraction_term", "within_rate_term", "unresolved"))
        )
        < 1e-9
    )
z = list(read("composition.tsv"))
meta["comp_matched"] = check_bh(z, "matched_p", "matched_q")
meta["comp_full"] = check_bh(z, "fraction_p", "fraction_q_primary")
s = [
    r
    for r in z
    if r["fraction_n1"] == r["n1"] and r["fraction_n0"] == r["n0"] and r["matched_p"] != ""
]
for r in s:
    assert abs(float(r["fraction_effect"]) - float(r["matched_effect"])) < 1e-7
meta["comp_reconciled_matching_units"] = len(s)
donor = {(r["feature"], r["lineage"]): r for r in read("donor_recurrence.tsv")}
confirm = {(r["gene"], r["lineage"]): r for r in read("gut_plus_focus.tsv")}
brief = []
for r in sorted(focus.values(), key=lambda v: float(v["q_tissue"] or 9)):
    g = r["gene"]
    l = r["lineage"]
    if g not in genes:
        continue
    t = confirm.get((g, l), {})
    u = donor.get((g, l), {})
    brief.append(
        dict(
            gene=g,
            lineage=l,
            focus=r["focus"],
            direction=r["expected"],
            n_disease=r["n_disease"],
            n_site=r["n_tissue"],
            site_direction=r["dir_tissue"],
            q_site=r["q_tissue"],
            holm_site=r["holm_tissue"],
            q_no_gut=r["q_outside_gut"],
            q_no_blood=r["q_outside_blood"],
            direction_donor=u.get("dir_tissue", ""),
            q_donor=u.get("q_tissue", ""),
            direction_conditional=u.get("conditional_dir_tissue", ""),
            q_conditional=u.get("conditional_q_tissue", ""),
            direction_confirm=t.get("direction", ""),
            q_confirm=t.get("q", ""),
            holm_confirm=t.get("holm", ""),
            confirm_site=t.get("other_site", ""),
        )
    )
write("candidate_lineages.tsv", brief)
lookup = []
for g in sorted(genes):
    vv = [r for r in brief if r["gene"] == g]
    e = [v for (k, _), v in local.items() if k == g and v["tested"] == "1"]

    def labs(k):
        return "|".join(r["lineage"] for r in vv if sig(r, k))

    lookup.append(
        dict(
            gene=g,
            focus=label(g),
            expected_bulk=GEN.get(g, ""),
            expected_kidney=REN.get(g, ""),
            tested_models=len(e),
            n_disease=len({v["disease_id"] for v in e}),
            n_lineages=len(vv),
            site_bh=labs("q_site"),
            site_holm=labs("holm_site"),
            confirmation_bh=labs("q_confirm"),
            confirmation_holm=labs("holm_confirm"),
        )
    )
write("candidate_index.tsv", lookup)
meta["genes"] = len(genes)
meta["summary_multi"] = Counter(v["focus"] for v in lookup if v["site_bh"])
meta["summary_confirm"] = Counter(v["focus"] for v in lookup if v["confirmation_bh"])
meta["not_repeated"] = [v["gene"] for v in lookup if not v["n_lineages"]]
meta["status"] = "passed"
savejson("verification.json", meta)
print(meta)
