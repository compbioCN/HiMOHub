from common import *


def gettable(n):
    return list(read(n + ".tsv")) + list(read("mp_" + n + ".tsv"))


aa = gettable("effects")
v = gettable("recovery")
ss = gettable("controlled_switch")
tt = gettable("controlled")
r = gettable("ibd_response")
assert set(x["program"] for x in aa) == {x["program"] for x in read("../atlas/programs.tsv")} | set(
    G
)
assert len(set(x["program"] for x in aa)) == 120
a = [x for x in M.values() if x["role"] != "reference"]
assert len(a) == 70 and sum(int(x["n"]) for x in a) == 1272
assert all("GSE201827_Placebo_364" != x["series"] for x in v)
for x in aa:
    assert abs(float(x["mean1"]) - float(x["mean0"]) - float(x["effect"])) < 1e-6
assert len(tt) == 1191
assert len(set(x["series"] for x in v)) == 46
z = [x for x in ss if x["program"] == "SK1" and x["criterion"] == "Lt<=N0 and Lt>Nt"][0]
assert [z[k] for k in ("tx_yes", "tx_all", "placebo_yes", "placebo_all")] == ["20", "33", "0", "22"]
assert [
    x
    for x in v
    if x["series"] == "A823_dupilumab_four_biopsies"
    and x["program"] == "SK1"
    and x["contrast"] == "Lt-Nt"
    and abs(float(x["effect"]) - 13.78) < 0.01
]
for n in ["", "mp_"]:
    yy = group(read(n + "paired_scores.tsv.gz"), "model", "program")
    for u in read(n + "effects.tsv"):
        if u["role"] == "reference":
            continue
        t0 = yy[u["model"], u["program"]]
        assert len(t0) == int(u["n1"]) == len({a["pair"] for a in t0})
        assert np.isclose(np.mean([float(z["change"]) for z in t0]), float(u["effect"]))
for k in ["A16", "A258"]:
    for (p,), vv in group([x for x in v if x["series"] == k], "program").items():
        q = {x["contrast"]: float(x["effect"]) for x in vv}
        assert np.isclose(q["Lt-H"] - q["L0-H"], q["Lt-L0"])
for a0 in tt:
    assert np.isclose(float(a0["active_delta"]) - float(a0["placebo_delta"]), float(a0["effect"]))
# All-program sensitivity family, retaining separate prespecified screen results.
xy = gettable("ibd_joint")
u1 = gettable("ra_repeated")
for u, pad in [(ss, 240), (tt, 1320), (r, 1440), (xy, 120), (u1, 120), (v, 0)]:
    bh(u, "p", "global_q", n=pad)
bh(tt, "perm_p", "global_perm_q", n=1320)
for (role,), q in group(aa, "role").items():
    bh(q, "p", "global_q", n=120 * sum(e["role"] == role for e in M.values()))
store = []
for label, u in [
    ("switch", ss),
    ("controlled", tt),
    ("ibd_response", r),
    ("joint", xy),
    ("ra_repeat", u1),
    ("reference", v),
    ("paired_or_tissue", aa),
]:
    for z in u:
        store.append(
            dict(
                family=label,
                model=z.get("series", z.get("model", "")),
                program=z["program"],
                contrast=z.get("contrast", z.get("criterion", "")),
                response=z.get("response", ""),
                p=z["p"],
                within_panel_q=z["q"],
                all120_q=z["global_q"],
                all120_perm_q=z.get("global_perm_q", ""),
            )
        )
save("both_panels.tsv", store)
assert len(
    {(s["family"], s["model"], s["program"], s["contrast"], s["response"]) for s in store}
) == len(store)
tr = [
    z
    for z in store
    if z["family"] == "switch"
    and z["contrast"].startswith("Lt<=")
    and z["program"] in ("SK1", "MP_Epithelial_01")
]
print(tr)
y = [x for x in aa if x["role"] == "active"]
d = dict(
    status="PASS",
    programs=120,
    primary_projects=len(set(z["project"] for z in a)),
    primary_disease_codes=len(set(z["disease_id"] for z in a)),
    primary_models=len(a),
    subject_pair_uses=1272,
    primary_model_programs=sum(x["role"] != "reference" for x in aa),
    active_tests=len(y),
    active_significant=sum(x["global_q"] < 0.05 for x in y),
    controlled_tests=len(tt),
    both_controls_significant=dict(
        Counter(x["model"] for x in tt if x["global_q"] < 0.05 and x["global_perm_q"] < 0.05)
    ),
    recovery_tests=len(v),
    extended_projects=len({z["project"] for z in a} | {z["project"] for z in v}),
    joint_significant=sum(z["global_q"] < 0.05 for z in xy),
    ra_repeat_significant=sum(z["global_q"] < 0.05 for z in u1),
)
Path("qa.json").write_text(json.dumps(d, indent=2) + "\n")
print(d)
