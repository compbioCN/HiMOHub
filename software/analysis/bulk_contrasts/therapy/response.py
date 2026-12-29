from stats import *

end = {
    "A12": "source_responder_vs_nonresponder_excluding_moderate",
    "A13": "source_responder_vs_nonresponder_excluding_moderate",
    "A15": "UC_response",
    "A16": "UC_response",
    "A258": "week8_response",
    "A259": "week8_response",
    "A852": "day15_ACR50",
    "A853": "day15_ACR50",
    "B72": "source_response",
    "B26": "source_response",
    "B27": "source_response",
    "A1049": "week12_PASI75",
    "A1050": "week12_PASI75",
    "A1051": "week12_PASI75",
    "A878": "AQLQ",
    "A893": "EULAR_good_vs_poor",
}
pasi = "A20 A21 A24 A25 A28 A29".split()
for k in pasi:
    end[k] = "week12_PASI75"
labels = {
    "Y": 1,
    "N": 0,
    "R": 1,
    "NR": 0,
    "responder": 1,
    "non_responder": 0,
    "moderate": None,
    "non-responder": 0,
    "R - responder": 1,
    "NR - non-responder": 0,
    "0": 0,
    "1": 1,
    "EULAR Good-responder": 1,
    "EULAR Poor-responder": 0,
    "EULAR Moderate-responder": None,
}
rr = []
reg = []
outcomes = []
for k, outcome in end.items():
    v, inc, i, j = raw[k]
    resp = []
    for ix, iy in zip(i, j):
        a1 = members[k][ix]
        a0 = members[k][iy]
        u = a1["response"]
        assert u == a0["response"]
        if k in pasi:
            assert float(a0["pasi"]) > 0
            z = int(float(a1["pasi"]) <= float(a0["pasi"]) * 0.25)
        elif k in ["A852", "A853"]:
            z = int(float(u) >= 50) if u else None
        else:
            z = labels[u]
        resp.append(z)
        outcomes.append(dict(model=k, pair=a1["pair"], outcome=outcome, response=z))
    a1 = np.array([s == 1 for s in resp])
    a0 = np.array([s == 0 for s in resp])
    ok = min(a0.sum(), a1.sum()) >= 5
    reg.append(
        dict(
            model=k,
            outcome=outcome,
            positive=int(a1.sum()),
            negative=int(a0.sum()),
            excluded=resp.count(None),
            eligible=int(ok),
        )
    )
    if not ok:
        continue
    for name, vals in v.items():
        for measure, y in [("baseline", vals[j]), ("paired_change", vals[i] - vals[j])]:
            rr.append(
                dict(
                    model=k,
                    outcome=outcome,
                    measure=measure,
                    feature=name,
                    type="program" if name in program_names else "gene",
                    positive=a1.sum(),
                    negative=a0.sum(),
                    **test(y[a1], y[a0]),
                )
            )
for kind in ["program", "gene"]:
    fam = [r for r in rr if r["type"] == kind]
    adj(fam, n=sum(r["eligible"] for r in reg) * 2 * (9 if kind == "program" else 104))
    print(kind, len(fam), Counter(r["measure"] for r in fam if r["q"] != "" and r["q"] < 0.05))
out("response_design.tsv", reg)
out("response_labels.tsv", outcomes)
out("response_results.tsv", rr)
