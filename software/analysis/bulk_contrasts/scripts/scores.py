from common5 import *
import math

design = list(rd("atlas/adjusted.tsv"))
samples = groups(rd(tmp / "model_units.tsv"), "idx")
qc = []
used = []
scores = []
effects = []
summary = []
ards = []
audit = []
old = {}
for k, p in source.items():
    for x in rd(p / "markers.tsv"):
        if x["symbol"] and x["effect"] not in ("", "NA"):
            old.setdefault(x["contrast"], {})[x["symbol"]] = float(x["effect"])
for r in design:
    k = r["idx"]
    ss = samples[k,]
    a = {x["sample"]: x for x in rd(tmp / "out" / (k + ".tsv"))}
    g = list(next(iter(a.values())))[1:]
    assert all(j["sample"] in a for j in ss)
    d = groups(
        ss,
        "arm",
        "pair" if r["covariates"] == "pair" else ("patient" if k in ("299", "492") else "sample"),
    )
    s = []
    Z = []
    for (arm, u), m in sorted(d.items()):
        Z.append(np.array([[float(a[j["sample"]][v]) for v in g] for j in m]).mean(0))
        s.append(
            dict(
                m[0],
                token=dig(r["project"] + "|" + u),
                flag=max([int(j["flag"]) for j in m if j["flag"] != ""], default=-1),
            )
        )
        for j in m:
            used.append(dict(idx=k, arm=arm, unit_id=s[-1]["token"], sample_hash=dig(j["sample"])))
    Z = np.array(Z)
    assert np.isfinite(Z).all()
    n1 = sum(x["arm"] == "case" for x in s)
    n0 = len(s) - n1
    b, _, _ = model(Z, s, r["covariates"])
    pre = old.get(r["contrast"], {})
    j = [i for i, v in enumerate(g) if v in pre]
    if j:
        z = [pre[g[i]] for i in j]
        delta = np.abs(b[j] - z)
        audit.append(
            dict(
                idx=k,
                project=r["project"],
                assay=r["assay"],
                changed=int(k in ["25", "26", "299", "406", "447", "554", "492"]),
                compared=len(j),
                mad=np.median(delta),
                max_diff=max(delta),
                direction=np.mean(b[j] * z >= 0),
                corr=np.corrcoef(b[j], z)[0, 1] if len(j) > 2 else "",
            )
        )
    st = Z.std(0, ddof=1)
    ok = st > 1e-7
    Z = (Z - Z.mean(0)) / np.where(ok, st, 1)
    ix = {v: i for i, v in enumerate(g) if ok[i]}
    sets = {}
    for u, l in programs.items():
        tags = [v for v in l if v in ix]
        passed = len(tags) >= math.ceil(0.7 * len(l))
        qc.append(
            dict(
                idx=k,
                program=u,
                n_gene=len(tags),
                expected=len(l),
                genes=",".join(tags),
                pass70=int(passed),
            )
        )
        if passed:
            sets[u] = [ix[v] for v in tags]
    r.update(
        n1=n1,
        n0=n0,
        n_program=len(sets),
        n_flagged=sum(x["flag"] == 1 for x in s) if s[0]["flag"] != -1 else "",
    )
    if not sets:
        continue
    G = np.stack([Z[:, ii].mean(1) for ii in sets.values()], axis=1)
    Z0 = G - G[n1:].mean(0)
    N = len(sets)
    for i, x in enumerate(s):
        scores.append(
            dict(
                idx=k,
                unit_id=x["token"],
                arm=x["arm"],
                flag=x["flag"] if x["flag"] != -1 else "",
                **{v: Z0[i, list(sets).index(v)] if v in sets else "" for v in programs},
            )
        )
    rel = G - G.mean(1)[:, None]
    bet, se, df = model(np.c_[G, Z, rel], s, r["covariates"])
    subset = None
    if r["n_flagged"] not in ("", 0):
        bad = {x["token"] for x in s if x["flag"] == 1}
        jj = [i for i, x in enumerate(s) if x["token"] not in bad]
        try:
            subset = model(G[jj], [s[i] for i in jj], r["covariates"])[0]
        except (ValueError, np.linalg.LinAlgError):
            pass
    for i, (v, ii) in enumerate(sets.items()):
        assert se[i] > 0
        B = bet[np.array(ii) + N]
        minus = (bet[i] * len(ii) - B) / (len(ii) - 1)
        effects.append(
            dict(
                idx=k,
                program=v,
                n_gene=len(ii),
                df=df,
                **ci(bet[i], se[i], df),
                n_agree=int(np.sum(B * bet[i] > 0)),
                drop_gene_same=int(all(minus * bet[i] > 0)),
                unadjusted=Z0[:n1, i].mean(),
                no_flags=subset[i] if subset is not None else "",
                relative=bet[N + len(g) + i] if N == 8 else "",
            )
        )
adjust(effects)
save("atlas/effects.tsv", effects)
save("atlas/contrasts.tsv", design)
save("atlas/coverage.tsv", qc)
save("atlas/units.tsv.gz", used)
save("atlas/profiles.tsv.gz", scores)
save("atlas/replay.tsv", audit)
print(
    len(scores),
    len(effects),
    len(audit),
    Counter((r["assay"], r["max_diff"] > 0.001) for r in audit),
)
print(
    "array mismatch",
    [
        (r["idx"], round(r["max_diff"], 3))
        for r in audit
        if r["assay"] == "array" and r["max_diff"] > 0.001
    ][:15],
)
print(
    "low correlation",
    [(r["idx"], round(r["corr"], 2)) for r in audit if r["corr"] != "" and r["corr"] < 0.9][:30],
)
