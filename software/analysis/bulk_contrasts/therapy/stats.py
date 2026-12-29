from design import *
import numpy as np
from scipy import stats
from scipy.stats import false_discovery_control
from collections import defaultdict, Counter
import math

genes = list(candidates)
program_names = [u["program"] for u in programs] + ["signed104"]
features = program_names + genes
sets = {u["program"]: {g: 1 for g in u["symbols"].split()} for u in programs}
sets["signed104"] = candidates
members = defaultdict(list)
for s in tsv("members.tsv"):
    members[s["model"]].append(s)
original = {(r["model"], r["gene"]): r for r in tsv("old_markers.tsv")}


def adj(rows, p="p", q="q", n=None):
    pp = [float(r[p]) if r.get(p) not in [None, ""] else 1.0 for r in rows]
    xx = false_discovery_control(np.array(pp + [1.0] * (max(0, (n or 0) - len(pp)))))
    for r, v in zip(rows, xx):
        r[q] = v if r.get(p) not in [None, ""] else ""


def values(k):
    s = members[k]
    d = {v["gene"]: v for v in tsv("work/" + k + ".rank.tsv")}
    rank = {g: np.array([float(v[u["sid"]]) for u in s]) for g, v in d.items()}
    assert len(set(v["sid"] for v in s)) == len(s)
    outp = {}
    support = {}
    for name, gg in sets.items():
        ok = [g for g in gg if g in d]
        support[name] = ok
        if len(ok) >= 0.7 * len(gg):
            outp[name] = np.mean([gg[g] * (rank[g] - 50) for g in ok], 0)
    for g in genes:
        if g in d:
            outp[g] = rank[g]
    ix1 = [i for i, u in enumerate(s) if u["arm"] == "case"]
    ix0 = [i for i, u in enumerate(s) if u["arm"] == "control"]
    if s[0]["pair"]:
        lookup = {s[i]["pair"]: i for i in ix0}
        ix0 = [lookup[s[i]["pair"]] for i in ix1]
    assert len(ix1) == data[k]["n1"] and len(ix0) == (len(ix1) if k in doses else data[k]["n0"])
    return outp, support, ix1, ix0


raw = {k: values(k) for k in bulk + ref + sc}


def test(x, y=None):
    n = len(x)
    assert n > 1
    if y is None:
        beta = x.mean()
        se = x.std(ddof=1) / math.sqrt(n)
        df = n - 1
        loo = (x.sum() - x) / (n - 1)
    else:
        m = len(y)
        beta = x.mean() - y.mean()
        v = x.var(ddof=1) / n
        w = y.var(ddof=1) / m
        se = math.sqrt(v + w)
        df = (v + w) ** 2 / (v * v / (n - 1) + w * w / (m - 1)) if se > 1e-12 else n + m - 2
        loo = np.r_[(x.sum() - x) / (n - 1) - y.mean(), x.mean() - (y.sum() - y) / (m - 1)]
    if se < 1e-12:
        return dict(
            effect=beta, se="", lo="", hi="", p="", loo=0, loo_min=loo.min(), loo_max=loo.max()
        )
    tcrit = stats.t.ppf(0.975, df)
    return dict(
        effect=beta,
        se=se,
        lo=beta - tcrit * se,
        hi=beta + tcrit * se,
        p=2 * stats.t.sf(abs(beta) / se, df),
        loo=int(np.all(loo * beta > 0)),
        loo_min=loo.min(),
        loo_max=loo.max(),
    )


def pair_delta(k, name):
    v, _, i, j = raw[k]
    return v[name][i] - v[name][j]


def base(k):
    r = meta(k)
    return {
        g: r[g]
        for g in "model project disease_id tissue lineage drug visit n role block site candidate_source_overlap".split()
    }


def signs(x):
    p = int((x > 0).sum())
    m = int((x < 0).sum())
    return dict(n_up=p, n_down=m, sign_p=stats.binomtest(p, p + m).pvalue if p + m else 1.0)


def score(k):
    v, inc, i, j = raw[k]
    for t in program_names:
        if t not in v:
            continue
        paired = bool(members[k][0]["pair"])
        diff = v[t][i] - v[t][j] if paired else None
        st = test(diff) if paired else test(v[t][i], v[t][j])
        yield dict(
            **base(k),
            program=t,
            n0=len(j),
            n_genes=len(inc[t]),
            symbols="|".join(inc[t]),
            **st,
            **(signs(diff) if paired else dict(n_up="", n_down="", sign_p="")),
        )


program_results = [z for k in bulk + sc + ref for z in score(k)]
for role in ["active", "reference", "placebo"]:
    block = [z for z in program_results if z["role"] == role]
    adj(block, n=sum(meta(k)["role"] == role for k in bulk + sc + ref) * len(program_names))
    adj(
        block,
        "sign_p",
        "sign_q",
        n=sum(meta(k)["role"] == role for k in bulk + sc + ref) * len(program_names),
    )
lookup = {(v["model"], v["program"]): v for v in program_results}


def refstat(k, name, program=True):
    site = location.get(k)
    rv = []
    for h in lesions.get(site, "").split():
        if blocks[h] == blocks[k]:
            continue
        rec = lookup.get((h, name)) if program else original.get((h, name))
        if rec and rec["p"] != "":
            rv.append((h, float(rec["effect"]), float(rec["q" if program else "fdr"])))
    pos = [h for h, e, p in rv if e > 0 and p < 0.05]
    neg = [h for h, e, p in rv if e < 0 and p < 0.05]
    return dict(
        ref_up="|".join(pos),
        ref_down="|".join(neg),
        ref_dir=1 if len(pos) >= 2 and not neg else -1 if len(neg) >= 2 and not pos else 0,
        ref_tested=len(rv),
    )


for v in program_results:
    v.update(
        refstat(v["model"], v["program"])
        if v["role"] != "reference"
        else dict(ref_up="", ref_down="", ref_dir=0, ref_tested=0)
    )
    v.update(
        opposite=int(v["ref_dir"] * v["effect"] < 0),
        opposite_hit=int(v["ref_dir"] * v["effect"] < 0 and v["q"] != "" and v["q"] < 0.05),
    )


def gene_stats():
    for k in bulk + sc:
        for g in genes:
            r = original.get((k, g))
            efd = {
                f: r[f] if r else "" for f in ["feature", "effect", "se", "lo", "hi", "p", "fdr"]
            }
            refz = refstat(k, g, False)
            op = int(candidates[g] * float(r["effect"]) < 0) if r else ""
            op2 = int(refz["ref_dir"] * float(r["effect"]) < 0) if r else ""
            dx = pair_delta(k, g) if g in raw[k][0] else None
            change = dx.mean() if dx is not None else ""
            same = int(np.all((dx.sum() - dx) * change > 0)) if dx is not None else ""
            yield dict(
                **base(k),
                gene=g,
                **efd,
                disease_sign=candidates[g],
                **refz,
                opposite=op,
                opposite_hit=int(op and float(r["fdr"]) < 0.05) if r else "",
                ref_opposite=op2,
                ref_opposite_hit=int(op2 and float(r["fdr"]) < 0.05) if r else "",
                rank_effect=change,
                rank_loo=same,
            )


def control_mask(k):
    v, inc, i, j = raw[k]
    if k not in ["A852", "A853"]:
        return np.ones(len(i), bool)
    c = db("source_registry/source_registry.sqlite")
    tags = dict(c.execute("select sample_id,title from geo_samples where project='GEO/GSE80060'"))
    ans = np.array([tags[members[k][u]["sid"]].startswith("SJIA_2_") for u in i])
    assert np.array_equal(ans, [tags[members[k][u]["sid"]].startswith("SJIA_2_") for u in j])
    return ans


def diff():
    for k, h in placebo.items():
        assert not ({s["sid"] for s in members[k]} & {s["sid"] for s in members[h]})
        mask = control_mask(k)
        m0 = control_mask(h)
        for f in features:
            if f not in raw[k][0] or f not in raw[h][0]:
                continue
            if f in program_names:
                assert raw[k][1][f] == raw[h][1][f], (k, h, f)
            x = pair_delta(k, f)[mask]
            y = pair_delta(h, f)[m0]
            yield dict(
                **{**base(k), "n": len(x)},
                control_model=h,
                n_placebo=len(y),
                feature=f,
                type="program" if f in program_names else "gene",
                active=x.mean(),
                placebo=y.mean(),
                **test(x, y),
            )


def writeall():
    out("programs.tsv", program_results)
    out(
        "score_coverage.tsv",
        [
            dict(
                model=k,
                program=t,
                n_used=len(raw[k][1][t]),
                n_defined=len(sets[t]),
                eligible=int(t in raw[k][0]),
            )
            for k in raw
            for t in program_names
        ],
    )
    g = list(gene_stats())
    for role in ["active", "placebo"]:
        adj([s for s in g if s["role"] == role], q="candidate_global_q")
    out("candidates.tsv", g)
    ctrl = list(diff())
    for kind in ["gene", "program"]:
        adj([s for s in ctrl if s["type"] == kind], n=len(placebo) * (104 if kind == "gene" else 9))
    out("controlled.tsv", ctrl)
    rows = []
    for k in bulk + sc:
        v, inc, i, j = raw[k]
        for i1, i0 in zip(i, j):
            s = members[k][i1]
            t = members[k][i0]
            for name in program_names:
                if name in v:
                    rows.append(
                        dict(
                            model=k,
                            pair=s["pair"],
                            before_sample=t["sid"],
                            after_sample=s["sid"],
                            program=name,
                            before=v[name][i0],
                            after=v[name][i1],
                            delta=v[name][i1] - v[name][i0],
                            drug_label=s["label"],
                        )
                    )
    out("patient_changes.tsv", rows)
    print(len(program_results), len(g), len(ctrl), len(rows))


if __name__ == "__main__":
    writeall()
