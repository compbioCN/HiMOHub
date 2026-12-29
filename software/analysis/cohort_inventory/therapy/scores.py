from common import *

coverage = []
V = {}
C = {}
scores = []
effects = []
ctrl = []
response = []
details = []
R = {(z["model"], z["pair"]): z for z in read(prev / "response_labels.tsv")}
A = {}
P = {}
B = {}
F = {}
sgntag = {}
label8 = meta("A852")
for k in [*M, *extras]:
    cols, v, a = score(k)
    coverage += a
    V[k] = v
    C[k] = cols
    if k not in M:
        continue
    z = M[k]
    s = m[k,]
    assert cols == [e["sid"] for e in s]
    case = [i for i, x in enumerate(s) if x["arm"] == "case"]
    cont = [i for i, x in enumerate(s) if x["arm"] == "control"]
    pairs = [s[i]["pair"] for i in case]
    paired = bool(pairs[0])
    if paired:
        bypair = {s[i]["pair"]: i for i in cont}
        cont = [bypair[x] for x in pairs]
        assert len(set(pairs)) == len(case) == len(cont)
    assert len(case) == int(z["n"]) and len(cont) == int(z["n0"])
    A[k] = case
    B[k] = cont
    P[k] = pairs
    F[k] = [s[i]["sid"] for i in cont]
    role = z["role"]
    is_tx = role != "reference"
    details.append(
        dict(
            **z,
            programs=len(v),
            ambiguity="mixed_drug"
            if k in ["A476", "A477", "A478", "A479", "A480"]
            else "trial_strata"
            if k == "A852"
            else "",
        )
    )
    for p, y in v.items():
        a = y[case]
        b = y[cont]
        if paired:
            d = a - b
            stat = test(d)
            u = sum(d > 0)
            l = sum(d < 0)
            if (u, l) not in sgntag:
                sgntag[u, l] = binomtest(u, u + l).pvalue if u + l else 1.0
            sig = sgntag[u, l]
            nup = u
            ndown = l
        else:
            stat = test(a, b)
            sig = nup = ndown = ""
        effects.append(
            dict(
                model=k,
                project=z["project"],
                disease_id=z["disease_id"],
                site=z["site"],
                role=role,
                program=p,
                visit=z["visit"],
                drug=z["drug"],
                paired=int(paired),
                n1=len(a),
                n0=len(b),
                mean1=a.mean(),
                mean0=b.mean(),
                **stat,
                n_up=nup,
                n_down=ndown,
                sign_p=sig,
            )
        )
        if is_tx:
            scores.extend(
                dict(model=k, program=p, pair=pair, baseline=r, followup=t1, change=t1 - r)
                for pair, r, t1 in zip(pairs, b, a)
            )
            if (k, pairs[0]) in R:
                labels = [R[k, x]["response"] for x in pairs]
                c = np.array(labels) == "1"
                n = np.array(labels) == "0"
                if min(sum(c), sum(n)) >= 5:
                    for when, u in [("baseline", b), ("change", d)]:
                        response.append(
                            dict(
                                model=k,
                                project=z["project"],
                                program=p,
                                drug=z["drug"],
                                role=role,
                                outcome=R[k, pairs[0]]["outcome"],
                                measure=when,
                                n_response=sum(c),
                                n_noresponse=sum(n),
                                **test(u[c], u[n]),
                            )
                        )
for (role,), a in group(effects, "role").items():
    n = sum(x["role"] == role for x in M.values()) * len(G)
    bh(a, n=n)
    bh(a, "sign_p", "sign_q", n=n)
bh(response, n=len({x["model"] for x in response}) * len(G) * 2)


def perm(d, e):
    vals = np.vstack([d, e])
    tgt = abs(d.mean(0) - e.mean(0))
    N = len(vals)
    n = min(len(d), len(e))
    vals -= vals.mean(0)
    total = math.comb(N, n)
    cnt = min(49999, total)
    full = total == cnt
    rng = np.random.default_rng(7321)
    it = itertools.combinations(range(N), n)
    tally = np.zeros(len(tgt), int)
    for b in range(0, cnt, 2000):
        j = min(2000, cnt - b)
        z = np.zeros((j, N))
        choice = (
            np.array(list(itertools.islice(it, j)))
            if full
            else np.argpartition(rng.random((j, N)), n - 1, axis=1)[:, :n]
        )
        z[np.arange(j)[:, None], choice] = 1
        tally += (abs(z @ vals * (1 / n + 1 / (N - n))) >= tgt - 1.0e-9).sum(0)
    return (tally + int(not full)) / (cnt + int(not full)), cnt


for k, h in pl.items():
    allprog = sorted(set(V[k]) & set(V[h]))
    a = M[k]
    if not allprog:
        continue
    assert not set(C[k]) & set(C[h])

    def change(j):
        mask = np.ones(len(A[j]), bool)
        if j in ("A852", "A853"):
            mask = np.array([label8[x]["title"].startswith("SJIA_2_") for x in F[j]])
        return np.stack([V[j][p][A[j]] - V[j][p][B[j]] for p in allprog], axis=1)[mask]

    d, e = change(k), change(h)
    assert len(d) > 2 and len(e) > 2
    if k == "A852":
        assert (len(d), len(e)) == (22, 9)
    pp, reps = perm(d, e)
    for i, p in enumerate(allprog):
        ctrl.append(
            dict(
                model=k,
                placebo_model=h,
                project=a["project"],
                disease_id=a["disease_id"],
                drug=a["drug"],
                program=p,
                n_active=len(d),
                n_placebo=len(e),
                active_delta=d[:, i].mean(),
                placebo_delta=e[:, i].mean(),
                **test(d[:, i], e[:, i]),
                permutations=reps,
                perm_p=pp[i],
            )
        )
bh(ctrl, n=len(pl) * len(G))
bh(ctrl, "perm_p", "perm_q", n=len(pl) * len(G))
if __name__ == "__main__":
    save("coverage.tsv", coverage)
    save("models.tsv", details)
    save("effects.tsv", effects)
    save("controlled.tsv", ctrl)
    save("paired_scores.tsv.gz", scores)
    save("response.tsv", response)
    print(len(G), len(scores), len(effects), len(ctrl), len(response))
    for role in ["active", "placebo", "reference"]:
        a = [v for v in effects if v["role"] == role]
        print(
            role,
            len(a),
            len({x["model"] for x in a}),
            Counter(z["site"] for z in a if z["q"] < 0.05),
        )
    print("ctrl", Counter(z["model"] for z in ctrl if z["q"] < 0.05 and z["perm_q"] < 0.05))
