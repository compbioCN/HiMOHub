from stats import *
import itertools, math

rng = np.random.default_rng(54661)
rows = tsv("controlled.tsv")
for k, h in placebo.items():
    rr = [r for r in rows if r["model"] == k]
    names = [s["feature"] for s in rr]
    a0 = np.stack([pair_delta(k, f) for f in names], axis=1)
    b0 = np.stack([pair_delta(h, f) for f in names], axis=1)
    a0 = a0[control_mask(k)]
    b0 = b0[control_mask(h)]
    x = np.vstack([a0, b0])
    v = x.mean(0)
    x -= v
    n = len(a0)
    m = len(b0)
    if n > m:
        n, m = m, n
    real = abs(a0.mean(0) - b0.mean(0))
    assert np.allclose(real, [abs(float(r["effect"])) for r in rr])
    tot = math.comb(n + m, n)
    full = tot <= 50000
    reps = min(tot, 50000)
    it = itertools.combinations(range(n + m), n)
    more = np.zeros(len(rr), int)
    for i in range(0, reps, 2000):
        n_z = min(2000, reps - i)
        ix = (
            np.array(list(itertools.islice(it, n_z)))
            if full
            else np.argpartition(rng.random((n_z, n + m)), n - 1, axis=1)[:, :n]
        )
        z = np.zeros((n_z, n + m))
        z[np.arange(n_z)[:, None], ix] = 1.0
        more += (np.abs((z @ x) * (1 / n + 1 / m)) >= real - 1e-10).sum(axis=0)
    for r, pp in zip(rr, (more + (not full)) / (reps + (not full))):
        r["perm_p"] = pp
        r["permutations"] = reps
        r["exhaustive"] = int(full)
for kind in ["program", "gene"]:
    adj(
        [r for r in rows if r["type"] == kind],
        p="perm_p",
        q="perm_q",
        n=len(placebo) * (9 if kind == "program" else 104),
    )
out("controlled.tsv", rows)
for r in rows:
    if r["type"] == "program" and (float(r["perm_q"]) < 0.05 or float(r["q"] or 1) < 0.05):
        print(r["model"], r["feature"], "%.3g" % float(r["q"] or 1), "%.3g" % r["perm_q"])
