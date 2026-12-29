"""Spearman permutation tests of independence. Integer arithmetic preserves ties."""

from functools import lru_cache
from itertools import permutations
from math import sqrt, factorial
import numpy as np
from scipy.stats import rankdata

SEED = 274
DRAWS = 9999


@lru_cache(maxsize=6)
def orders(n):
    a = np.asarray(list(permutations(range(n))), dtype=np.int16)
    a.setflags(write=False)
    return a


def centered(v):
    return np.rint(2 * rankdata(v) - len(v) - 1).astype("int64")


def test(pairs):
    n = len(pairs)
    if n < 3:
        return None
    a, b = map(centered, zip(*pairs))
    # Make the Monte Carlo draw independent of row order and choice of x vs y.
    x, y = map(np.asarray, zip(*min(sorted(zip(a, b)), sorted(zip(b, a)))))
    norm = sqrt(int(x @ x) * int(y @ y))
    if norm == 0:
        return None
    observed = int(x @ y)
    more = lambda perm: int(np.count_nonzero(np.abs(perm @ y) >= abs(observed)))
    if n <= 8:
        trials = factorial(n)
        count = more(x[orders(n)])
        p = count / trials
    else:
        rng = np.random.default_rng(SEED)
        count = 0
        for start in range(0, DRAWS, 512):
            batch = np.broadcast_to(x, (min(DRAWS - start, 512), n))
            count += more(rng.permuted(batch, axis=1))
        trials = DRAWS
        p = (1 + count) / (1 + trials)
    return dict(
        rho=observed / norm,
        p=p,
        trials=trials,
        exact=n <= 8,
        extreme=count,
        seed=SEED if n > 8 else None,
    )


def adjust(rows):
    subset = sorted([r for r in rows if r.get("p") is not None], key=lambda r: r["p"])
    peak = 0
    for i, r in enumerate(subset):
        peak = max(peak, (len(subset) - i) * r["p"])
        r["holm"] = min(peak, 1.0)
    return rows
