import numpy as np
from scipy.stats import chi2, norm, false_discovery_control


def cox(Z, time, event, control=False):
    steps = []
    num = Z[event].sum(axis=0)
    for t in np.unique(time[event]):
        deaths = (time == t) & event
        for r in range(deaths.sum()):
            steps.append((time >= t) - r / deaths.sum() * deaths)
    weights = np.array(steps, "d")
    b = np.zeros(Z.shape[1])
    for _ in range(40):
        xb = Z * b
        exp = np.exp(xb - xb.max(axis=0))
        normal = weights @ exp
        mean = (weights @ (exp * Z)) / normal
        score = num - mean.sum(axis=0)
        info = ((weights @ (exp * (Z**2))) / normal - mean**2).sum(axis=0)
        b = np.clip(b + np.clip(score / np.maximum(info, 1.0e-10), -1, 1), -15, 15)
    se = 1 / np.sqrt(np.maximum(info, 1.0e-20))
    keep = (np.abs(b) < 14.9) & (info > 1.0e-5) & (np.abs(score) < 1.0e-6) & (se < 5)
    p = 2 * norm.sf(np.abs(b / se))
    q = np.full(len(p), np.nan)
    mask = keep.copy()
    if control:
        mask[-1] = False
    q[mask] = false_discovery_control(p[mask])
    return b, se, p, q, keep


def km(status, time, event):
    n = int(sum(status))
    cum = 1
    rows = []
    for t in np.unique(time[status]):
        risk = int(((time >= t) & status).sum())
        drop = int(((time == t) & status & event).sum())
        cens = int(((time == t) & status & ~event).sum())
        cum *= 1 - drop / risk
        rows.append(
            dict(years=float(t), risk=risk, relapses=drop, censored=cens, probability=round(cum, 7))
        )
    return dict(n=n, events=int(sum(status & event)), rows=rows)


def logrank(Y, time, event):
    obs = Y[event].sum(axis=0)
    exp = 0
    var = 0
    for t in np.unique(time[event]):
        risk = time >= t
        r = risk.sum()
        d = ((time == t) & event).sum()
        if r <= 1:
            continue
        share = Y[risk].mean(axis=0)
        exp += d * share
        var += d * share * (1 - share) * (r - d) / (r - 1)
    p = chi2.sf((obs - exp) ** 2 / np.maximum(var, 1e-12), 1)
    eligible = (var > 0) & (Y.sum(axis=0) >= 5) & ((~Y).sum(axis=0) >= 5)
    q = np.full_like(p, np.nan)
    q[eligible] = false_discovery_control(p[eligible])
    return p, q, eligible
