import numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import t, false_discovery_control
from itertools import product

w = Path(__file__).resolve().parent
s = pd.read_table(w / "spatial/allocation_specimens.tsv")
ans = []
for test, d in s[s.project == "GSE314158"].groupby("test"):
    x = d.pivot(index="record", columns="group_code", values="log2odds")
    v = (x.LS - x.NL).to_numpy()
    assert np.isfinite(v).all() and len(v) == 7
    m = v.mean()
    h = t.ppf(0.975, 6) * v.std(ddof=1) / np.sqrt(7)
    p = np.mean(
        np.abs((np.asarray(list(product([-1, 1], repeat=7))) * v).mean(axis=1)) >= abs(m) - 1e-12
    )
    ans.append(
        dict(
            test=test,
            participants=len(v),
            positive=(v > 0).sum(),
            mean_log2_ratio=m,
            ratio=2**m,
            ratio_lo=2 ** (m - h),
            ratio_hi=2 ** (m + h),
            p=p,
        )
    )
z = pd.DataFrame(ans)
z["q"] = false_discovery_control(z.p)
print(z.to_string(index=False))
z.to_csv(w / "spatial/paired_site.tsv", sep="\t", index=False)
