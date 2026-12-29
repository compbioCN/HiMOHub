from itertools import combinations
from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats

r = Path(__file__).resolve().parent / "public"
d = pd.read_table(r / "Bulk_associations.tsv")
model = d[d.model == "Lineage adjusted"]
z = np.arctanh(model.pivot(index="block", columns=["feature", "other"], values="r"))
tests = []
for a, b in combinations(z.columns, 2):
    x = z[a] - z[b]
    lo, hi = stats.t.interval(0.95, len(x) - 1, loc=x.mean(), scale=stats.sem(x))
    tests.append(
        dict(
            first=" / ".join(a),
            second=" / ".join(b),
            blocks=len(x),
            delta_z=x.mean(),
            lo=lo,
            hi=hi,
            p=stats.ttest_1samp(x, 0).pvalue,
        )
    )
t = pd.DataFrame(tests)
t["q"] = stats.false_discovery_control(t.p)
print(t.loc[t["second"].eq("Early / S100") & t["first"].eq("Complement / S100")])
t.to_csv(r / "Bulk_contrasts.tsv", index=False, sep="\t")
