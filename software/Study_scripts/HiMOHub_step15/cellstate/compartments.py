from common import *
from meta import meta
import pandas as pd
from scipy.stats import t
from scipy.stats import false_discovery_control

a = pd.read_table("meta_input.tsv.gz", keep_default_na=False)
a = a[a.cluster.eq("T") & a.tf.eq("STAT1")]
b = pd.read_table("validation_all.tsv", keep_default_na=False)
b = b[b.largest_source]
rows = []
for tag, d in [("Discovery", a), ("Additional", b), ("Combined", pd.concat([a, b]))]:
    blood = d.tissue.isin(["white blood cells", "blood", "PBMC"])
    z = [meta(d[blood]), meta(d[~blood])]
    for k, v in zip(["Blood", "Local"], z):
        rows.append(dict(set=tag, arm=k, **v))
    g = z[0]["g"] - z[1]["g"]
    var = [i["se"] ** 2 for i in z]
    df = sum(var) ** 2 / sum(v * v / (h["sources"] - 1) for v, h in zip(var, z))
    se = np.sqrt(sum(var))
    p = t.sf(abs(g / se), df) * 2
    print(tag, [(h["sources"], h["g"], h["p"]) for h in z], g, se, p)
    rows.append(
        dict(
            set=tag,
            arm="Difference",
            g=g,
            se=se,
            lo=g - t.ppf(0.975, df) * se,
            hi=g + t.ppf(0.975, df) * se,
            p=p,
        )
    )
q = pd.DataFrame(rows)
q["q"] = false_discovery_control(q.p)
q.to_csv("compartments.tsv", index=False, sep="\t", float_format="%.10g")
