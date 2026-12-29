from models import *

rng = np.random.default_rng(6251)
nets = pd.read_table(O / "Context24_network.tsv")
raw = pd.read_pickle(Q / "raw.pkl")
risks = pd.read_table(O / "Context24_risk.tsv")
scores = pd.read_pickle(Q / "scores.pkl")
rows = []
for k in groups:
    a = raw[(raw.subtype == k) & (raw.arm == "case") & (raw.n >= 20)].copy()
    p = scores[k][0]
    p = p[p.history == "IN"]
    if p.donor.nunique() < 6:
        continue
    n = nets[nets.subtype == k]
    l = risks[(risks.subtype == k) & (risks.expressed == 1)].gene.tolist()
    targets = [v.split("|") for v in n.targets]
    x = a[sorted({i[1:] for vec in targets for i in vec} | set(l))]
    units = np.minimum(a.loc[p.idx].depth.values, a.loc[p.idx2].depth.values).astype("int64")
    b = np.log2(1e6 * x.div(a.depth, axis=0) + 1)
    weights = pd.DataFrame(0.0, index=x.columns, columns=n.factor)
    for f, v in zip(n.factor, targets):
        for g in v:
            weights.at[g[1:], f] = (1 if g[0] == "+" else -1) / len(v)
    sd = (((b - b.mean()) / b.std()) @ weights).std()

    def average(idx):
        m = x.loc[idx].to_numpy(dtype="int64")
        total = a.loc[idx].depth.to_numpy(dtype="int64")[:, None]
        h = np.zeros(m.shape)
        for j in range(100):
            h += (
                np.log2(1 + rng.hypergeometric(m, total - m, units[:, None]) * 1e6 / units[:, None])
                / 100
            )
        return pd.DataFrame(h, index=p.index, columns=x.columns)

    y = average(p.idx2) - average(p.idx)
    for kind, z in [("TF", ((y / b.std()) @ weights) / sd), ("Cis", y[l])]:
        m = z.groupby(p.donor).mean()
        for label, bt, lo, hi, pv in zip(z.columns, *twosided(m)):
            rows.append([k, kind, label, len(m), bt, lo, hi, pv])
d = save(
    pd.DataFrame(rows, columns="subtype kind signal people beta lo hi p".split()), "depth", ["kind"]
)
print(
    d[d.signal.isin(["IRF1", "STAT1", "TNFRSF4", "ORMDL3", "GATA3", "SOX9", "KLF4", "GLI2"])]
    .round(3)
    .to_string(index=False)
)
