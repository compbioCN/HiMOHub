"""Cross-sectional comparison of capillary and venous RNA in additional sources."""

from paired import *


def run():
    f = pd.read_pickle(Q / "external.pkl")
    data = []
    for i, m in f.groupby("study"):
        for target, parent in [("IgG", "Plasma"), ("IL1B", "MonoMac")]:
            h = m[m[parent] >= 20].copy()
            h[target] = 100 * h[target] / h[parent]
            for prog in ["Adhesion", "Rolling", "Arrest"]:
                name = ["CA4 | " + prog, "Venous | " + prog, target]
                z = h.dropna(subset=name)
                t = z.groupby("who")[name].mean()
                if len(t) < 8 or (t[target] > 0).sum() < 4:
                    continue
                label = z.groupby("who").arm.apply(lambda w: w.mode().iat[0]).loc[t.index]
                ctrl = pd.get_dummies(label, dtype=float, drop_first=True).values
                r = t.rank().values
                if ctrl.shape[1]:
                    X = np.c_[np.ones(len(t)), ctrl]
                    r = r - X @ np.linalg.lstsq(X, r, rcond=None)[0]
                if np.any(np.std(r, axis=0) < 1e-8):
                    continue
                n = norm(r[None, :, :])[0]
                cor = n[:, 2] @ n[:, :2]
                data.append(
                    dict(
                        project_number=i,
                        project=h.project.iat[0],
                        tissue=z.tissue.mode().iat[0] or "Multiple",
                        people=len(t),
                        target=target,
                        program=prog,
                        CA4=cor[0],
                        Venous=cor[1],
                        delta=cor[0] - cor[1],
                    )
                )
    v = pd.DataFrame(data)
    v.to_csv(O / "Select26_context.tsv", index=False, sep="\t", float_format="%.10g")
    print(v.query('program=="Adhesion"').drop(columns=["project"]).round(3).to_string(index=False))


if __name__ == "__main__":
    run()
