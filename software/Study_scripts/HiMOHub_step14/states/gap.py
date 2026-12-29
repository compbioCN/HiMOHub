from groups import *


def pair():
    y = pd.read_table("mucosa_participants.tsv")
    m = pd.read_table(V / "mucosa_meta.tsv")
    out = []
    for dx, h in m.groupby("dx"):
        b = y[(y.dx == dx) & (y.model == "Clinical")].copy()
        b.index = h.index
        for target in ["pathology", "IPSS"]:
            v = [i for i in ["pathology", "IPSS"] if i != target]
            for model, j in [
                ("Clinical", []),
                ("Lineage", ["PTPRC", "CD68", "EPCAM"] + v),
                ("Independent", ["PTPRC", "CD68", "EPCAM"] + v + ["Load"]),
            ]:
                h = h.copy()
                h["Load"] = b.Load
                D = mat(h, ["age", "female", "ileal", "resected", "Berlin"] + j)
                for feat in ["T lineage", "Cytotoxic", "Effector", "Gap"]:
                    x = (b.Effector - b["T lineage"]) if feat == "Gap" else b[feat]
                    q = corr(res(D, x), res(D, h[target]), len(h) - np.linalg.matrix_rank(D) - 1)
                    out.append(dict(dx=dx, target=target, feature=feat, model=model, **q))
    v = tab("gap", bh(pd.DataFrame(out)))
    print(v.query("feature=='Gap' and model!='Clinical'").round(5))


pair()
