from pathlib import Path
import pandas as pd, numpy as np
from collections import Counter
from scipy.cluster.hierarchy import linkage, leaves_list

W = Path(__file__).resolve().parents[1]
R = W.parent
D = R / "program_families/atlas"
T = W / "landscape"
P = W / "programs/public"


def rd(p):
    return pd.read_table(p, keep_default_na=True)


def out(d, f):
    d.to_csv(P / (f + ".tsv"), sep="\t", index=False, float_format="%.10g")


def rebuild():
    c = rd(T / "catalog.tsv")
    fam = rd(D / "families.tsv")
    local = rd(D / "membership.tsv")
    allfac = rd(D / "catalog.tsv")
    assert c.signature.is_unique and c.short.is_unique and len(c) == 85
    assert len(allfac) == 5337 and sum(allfac.stability >= 0.80) == 5048
    assert allfac.groupby(["p", "cluster"]).ngroups == 980 and allfac.block.nunique() == 40
    sig = c.set_index("signature")
    v = []
    for f, t in local.groupby("family"):
        support = Counter()
        score = Counter()
        for k, s in t.groupby("block"):
            a = Counter()
            for row in s.itertuples():
                for j, g in enumerate(row.members.split("|")):
                    a[g] += 1 / (12 + j)
            for j, (g, x) in enumerate(a.most_common(30)):
                support[g] += 1
                score[g] += 1 / (12 + j)
        genes = sorted(
            [g for g in support if support[g] >= 2], key=lambda g: (-support[g], -score[g], g)
        )[:30]
        assert genes == sig.at[f, "genes"].split("|"), (f, genes)
        for j, g in enumerate(genes):
            v.append(
                [
                    sig.at[f, "name"],
                    sig.at[f, "short"],
                    j + 1,
                    g,
                    support[g],
                    t.block.nunique(),
                    support[g] / t.block.nunique(),
                    score[g],
                ]
            )
    out(
        pd.DataFrame(v, columns="family short rank gene votes sources share weight".split()),
        "Consensus_genes",
    )
    a = rd(W / "design/public/clusters.tsv").set_index("cluster")
    m = (
        rd(D / "cluster_coverage.tsv").set_index("cluster")
        if "cluster" in rd(D / "cluster_coverage.tsv")
        else pd.read_table(D / "cluster_coverage.tsv", index_col=0)
    )
    m = m.loc[a.index, c.signature]
    x = pd.read_table(D / "cluster_score.tsv", index_col=0).loc[a.index, c.signature]
    assert (
        a.profiles.sum() == 23031807
        and m.le(a.profiles, axis=0).all().all()
        and m.shape == (258, 85)
    )
    count = m.groupby(a.lineage).sum()
    mean = (x * m).groupby(a.lineage).sum() / count
    old = rd(T / "lineage.tsv")
    seq = old["class"].unique()
    z = (mean - mean.mean()) / mean.std(ddof=0)

    def flat(x):
        return x.loc[seq].T.to_numpy().ravel()

    assert np.allclose(flat(z), old.z, equal_nan=True, atol=2e-7)
    mat = pd.DataFrame(
        dict(
            program=np.repeat(c.name, 33),
            short=np.repeat(c.short, 33),
            lineage=np.tile(seq, 85),
            n=flat(count),
            score=flat(mean),
            z=flat(z),
        )
    )
    out(mat, "Program_activity")
    w = c.merge(
        fam[["family", "factors", "lineages", "tissues", "subtypes"]],
        left_on="signature",
        right_on="family",
        validate="1:1",
    )
    w = w.merge(rd(T / "pan.tsv")[["name", "up_contexts"]], how="left", on="name")
    out(
        w[
            [
                "name",
                "short",
                "theme",
                "representatives",
                "lead",
                "sources",
                "factors",
                "lineages",
                "tissues",
                "subtypes",
                "peak_lineage",
                "peak_subtype",
                "up_contexts",
                "bulk_pan_q",
                "cell_BH",
            ]
        ],
        "Family_summary",
    )
    print(len(v), len(local), m.shape, mat.z.isna().sum(), c.bulk_pan_q.lt(0.05).sum())


if __name__ == "__main__":
    rebuild()
