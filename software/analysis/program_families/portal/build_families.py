"""Append immutable family resources. Keep the evaluated bulk-query portal manifest intact."""

from pathlib import Path
import hashlib
import pandas as pd
import numpy as np

P = Path(__file__).resolve().parent
R = P / "derived"
A = P.parent / "atlas"


def digest(f):
    with open(f, "rb") as z:
        return hashlib.file_digest(z, "sha256").hexdigest()


def read(f):
    return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)


index = []


def publish(k, table, names):
    target = R / (k + ".tsv")
    table.to_csv(target, sep="\t", index=False, float_format="%.10g")
    origin = [A / n for n in names.split()]
    index.append(
        dict(
            dataset=k,
            rows=len(table),
            fields=len(table.columns),
            filename=target.name,
            source=" | ".join(str(f.relative_to(P.parents[1])) for f in origin),
            sha256=digest(target),
            input_digests=" | ".join(map(digest, origin)),
        )
    )


fam = read(A / "families.tsv")
assert fam[["family", "lead", "genes"]].equals(read(A / "cells/families.tsv"))
ref = read(A / "refit.tsv").rename(columns={"family": "signature"})
m = read(R / "clusters.tsv")
score = pd.read_csv(A / "cluster_score.tsv", sep="\t", index_col=0)
coverage = pd.read_csv(A / "cluster_coverage.tsv", sep="\t", index_col=0)
assert np.array_equal(score.columns, fam.family) and set(score.index) == set(m.cluster)
assert (
    score.shape == (258, 85)
    and coverage.columns.equals(score.columns)
    and coverage.index.equals(score.index)
)
assert score.isna().equals(coverage.eq(0))
frame = pd.DataFrame(
    dict(
        signature=np.repeat(score.columns, 258),
        cluster=np.tile(score.index, 85),
        mean_score=score.values.T.ravel(),
        scored=coverage.values.T.ravel(),
    )
)
frame = frame.merge(m[["cluster", "lineage", "name", "n", "color"]], on="cluster", validate="m:1")
frame = frame.rename(columns={"n": "profiles"})
frame["coverage"] = frame.scored / frame.profiles.astype(int)
assert frame.coverage.between(0, 1).all()
assert frame.groupby("signature").profiles.apply(lambda v: v.astype(int).sum()).eq(23031807).all()
effects = (
    read(A / "family_effects.tsv.gz")
    .query('split=="source"')
    .rename(columns={"program": "signature"})
)
fold = (
    read(A / "fold_genes.tsv")
    .query('split=="source"')
    .rename(columns={"program": "signature", "excluded": "block"})
)
models = read(R / "models.tsv")
e = effects.merge(
    models[
        [
            "p",
            "block",
            "cluster",
            "dx",
            "n",
            "case",
            "ref",
            "tissue",
            "project",
            "modality",
            "covariates",
        ]
    ],
    on=["p", "block", "cluster", "dx", "n", "case", "ref"],
    validate="m:1",
)
assert (
    len(e) == len(effects) == len(e.merge(fold, on=["signature", "split", "block"], validate="m:1"))
)
e = e.merge(
    read(R / "diseases.tsv")[["disease_id", "label"]].rename(
        columns={"disease_id": "dx", "label": "disease"}
    ),
    on="dx",
    validate="m:1",
)
e["resolution"] = np.select(
    [e.cluster == "Total", e.cluster.str.contains(r"\.")], ["All", "Subtype"], default="Lineage"
)
e = e.merge(m[["cluster", "name"]], on="cluster", how="left", validate="m:1").fillna("")
e = e[
    "signature dx disease tissue cluster name case ref beta lo hi q pval resolution n modality covariates p project block split".split()
]
e = e.sort_values("q", key=lambda a: a.astype(float))
fam = fam.rename(columns={"family": "signature"})
fam["scored_clusters"] = fam.signature.map(frame.groupby("signature").mean_score.count())
fam["effects"] = fam.signature.map(e.groupby("signature").size()).fillna(0).astype(int)
fam["refits"] = fam.signature.map(ref.groupby("signature").size()).fillna(0).astype(int)
genes = pd.DataFrame(
    [(r.signature, k + 1, g) for r in fam.itertuples() for k, g in enumerate(r.genes.split("|"))],
    columns=["signature", "rank", "gene"],
)
publish("families", fam, "families.tsv")
publish("family_genes", genes, "families.tsv")
publish("family_scores", frame, "cluster_score.tsv cluster_coverage.tsv")
publish("family_effects", e, "family_effects.tsv.gz")
publish("family_votes", fold, "fold_genes.tsv")
publish("family_refit", ref, "refit.tsv")
pd.DataFrame(index).to_csv(R / "family_catalog.tsv", sep="\t", index=False)
print(
    "family, genes, scores, scored, effects, votes, refits",
    len(fam),
    len(genes),
    len(frame),
    frame.mean_score.count(),
    len(e),
    len(fold),
    len(ref),
)
print("BH", (e.q.astype(float) < 0.05).sum(), "domains", e.groupby("resolution").size().to_dict())
