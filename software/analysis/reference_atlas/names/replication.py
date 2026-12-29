"""Matched donor and study marker direction in the graph training profiles."""

import csv, gzip
import numpy as np
import pandas as pd
import scipy.sparse as sp
from subtypes import HERE, NO_PREFIX, HOUSE, write_tsv, number

ROOT = HERE.parent
RARE = ("Odontoblast", "Stellate")


def rare_references(lin, genes):
    """Use all directly clustered profiles with the final linked donor codes."""
    folder = ROOT / "models" / "rare" / lin
    a = pd.read_pickle(folder / "assigned.pkl").copy().reset_index(drop=True)
    y = sp.load_npz(folder / "fit.npz").tocsr()
    z = pd.read_csv(folder / "partition.tsv", sep="\t").cluster.to_numpy(dtype=int)
    if y.shape != (len(a), len(genes)) or len(z) != len(a) or (z < 0).any():
        raise ValueError("Incorrect rare lineage reference dimensions for " + lin)
    if a.duplicated(["unit", "pos"]).any():
        raise ValueError("Duplicated training profile for " + lin)
    if (a.lineage.astype(str) != lin).any():
        raise ValueError("Incorrect lineage in " + str(folder))
    a["pid"] = a["donor"].fillna("").astype(str)
    a.loc[
        a.pid.str.lower().isin(["na", "nan", "unknown", "-1", "none", "pooled", "unassigned"]),
        "pid",
    ] = ""
    a["cluster"] = [lin + "." + str(v).zfill(2) if v else "" for v in z]
    keep = z > 0
    return a.loc[keep].reset_index(drop=True), y[keep]


def reference_groups(df, x, genes):
    rare = {lin for lin in RARE if (ROOT / "models" / "rare" / lin / "partition.tsv").is_file()}
    groups = df.groupby("lineage").indices
    for lin in sorted(set(groups) | rare):
        if lin in rare:
            a, y = rare_references(lin, genes)
            if len(a):
                yield lin, a, y, "all_profiles"
        else:
            ix = groups[lin]
            ix = ix[df.cluster.to_numpy()[ix] != ""]
            if len(ix):
                yield lin, df.iloc[ix].reset_index(drop=True), x[ix], "graph_landmarks"


def load():
    model = ROOT / "models"
    df = pd.read_pickle(model / "assigned.pkl").copy()
    df.loc[df["mode"] == "unknown", "mode"] = "cell"
    df.loc[df.project == "CELLxGENE/dc30c3ec-46d6-4cd8-8ec1-b544a3d0f503", "mode"] = "nucleus"
    df["cluster"] = ""
    df["donor"] = df["donor"].fillna("").astype(str)
    df.loc[
        df.donor.str.lower().isin(["na", "nan", "unknown", "-1", "none", "pooled", "unassigned"]),
        "donor",
    ] = ""
    with (ROOT / "core" / "linked_donors.tsv").open() as f:
        linked = {r["donor"]: r["linked"] for r in csv.DictReader(f, delimiter="\t")}
    if set(df.donor) - set(linked) - {""}:
        raise ValueError("Incomplete donor crosswalk")
    df["pid"] = df.donor.map(linked).fillna("")
    for f in sorted(model.glob("*/partition.tsv")):
        lin = f.parent.name
        ids = np.load(f.parent / "model.npz")["j"]
        z = pd.read_csv(f, sep="\t").cluster.to_numpy()
        z[np.isin(z, np.flatnonzero(np.bincount(z) < max(12, round(0.001 * len(z)))))] = 0
        assert len(z) == len(ids)
        df.iloc[ids, df.columns.get_loc("cluster")] = [
            lin + "." + str(v).zfill(2) if v else "" for v in z
        ]
        df.iloc[ids, df.columns.get_loc("lineage")] = lin
    x = sp.load_npz(model / "fit.npz")
    genes = pd.read_csv(ROOT / "core/genes.tsv", sep="\t", keep_default_na=False).gene.to_numpy(str)
    assert x.shape == (len(df), len(genes))
    return df, x, genes


def grouping(df, fields):
    ids, unq = pd.factorize(pd.MultiIndex.from_frame(df[fields]), sort=False)
    return ids, unq.to_frame(index=False).set_axis(fields, axis=1)


def paired(df, ids, meta, mask, X, minimum):
    Y = sp.csr_matrix(
        (np.ones(len(df), "f"), (ids, np.arange(len(df)))), shape=(len(meta), len(df))
    )
    n = np.bincount(ids[mask], minlength=len(meta))
    r = np.bincount(ids[~mask], minlength=len(meta))
    take = (n >= minimum) & (r >= minimum)
    if "pid" in meta:
        take &= meta.pid.to_numpy() != ""
    indices = np.flatnonzero(take)
    f = meta.iloc[indices].reset_index(drop=True)
    if not len(indices):
        return f, pd.DataFrame(columns=range(X.shape[1]))
    A = Y[indices]
    delta = (A[:, mask] @ X[mask]).toarray() / n[indices, None] - (
        A[:, ~mask] @ X[~mask]
    ).toarray() / r[indices, None]
    return f, pd.DataFrame(delta)


def run():
    df, x, genes = load()
    print("Landmarks", x.shape, flush=True)
    valid = np.array([not NO_PREFIX.match(g) and g not in HOUSE for g in genes])
    lookup = {g: j for j, g in enumerate(genes)}
    known = {}
    if (HERE / "subtypes.tsv").exists():
        with (HERE / "subtypes.tsv").open() as f:
            known = {
                r["cluster"]: r["markers"].split("|")[0] for r in csv.DictReader(f, delimiter="\t")
            }
    hits = []
    summary = []
    with gzip.open(HERE / "marker_projects.tsv.gz", "wt") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(
            "cluster lineage gene project paired_donors positive_donors median_delta".split()
        )
        for lin, a, y, scope in reference_groups(df, x, genes):
            ids, meta = grouping(a, ["project", "mode", "tissue", "pid"])
            sid, smeta = grouping(a, ["project", "mode", "tissue"])
            lab, clusters = pd.factorize(a.cluster, sort=True)
            mat = sp.csr_matrix(
                (np.ones(len(a), "f"), (lab, np.arange(len(a)))), shape=(len(clusters), len(a))
            )
            S = (mat @ y).toarray().astype(float)
            n = np.bincount(lab)
            binary = y.copy()
            binary.eliminate_zeros()
            binary.data[:] = 1
            D = (mat @ binary).toarray().astype(float)
            for j, cid in enumerate(clusters):
                sel = lab == j
                z = a.loc[sel]
                d = D[j] / n[j]
                m = S[j] / n[j]
                other = len(a) - n[j]
                dn = (D.sum(axis=0) - D[j]) / max(1, other)
                mn = (S.sum(axis=0) - S[j]) / max(1, other)
                use = valid & (d >= 0.015) & (D[j] >= 3) & (d > dn) & (m > mn) & (other > 0)
                score = np.where(
                    use,
                    np.sqrt(np.maximum(0, (d - dn) * (m - mn)))
                    * np.log2(1 + (d + 0.02) / (dn + 0.02)),
                    0,
                )
                idx = [g for g in np.argsort(-score, kind="stable")[:10] if score[g] > 0]
                nr = len(idx)
                lead = known.get(cid, "")
                if lead in lookup and lookup[lead] not in idx:
                    idx.append(lookup[lead])
                X = y[:, idx]
                v, delta = paired(a, ids, meta, sel, X, 3)
                sv, ds = paired(a, sid, smeta, sel, X, 10)
                donor = delta.groupby(v.pid).mean()
                both = delta.groupby([v.project, v.pid]).mean()
                site = ds.groupby(sv.project).mean()
                paired_proj = both.groupby(level=0).median()
                panel = paired_proj.loc[both.groupby(level=0).size() >= 3]
                known_n = len(set(z.pid) - {""})
                r = dict(
                    cluster=cid,
                    lineage=lin,
                    reference_scope=scope,
                    landmarks=len(z),
                    known_donors=known_n,
                    projects=z.project.nunique(),
                    blocks=z.block.nunique(),
                    paired_donors=len(donor),
                    paired_projects=len(paired_proj),
                    projects_ge3_donors=len(panel),
                    unpaired_or_paired_projects=len(site),
                )
                supported = 0
                for h, k in enumerate(idx):
                    g = genes[k]
                    pos = int((donor[h] > 0).sum())
                    dp = number(donor[h].median()) if len(donor) else ""
                    if h < nr and len(donor) >= 3 and pos > len(donor) / 2:
                        supported += 1
                    hits.append(
                        dict(
                            **r,
                            gene=g,
                            rank=h + 1 if h < nr else "",
                            name_marker=int(g == lead),
                            mean_in=number(m[k]),
                            mean_rest=number(mn[k]) if other else "",
                            detected_in=number(d[k]),
                            detected_rest=number(dn[k]) if other else "",
                            donor_positive=pos,
                            donor_negative=int((donor[h] < 0).sum()),
                            donor_median_delta=dp,
                            projects_positive_paired=int((paired_proj[h] > 0).sum()),
                            projects_positive_ge3=int((panel[h] > 0).sum()),
                            projects_positive_pooled=int((site[h] > 0).sum()),
                        )
                    )
                for pr, values in both.groupby(level=0):
                    pos = (values > 0).sum().to_numpy()
                    med = values.median().to_numpy()
                    for h, k in enumerate(idx):
                        out.writerow(
                            [cid, lin, genes[k], pr, len(values), int(pos[h]), number(med[h])]
                        )
                summary.append(
                    dict(
                        **r,
                        markers="|".join(genes[k] for k in idx[:nr]),
                        ranked=nr,
                        markers_majority_positive=supported if len(donor) >= 3 else "",
                    )
                )
    write_tsv(HERE / "marker_support.tsv", hits)
    write_tsv(HERE / "cluster_support.tsv", summary)
    print(
        "Clusters",
        len(summary),
        "markers",
        len(hits),
        "paired in at least three donors",
        sum(r["paired_donors"] >= 3 for r in summary),
    )


if __name__ == "__main__":
    run()
