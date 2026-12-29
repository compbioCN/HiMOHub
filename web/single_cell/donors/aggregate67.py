"""Pool complete donor counts, then repeat the original eligibility and design checks."""

import json, os, sys, multiprocessing, csv
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp

D = Path(__file__).resolve().parent
H = D.parents[1]
G = H / "program_discovery/discovery"
D27 = H / "cellular_landscape/differential"
D42 = H / "clinical_groups/clinical"
D46 = H / "study_models/clinical"
save = D / "models"
sys.path[:0] = [str(D.parent), str(G)]
import groups67 as g
import common as orig


def read(p):
    data = json.loads(p.read_bytes())
    if p.name == "catalog.json":
        # Frozen donor catalogs identify primary contrasts by a shared tier and evidence label.
        for project in data["projects"].values():
            for contrast in project["contrasts"]:
                tier = contrast["tier"]
                if tier.startswith("Step ") and tier[5:].isdecimal():
                    if contrast["evidence"] != tier + " donor comparison":
                        raise ValueError("Inconsistent primary donor evidence")
                    contrast.update(tier="Primary", evidence="Primary donor comparison")
    return data


CAT = {}
AB = {}
SRC = {}
for stage, src in [
    (27, D27 / "catalog.json"),
    (42, D42 / "additional.json"),
    (46, D46 / "models.json"),
]:
    cat = read(src)
    AB.update(cat["abundance"])
    for v in cat["projects"].values() if isinstance(cat["projects"], dict) else cat["projects"]:
        for c in v["contrasts"]:
            cid = c["key"]
            assert cid not in CAT
            CAT[cid] = c
            SRC[cid] = 9 if c["tier"] == "Primary" else stage
assert len(CAT) == 131
T = pd.read_table(G / "units.tsv.gz", dtype=str, keep_default_na=False)
for col in ["sid", "dn", "dm", "depth", "n", "age_num", "id"]:
    T[col] = pd.to_numeric(T[col], errors="coerce")


def table(cid, counts=True):
    stage = SRC[cid]
    if stage == 9:
        p, dx = cid.split("__")
        t = T[(T.p == p) & (T.dx.isin(["Ref", dx]))].copy()
        t["row"] = t.id
        t["group"] = (t.dx == dx).astype(int)
        t["n"] = t.dn
        mat, genes = orig.mat(p) if counts else (None, None)
    else:
        folder = (D27 if stage == 27 else D / f"restore{stage}") / "matrices" / cid
        t = pd.read_table(folder / "strata.tsv", dtype={"donor": str}, keep_default_na=False)
        t["dn"] = t.n
        t["dx"] = np.where(t.group == 1, "case", "Ref")
        mat = sp.load_npz(folder / "pb.npz").tocsr() if counts else None
        genes = (
            pd.read_table(folder / "genes.tsv", dtype=str, keep_default_na=False).gene.values
            if counts
            else None
        )
    assert t[t.cluster == "Total"].n.sum() == CAT[cid]["profiles"], cid
    if counts:
        assert np.array_equal(mat[t.row].sum(1).A1, t.depth)
    return t, mat, genes


def labelmap(i):
    result = {}
    for r in g.rows(i, "subtype"):
        keys = sorted(r["keys"])
        cluster = "_".join(keys)
        assert len(set(k.split(".")[0] for k in keys)) == 1
        for k in keys:
            result[k] = (cluster, r["label"], keys)
    return result


def fit(cid):
    c = CAT[cid]
    i = int(c["id"])
    subset = labelmap(i)
    t, M, genes = table(cid)
    out = []
    for r in c["models"]:
        if r["level"] == "subtype" and len(subset[r["cluster"]][2]) > 1:
            continue
        out.append(
            dict(
                id=i,
                cid=cid,
                key=r["key"],
                cluster=r["cluster"],
                label=subset[r["cluster"]][1] if r["level"] == "subtype" else r["label"],
                level=r["level"],
                paired=int(c["paired"]),
                is_discovery=SRC[cid] == 9,
                n_case=r["n_case"],
                n_ref=r["n_ref"],
                profiles=r["profiles"],
                refit=0,
                adjustment=r["adjustment"],
            )
        )
    for r in g.rows(i, "subtype"):
        cl, lab, keys = subset[r["keys"][0]]
        if len(keys) == 1:
            continue
        x = t[t.cluster.isin(keys)].copy()
        if x.empty:
            continue
        j, bid = np.unique(x.sid, return_inverse=True)
        op = sp.csr_matrix((np.ones(len(x), "i8"), (bid, x.row.values)), shape=(len(j), M.shape[0]))
        mat = op @ M
        a = x.drop_duplicates("sid").set_index("sid").loc[j].copy()
        a["n"] = a["dn"] = x.groupby("sid").n.sum()
        a["depth"] = x.groupby("sid").depth.sum()
        assert np.array_equal(mat.sum(1).A1, a.depth)
        a["ix"] = np.arange(len(a))
        a = orig.eligible(a.reset_index())
        if SRC[cid] == 9:
            b = orig.prep(a, cid.split("__")[1])
            if b is None:
                continue
            a, X, _ = b
            adj = ",".join(X.columns)
        else:
            if c["paired"]:
                a = a[a.donor.isin(a.donor.value_counts().loc[lambda s: s == 2].index)]
            if min(a.group.sum(), len(a) - a.group.sum()) < (5 if c["paired"] else 3):
                continue
            a = a.sort_values(["group", "donor"]).reset_index(drop=True)
            X = pd.DataFrame(dict(intercept=np.ones(len(a)), case=a.group))
            if c["paired"]:
                X = pd.concat(
                    [X, pd.get_dummies(a.donor, drop_first=True, dtype=int, prefix="block")], axis=1
                )
            adj = "Paired donor" if c["paired"] else "Unadjusted"
        assert a.donor.nunique() * (2 if c["paired"] else 1) == len(a)
        assert (X.case.values == a.group.values).all() and np.linalg.matrix_rank(
            X.values
        ) == X.shape[1]
        assert len(X) - X.shape[1] >= 4
        key = cid + "__" + cl
        m = mat[a.ix].toarray()
        assert np.min(m) >= 0 and np.max(m) < 2**31
        m.astype("<i4").tofile(save / (key + ".bin"))
        pd.DataFrame(dict(gene=genes)).to_csv(save / (key + ".gene"), sep="\t", index=False)
        orig.write(X, save / (key + ".design"))
        orig.write(a[["sid", "donor", "group", "dx", "dn", "depth"]], save / (key + ".donors"))
        nc = int(a.group.sum())
        nr = len(a) - nc
        out.append(
            dict(
                id=i,
                cid=cid,
                key=key,
                cluster=cl,
                label=lab,
                level="subtype",
                paired=int(c["paired"]),
                is_discovery=True,
                n_case=nc,
                n_ref=nr,
                profiles=int(a.dn.sum()),
                refit=1,
                adjustment=adj,
            )
        )
    assert len(set((s["label"], s["level"]) for s in out)) == len(out)
    return out


if __name__ == "__main__":
    os.umask(0o077)
    save.mkdir(exist_ok=True)
    with multiprocessing.get_context("fork").Pool(10) as pool:
        result = []
        for j, rows in enumerate(pool.imap_unordered(fit, CAT), 1):
            result += rows
            print(j, rows[0]["cid"], len(rows), flush=True)
    models = pd.DataFrame(result).sort_values(["cid", "key"])
    assert models.key.is_unique
    orig.write(models, D / "models.tsv")
    orig.write(models[models.refit == 1], D / "refits.tsv")
    print(len(models), models.refit.sum())
