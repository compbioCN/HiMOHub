"""Donor-level abundance and gene effect index for newly resolved diagnosis comparisons."""

from groups42 import *
import scipy.stats as st
import pandas as pd
from differential import service as de
from collections import defaultdict


def test(i, c):
    info = sc.info(i)["fields"]
    with np.load(S / "qc" / f"{i}.npz") as f:
        donors = f["donor"]
    with np.load(R / f"{i}.npz") as f:
        diag = f["diagnosis"]
    lab = json.loads((R / "groups.json").read_text())[str(i)]["diagnosis"]["labels"]
    case, ref = lab.index(c["case"]), lab.index(c["ref"])
    with np.load(sc.path(i) / "layout.npz") as f:
        site = np.array([r["label"] == c["tissue"] for r in info["tissue"]])[f["tissue"]]
        tech = np.array([r["label"] == c["mode"] for r in info["modality"]])[f["modality"]]
        sub = f["subtype"]
        lin = f["lineage"]
    mask = site & tech & (donors > 0) & np.isin(diag, [case, ref])
    d = donors[mask]
    first = np.unique(d[diag[mask] == case])
    second = np.unique(d[diag[mask] == ref])
    assert not set(first) & set(second)
    assert (len(first), len(second)) == (c["n_case"], c["n_ref"])
    assert mask.sum() == c["profiles"], (c["key"], mask.sum(), c["profiles"])
    labels = {
        r["lineage"]: r["label"]
        for r in csv.DictReader(
            open(D.parent / "HiMOHub_step8/release/lineages.tsv"), delimiter="\t"
        )
    }
    nc = int(d.max())
    lines = counts(d, lin[mask], nc, len(info["lineage"]))
    subs = counts(d, sub[mask], nc, len(info["subtype"]))
    assert np.array_equal(lines.sum(1), subs.sum(1))
    out = []
    first_cell = np.unique(sub, return_index=True)[1]
    for lev, mat in [("lineage", lines), ("subtype", subs)]:
        for j, label in enumerate(info[lev]):
            num = mat[:, j]
            if lev == "lineage":
                codes = {
                    r["key"].split(".")[0]
                    for n, r in enumerate(info["subtype"])
                    if lin[first_cell[n]] == j
                }
                assert len(codes) == 1
                key = next(iter(codes))
                denom = lines.sum(1)
                parent = "All named profiles"
            else:
                key = label["key"]
                ind = np.unique(lin[sub == j])
                assert len(ind) == 1
                denom = lines[:, ind[0]]
                parent = labels[key.split(".")[0]]
            assert np.all(num <= denom)
            left = first[denom[first - 1] >= 100] - 1
            right = second[denom[second - 1] >= 100] - 1
            if min(len(left), len(right)) < 3 or (num[np.r_[left, right]] >= 5).sum() < 5:
                continue
            x = num[left] / denom[left] * 100
            y = num[right] / denom[right] * 100
            if x.var() + y.var() == 0:
                continue
            t = st.ttest_ind(x, y, equal_var=False)
            ci = t.confidence_interval()
            out.append(
                dict(
                    cluster=key,
                    label=label["label"],
                    level="class" if lev == "lineage" else lev,
                    n_case=len(left),
                    n_ref=len(right),
                    case_mean=float(x.mean()),
                    ref_mean=float(y.mean()),
                    effect=float(x.mean() - y.mean()),
                    lo=float(ci.low),
                    hi=float(ci.high),
                    p=float(t.pvalue),
                    q=None,
                    denominator=parent,
                    method="Welch t test",
                    small=min(len(left), len(right)) < 5,
                )
            )
    for r, q in zip(out, st.false_discovery_control([r["p"] for r in out])):
        r["q"] = float(q)
    return sorted(out, key=lambda a: (a["q"], a["p"]))


def run():
    data = json.loads((D / "newde/models.json").read_text())
    extra = dict(projects=[], abundance={}, ids=list(data))
    allrows = []
    indices = []
    models = []
    catalog = json.loads((D.parent / "HiMOHub_step30/index/catalog.json").read_text())
    for k, cts in data.items():
        i = int(k)
        project = sc._STUDIES[i]["project"]
        assert not de.getdata()["projects"][k]["contrasts"]
        for c in cts:
            a = test(i, c)
            c.update(prop_n=len(a), prop_hits=sum(r["q"] < 0.05 for r in a))
            extra["abundance"][c["key"]] = a
            allrows.extend(
                dict(project=project, contrast=c["key"], case=c["case"], reference=c["ref"], **x)
                for x in a
            )
            print(
                i,
                c["key"],
                c["n_case"],
                c["n_ref"],
                c["profiles"],
                len(c["models"]),
                len(a),
                c["prop_hits"],
            )
            for m in c["models"]:
                table = pd.read_table(
                    D / "newde/tests" / (m["key"] + ".de.tsv.gz"),
                    quoting=csv.QUOTE_NONE,
                    keep_default_na=False,
                )
                assert len(table) == m["genes"] and not table.gene.duplicated().any()
                assert np.allclose(
                    st.false_discovery_control(table["P.Value"]),
                    table["adj.P.Val"],
                    rtol=2e-5,
                    atol=1.0e-12,
                )
                assert int(sum(table["adj.P.Val"] < 0.05)) == m["hits"]
                indices.append(
                    pd.DataFrame(
                        {
                            "gene": table.gene.str.upper(),
                            "idx": len(models),
                            "effect": table.logFC,
                            "lo": table["CI.L"],
                            "hi": table["CI.R"],
                            "p": table["P.Value"],
                            "q": table["adj.P.Val"],
                        }
                    )
                )
                models.append(
                    dict(
                        project=project,
                        idx=catalog["studies"][i]["idx"],
                        **{
                            v: c[v]
                            for v in [
                                "title",
                                "case",
                                "ref",
                                "tissue",
                                "mode",
                                "source",
                                "tier",
                                "paired",
                            ]
                        },
                        **m,
                    )
                )
        extra["projects"].append(
            dict(
                id=i,
                project=project,
                contrasts=cts,
                models=sum(len(c["models"]) for c in cts),
                genes=sum(m["genes"] for c in cts for m in c["models"]),
                proportions=sum(c["prop_n"] for c in cts),
                reason="",
                status="available",
                matched_donors=max(c["n_donors"] for c in cts),
                minimum_arm=max(min(c["n_case"], c["n_ref"]) for c in cts),
            )
        )
    pd.DataFrame(allrows).to_csv(D / "audit/abundance.tsv", sep="\t", index=False)
    pd.DataFrame(models).to_csv(D / "audit/genes.tsv", sep="\t", index=False)
    combined = pd.concat(indices, ignore_index=True).sort_values("gene")
    genes, start = np.unique(combined.gene, return_index=True)
    np.savez(
        OUT / "effect.npz",
        genes=genes.astype("U"),
        start=np.append(start, len(combined)),
        idx=combined.idx.to_numpy(),
        values=combined[["effect", "lo", "hi", "p", "q"]].to_numpy(),
    )
    extra["models"] = models
    (D / "clinical/additional.json").write_text(json.dumps(extra, allow_nan=False))


if __name__ == "__main__":
    run()
