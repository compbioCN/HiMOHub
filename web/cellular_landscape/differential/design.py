"""Assemble donor-pseudobulk contrasts. Aggregate only the confirmed reference atlas named strata."""

from pathlib import Path
import os, json
import numpy as np, pandas as pd
from scipy import sparse as sp, stats

D = Path(__file__).resolve().parent
H = D.parents[1]
G = H / "program_discovery/discovery"
S = H / "multiomics/perstudy"
A = H / "reference_atlas"


def read(p):
    return pd.read_table(p, dtype=str, keep_default_na=False)


def write(t, p):
    t.to_csv(p, index=False, sep="\t", float_format="%.13g")


I = pd.read_table(S / "audit.tsv", index_col="project")
units = read(S / "units.tsv").set_index("unit")
lineages = read(A / "release/lineages.tsv").set_index("lineage").label.to_dict()
clust = read(H / "multiomics/portal/derived/clusters.tsv").set_index("cluster")


def level(k):
    return "all" if k == "Total" else "subtype" if "." in k else "class"


def label(k):
    return (
        "All named profiles"
        if k == "Total"
        else lineages[k]
        if "." not in k
        else clust.at[k, "name"]
        + (" (" + k + ")" if clust.name.eq(clust.at[k, "name"]).sum() > 1 else "")
    )


dxlabels = {
    "01.01": "Rheumatoid arthritis",
    "01.02": "Systemic lupus erythematosus",
    "01.04": "Sjögren disease",
    "01.07": "Juvenile dermatomyositis",
    "01.05": "Systemic sclerosis",
    "02.01": "Crohn disease",
    "02.02": "Ulcerative colitis",
    "02.06": "MASLD / MASH",
    "03.02": "COPD",
    "03.04": "Cystic fibrosis",
    "03.05": "Chronic rhinitis",
    "04.01": "Multiple sclerosis",
    "04.03": "Alzheimer disease",
    "04.04": "Parkinson disease",
    "05.01": "Atherosclerotic cardiovascular disease",
    "06.02": "Atopic dermatitis",
    "08.01": "Periodontitis",
    "09.01": "Sepsis",
    "02.09": "Celiac disease",
    "06.01": "Psoriasis",
}
gene_labels = read(A / "core/genes.tsv").gene.to_numpy()


def classify(i, a):
    a = a.copy()
    if i in [42, 88]:
        key = "condition" if i == 42 else "diagnosis"
        obs = []
        for u in a.unit.unique():
            p = (A / units.at[u, "matrix"]).parent / "obs.tsv.gz"
            obs.append(
                pd.read_table(
                    p, usecols=["donor", key], dtype=str, keep_default_na=False
                ).drop_duplicates()
            )
        obs = pd.concat(obs).drop_duplicates()
        assert not obs.donor.duplicated().any()
        z = a.donor.map(obs.set_index("donor")[key])
    elif i in [45, 47, 49, 52, 54, 55, 56, 59, 60, 67, 70, 82]:
        z = a.unit.map(
            {
                u: json.load(open((A / units.at[u, "matrix"]).parent / "meta.json"))["method"][
                    "source_label"
                ]
                for u in a.unit.unique()
            }
        )
    else:
        z = a.disease
    a["source_label"] = z
    return a


def extra(a):
    i = int(a.id.iloc[0])
    a = classify(i, a)
    case = a.reference_class.eq("case")
    ref = a.reference_class.eq("control")

    def add(code, user, ctrl, yes, no, paired=False, site="", evidence="Source donor groups"):
        if paired:
            donors = set(a[yes].donor) & set(a[no].donor)
            yes = yes & a.donor.isin(donors)
            no = no & a.donor.isin(donors)
        else:
            donors = set(a[yes].donor) & set(a[no].donor)
            yes = yes & ~a.donor.isin(donors)
            no = no & ~a.donor.isin(donors)
        if min(a[yes].donor.nunique(), a[no].donor.nunique()) < (5 if paired else 3):
            return
        assert not (yes & no).any()
        vals = a[yes | no].copy()
        vals["group"] = yes[yes | no].astype(int)
        vals["sid"] = vals.groupby(["group", "donor"], sort=True).ngroup()
        e = dict(code=code, case=user, ref=ctrl, paired=paired, site=site, evidence=evidence)
        yield e, vals

    if i in [10, 18]:
        # The blood annotation reflects clinical status, not histology of a blood draw.
        yield from add(
            "CDstatus",
            "Crohn disease · inflamed",
            "Crohn disease · uninflamed",
            case & a.inflammation.eq("inflamed"),
            case & a.inflammation.eq("uninflamed"),
            evidence="Clinical inflammation status in Crohn disease",
        )
    elif i == 11:
        yield from add(
            "ARI", "ACPA+ at risk", "Study controls", a.reference_class.eq("at_risk"), ref
        )
        yield from add(
            "ERA",
            "ACPA+ early rheumatoid arthritis",
            "ACPA+ at risk",
            case,
            a.reference_class.eq("at_risk"),
        )
    elif i == 68:
        for dx in ["02.01", "02.02"]:
            for j, site in enumerate(sorted(a.site.unique())):
                c = a.diagnosis_code.eq(dx) & a.site.eq(site) & case
                yield from add(
                    "TX" + dx.replace(".", "") + str(j),
                    dxlabels[dx] + " post-treatment",
                    dxlabels[dx] + " baseline",
                    c & a.treatment.eq("Post"),
                    c & a.treatment.eq("Pre"),
                    True,
                    site.replace("_", " "),
                    "GEO GSE282122 · same donor, diagnosis and biopsy site",
                )
    elif i == 43:
        for j, site in enumerate(
            [
                "chronic_active_MS_lesion_edge",
                "chronic_inactive_MS_lesion_edge",
                "MS_periplaque_white_matter",
            ]
        ):
            yield from add(
                "MS" + str(j),
                site.replace("_", " "),
                "Control white matter",
                case & a.site.eq(site),
                ref & a.site.eq("control_white_matter"),
            )
    elif i in [42, 45, 56, 67, 70, 82, 88]:
        cases = sorted(a[case].source_label.unique())
        assert all(cases)
        for j, v in enumerate(cases):
            yield from add(
                "group" + str(j),
                v,
                "Study controls",
                case & a.source_label.eq(v),
                ref,
                evidence="Original subgroup labels",
            )
        if len(cases) == 2:
            yield from add(
                "subgroups",
                cases[1],
                cases[0],
                case & a.source_label.eq(cases[1]),
                case & a.source_label.eq(cases[0]),
                evidence="Original subgroup labels",
            )
    elif i in [47, 49, 52, 54, 55, 59, 60]:
        v = list(a[case].source_label.unique())
        if len(v) == 1 and v[0]:
            yield from add(
                "case", v[0], "Study controls", case, ref, evidence="Source sample attributes"
            )
    elif i in [48, 64, 66, 69, 75]:
        v = {
            48: "Psoriasis",
            64: "Endometriosis",
            66: "Systemic sclerosis",
            69: "Multiple sclerosis",
            75: "Systemic sclerosis",
        }[i]
        yield from add(
            "case", v, "Study controls", case, ref, evidence="Source arm and project labels"
        )
    else:
        for dx in sorted(set(a[case].diagnosis_code) & set(dxlabels)):
            yield from add(
                "dx" + dx.replace(".", ""),
                "NASH" if i == 29 else dxlabels[dx],
                "Study controls",
                case & a.diagnosis_code.eq(dx),
                ref,
            )


def join_matrix(a, covered):
    tabs = []
    for u, t in a.groupby("unit"):
        M = sp.load_npz(G / "pseudobulk" / (u + ".npz")).tocsr()
        mat = M[t.unit_row.astype(int).values].astype(np.int64)
        assert np.array_equal(mat.sum(1).A1, t.mapped.astype(int).values)
        tabs.append(mat)
    x = pd.concat([u for _, u in a.groupby("unit")], ignore_index=True)
    cov = (
        covered[x.measurement_id.astype(int).unique()].sum(axis=0).A1 == x.measurement_id.nunique()
    )
    cols = gene_labels[cov]
    xmat = sp.vstack(tabs, format="csr")[:, cov]
    group = pd.DataFrame(
        {
            "sid": np.tile(x.sid, 3),
            "cluster": np.r_[x.cluster.values, x.lineage.values, np.full(len(x), "Total")],
            "n": np.tile(x.n, 3),
        }
    )
    grp = group.groupby(["sid", "cluster"])
    s = sp.csr_matrix(
        (np.ones(len(group), dtype=np.int64), (grp.ngroup().values, np.tile(np.arange(len(x)), 3))),
        shape=(grp.ngroups, len(x)),
    )
    m = grp.n.sum().reset_index()
    y = (s @ xmat).tocsr()
    m["depth"] = y.sum(1).A1
    m["row"] = np.arange(len(m))
    assert m[m.cluster.eq("Total")].n.sum() == a.n.sum()
    return m, y, cols


def extend(data):
    cover = sp.load_npz(A / "release/measured_genes.npz").astype(np.int32)
    cover.eliminate_zeros()
    skip = (set(range(1, 42)) - {10, 11, 12, 18, 27, 29}) | {259}
    tmp = D / "matrices"
    tmp.mkdir(exist_ok=True)
    rows = []
    plans = []
    candidates = data[
        ~data.id.isin(skip)
        & data.donor.ne("")
        & data.tissue.ne("")
        & data.scale.eq("counts")
        & data.treatment.ne("Post")
        | ((data.id == 68) & data.donor.ne("") & data.scale.eq("counts"))
    ].copy()
    for j, ((i, tissue, mode), a) in enumerate(candidates.groupby(["id", "tissue", "modality"])):
        if a.donor.nunique() < 6:
            continue
        for e, vals in extra(a):
            cid = "x%03d_%03d_%s" % (i, j, e["code"])
            part = tmp / cid
            part.mkdir(exist_ok=True)
            m, M, cols = join_matrix(vals, cover)
            meta = vals[["donor", "group", "sid"]].drop_duplicates().set_index("sid").sort_index()
            assert len(meta) == meta.index.nunique() and (
                e["paired"] or not meta.donor.duplicated().any()
            )
            m = m.join(meta, on="sid")
            write(m, part / "strata.tsv")
            sp.save_npz(part / "pb.npz", M.astype(np.int32), compressed=False)
            assert M.max() < 2**31
            write(pd.DataFrame({"gene": cols}), part / "genes.tsv")
            write(
                vals[
                    [
                        "sid",
                        "unit",
                        "unit_row",
                        "donor",
                        "source_label",
                        "site",
                        "treatment",
                        "inflammation",
                        "group",
                        "n",
                    ]
                ],
                part / "inputs.tsv",
            )
            n_case = meta.group.sum()
            n_ref = len(meta) - n_case
            plans.append(
                dict(
                    key=cid,
                    id=i,
                    tissue=tissue,
                    mode=mode,
                    n_case=n_case,
                    n_ref=n_ref,
                    profiles=vals.n.sum(),
                    block=a.block.iloc[0],
                    **e,
                )
            )
            for c, b in m[(m.n >= 20) & (m.depth >= 10000)].groupby("cluster"):
                if e["paired"]:
                    b = b[b.donor.isin(b.donor.value_counts().loc[lambda t: t.eq(2)].index)]
                    if len(b) < 10:
                        continue
                if min(b.group.sum(), len(b) - b.group.sum()) < 3:
                    continue
                rows.append(
                    dict(
                        cid=cid,
                        key=cid + "__" + c,
                        cluster=c,
                        n_case=b.group.sum(),
                        n_ref=len(b) - b.group.sum(),
                        paired=int(e["paired"]),
                        profiles=b.n.sum(),
                    )
                )
                # Sufficient pseudobulk rows and indexes in the same order for R.
                write(b[["row", "group", "donor", "sid"]], part / (c + ".donors"))
                mat = M[b.row].toarray()
                mat.astype("<i4").tofile(part / (c + ".bin"))
            print(cid, tissue, mode, e["case"], e["ref"], n_case, n_ref, len(rows), flush=True)
    write(pd.DataFrame(rows), D / "extra_models.tsv")
    write(pd.DataFrame(plans), D / "extra_contrasts.tsv")


def readall():
    a = read(G / "strata.tsv.gz")
    a.n = a.n.astype(int)
    assert a.n.sum() == 23031807 and a.groupby("project").n.sum().sort_index().equals(
        I.profiles.sort_index()
    )
    a["id"] = a.project.map(I.id)
    return a


if __name__ == "__main__":
    extend(readall())
