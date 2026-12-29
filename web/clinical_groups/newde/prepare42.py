"""Stratify exact count strata after independently checking named cell, donor and diagnostic assignments."""

from pathlib import Path
import numpy as np, pandas as pd, h5py, json, sys, re, csv
import scipy.sparse as sp

D = Path(__file__).resolve().parent
H = D.parents[1]
A = H / "reference_atlas/release"
P = H / "cellular_landscape"
R = D.parent / "recovery"
sys.path.insert(0, str(P / "differential"))
from design import join_matrix, write, label, level

plans = {
    92: ("Coeliac", "control", ["duodenum"]),
    51: ("CD", "control", ["ileum", "colon"]),
    58: ("COPD", "Control", ["lung"]),
    63: ("rheumatoid arthritis", "osteoarthritis", ["synovium"]),
    76: ("NASH", "NAFLD", ["liver"]),
    90: ("Active SJIA", "Inactive SJIA", ["PBMC"]),
}


def sample_code(i, r):
    c = dict(k.split(": ", 1) for k in json.loads(r["chr"]) if ": " in k)
    name = r["label"]
    if i == 51:
        return c["patient"]
    if i == 58:
        return name.split(",")[0]
    if i == 63:
        return re.search(r": ((?:RA|OA)\d+)B \(GEX\)", name)[1]
    if i == 76:
        return c["patient id"]
    if i == 90:
        return re.search(r"ID (\d+)", name)[1]
    if i == 92:
        return re.sub("_rep2$", "", c["subject id"])
    raise ValueError(i)


def geo_records():
    """Cross-check aliases directly against the local GEO archive without saving identifiers."""
    sys.path.insert(0, str(R))
    from audit import allunits, get_geo, link

    geo = get_geo()
    for i in plans:
        for u in allunits[i]:
            if u["source"] == "incoming":
                continue
            item = link(u, geo)
            if item:
                yield dict(
                    id=i,
                    index=u["local"],
                    kept=u["keep"],
                    label=item["title"],
                    chr=item["characteristics_json"],
                )


def prepare():
    j = json.loads((R / "groups.json").read_text())
    old = json.loads((P / "differential/catalog.json").read_text())["projects"]
    geo = list(geo_records())
    named = np.load(A / "analysis_rows.npy", mmap_mode="r")
    f = h5py.File(A / "HiMOHub.h5ad")
    cover = sp.load_npz(A / "measured_genes.npz").astype(np.int32)
    cover.eliminate_zeros()
    keys = ["unit", "tissue", "modality", "lineage", "cluster", "donor", "scale"]
    st = pd.read_table(
        H / "program_discovery/discovery/strata.tsv.gz", keep_default_na=False, dtype=str
    )
    assert st.n.astype(int).sum() == len(named) == 23031807
    index = {}
    rows = []
    checks = []
    for i, (case, ref, sites) in plans.items():
        study = old[str(i)]
        project = study["project"]
        a = np.load(P / f"perstudy/data/{i}/cell.npz")
        b = np.load(H / f"backend/sc30/qc/{i}.npz")["donor"]
        dx = np.load(R / f"{i}.npz")["diagnosis"]
        meta = j[str(i)]["diagnosis"]
        r = a["row"]
        ix = np.load(P / f"study/index/{i}/verified.npy")
        assert np.array_equal(named[ix], r)
        assert np.all(np.diff(r) > 0) and len(b) == len(dx) == len(r) == study["profiles"]
        cc = {}
        for k in keys:
            obs = f["obs/" + k]
            codes = obs["codes"][r[0] : r[-1] + 1][r - r[0]]
            if k in a:
                assert np.array_equal(a[k], codes)
            cc[k] = obs["categories"].asstr()[:][codes]
        assert (f["obs/project/codes"][r[0] : r[-1] + 1][r - r[0]] == i).all()
        t = pd.DataFrame(cc)
        t["d"] = b
        t["dx"] = np.array(meta["labels"])[dx]
        assert (t.donor.eq("") == t.d.eq(0)).all()
        assert t[["donor", "d"]].drop_duplicates().shape[0] == t.donor.nunique() == t.d.nunique()
        assert not (t[t.d > 0].groupby("d").dx.nunique() > 1).any()
        assert t.groupby("unit").dx.nunique().max() == 1
        # Independent mapping from original GEO subject or title fields.
        seen = {}
        checked = 0
        for rr in geo:
            if int(rr["id"]) != i:
                continue
            ids = np.unique(b[int(rr["index"]) : int(rr["index"]) + int(rr["kept"])])
            assert len(ids) == 1
            donor = int(ids[0])
            if donor:
                val = sample_code(i, rr)
                assert val
                assert seen.setdefault(val, donor) == donor
                checked += int(rr["kept"])
        assert (
            len(seen) == len(set(seen.values())) == len(set(b[b > 0])) and checked == (b > 0).sum()
        )
        u = st[st.project.eq(project)].copy()
        u["n"] = u.n.astype(int)
        assert t.groupby(keys).size().equals(u.set_index(keys).n.sort_index())
        assert u.scale.eq("counts").all() and u.modality.eq("cell").all()
        u["donor"] = u.donor.map(t.drop_duplicates("donor").set_index("donor").d)
        u["dx"] = u.unit.map(t.drop_duplicates("unit").set_index("unit").dx)
        assert u.dx.notna().all() and u.donor.notna().all()
        u = u[(u.donor > 0) & u.dx.isin((case, ref))].copy()
        for site in sites:
            x = u[u.tissue.eq(site)].copy()
            cid = f"new{i}_{site.lower()}"
            x["group"] = x.dx.eq(case).astype(int)
            x["sid"] = x.groupby(["group", "donor"], sort=True).ngroup()
            donors = x[["sid", "group", "donor"]].drop_duplicates().set_index("sid")
            assert not donors.donor.duplicated().any() and donors.index.is_unique
            nc = int(donors.group.sum())
            nr = len(donors) - nc
            assert min(nc, nr) >= 3
            z, M, genes = join_matrix(x, cover)
            assert M.data.min() >= 0 and M.data.max() < 2**31 and np.issubdtype(M.dtype, np.integer)
            z = z.join(donors, on="sid")
            path = D / "matrices" / cid
            path.mkdir(parents=True, exist_ok=True)
            write(pd.DataFrame({"gene": genes}), path / "genes.tsv")
            write(z, path / "strata.tsv")
            evidence = (
                meta["source"] + " · " + project.split("/")[-1] + " · independent donor codes"
            )
            if i == 63:
                evidence += " · linked synovial B-series libraries only"
            if i == 51:
                evidence += " · biopsies pooled within site and donor"
            rec = dict(
                key=cid,
                id=i,
                title=f"{site} · scRNA · {case} vs {ref}",
                case=case,
                ref=ref,
                tissue=site,
                mode="cell",
                n_case=nc,
                n_ref=nr,
                n_donors=nc + nr,
                paired=False,
                profiles=int(x.n.sum()),
                source=x.block.iloc[0],
                tier="Exploratory",
                evidence=evidence,
                small=min(nc, nr) < 5,
                models=[],
                prop_n=0,
                prop_hits=0,
            )
            index.setdefault(str(i), []).append(rec)
            for c, m in z.groupby("cluster", sort=True):
                keep = m[(m.n >= 20) & (m.depth >= 10000)]
                ca = int(keep.group.sum())
                co = len(keep) - ca
                checks.append(
                    dict(
                        contrast=cid,
                        cluster=c,
                        label=label(c),
                        n_case=ca,
                        n_ref=co,
                        eligible=int(min(ca, co) >= 3),
                        profiles=int(keep.n.sum()),
                        shared_genes=len(genes),
                    )
                )
                if min(ca, co) < 3:
                    continue
                rows.append(
                    dict(
                        cid=cid,
                        key=cid + "__" + c,
                        cluster=c,
                        n_case=ca,
                        n_ref=co,
                        paired=0,
                        profiles=int(keep.n.sum()),
                    )
                )
                write(keep[["row", "group", "donor", "sid"]], path / (c + ".donors"))
                M[keep.row].toarray().astype("<i4").tofile(path / (c + ".bin"))
            print(
                project,
                cid,
                case,
                nc,
                ref,
                nr,
                rec["profiles"],
                "profiles",
                len(genes),
                "genes",
                sum(a["cid"] == cid for a in rows),
                "eligible",
                flush=True,
            )
    f.close()
    write(pd.DataFrame(rows), D / "extra_models.tsv")
    write(pd.DataFrame(checks), D / "eligibility.tsv")
    (D / "plans.json").write_text(json.dumps(index, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    prepare()
