from publish_extra import *


def handle(k):
    f = tag({"ra": "5af10c", "skin": "8520a6", "nmo": "97a41f"}[k])
    if (outdir(f) / "READY").exists():
        return
    m = pd.read_csv(C / (k + ".meta"), sep="\t", dtype=str, keep_default_na=False)
    g = (C / (k + ".gene")).read_text().splitlines()
    x = sp.csr_matrix(
        tuple(np.fromfile(C / (k + "." + r), "<i4") for r in "xip"), shape=(len(m), len(g))
    )
    x.sum_duplicates()
    x.eliminate_zeros()
    assert np.array_equal(x.sum(1).A1, m.nCount_RNA.astype(int)) and np.array_equal(
        np.diff(x.indptr), m.nFeature_RNA.astype(int)
    )
    if k == "ra":
        assert m.patient.nunique() == 9 and set(m.treatment) == {"AT", "BT"}
        return prepare(
            f,
            x,
            g,
            "synovial fluid",
            don=m.patient,
            arm="case",
            label=m.celltype,
            disease="rheumatoid arthritis",
            dx="01.01",
            phase=m.treatment.map({"AT": "post", "BT": "baseline"}),
            drug=m.drug,
            method="RNA counts. Both visits are RA. Pair patient codes across treatment, no healthy comparator",
        )
    if k == "skin":
        cond = m.STATUS.str.replace("[0-9]+$", "", regex=True)
        ok = (
            cond.isin(["NML", "AD", "Pso"])
            & (m.chem == "v3")
            & (m.order == "post")
            & (m.spike.str.lower() == "yes")
            & (m["scDblFinder.class"] == "singlet")
        )
        assert m[ok].STATUS.nunique() == m[ok].donor.nunique()
        return prepare(
            f,
            x,
            g,
            "skin",
            don=m.STATUS,
            arm=cond.map({"NML": "control", "AD": "case", "Pso": "case"}),
            label=m.Ident2,
            disease=cond.map({"NML": "healthy", "AD": "atopic dermatitis", "Pso": "psoriasis"}),
            dx=cond.map({"NML": "06.01|06.02", "AD": "06.02", "Pso": "06.01"}),
            method="RNA counts only. AD, psoriasis and shared normal controls included once. Historical v3/post processing/spike-in restriction, author singlets only",
            valid=ok.to_numpy(),
        )
    if k == "nmo":
        assert m["orig.ident"].nunique() == 25
        return prepare(
            f,
            x,
            g,
            "PBMC",
            don=m["orig.ident"],
            arm="case",
            label=m.anno2,
            disease="neuromyelitis optica spectrum disorder",
            dx="04.02",
            method="ZIP member nmo25_pbmc.rds, 25 author subject codes, no comparator",
        )


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(
        3, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        list(pool.map(handle, ["ra", "skin", "nmo"]))
