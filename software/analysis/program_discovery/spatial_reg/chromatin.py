from support import *

p = paths().set_index("file_id")
ref = read(E / "extended/tables/reference38.tsv")
ref = (
    ref[ref.chr.str.fullmatch("chr([0-9]+|X|Y)") & ref.symbol.notna()]
    .sort_values(["chr", "tss", "gene_id"])
    .drop_duplicates("symbol")
)
ref = ref.drop_duplicates(["chr", "tss"])


def near(coords):
    near = pd.merge_asof(
        coords.sort_values("mid"),
        ref.sort_values("tss"),
        by="chr",
        left_on="mid",
        right_on="tss",
        direction="nearest",
    )
    near["distance"] = near.mid - near.tss
    return near


def peaks(names):
    co = pd.Series(names).str.split("[:_-]", regex=True, expand=True)
    co["mid"] = (co[1].astype(int) + co[2].astype(int)) // 2
    co["chr"] = co[0].str.lower().str.replace("chrx", "chrX").str.replace("chry", "chrY")
    return co[["chr", "mid"]]


def joint():
    u = read(R / "units.tsv")
    data = []
    tab = []
    with h5py.File(R / "HiMOHub.h5ad") as f:
        t = read(E / "extended/tables/multiome_atac.tsv").query("filtered==1")
        for a in t.merge(u, on=["file_id", "project"]).itertuples():
            line = "MonoMac" if a.project.endswith("277496") else "T"
            m0 = mask(a.start, a.stop)
            if not len(m0):
                continue
            m0 = m0[ob(f["obs"], "lineage", a.start, a.stop, m0) == line]
            if not len(m0):
                continue
            ids = f["obs/row"][a.start : a.stop][m0]
            with h5py.File(io.BytesIO(Path(p.loc[a.file_id, "path"]).read_bytes())) as j:
                m = j["matrix"]
                z = sparse.csr_matrix(
                    (m["data"][:], m["indices"][:], m["indptr"][:]),
                    shape=tuple(m["shape"][:][::-1]),
                )[ids]
                z.sum_duplicates()
                z.eliminate_zeros()
                ix = m["features/feature_type"][:] == b"Peaks"
                names = m["features/name"].asstr()[:]
                rn = z[:, ~ix]
                at = z[:, ix]
                check = sparse.load_npz(R.parent / a.matrix).tocsr()[
                    f["obs/source_index"][a.start : a.stop][m0]
                ]
                assert (rn != check).nnz == 0
                use = (
                    (rn.sum(1).A1 >= 500)
                    & (at.sum(1).A1 >= 500)
                    & (np.diff(rn.indptr) >= 200)
                    & (np.diff(at.indptr) >= 200)
                )
                print(a.sample, a.arm, line, use.sum(), names[ix][:2])
                if not sum(use):
                    continue
                r = (
                    pd.DataFrame(dict(gene=names[~ix], RNA=rn[use].sum(0).A1))
                    .groupby("gene")
                    .RNA.sum()
                )
                co = peaks(names[ix])
                co["ATAC"] = at[use].sum(0).A1
                n = near(co)
                for w in [500, 1000, 2000, 5000]:
                    k = (
                        n[abs(n.distance) <= w]
                        .groupby("symbol")
                        .ATAC.agg(["sum", "size"])
                        .rename(columns={"sum": "ATAC", "size": "peaks"})
                    )
                    k = k.join(r, how="inner").rename_axis("gene").reset_index()
                    k["RNA_log"] = np.log2(1 + 1e6 * k.RNA / r.sum())
                    k["ATAC_log"] = np.log2(1 + 1e6 * k.ATAC / co.ATAC.sum())
                    data.append(
                        k.assign(
                            project=a.project,
                            sample=a.sample,
                            arm=a.arm,
                            lineage=line,
                            n=sum(use),
                            window=w,
                        )
                    )
                    tab.append(
                        [
                            a.project,
                            a.sample,
                            a.arm,
                            line,
                            sum(use),
                            w,
                            len(k),
                            st.spearmanr(k.RNA, k.ATAC).statistic,
                        ]
                    )
    save(
        pd.DataFrame(tab, columns="project sample arm lineage cells window genes rho".split()),
        "atac_correlation",
    )
    all = pd.concat(data)
    save(all, "atac_joint")
    chosen = all.query('window==2000 and lineage=="MonoMac"')
    assert chosen["sample"].nunique() == 5
    chosen = chosen.groupby("gene").filter(lambda x: len(x) == 5)
    mean = chosen.groupby(["gene", "arm"])[["RNA_log", "ATAC_log"]].mean()
    d = (mean.xs("case", level=1) - mean.xs("control", level=1)).reset_index()
    save(d, "atac_delta")
    print("delta", len(d), st.spearmanr(d.RNA_log, d.ATAC_log))


def chip():
    qc = []
    tables = []
    overlaps = []
    rng = np.random.default_rng(21)
    refdict = ref.set_index("symbol")
    t = load("atac_joint")
    at = t[t.lineage == "MonoMac"].groupby(["window", "gene"]).size().reset_index(name="ns")
    for a in p[p.name.str.contains("GSE294235_H3")].itertuples():
        mark = a.name.split("_")[1]
        tb = read(a.path)
        qc.append(
            [
                mark,
                len(tb),
                tb.PEAK_ID.nunique(),
                len(tb.drop_duplicates()),
                tb.PEAK_ID.duplicated().mean(),
            ]
        )
        uniq = tb.drop_duplicates()
        # Keep only intervals with a single unique value vector across all columns.
        uniq = uniq[~uniq.PEAK_ID.duplicated(keep=False)].reset_index(drop=True)
        nums = uniq.loc[:, uniq.columns.str.contains("_K1_")]
        nums = np.arcsinh(nums) / np.log(2)
        v1 = nums.loc[:, nums.columns.str.contains("_RA_")]
        v0 = nums.loc[:, nums.columns.str.contains("_HC_")]
        print(mark, qc[-1], len(nums), v1.shape, v0.shape)
        test = st.ttest_ind(v1, v0, axis=1, equal_var=False)
        df = peaks(uniq.PEAK_ID)
        df["interval"] = uniq.PEAK_ID
        df["effect"] = v1.mean(axis=1) - v0.mean(axis=1)
        df["mean"] = nums.mean(axis=1)
        df["p"] = np.nan_to_num(test.pvalue, nan=1.0)
        df["q"] = st.false_discovery_control(df.p)
        df["lo"], df["hi"] = test.confidence_interval()
        near0 = near(df)
        tables.append(near0.assign(mark=mark, n1=v1.shape[1], n0=v0.shape[1]))
        for w in at.window.unique():
            open0 = at.query("window==@w and ns==5").gene
            chi = near0[abs(near0.distance) <= w].symbol.unique()
            mat = ref[["chr", "symbol", "tss"]].copy()
            mat["ATAC"] = mat.symbol.isin(open0)
            mat["ChIP"] = mat.symbol.isin(chi)
            mat["block"] = mat.tss // 5000000
            # Conditional permutation of positive gene labels within 5 Mb bins, equivalent to independent hypergeometric draws.
            blk = mat.groupby(["chr", "block"]).agg(
                n=("symbol", "size"), a=("ATAC", "sum"), c=("ChIP", "sum")
            )
            null = sum((rng.hypergeometric(b.a, b.n - b.a, b.c, 2000) for b in blk.itertuples()))
            obs = (mat.ATAC & mat.ChIP).sum()
            overlaps.append(
                [
                    mark,
                    w,
                    len(open0),
                    len(chi),
                    obs,
                    null.mean(),
                    *np.quantile(null, [0.025, 0.975]),
                    (1 + sum(null >= obs)) / 2001,
                ]
            )
    print(overlaps)
    save(
        pd.DataFrame(overlaps, columns="mark window ATAC ChIP obs expected lo hi p".split()),
        "peak_overlap",
    )
    save(
        pd.DataFrame(qc, columns="mark raw unique_interval unique_vector repeat_fraction".split()),
        "chip_qc",
    )
    save(pd.concat(tables), "chip_tests")


if __name__ == "__main__":
    if "chip" not in sys.argv:
        joint()
    chip()
