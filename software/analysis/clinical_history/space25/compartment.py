"""Within-compartment and marker-restricted estimates. Sensitivity analyses in the discovery tissue."""

from fit import *


def calc():
    rows = []
    dct = pd.read_pickle(Q / "samples.pkl").set_index("i")
    x = pd.read_pickle(Q / "xen.pkl")
    renal = pd.read_pickle(K / "renal_cells.pkl.gz")
    qc = pd.read_table(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    omit = set(qc.loc[qc.participant_labels > 1, "unit"])
    it = [ix for u, ix in renal.groupby("unit").indices.items() if u not in omit]
    for i, ix in zip(sorted(dct.query("organ=='Kidney'").index), it, strict=True):
        rec, f, xy, depth, region, a, N, r, dist, m, t = pd.read_pickle(Q / f"graph{i}.pkl")
        y = x.iloc[ix[a]]
        assert np.array_equal(y.CD74, m.CD74)
        assert np.array_equal(renal.iloc[ix].umi, depth)
        # Positive endothelial markers and exclusion of detected myeloid lineage transcripts.
        ec = y[["PECAM1", "KDR", "FLT1"]].sum(1).to_numpy() > 0
        no_my = y[["C1QB", "C1QC", "TYROBP", "FCER1G", "CSF1R"]].sum(1).to_numpy() == 0
        other = region[a] == "Other"
        peri = region[a] == "Peri"
        glom = region[a] == "Glom"
        keys = ["CD74", "SELP", "SELE"]
        types = ["C1Q Mac", "Myeloid", "T cells", "Fibroblasts"]
        Y = t[types].to_numpy(float)
        delta = 100 * (Y[N[:, :12]].mean(1) - Y[N[:, 24:]].mean(1))
        depth0 = np.log1p(depth[a])
        for s, j in [
            ("Endothelial RNA", ec),
            ("No myeloid RNA", no_my),
            ("Both filters", ec & no_my),
            ("Glomerular", glom),
            ("Periglomerular", peri),
            ("Other", other),
        ]:
            if j.sum() < 40:
                continue
            A = np.column_stack(
                [
                    np.ones(len(a)),
                    encode(f[a]),
                    encode(region[a]),
                    depth0,
                    depth0**2,
                    np.log(dist[:, 11]),
                    np.log(dist[:, 59]),
                    np.log(r),
                ]
            )[j]
            Z = m[keys].to_numpy()[j] > 0
            D = Z - A @ np.linalg.lstsq(A, Z, rcond=None)[0]
            for ii, k in enumerate(keys):
                v = Z[:, ii].sum()
                if min(v, len(Z) - v) < 20 or np.sum(D[:, ii] ** 2) < 1e-5:
                    continue
                b = D[:, ii] @ delta[j] / np.sum(D[:, ii] ** 2)
                for l, name in enumerate(types):
                    rows.append([rec["group"], i, k, name, s, len(Z), v, b[l]])
    x = pd.DataFrame(rows, columns="group idx marker partner stratum centers marked beta".split())
    x.to_pickle(Q / "compartment.pkl")


def report():
    z = pd.read_pickle(Q / "compartment.pkl")
    rows = []
    for k, v in z.groupby(["group", "marker", "partner", "stratum"]):
        if len(v) < 5 or v.beta.std() < 1e-8:
            continue
        rows.append([*k, v.centers.sum(), v.marked.sum(), *test(v.beta)])
    x = save(
        pd.DataFrame(
            rows,
            columns="group marker partner stratum centers marked units higher beta lo hi p".split(),
        ),
        "compartment",
        ["group"],
    )
    print(
        x.query("group=='Disease' and marker=='CD74' and partner=='C1Q Mac'")
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    calc()
    report()
