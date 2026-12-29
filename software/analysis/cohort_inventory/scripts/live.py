from chunks import *
from concurrent.futures import ProcessPoolExecutor
import scipy.sparse as sp
import h5py


def value(ds):
    if isinstance(ds, h5py.Group):
        return np.asarray(ds["categories"].asstr()[:].tolist() + ["MISSING"], dtype=object)[
            ds["codes"][:]
        ]
    return ds.asstr()[:] if ds.dtype.kind in "SO" else ds[:]


def getids(o, key, job, z):
    v = lambda s: value(o[s])
    disease = v("disease")
    ix = (
        v("is_primary_data").astype(bool)
        & (v("tissue") == z["tissue"])
        & np.isin(disease, ["normal", z["case_label"]])
    )
    donors = v("donor_id")
    rule = z["selection"]
    arm = disease != "normal"
    namespace = z["source"]
    if key == "v1":
        if rule == "lesional":
            ix &= np.isin(v("disease_lesional"), ["Healthy", "Lesional"])
        if rule == "untreated":
            ix &= np.isin(v("treatment"), ["healthy", "untreated"])
        if rule == "cohort2":
            ix &= v("Processing_Cohort").astype(float) == 2.0
        if rule == "V1":
            ix &= v("visit") == "V1"
        if rule == "pbmc_v3":
            ix &= (v("design") == "PBMC") & (v("assay") == "10x 5' v3")
        if rule == "bronchus_v3":
            ix &= v("assay") == "10x 3' v3"
        if rule == "singlets":
            ix &= v("demux_doublet_call") == "SNG"
        if rule == "cortex":
            ix &= (
                (v("suspension_type") == "nucleus")
                & (v("Age") >= 24)
                & (v("Age") <= 73)
                & (v("sex") == "male")
            )
    else:
        namespace = {
            "Emp_immune": "emphysema",
            "Emp_nonimmune": "emphysema",
            "CD_LP": "TI",
            "CD_EP": "TI",
            "CD_stroma": "TI",
        }.get(job, z["source"])
        if job == "AD_paired":
            cond = v("disease_lesional")
            common = set(donors[ix & (cond == "Lesional")]) & set(
                donors[ix & (cond == "Non-lesional")]
            )
            ix &= (
                np.isin(donors, list(common))
                & np.isin(cond, ["Lesional", "Non-lesional"])
                & (disease == "atopic eczema")
            )
            donors = np.where(cond == "Lesional", donors + "_L", donors + "_NL")
        if job == "MYO_subtype":
            ix &= (disease == "myocarditis") & np.isin(
                v("Condition"), ["Post-COVID-19", "Non-COVID-19"]
            )
        if job in ("CD_LP", "CD_EP", "CD_stroma"):
            ix &= (v("assay") == "10x 3' v3") & np.isin(v("Type"), ["Heal", "Infl"])
        if job == "CD_paired":
            ix &= (v("study") == "Martin2019") & (v("donor_disease") == "CD")
            ix &= np.isin(donors, list(set(donors[ix & arm]) & set(donors[ix & (~arm)])))
            donors = np.where(arm, donors + "_L", donors + "_NL")
        if job in ("ADem_cortex", "Park_cortex"):
            low, high = (65, 95) if job == "ADem_cortex" else (72, 94)
            ix &= (v("Age") >= low) & (v("Age") <= high) & (v("suspension_type") == "nucleus")
            ix &= arm | (v("Control").astype(float) == 1)
        if job in ("CD_ibdverse", "CD_activity"):
            cond = v("author_inflammation_status")
            if job == "CD_ibdverse":
                ix &= (~arm) | (cond == "inflamed")
            else:
                ix &= arm
        if job == "ERA_blood":
            grp = v("subject.diseaseGroup")
            ix = (
                v("is_primary_data").astype(bool)
                & (v("tissue") == "blood")
                & np.isin(grp, ["ACPA+ Early RA (ERA)", "Control (HC1)"])
                & (v("sample.daysSinceFirstVisit") == 0)
                & np.isin(v("batch_id"), ["B122", "B178"])
            )
    for col in ["scrub_doublets", "predicted_doublets"] + (
        ["predicted_doublets_default", "predicted_doublet"] if key == "v2" else []
    ):
        if col in o:
            ix &= ~np.isin(v(col).astype(str), ["True", "1", "true"])
    return np.flatnonzero(ix), donors[ix], v("cell_type")[ix], namespace


markers = "CD3D CD3E CD8A CD8B CD4 TRAC CCL5 CCR7 LEF1 TCF7 IL7R GZMK GZMB KLRD1 PRF1 NKG7 GNLY KLRB1 IL2RA FOXP3 CTLA4 TIGIT CXCR5 PDCD1 ICOS CXCL13 TRDC TRGC2 TRAV1-2 SLC4A10 CCR6 RORA CD69 ITGAE CCR10 CXCR6 ZNF683 LAG3 ENTPD1 TNFRSF9 KLRG1 FCGR3A FCGR3B MRC1 LST1 S100A8 S100A9 FCN1 CD14 CD68 CTSS C1QA C1QB C1QC APOE APOC1 FOLR2 LYVE1 TREM2 SPP1 LPL FABP4 MARCO LAMP3 CCR7 CLEC9A CLEC10A CD1C CD1A FCER1A LILRA4 MS4A1 CD79A CD79B CD74 CD27 IGHD IGHM TCL1A FCRL5 JCHAIN MZB1 XBP1 CD38 EPCAM KRT5 KRT8 KRT18 KRT19 KRT14 KRT10 KRT1 ALDH1A1 CDH1 SCGB1A1 FOXJ1 SFTPC SFTPA1 AGER MUC2 LGR5 OLFM4 CA1 FABP1 BEST4 FCGBP CLCA1 REG4 CHGA CDX2 COL1A1 DCN PDGFRA ACTA2 RGS5 KDR ACKR1 PECAM1 CCL21 VWF CD34 FAP C3 C7 GFAP GAD1 GAD2 SLC17A7 VIP SST PVALB AQP4 MBP MOG PDGFRA PLP1 OLIG2 RBFOX3 MAP2 SLC1A3 P2RY12 TMEM119 CX3CR1 TYROBP ROBO2".split()
panel = sorted(
    set(markers)
    | {a["gene"] for a in read("atlas/weights.tsv")}
    | {x for a in read(S / "skin/programs.tsv") for x in a["panel"].split(",")}
)


def extract(j):
    k, j, d, z, rec = targets[j]
    dest = cache / (j + ".npz")
    if dest.exists():
        return
    fpath = cache / rec["file_id"]
    if not fpath.exists():
        return
    rows = list(read(d / "cell_types.tsv"))
    code = {(a["donor"], a["cell_type"]): i for i, a in enumerate(rows)}
    with h5py.File(fpath, "r", locking=False, rdcc_nbytes=4194304) as f:
        ix, don, ct, ns = getids(f["obs"], k, j, z)
        ids = {x: tag(ns + "|" + x) for x in set(don)}
        lookup = np.array([code.get((ids[a], b), -1) for a, b in zip(don, ct)], dtype=np.int32)
        assert min(lookup) >= 0, (j, Counter(don[lookup < 0]).most_common(2))
        r = f["raw"] if "raw/X" in f else f
        g = value(r["var/feature_name"])
        G = unique([x.strip() for x in g])
        m = r["X"]
        ptr = m["indptr"][:].astype("i8")
        mito = np.array([x.upper().startswith("MT-") for x in g])
        out = []
        meta = []
        ks = np.array([i for i, gene in enumerate(panel) if gene in G])
        ixg = [G[panel[i]] for i in ks]
        P = sp.csr_matrix((np.ones(len(ks), dtype="i4"), (ixg, ks)), shape=(len(g), len(panel)))
        for start in range(0, len(ptr) - 1, 8192):
            end = min(len(ptr) - 1, start + 8192)
            a, b = np.searchsorted(ix, [start, end])
            if a == b:
                continue
            sl = slice(ptr[start], ptr[end])
            M = sp.csr_matrix(
                (m["data"][sl].astype("i4"), m["indices"][sl], ptr[start : end + 1] - ptr[start]),
                shape=(end - start, len(g)),
            )[ix[a:b] - start]
            M.sum_duplicates()
            M.eliminate_zeros()
            n = M.sum(1).A1
            ng = np.diff(M.indptr)
            mt = M[:, mito].sum(1).A1
            use = (
                (n >= 500)
                & (ng >= 200)
                & (mt <= n * (0.05 if z["suspension"] == "nucleus" else 0.20))
            )
            meta.append(np.column_stack([ix[a:b], lookup[a:b], n, ng, mt])[use].astype("i4"))
            out.append((M[use] @ P).tocsr())
        meta = np.vstack(meta)
        x = sp.vstack(out, format="csr")
        x.sort_indices()
        cnt = np.bincount(meta[:, 1], minlength=len(rows))
        expect = np.array([int(a["kept"]) for a in rows])
        assert np.array_equal(cnt, expect), (j, cnt.sum(), expect.sum(), sum(cnt != expect))
        assert x.max() < 65536
        with open(cache / (j + ".writing"), "wb") as h:
            np.savez(
                h,
                meta=meta,
                indptr=x.indptr,
                indices=x.indices.astype("u2"),
                data=x.data.astype("u2"),
                mapped=ks,
            )
        os.replace(cache / (j + ".writing"), dest)
        print("OK", j, len(meta), x.nnz, flush=True)


def run(j):
    try:
        extract(j)
    except Exception as ex:
        import traceback

        traceback.print_exc()
        print("FAILED", j, str(ex)[:100], flush=True)


if __name__ == "__main__":
    save("cells/panel.tsv", ({"gene": v} for v in panel))
    with ProcessPoolExecutor(6) as pool:
        seen = set()
        while True:
            ready = [
                j
                for j, x in targets.items()
                if (cache / x[4]["file_id"]).is_file() and j not in seen
            ]
            for j in ready:
                seen.add(j)
                pool.submit(run, j)
            if len(seen) == len(targets) or "once" in sys.argv or (cache / "stop").exists():
                break
            time.sleep(5)
