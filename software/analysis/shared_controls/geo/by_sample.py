from agg import *
import h5py


def work(g):
    a = Data(g)
    gs = {r["sample_id"]: r for r in geos(a.pr)}
    records = files(g)
    assert len({r["name"].split("_")[0] for r in records}) == len(records) == len(gs)
    if g == "168191":
        common = None
        for row in records:
            if "periph" not in row["name"]:
                continue
            with h5py.File(cp(row["file_id"]), "r", locking=False) as f:
                h = f[next(iter(f))]
                genes = h["features/name" if "features" in h else "gene_names"].asstr()[:].tolist()
                valid = {k for k, v in collections.Counter(genes).items() if v == 1}
                common = valid if common is None else common & valid
        shared = sorted(common)
    for row in records:
        r = gs[row["name"].split("_")[0]]
        c = char(r)
        t = r["title"]
        tag = row["file_id"]
        attr = {}
        lab = typ = "All_captured"
        assert r["organism"] == "Homo sapiens"
        if g == "268626":
            d = t.split("_")[-1]
            v = d[:2]
            typ = "negatively selected peripheral monocytes"
            lab = "MonoMac"
            assert (
                v
                == {"Crohn's Disease": "CD", "Ulcerative Colitis": "UC", "Healthy Control": "HC"}[
                    c["diagnosis"]
                ]
                and c["cell type"] == "Total monocytes"
            )
        if g == "213849":
            v = {"Healthy control": "HC", "Atopic dermatitis": "AD", "Prurigo nodularis": "PN"}[
                c["disease state"]
            ]
            if v == "PN":
                continue
            d = v + t.split()[-1]
            typ = "sorted skin CD3-positive T lymphocytes"
            lab = "T"
            assert c["cell type"] == "CD3+ T lymphocytes"
        if g == "309906":
            d = c["individual"]
            v = d[:2]
            attr["sex"] = c["Sex"]
            lab = "T"
            typ = "sorted circulating Tscm"
            assert (
                c["cell type"] == "sorted Tscm cells"
                and v == {"Rheumatoid Arthritis": "RA", "Healthy control": "HC"}[c["disease state"]]
            )
        if g == "231993":
            d = c["individual"]
            v = c["sample group"]
            if v == "UC-self control":
                continue
            assert (v == "UC" and c["tissue"] == "Inflamed colon region") or (
                v == "HC" and c["disease"] == "Healthy"
            )
        if g == "168191":
            if c["tissue"] != "Peripheral lung":
                continue
            d = " ".join(t.split()[:2])
            v = c["diagnosis"]
            attr = dict(age=int(c["age"]), sex=c["Sex"])
        if g == "196150":
            if "Synovium" not in t:
                continue
            d = t.replace(" ", "").replace("Synovium", "")
            v = "RA"
            lab = "B"
            typ = "sorted synovial B cells"
        if g == "335977":
            v = "PSO" if c["disease state"] == "psoriasis" else "HC"
            d = v + t.split()[-1]
            attr = dict(batch=c["batch"])
            lab = "T"
            typ = "sorted gamma-delta T cells"
        if g == "153760":
            if c["tissue"] != "Skin Suction blister":
                continue
            d = t
            v = d[:2]
            attr = dict(chemistry=c["chemistry"])
        if g != "168191":
            assert d not in a.meta
        attr["label"] = v
        if row["format"] == "10x_h5":
            other = []
            with h5py.File(cp(tag), "r", locking=False) as f:
                assert len(f) == 1
                h = f[next(iter(f))]
                if "features" in h:
                    b = h["features"]
                    assert set(b["feature_type"].asstr()[:]) == {"Gene Expression"}
                    feat = list(zip(b["id"].asstr()[:], b["name"].asstr()[:]))
                else:
                    feat = list(zip(h["genes"].asstr()[:], h["gene_names"].asstr()[:]))
                z = sp.csr_matrix(
                    (h["data"][:], h["indices"][:], h["indptr"][:]),
                    shape=tuple(h["shape"][:][::-1]),
                )
                bar = h["barcodes"][:]
                assert (
                    z.data.min() >= 0
                    and z.data.max() < 2**30
                    and (z.dtype.kind in "iu" or (z.data == np.floor(z.data)).all())
                )
                z.data = z.data.astype(np.int32)
        else:
            other = [row["barcode_file"], row["feature_file"]]
            z = mtx(tag)
            bar = vec(other[0])
            feat = parse_features(other[1])
        assert len(set(bar)) == z.shape[0] == len(bar)
        z.sum_duplicates()
        z.eliminate_zeros()
        if g == "168191":
            lookup = {j: i for i, (_, j) in enumerate(feat)}
            orig = z.sum()
            orig_genes = len(feat)
            z = z[:, [lookup[j] for j in shared]].tocsr()
            z.sort_indices()
            feat = [(j, j) for j in shared]
            assert z.sum() / orig > 0.90
        a.add(
            tag,
            other,
            z,
            feat,
            [d] * len(bar),
            {d: attr},
            [typ] * len(bar),
            {typ: lab},
            r["sample_id"],
        )
        if g == "168191":
            a.lib[-1].update(
                source_features=orig_genes, source_umi=orig, fraction_retained=z.sum() / orig
            )
    if g == "268626":
        a.save(
            "CD_monocytes",
            "02.01",
            "Crohn disease",
            "peripheral blood",
            "negative selection for total monocytes; untreated; shared controls",
            "none",
            "CD",
            "HC",
        )
        a.save(
            "UC_monocytes",
            "02.02",
            "ulcerative colitis",
            "peripheral blood",
            "negative selection for total monocytes; untreated; shared controls",
            "none",
            "UC",
            "HC",
        )
    if g == "213849":
        a.save(
            "AD_skin_T",
            "06.02",
            "atopic dermatitis",
            "skin",
            "CD3 sorted T lymphocytes in lesional biopsies vs healthy surgery specimens",
            "none",
            "AD",
            "HC",
        )
    if g == "309906":
        a.save(
            "RA_Tscm",
            "01.01",
            "rheumatoid arthritis",
            "peripheral blood",
            "FACS sorted Tscm; RA includes three JAK inhibitor recipients",
            "sex",
            "RA",
            "HC",
        )
    if g == "231993":
        a.save(
            "UC_colon_mixed",
            "02.02",
            "ulcerative colitis",
            "colon",
            "inflamed UC vs healthy; anatomical segment unspecified in controls; mixed cells",
            "none",
            "UC",
            "HC",
        )
    if g == "168191":
        a.save(
            "COPD_peripheral_mixed",
            "03.02",
            "chronic obstructive pulmonary disease",
            "peripheral lung",
            "sum replicates by donor; unbalanced age and reference versions; common symbols; no inference",
            "none",
            "COPD",
            "Healthy",
            "descriptive",
        )
    if g == "196150":
        a.save(
            "RA_synovial_B",
            "01.01",
            "rheumatoid arthritis",
            "synovium",
            "raw droplets with technical thresholds only; FACS sorted B cells; no controls",
            "none",
            "RA",
            "HC",
            "descriptive",
        )
    if g == "335977":
        a.save(
            "PSO_gdT",
            "06.01",
            "psoriasis",
            "peripheral blood",
            "capture batch nested in diagnosis; no inference",
            "batch",
            "PSO",
            "HC",
            "descriptive",
        )
    if g == "153760":
        a.save(
            "AD_blister",
            "06.02",
            "atopic dermatitis",
            "skin suction blister",
            "clinical labels by title; donor identity not confirmed",
            "chemistry",
            "AD",
            "HC",
            "descriptive",
        )


if __name__ == "__main__":
    for g in sys.argv[1:]:
        work(g)
