"""Independent array, HCA and DDBJ library inputs anchored to clinical source files."""

from info import *
from agg import *
import h5py, io, zipfile


def src(k):
    return Data(keys[k])


def ann(k, part):
    (v,) = [x["file_id"] for x in data(k, "annotation") if part in x["name"]]
    return v


def sdrf(k):
    with open(cp(ann(k, "sdrf")), encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def h5(f):
    with h5py.File(f, "r", locking=False) as h:
        if "matrix" in h:
            b = h["matrix"]
        else:
            assert len(h) == 1
            b = h[next(iter(h))]
        z = sp.csr_matrix(
            (b["data"][:], b["indices"][:], b["indptr"][:]), shape=tuple(b["shape"][:][::-1])
        )
        l = b["barcodes"].asstr()[:]
        if "features" in b:
            ft = b["features"]
            f = list(zip(ft["id"].asstr()[:], ft["name"].asstr()[:]))
            m = ft["feature_type"].asstr()[:]
        else:
            f = list(zip(b["genes"].asstr()[:], b["gene_names"].asstr()[:]))
            m = np.array(["Gene Expression"] * len(f))
    assert (
        len(set(l)) == len(l)
        and z.shape == (len(l), len(f))
        and z.data.min() >= 0
        and z.data.max() < 2**30
        and (z.data == np.floor(z.data)).all()
    )
    z.data = z.data.astype(np.int32)
    z.sum_duplicates()
    z.eliminate_zeros()
    z.sort_indices()

    def part(t):
        ids = np.where(m == t)[0]
        zz = z[:, ids].tocsr()
        zz.sort_indices()
        return zz, [f[j] for j in ids]

    return *part("Gene Expression"), l, *part("Antibody Capture")


def one(r, common=None):
    t = r["file_id"]
    l = vec(r["barcode_file"])
    f = parse_features(r["feature_file"])
    z = mtx(t)
    assert len(set(l)) == z.shape[0] == len(l) and len(f) == z.shape[1]
    n = z.sum()
    if common:
        lookup = {k: i for i, k in enumerate(f)}
        assert len(lookup) == len(f)
        z = z[:, [lookup[k] for k in common]].tocsr()
        z.sort_indices()
        f = common
        assert z.sum() / n > 0.9
    return z, f, [r["barcode_file"], r["feature_file"]], z.sum() / n


def common_panel(rows):
    panels = [set(parse_features(r["feature_file"])) for r in rows]
    common = sorted(set.intersection(*panels))
    assert len(common) > 15000
    return common


def single_lib(
    a, r, z, f, other, d, att, ty="All_captured", lin="All_captured", exclude=None, name=None
):
    assert d not in a.meta
    a.add(
        r["file_id"],
        other,
        z,
        f,
        [d] * z.shape[0],
        {d: att},
        [ty] * z.shape[0],
        {ty: lin},
        name or r["name"],
        excluded=exclude,
    )


def syn():
    k = "8322"
    a = src(k)
    meta = {r["Source Name"]: r for r in sdrf(k)}
    for r in data(k):
        d = re.search("(HC|SA)[0-9]+P?", r["name"])[0]
        c = meta[d]
        if c["Characteristics[disease]"] != "rheumatoid arthritis":
            continue
        assert (
            c["Characteristics[individual]"] == d
            and c["Characteristics[cell type]"] == "macrophage"
        )
        label = c["Characteristics[response to treatment]"].split(" ")[0]
        z, f, other, ret = one(r)
        att = dict(
            label=label,
            sex=c["Characteristics[sex]"],
            age=int(c["Characteristics[age]"]),
            umi_length=c["Comment[umi barcode size]"],
        )
        single_lib(
            a, r, z, f, other + [ann(k, "sdrf")], d, att, "sorted synovial macrophages", "MonoMac"
        )
    print(
        "syn", collections.Counter((r["label"], r["sex"], r["umi_length"]) for r in a.meta.values())
    )
    for v, t in [("naïve", "untreated"), ("resistant", "resistant")]:
        a.save(
            "RA_syn_mac_" + t,
            "01.01",
            "rheumatoid arthritis",
            "synovium",
            t
            + " vs remission, independent female subjects, sorted macrophages, controls shared between contrasts",
            "age+umi_length",
            v,
            "remission",
        )


def kidney():
    k = "13596"
    a = src(k)
    meta = {r["Source Name"]: r for r in sdrf(k)}
    common = common_panel(data(k))
    for r in data(k):
        name = r["name"].split("_")[0]
        c = meta[name]
        if name == "NC":
            continue
        label = "AGN" if name.startswith("AGN") else "LN"
        z, f, other, ret = one(r, common)
        single_lib(
            a,
            r,
            z,
            f,
            other + [ann(k, "sdrf")],
            c["Characteristics[individual]"],
            dict(label=label, age=c["Characteristics[age]"], sex=c["Characteristics[sex]"]),
            "CD45+ kidney immune",
            "Immune_aggregate",
        )
        a.lib[-1]["fraction_retained"] = ret
    a.save(
        "AGN_kidney",
        "01.12",
        "ANCA-associated vasculitis",
        "kidney",
        "active disease vs one lupus nephritis specimen, no inference, nephrectomy control excluded",
        "none",
        "AGN",
        "LN",
        "descriptive",
    )


def mtxblood():
    k = "17153"
    a = src(k)
    meta = {r["Derived Array Data File"]: r for r in sdrf(k)}
    for r in data(k):
        d = r["name"].split("_")[0]
        if not d.startswith("RA"):
            continue
        t = r["file_id"]
        q = ann(k, d + "_QC_")
        md = meta[r["name"]]
        assert md["Characteristics[disease]"] == "rheumatoid arthritis"
        z, f, l, ab, af = h5(cp(t))
        meta0 = list(csv.DictReader(open(cp(q)), delimiter="\t"))
        rows = {i["barcode"]: i for i in meta0}
        assert len(rows) == len(l) == len(meta0) and set(l) == set(rows)
        labels = ["HTO-Baseline", "HTO-12w_MTX"]
        sel = np.where([rows[i]["hto_demux"] in labels for i in l])[0]
        ks = [d + "_" + rows[l[j]]["hto_demux"] for j in sel]
        attrs = {d + "_" + v: dict(label=v, pair=donor(a.pr, d)) for v in labels}
        excl = [rows[l[j]]["pass_QC"] != "True" for j in sel]
        a.add(
            t,
            [ann(k, "sdrf"), q],
            z[sel],
            f,
            ks,
            attrs,
            ["All_captured"] * len(ks),
            {"All_captured": "All_captured"},
            d,
            excluded=excl,
        )
        a.lib[-1].update(
            all_barcodes=len(l), hashtag_assignment="baseline or 12w singlet; pass_QC from deposit"
        )
    a.save(
        "RA_MTX_12w",
        "01.01",
        "rheumatoid arthritis",
        "PBMC",
        "week 12 vs baseline after methotrexate in same patients; HTO singlets with author QC; mixed PBMC",
        "paired",
        "HTO-12w_MTX",
        "HTO-Baseline",
    )


def ileum():
    k = "9dd91b6e"
    a = src(k)
    gs = {r["sample_id"]: r for r in geos("GEO/GSE202052")}
    common = common_panel(data(k))
    for r in data(k):
        gsm, d = r["name"].split("_")[:2]
        c = char(gs[gsm])
        assert gs[gsm]["title"] == d and c["time point"] == "Screening/Baseline"
        z, f, more, ret = one(r, common)
        single_lib(
            a,
            r,
            z,
            f,
            more + [ann(k, "metadata")],
            d,
            dict(
                label=c["disease status"], age=int(c["age"]), sex=c["gender"], reference=r["n_vars"]
            ),
        )
        a.lib[-1].update(fraction_retained=ret, geo_gsm=gsm)
    for v, t in [("Treatment-Naïve CD", "untreated"), ("Established CD", "established")]:
        a.save(
            "CD_GCA_" + t,
            "02.01",
            "Crohn disease",
            "ileum",
            t
            + " vs non-IBD at screening, same source as GSE202052, shared controls; common genes only",
            "age+sex+reference",
            v,
            "Not IBD",
        )


def lung():
    k = "f7b46477"
    a = src(k)
    for r in data(k):
        d = r["name"].split("_")[1]
        if not d.startswith(("NL", "TXP")):
            continue
        g = "emphysema" if d.startswith("TXP") else "control"
        z, f, more, ret = one(r)
        assert f[0][0].startswith("ENSG")
        single_lib(a, r, z, f, more + [ann(k, "metadata")], d, dict(label=g))
    a.save(
        "Emphysema_lung",
        "03.02",
        "pulmonary emphysema",
        "lung",
        "human emphysema vs normal; exclude murine samples, mixed lung tissue",
        "none",
        "emphysema",
        "control",
    )


def endo():
    k = "2b81ecc4"
    a = src(k)
    for r in data(k):
        match = re.search("_(E0[1-9])_(EcP|EuE)_filtered", r["name"])
        if match is None or match[1] == "E08":
            continue
        _, p, v = match.group(0), match[1], match[2]
        z, f, l, _, _ = h5(cp(r["file_id"]))
        single_lib(
            a, r, z, f, [ann(k, "metadata")], p + "_" + v, dict(label=v, pair=donor(a.pr, p))
        )
    a.save(
        "ENDO_sites_paired",
        "07.05",
        "endometriosis",
        "peritoneal lesions and endometrium",
        "EcP vs eutopic endometrium within donor, anatomy differs; exclude adjacent tissue, ovarian lesions and organoids",
        "paired",
        "EcP",
        "EuE",
    )


if __name__ == "__main__":
    import traceback

    for v in sys.argv[1:]:
        try:
            globals()[v]()
        except Exception as e:
            print("ERROR", v, repr(e), flush=True)
            traceback.print_exc()
