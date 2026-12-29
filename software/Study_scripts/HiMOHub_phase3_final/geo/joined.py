from plan import *
from textcounts import *
import tarfile, io, h5py


def rib(s):
    return [(x, x) for x in s]


def wbc():
    g = "267033"
    a = Data(g)
    tag = results(g)[0]["file_id"]
    (meta,) = [r["file_id"] for r in configs(g) if "metadata" in r["name"]]
    z, x, y = dense(tag, " ")
    x = [i.strip('"') for i in x]
    y = [i.strip('"') for i in y]
    r = read(meta, " ")
    hdr = ["code", *next(r)]
    rr = {j[0]: dict(zip(hdr, j)) for j in r}
    q = [rr[i] for i in x]
    assert len(rr) == len(x)
    labs = [v["cell.type"] for v in q]
    mm = {
        "Neutrophil": "Neutrophil",
        "CD14+ Monocyte": "MonoMac",
        "CD16+ Monocyte": "MonoMac",
        "NK": "NK",
        "B-cell": "B",
        "Monocyte": "MonoMac",
        "Megakaryocyte": "Other",
        "Basophil": "Basophil",
        "Plasmacytoid dendritic cell": "DC",
        "Plasma cell": "Plasma",
    }
    for t in set(labs) - mm.keys():
        assert "T-cell" in t
        mm[t] = "T"
    ds = [v["sampleID"] for v in q]
    attrs = {
        s["title"]: dict(label=char(s)["disease"], sex=char(s)["Sex"].lower()) for s in samples(g)
    }
    print(
        "check",
        len(ds),
        len(set(ds)),
        len(attrs),
        len(y),
        len(set(y)),
        set(
            (attrs[d]["label"], v["Control_MAFLD"], attrs[d]["sex"], v["gender"])
            for d, v in zip(ds, q)
        ),
        flush=True,
    )
    assert set(ds) == set(attrs) and all(
        attrs[d]["label"] == v["Control_MAFLD"] and attrs[d]["sex"] == v["gender"][0].lower()
        for d, v in zip(ds, q)
    )
    a.add(
        tag,
        [meta],
        z,
        rib(y),
        ds,
        attrs,
        labs,
        mm,
        "15 reported subject codes",
        obs=([v["n_counts"] for v in q], [v["n_genes"] for v in q]),
    )
    a.save(
        "MAFLD_WBC",
        "02.06",
        "MAFLD/MASH",
        "white blood cells",
        "MAFLD/MASH vs controls; author cell labels; includes full NAS spectrum",
        "sex",
        "MAFLD/MASH",
        "Control",
    )


def ra():
    g = "296117"
    a = Data(g)
    tag = results(g)[0]["file_id"]
    m = list(csv.DictReader(open(cache / "RA.meta"), delimiter="\t"))
    sy = (cache / "RA.genes").read_text().splitlines()
    z = sp.csr_matrix(
        tuple(np.fromfile(cache / ("RA." + k), "<i4") for k in "xip"), shape=(len(m), len(sy))
    )
    attrs = {
        r["orig.ident"]: dict(label=r["treatment"], pair=donor(a.pr, r["patient"]), drug=r["drug"])
        for r in m
    }
    mm = {
        "Macrophage": "MonoMac",
        "DC": "DC",
        "T cell": "T",
        "NK cell": "NK",
        "B cell": "B",
        "Neutrophil": "Neutrophil",
        "Fibroblast": "Fibroblast",
    }
    cases = {r["title"]: char(r) for r in samples(g)}
    print(
        "check",
        set((k, v["label"], v["drug"], cases[k]["treatment"]) for k, v in attrs.items()),
        flush=True,
    )
    assert set(cases) == set(attrs) and len({v["pair"] for v in attrs.values()}) == 9
    assert all((r["label"] == "BT") == k.endswith("_1") for k, r in attrs.items())
    a.add(
        tag,
        [],
        z,
        rib(sy),
        [r["orig.ident"] for r in m],
        attrs,
        [r["celltype"] for r in m],
        mm,
        "RA paired",
        obs=([r["nCount_RNA"] for r in m], [r["nFeature_RNA"] for r in m]),
    )
    a.save(
        "RA_SF_paired",
        "01.01",
        "rheumatoid arthritis",
        "synovial fluid",
        "after vs before therapy, pooling adalimumab and tofacitinib; paired, no untreated arm",
        "paired",
        "AT",
        "BT",
    )


def archive(row):
    tag = row["file_id"]
    fn = cache / (tag + ".arc.npz")
    fn2 = cache / (tag + ".arc.json")
    if fn.exists() and fn2.exists():
        return sp.load_npz(fn), *json.loads(fn2.read_text())
    f = gzip.open(cp(tag), "rb")
    with tarfile.open(fileobj=f, mode="r|*") as tf:
        b = {}
        for obj in tf:
            if (
                not obj.isfile()
                or "/raw/" in obj.name.lower()
                or obj.name.split("/")[-1].startswith((".", "_"))
            ):
                continue
            assert obj.size < 2**31
            k = obj.name.split("/")[-1].split(".")[0]
            assert k not in b
            v = tf.extractfile(obj).read()
            b[k] = gzip.decompress(v) if v.startswith(b"\x1f\x8b") else v
    assert "barcodes" in b and "matrix" in b, list(b)
    labels = b["barcodes"].decode().splitlines()
    feat = [r.split("\t")[:2] for r in b.get("features", b.get("genes")).decode().splitlines()]
    z = mmread(io.BytesIO(b["matrix"])).T.tocsr()
    assert z.data.min() >= 0 and z.data.max() < 2**30 and np.all(z.data == np.floor(z.data))
    z.data = z.data.astype(np.int32)
    z.eliminate_zeros()
    assert z.shape == (len(labels), len(feat)) and len(set(labels)) == len(labels)
    sp.save_npz(fn, z, compressed=False)
    fn2.write_text(json.dumps([labels, feat]))
    return z, labels, feat


def ms():
    g = "179590"
    a = Data(g, True)
    (tag,) = [r["file_id"] for r in configs(g) if "metadata" in r["name"]]
    md = list(csv.DictReader(gzip.open(cp(tag), "rt")))
    mm = dict(
        Oli="Oligodendrocyte",
        Ast="Astrocyte",
        Exc="Neuron",
        Inh="Neuron",
        Mye="Myeloid_mixed",
        OPC="OPC",
        Per="Mural",
        Endo="Endothelial",
        Lym="Other",
    )
    for r in results(g):
        k = r["name"].split("_")[1]
        s = [v for v in md if v["sample.ID"] == k]
        z, l, f = archive(r)
        index = {k + "_" + i.split("-")[0]: n for n, i in enumerate(l)}
        print("check", k, z.shape, len(s), l[0], s[0]["cell_barcode"], flush=True)
        assert len(index) == len(l) and len({v["cell_barcode"] for v in s}) == len(s)
        z = z[[index[v["cell_barcode"]] for v in s]]
        attrs = {k: dict(label=s[0]["disease.status"], age=s[0]["age"], sex=s[0]["sex"])}
        raw = z.sum(axis=1).A1
        ref = np.array([int(v["nCount_RNA"]) for v in s])
        rho = np.corrcoef(raw, ref)[0, 1]
        print("QC", k, rho, np.quantile((raw - ref) / raw, [0, 0.5, 0.99, 1]), flush=True)
        assert rho > 0.999 and np.quantile(np.abs(raw - ref) / raw, 0.99) < 0.02
        a.add(r["file_id"], [tag], z, f, [k] * len(s), attrs, [v["broad.label"] for v in s], mm, k)
        a.lib[-1].update(
            umi_corr=rho,
            median_abs_diff=float(np.median(abs(raw - ref))),
            fraction_umi_diff=sum(raw - ref) / sum(raw),
        )
    assert sum(i["cells"] for i in a.lib) == len(md)
    a.save(
        "MS_cortex_course",
        "04.01",
        "multiple sclerosis",
        "prefrontal cortex",
        "SPMS vs RRMS without healthy controls, annotated nuclei only",
        "age+sex",
        "SPMS",
        "RRMS",
    )


if __name__ == "__main__":
    for i in sys.argv[1:]:
        globals()[i]()
