from joined import *
import traceback


def load(r):
    tag = r["file_id"]
    other = []
    if r["format"] == "10x_h5":
        with h5py.File(cp(tag), "r", locking=False) as f:
            assert len(f) == 1
            h = f[next(iter(f))]
            if "features" in h:
                b = h["features"]
                feat = list(zip(b["id"].asstr()[:], b["name"].asstr()[:]))
                keep = np.where(b["feature_type"].asstr()[:] == "Gene Expression")[0]
            else:
                feat = list(zip(h["genes"].asstr()[:], h["gene_names"].asstr()[:]))
                keep = np.arange(len(feat))
            z = sp.csr_matrix(
                (h["data"][:], h["indices"][:], h["indptr"][:]), shape=tuple(h["shape"][:][::-1])
            )
            bar = h["barcodes"][:]
            if len(keep) < len(feat):
                z = z[:, keep]
                feat = [feat[i] for i in keep]
    elif r["format"] == "mtx":
        other = [r["barcode_file"], r["feature_file"]]
        z = mtx(tag)
        bar = vec(other[0])
        ft = list(read(other[1]))
        ix = [i for i, row in enumerate(ft) if len(row) == 2 or row[2] == "Gene Expression"]
        feat = [tuple(a.removeprefix("GRCh38_") for a in ft[i][:2]) for i in ix]
        if len(ix) != z.shape[1]:
            z = z[:, ix].tocsr()
    else:
        z, bar, feat = archive(r)
    assert len(set(bar)) == z.shape[0] == len(bar)
    assert (
        z.data.min() >= 0
        and z.data.max() < 2**30
        and (z.dtype.kind in "iu" or (z.data == np.floor(z.data)).all())
    )
    z.data = z.data.astype(np.int32)
    z.sum_duplicates()
    z.eliminate_zeros()
    z.sort_indices()
    return z, feat, other


def gen(g, s, r):
    t = s["title"]
    c = char(s)
    d = t
    attrs = {}
    lin = typ = "All_captured"
    v = None
    group = "total"
    if g == "335789":
        v = c["genotype"]
    if g == "342074":
        v = "HC" if t.endswith("HC") else "sepsis"
    if g == "138266":
        d0, group = t.split("_")
        same = {v["title"].split("_")[0] for v in samples(g) if v["title"].endswith("_PBMC")}
        if d0 not in same or int(r["matrix_columns_or_rows"]) >= 100000:
            return
        v = "MS" if d0.startswith("MS") else "IIH"
        attrs["subject"] = donor(gse(g), d0)
    if g == "167363":
        if t.startswith("HC"):
            return
        v = t[-2:]
        p = (c.get("donor") or c["donor id"]).split()[-1]
        attrs["pair"] = donor(gse(g), p)
    if g == "233870":
        v = "NC" if t.startswith("NC") else "AS"
    if g == "214411":
        if "cycle phase" not in c:
            return
        v = "EMS" if t.startswith("EMS") else "N"
        attrs["cycle"] = c["cycle phase"]
    if g == "270667":
        if "Tissue" not in t:
            return
        d = t.split(",")[0]
        v = t.split(", ")[1]
        attrs["reference"] = r["n_vars"]
    if g == "354519":
        match = re.fullmatch(r"GSM[0-9]+_((?:RA|OA)[0-9]+)B_GEX_matrix.mtx.gz", r["name"])
        if not match:
            return
        assert c["tissue"] == "synovium" and c["batch"] == "RA_OA_synovium"
        d = match[1]
        v = d[:2]
        lin = "Immune_aggregate"
        typ = "synovial immune cells B-suffix libraries"
    if g == "244515":
        d = r["name"].split("_")[1]
        v = re.sub("[0-9]", "", d)
        assert v in ["H", "PD", "PDDM"]
    if g == "307297":
        d = "_".join(r["name"].split("_")[1:3])
        v = c["subject status"]
        if v not in ["RA-ILD patient", "Control"]:
            return
    if g == "228421":
        if "Non Lesional" in t or "V2" in t:
            return
        v = t.split("-")[1][:2]
        attrs["pair"] = donor(gse(g), t.split("-")[0])
    if g == "283882":
        v = "HC" if t.startswith("H-") else "PD"
    if g == "217235":
        d = c["patient id"]
        v = c["disease"]
        lin = "T"
        typ = "sorted memory CD4 T"
    if g == "279838":
        d = t.split(", ")[1]
        v = d.split("_")[0]
        lin = "T"
        typ = "sorted Tfh"
    if g == "298578":
        v = "HD" if "Healthy" in t else "SLE"
    if g == "253568":
        v = c["disease state"]
        d = t.split(", ")[-1]
        attrs["cohort"] = t.split(", ")[1]
    if g == "209635":
        group, v = c["time"].split("-")
        d = c["individual"] + "_" + v
        attrs["pair"] = donor(gse(g), c["individual"])
    if g == "209832":
        v = t.split()[0]
        attrs["sex"] = c["gender"]
    if g == "276583":
        if "_EOS" not in t:
            return
        v = "HC" if c["condition"] == "Healthy" else "asthma"
        lin = "Eosinophil"
        typ = "sorted eosinophils"
    if g == "217561":
        v = t[:-1]
    if g == "327243":
        v = "IIH" if "Ctrl" in t else "MS"
    if g == "249622":
        d = t.split("_")[0]
        v = "HS" if d.startswith("HS") else "HC"
        lin = "T"
        typ = "sorted CD4 T"
        attrs["sort"] = "pooled" if c["cell type"].startswith("1:1") else "separate"
    if g == "249793":
        if "skin" not in c["tissue"]:
            return
        d = t.split("_")[0]
        v = "HS" if d.startswith("HS") else "HC"
        lin = "Immune_aggregate"
        typ = "sorted CD3-negative immune cells"
    if g in ["249622", "249793"]:
        attrs["subject"] = donor("GEO/GSE249622", d)
    if g == "151177":
        d = r["name"].split("_")[1]
        if d.endswith("F") or d in ("Psoriasis08", "Psoriasis09", "Psoriasis11", "Psoriasis12"):
            return
        v = c["disease state"]
    if g == "183047":
        if "preTx_LS" not in t and "postTx_week12_LS" not in t:
            return
        k = t.split("_")[0]
        if k[-2:] not in ["04", "05", "07", "08"]:
            return
        v = "pre" if "preTx" in t else "post"
        attrs["pair"] = donor(gse(g), k)
        d = k + "_" + v
    if g == "247264":
        k, v = r["name"].split("_")[1:3]
        if not k.startswith("CD") or not c["cell type"].startswith("CD3"):
            return
        lin = "T"
        typ = "sorted CD3 T"
        attrs["pair"] = donor(gse(g), k)
        d = k + "_" + v
    if g == "290220":
        v = c["group"]
        attrs.update(age=int(c["age"]), sex=c["Sex"])
        if v.endswith("re"):
            return
    if g == "292979":
        v = c["disease"]
        attrs["batch"] = c["batch"]
    if g == "335832":
        v = c["subject group"]
        if "exclude" in v:
            return
        d = t.split("_")[0]
        lin = "Immune_aggregate"
        typ = "plaque immune cells"
    if g == "175453":
        v = "HC" if "Control" in t else "sepsis"
    if g == "334588":
        d = t.split(", ")[-1]
        if "CLE" not in d or int(d.split("CLE")[1]) > 6:
            return
        v = "non" if d.startswith("NL") else "lesion"
        attrs["pair"] = donor(gse(g), d.split("_")[-1])
    if g == "159354":
        d = t.split()[1]
        v = c["disease"]
        typ = c["cell type"]
        if typ.startswith("EPCAM+"):
            group = "EPCAM"
            typ = "sorted EPCAM+"
            lin = "Epithelial"
        elif typ == "CD45+":
            group = "CD45"
            lin = "Immune_aggregate"
        elif typ == "CD31+":
            group = "CD31"
            lin = "Endothelial"
        else:
            return
        d = d + "_" + group
        attrs["subject"] = donor(gse(g), t.split()[1])
    if g == "234702":
        v = "RA"
        typ = "articular chondrocytes"
        lin = "Chondrocyte"
    if g == "272774":
        v = t.split(",")[0]
    if g == "231794":
        v = "PV" if "PV" in t else "HC"
        attrs.update(age=int(c["age"]), sex=c["gender"])
    if g == "229173":
        v = t.split(", ")[-1].strip()[0]
    if g == "182270":
        if c["status"] == "Healthy control" or "UC8colon" in r["name"]:
            return
        v = "UC" if c["disease"] == "Ulcerative colitis" else "HC"
    assert v is not None
    return group, d, dict(label=v, **attrs), typ, lin


def make(g):
    reg = {s["sample_id"]: s for s in samples(g)}
    parts = collections.defaultdict(list)
    for r in results(g):
        if "raw" in r["name"] or not r["name"].startswith("GSM"):
            continue
        uid = r["name"].split("_")[0]
        v = gen(g, reg[uid], r)
        if v:
            parts[v[0]].append((r, uid, *v[1:]))
    assert parts
    for group, rows in parts.items():
        a = Data(g)
        common = None
        if g in (
            "244515",
            "270667",
            "217235",
            "283882",
            "234702",
            "272774",
            "231794",
            "229173",
            "182270",
        ):
            ll = []
            for r, *_ in rows:
                z, f, other = load(r)
                ll.append(set(map(tuple, f)))
                del z
            common = sorted(set.intersection(*ll))
            assert len(common) > 10000
        for r, uid, d, attrs, typ, lin in rows:
            z, f, other = load(r)
            n = z.sum()
            nf = len(f)
            if common:
                pos = {tuple(k): i for i, k in enumerate(f)}
                assert len(pos) == len(f)
                z = z[:, [pos[k] for k in common]].tocsr()
                z.sort_indices()
                f = common
                assert z.sum() / n > 0.90
            if g not in ["159354", "183047", "249622"]:
                assert d not in a.meta
            a.add(
                r["file_id"],
                other,
                z,
                f,
                [d] * z.shape[0],
                {d: attrs},
                [typ] * z.shape[0],
                {typ: lin},
                uid,
            )
            a.lib[-1].update(source_features=nf, source_umi=n, fraction_retained=z.sum() / n)
            del z
        print(
            "CHECK", g, group, collections.Counter(i["label"] for i in a.meta.values()), flush=True
        )
        for q in csv.DictReader(open("contrasts.tsv"), delimiter="\t"):
            if q["gse"] == g and q["group"] == group:
                assert q["case"] in [i["label"] for i in a.meta.values()]
                assert q["ref"] == "none" or q["ref"] in [i["label"] for i in a.meta.values()]
                a.save(
                    *(q[i] for i in "job dx condition tissue note adjustment case ref mode".split())
                )


if __name__ == "__main__":
    for g in sys.argv[1:]:
        try:
            make(g)
        except Exception as e:
            print("ERROR", g, repr(e), flush=True)
            traceback.print_exc()
