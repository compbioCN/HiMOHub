from libs import *


def read_obj(name, assay, n):
    raw = cache / (name + "." + assay)
    genes = Path(str(raw) + "genes").read_text().splitlines()
    z = sp.csr_matrix(
        tuple(np.fromfile(str(raw) + key, "<i4") for key in "xip"), shape=(n, len(genes))
    )
    z.sum_duplicates()
    z.eliminate_zeros()
    z.sort_indices()
    return z, [(s, s) for s in genes]


def emit_adt(a, z, feat, ab, panel, ids, lineage, excl=None):
    n, q, m, mt = pcs(z, feat, False)
    use = (n >= 500) & (q >= 200) & (m <= n * 0.20)
    if excl is not None:
        use &= ~np.array(excl)
    assert len(ids) == len(lineage) == z.shape[0] == ab.shape[0]
    keys = sorted(set(zip(ids, lineage)))
    code = {k: i for i, k in enumerate(keys)}
    ag = sp.csr_matrix(
        (
            np.ones(use.sum(), np.int64),
            ([code[k] for k, b in zip(zip(ids, lineage), use) if b], np.flatnonzero(use)),
        ),
        shape=(len(keys), len(use)),
    )
    bulk = (ag @ z).sum(axis=1).A1
    cnt = (ag @ ab).toarray()
    assert cnt.sum() == ab[use].sum()
    for j, key in enumerate(keys):
        ncell = int(ag.getrow(j).sum())
        d, lin = key
        if ncell:
            assert a.count[key].sum() == bulk[j]
            v = dict(
                project=a.pr, donor=donor(a.pr, d), lineage=lin, cells=ncell, adt_umi=cnt[j].sum()
            )
            yield {**v, **{fid: x for (fid, symbol), x in zip(panel, cnt[j])}}


def record(k, panel, res):
    assert len(set(i for i, j in panel)) == len(panel)
    tab(here / "adt" / (k + "_features.tsv"), [dict(id=i, label=j) for i, j in panel])
    tab(here / "adt" / (k + "_counts.tsv"), res)


def ssc():
    k = "E-GEAD-872"
    a = src(k)
    (r,) = data(k)
    p = cp(r["file_id"])
    zfile = zipfile.ZipFile(p)
    res = []
    panel = None
    for row in sdrf(k):
        name = row["Derived Array Data File"]
        d = row["Characteristics[isolate]"]
        if not name.endswith(".h5") or name in ("SSc1_onset.h5", "SSc1_after.h5"):
            continue
        assert (
            row["Characteristics[tissue]"] == "PBMC"
            and d not in a.meta
            and zfile.getinfo(name).file_size < 2e9
        )
        v = d.split("_")[0]
        assert v in ("SSc", "HD")
        z, f, l, ab, af = h5(io.BytesIO(zfile.read(name)))
        if panel is None:
            panel = af
        print("ADT sample", len(l), len(af), flush=True)
        assert panel == af
        at = dict(label=v, age=int(row["Characteristics[age]"]), sex=row["Characteristics[sex]"])
        single_lib(a, r, z, f, [ann(k, "sdrf")], d, at, name=name)
        res.extend(emit_adt(a, z, f, ab, af, [d] * len(l), ["All_captured"] * len(l)))
    assert len(a.meta) == 27
    a.save(
        "SSc_CITE_blood",
        "01.05",
        "systemic sclerosis",
        "PBMC",
        "SSc vs healthy, earliest PBMC per donor only; excludes crisis repeat visits, kidney and whole blood; mixed cells",
        "age+sex",
        "SSc",
        "HD",
    )
    record("ssc", panel, res)


def nmo():
    k = "E-GEAD-887"
    a = src(k)
    (r,) = data(k)
    m = list(csv.DictReader(open(cache / "nmo.meta"), delimiter="\t"))
    z, f = read_obj("nmo", "RNA", len(m))
    ids = [v["orig.ident"] for v in m]
    attrs = {r["Source Name"]: dict(label="NMO") for r in sdrf(k)}
    assert set(ids) == set(attrs) and len(attrs) == 25
    types = [v["anno2"] for v in m]
    mm = {
        "B": "B",
        "CD4T": "T",
        "CD8T": "T",
        "DC": "DC",
        "Mono": "MonoMac",
        "NK": "NK",
        "Other_T": "T",
    }
    fine = {r["anno2"]: mm[r["anno1"]] for r in m}
    fine["Plasmablast"] = "Plasma"
    a.add(
        r["file_id"],
        [ann(k, "sdrf")],
        z,
        f,
        ids,
        attrs,
        types,
        fine,
        "nmo25_pbmc.rds",
        obs=([v["nCount_RNA"] for v in m], [v["nFeature_RNA"] for v in m]),
    )
    a.save(
        "NMOSD_PBMC",
        "04.02",
        "neuromyelitis optica spectrum disorder",
        "PBMC",
        "25 patients, no matched controls, author cell labels",
        "none",
        "NMO",
        "none",
        "descriptive",
    )


def skin():
    k = "5bd01deb"
    a = src(k)
    (r,) = [i for i in data(k) if "Object" in i["name"]]
    m = list(csv.DictReader(open(cache / "skin.meta"), delimiter="\t"))
    z, f = read_obj("skin", "RNA", len(m))
    ab, af = read_obj("skin", "ADT", len(m))
    ids = [v["STATUS"] for v in m]
    attrs = {}
    for d in sorted(set(ids)):
        links = {(q["donor"], q["chem"], q["order"], q["spike"]) for q in m if q["STATUS"] == d}
        assert len(links) == 1
        d0, c, o, s = next(iter(links))
        if not re.match("(NML|Pso|AD)[0-9]+$", d) or c != "v3" or o != "post" or s.lower() != "yes":
            continue
        attrs[d] = dict(label=re.sub("[0-9]", "", d), spike=s.lower())
    sel = [j for j, d in enumerate(ids) if d in attrs]
    assert len({m[j]["donor"] for j in sel}) == len(attrs)
    print("skin", collections.Counter((v["label"], v["spike"]) for v in attrs.values()))
    z = z[sel]
    ab = ab[sel]
    m = [m[j] for j in sel]
    ids = [ids[j] for j in sel]
    assert np.array_equal(ab.sum(axis=1).A1, np.array([int(v["nCount_ADT"]) for v in m]))
    mm = {}
    for cats, lin in [
        (
            "Tcm Trm1 Trm2 Trm3 Trm-c eTreg1 eTreg2 cmTreg Treg-c Tn Tmm1 Tmm2 Tmm3 CTLex CTLem CTL-c Tet",
            "T",
        ),
        ("Mast Mast-c", "Mast"),
        ("Mono InfMono Mac1 Mac2 Mac3 Mac4", "MonoMac"),
        ("LC1 LC2 LC3 moDC1 moDC2 moDC3 DC1 DC2 DC3 migDC", "DC"),
        ("ILC/NK ILC/NK-c", "Other"),
        ("B", "B"),
        ("NK", "NK"),
        ("ILC2", "ILC"),
        ("Plasma", "Plasma"),
    ]:
        for t in cats.split():
            mm[t] = lin
    typ = [v["Ident2"] for v in m]
    excl = [v["scDblFinder.class"] != "singlet" for v in m]
    a.add(
        r["file_id"],
        [ann(k, "metadata")],
        z,
        f,
        ids,
        attrs,
        typ,
        mm,
        "RNA and ADT",
        excluded=excl,
        obs=([v["nCount_RNA"] for v in m], [v["nFeature_RNA"] for v in m]),
    )
    res = list(emit_adt(a, z, f, ab, af, ids, [mm[t] for t in typ], excl))
    record("skin", af, res)
    for v, j, dx, cond in [
        ("AD", "AD", "06.02", "atopic dermatitis"),
        ("Pso", "PSO", "06.01", "psoriasis"),
    ]:
        a.save(
            j + "_skin_CITE",
            dx,
            cond,
            "skin",
            cond
            + " vs normal, v3, order=post, spike=yes only, shared controls, mixed treatment; author Ident2",
            "none",
            v,
            "NML",
        )


if __name__ == "__main__":
    for name in sys.argv[1:]:
        globals()[name]()
