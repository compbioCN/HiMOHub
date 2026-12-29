from source import *
import h5py, pandas as pd, numpy as np, scipy.sparse as sp, traceback, re, multiprocessing as mp

F = {
    r["file_id"]: r
    for r in read(project_root / "HiMOHub_phase3/inventory/files.tsv")
    if r["file_id"] in O
}
H = {
    r["file_id"]: r
    for r in read(project_root / "HiMOHub_phase3/inventory/h5ad_check.tsv")
    if r["file_id"] in O
}
path = Path("incoming/units")
path.mkdir(exist_ok=True)
audit = Path("meta/h5")
audit.mkdir(exist_ok=True)
cases = {
    "rheumatoid arthritis": "01.01",
    "systemic lupus erythematosus": "01.02",
    "sjogren syndrome": "01.04",
    "sjögren syndrome": "01.04",
    "systemic sclerosis": "01.05",
    "scleroderma": "01.05",
    "dermatomyositis": "01.07",
    "juvenile dermatomyositis": "01.07",
    "crohn disease": "02.01",
    "crohn's disease": "02.01",
    "cd": "02.01",
    "ulcerative colitis": "02.02",
    "uc": "02.02",
    "primary biliary cholangitis": "02.05",
    "nash": "02.06",
    "celiac disease": "02.09",
    "asthma": "03.01",
    "chronic obstructive pulmonary disease": "03.02",
    "copd": "03.02",
    "idiopathic pulmonary fibrosis": "03.03",
    "cystic fibrosis": "03.04",
    "chronic rhinitis": "03.05",
    "multiple sclerosis": "04.01",
    "ms": "04.01",
    "alzheimer disease": "04.03",
    "parkinson disease": "04.04",
    "atherosclerosis": "05.01",
    "atherosclerotic cardiovascular disease": "05.01",
    "myocarditis": "05.02",
    "type 2 diabetes mellitus": "05.03",
    "obesity": "05.04",
    "psoriasis": "06.01",
    "atopic dermatitis": "06.02",
    "atopic eczema": "06.02",
    "lupus nephritis": "07.02",
    "periodontitis": "08.01",
    "gingivitis": "08.02",
    "pulpitis": "08.09",
    "sepsis": "09.01",
}


def diagnose(s, project):
    w = s.strip().lower()
    if not w or w in ("na", "unknown", "none", "nan", "unassigned"):
        return ("", "")
    if w in (
        "normal",
        "healthy",
        "healthy control",
        "normal control",
        "control",
        "hc",
        "donor",
        "healthy donor",
        "healthy controls",
    ):
        return ("control", "")
    if w == "ad" and "GSE204762" in project:
        return "case", "06.02"
    if w == "mondo_0005011" and "GSE307632" in project:
        return "case", "02.01"
    if re.search("carcinoma|cancer|maligna|neoplasm", w):
        return "exclude", ""
    parts = w.split(" || ")
    c = sorted(set(cases[z] for z in parts if z in cases))
    if c:
        return "case", "|".join(c)
    if w in ("pulmonary emphysema", "pulmonary fibrosis", "inflammatory bowel disease"):
        return ("context", "")
    return "exclude", ""


def col(g, key, n):
    if key not in g:
        return pd.Series(pd.Categorical.from_codes(np.zeros(n, "i1"), [""]))
    d = g[key]
    if "__categories/" + key in g:
        cat = g["__categories/" + key]
        c = cat.asstr()[:] if cat.dtype.kind in "OS" else cat[:].astype(str)
        return pd.Series(pd.Categorical.from_codes(d[:], c))
    if isinstance(d, h5py.Group):
        if "codes" in d:
            cat = d["categories"]
            c = cat.asstr()[:] if cat.dtype.kind in "OS" else cat[:].astype(str)
            return pd.Series(pd.Categorical.from_codes(d["codes"][:], c))
        d = d["values"]
    return pd.Series(d.asstr()[:] if d.dtype.kind in "OS" else d[:].astype(str), dtype="category")


def convert(x, func):
    vals = np.array([func(str(c)) for c in x.cat.categories] + [func("")], object)
    return pd.Categorical(vals[x.cat.codes.to_numpy()])


def gene_info(r):
    v = r["var"]
    n = len(next(iter([v[a] for a in v if isinstance(v[a], h5py.Dataset)])))
    for key in [
        "feature_name",
        "gene_symbols",
        "gene_symbol",
        "gene_name",
        "gene",
        "symbol",
        "Gene",
        "SYMBOL",
        v.attrs.get("_index", "_index"),
        "_index",
        "index",
    ]:
        if key not in v:
            continue
        g = col(v, key, n).astype(object).fillna("").values
        if len(g) and len(set(g)) > 1000:
            return list(map(str, g)), key
    raise ValueError("no whole-transcriptome features")


def info(k):
    rec = O[k]
    p = rec["project"]
    u = F[k]
    i = k[:12]
    src = Path(".cache", k)

    def done(status, **more):
        log = dict(project=p, status=status, **more)
        (audit / (i + ".json")).write_text(json.dumps(log))
        print(i, status, more.get("selected", ""), flush=True)
        return []

    try:
        if k.startswith(("0d6ca5", "e82072")) or p.startswith(
            ("HCA/ec6476", "HCA/dcbb50", "HCA/5a54c")
        ):
            return done("secondary diagnosis or out of scope")
        with src.open("rb") as b:
            isgz = b.read(2) == b"\x1f\x8b"
        if isgz:
            out = src.with_suffix(".h5")
            with gzip.open(src, "rb") as b, out.open("wb") as w:
                shutil.copyfileobj(b, w, 8 << 20)
            src = out
        with h5py.File(src, "r", locking=False) as f:
            obs = f["obs"]
            n = int(rec["n"])
            legacy = isinstance(obs, h5py.Dataset)
            if legacy:
                rawobs = obs[:]
                obs = {t: rawobs[t] for t in rawobs.dtype.names}

            def get(*keys):
                key = next((a for a in keys if a and a in obs), "")
                if not legacy or not key:
                    return col(obs, key, n)
                return pd.Series(
                    pd.Categorical.from_codes(obs[key], f["uns/" + key + "_categories"].asstr()[:])
                )

            def st(*keys):
                return get(*keys).astype(object).fillna("")

            layer = next(
                a
                for a in ["layers/counts", "raw/X", H.get(k, {}).get("layer", ""), "X"]
                if a and a in f
            )
            m = f[layer]
            G = f["raw"] if layer == "raw/X" else f
            g, gkey = (list(G["var"]["index"].astype(str)), "index") if legacy else gene_info(G)
            if isinstance(m, h5py.Group):
                typ = m.attrs.get(
                    "encoding-type", str(m.attrs.get("h5sparse_format", "")) + "_matrix"
                )
                s = m.attrs.get("shape", m.attrs.get("h5sparse_shape"))
                v = m["data"][:100000]
            else:
                typ = "dense"
                s = m.shape
                v = m[:24].ravel()
            assert tuple(s) == (n, len(g)), (s, n, len(g))
            if len(g) < 6000:
                return done("limited feature set", genes=len(g))
            if min(v) < 0:
                return done("scaled negative values")
            scale = (
                "counts"
                if np.max(np.abs(v - np.round(v))) < 1e-5
                else "lognorm"
                if max(v) < 25
                else "normalized"
            )
            di = get(
                "disease",
                u["h5_condition_field"],
                "Diagnosis",
                "health_status",
                "disease_status",
                "diagnosis",
                "Condition",
                "condition",
            )
            if k.startswith("03ae2c"):
                di = pd.Series(
                    convert(
                        get("Donor"),
                        lambda z: "NASH" if "NASH" in z else "normal" if "CTRL" in z else "",
                    )
                )
            if k.startswith("e4a43d"):
                di = pd.Series(convert(get("Source"), lambda z: "normal" if z == "HV" else z))
            arm = convert(di, lambda a: diagnose(a, p)[0])
            dis = convert(di, lambda a: diagnose(a, p)[1])
            ok = arm != "exclude"
            if "is_primary_data" in obs:
                ok &= st("is_primary_data").isin(["True", "1", "true"]).values
            for t in [
                "scrub_doublets",
                "predicted_doublets",
                "predicted_doublets_default",
                "predicted_doublet",
                "doublet",
                "doublet_class",
                "scDblFinder.class",
            ]:
                if t in obs:
                    ok &= ~st(t).isin(["True", "1", "true", "doublet", "Doublet"]).values
            if p.startswith("CELLxGENE") and not (ok & np.isin(arm, ["context", "case"])).any():
                return done("no qualifying diagnosis", n=n)
            ix = np.flatnonzero(ok)
            if len(ix) == 0:
                return done("no qualifying rows", n=n, diseases=list(di.cat.categories)[:35])
            donor = get(
                "donor_id",
                "patient_id",
                u["h5_donor_field"],
                "individual",
                "donor",
                "patient",
                "subject_id",
                "DonorID",
                "patientID",
            )
            ns = projects[p]["block"]

            def dh(a):
                return (
                    tag(ns + "|" + a.strip())
                    if a.strip().lower()
                    not in (
                        "unknown",
                        "pooled",
                        "nan",
                        "na",
                        "none",
                        "",
                        "n/a",
                        "unassigned",
                        "not available",
                        "not applicable",
                        "-1",
                        "missing",
                        "multiple",
                        "pool",
                    )
                    else ""
                )

            if legacy:
                donor = get("Donor")
            if k.startswith("a728d6"):
                donor = get("no_valid_id")
            dd = convert(donor, dh)
            md = H.get(k, {}).get("suspension_terms", "")
            if k.startswith("03ae2c"):
                md = "nucleus"
            if k.startswith("e4a43d"):
                md = "cell"
            if md not in ("cell", "nucleus"):
                md = (
                    "nucleus"
                    if "snrna" in projects[p]["title"].lower()
                    else "cell"
                    if p.startswith(
                        (
                            "GEO/GSE204762",
                            "GEO/GSE233145",
                            "GEO/GSE193770",
                            "GEO/GSE307632",
                            "专题资源/Gut Cell",
                            "GEO/GSE222374",
                            "HCA/c0518",
                            "ArrayExpress/E-MTAB-169",
                        )
                    )
                    else "unknown"
                )
            mode = convert(get("suspension_type"), lambda a: a if a in ("cell", "nucleus") else md)
            label = get(
                rec["label_key"],
                "cell_type",
                "Cell_type",
                "Cell Type",
                "annotation",
                "celltype",
                "CellType",
                "cell_type_annotation",
            )
            tissue = get("tissue", u["h5_tissue_field"], "Tissue", "organ", "Organ")
            if legacy:
                tissue = get("Location")
            if p in [
                "GEO/GSE212837",
                "GEO/GSE204762",
                "GEO/GSE233145",
                "GEO/GSE222374",
                "GEO/GSE193770",
            ]:
                tissue = pd.Series(
                    pd.Categorical.from_codes(
                        np.zeros(n, "i1"),
                        [
                            {
                                "GEO/GSE212837": "liver",
                                "GEO/GSE204762": "skin",
                                "GEO/GSE233145": "bronchial epithelium culture",
                                "GEO/GSE222374": "lung",
                                "GEO/GSE193770": "blood",
                            }[p]
                        ],
                    )
                )
            meta = pd.DataFrame(
                dict(
                    row=ix,
                    donor=dd[ix],
                    arm=arm[ix],
                    diagnosis=dis[ix],
                    disease=di.iloc[ix].array,
                    label=label.iloc[ix].array,
                    tissue=tissue.iloc[ix].array,
                    mode=mode[ix],
                )
            )
            meta.to_pickle(".cache/" + i + ".pkl")
            gfile = Path("meta", i + ".genes.tsv")
            pd.DataFrame({"gene": g}).to_csv(gfile, sep="\t", index=False)
            if gkey == "feature_name" and G["var"].attrs.get("_index", "_index") in G["var"]:
                ens = col(G["var"], G["var"].attrs.get("_index", "_index"), len(g))
                pd.DataFrame({"id": ens, "gene": g}).to_csv(
                    "meta/" + i + ".map.tsv", sep="\t", index=False
                )
            ctx = dict(
                file_id=k,
                project=p,
                mode=md,
                scale=scale,
                source_is_filtered=True,
                source_name=u["name"],
                layer=layer,
                typ=typ,
                gene_key=gkey,
                tissue="",
                n=n,
                selected=len(ix),
                features=len(g),
                donors=len(set(dd[ix]) - {""}),
                sample_names=list(di.cat.categories)[:80],
            )
            (audit / (i + ".context")).write_text(json.dumps(ctx))
            jobs = []
            for a in range(0, n, 65000 if typ == "csr_matrix" else n):
                b = min(n, a + (65000 if typ == "csr_matrix" else n))
                l, h = ix.searchsorted([a, b])
                if l < h:
                    jobs.append((str(src), ctx, int(l), int(h)))
            return jobs
    except Exception as e:
        traceback.print_exc()
        return done("error", error=str(e))


def write(args):
    src, c, l, h = args
    k = c["file_id"]
    i = k[:12]
    d = path / ("h" + i + "r" + str(l))
    d.mkdir(exist_ok=True)
    if (d / "READY").exists():
        return True
    try:
        tab = pd.read_pickle(".cache/" + i + ".pkl").iloc[l:h]
        ix = tab.row.values
        g = c["features"]
        with h5py.File(src, "r", locking=False, rdcc_nbytes=16 << 20) as f:
            x = f[c["layer"]]
            if c["typ"] == "csr_matrix":
                a = int(ix[0])
                b = int(ix[-1]) + 1
                ptr = x["indptr"][a : b + 1].astype("i8")
                z = slice(ptr[0], ptr[-1])
                idx = x["indices"][z]
                val = x["data"][z]
                ptr -= ptr[0]
                if c["scale"] == "counts" and val.max(initial=0) < 32768:
                    val = val.astype("i2")
                X = sp.csr_matrix((val, idx, ptr), shape=(b - a, g))
                X = X[ix - a] if len(ix) != b - a else X
            elif c["typ"] == "csc_matrix":
                X = sp.csc_matrix(
                    (x["data"][:], x["indices"][:], x["indptr"][:]), shape=(c["n"], g)
                ).tocsr()[ix]
            else:
                X = sp.vstack(
                    [sp.csr_matrix(x[a : a + 512]) for a in range(0, c["n"], 512)], format="csr"
                )[ix]
        X.eliminate_zeros()
        sp.save_npz(d / "X.npz", X, compressed=False)
        shutil.copyfile("meta/" + i + ".genes.tsv", d / "genes.tsv")
        tab.to_csv(
            d / "obs.tsv.gz",
            index=False,
            sep="\t",
            compression={"method": "gzip", "compresslevel": 1},
        )
        (d / "meta.json").write_text(json.dumps({**c, "n": len(ix), "source_n": c["n"]}))
        (d / "READY").touch()
        return True
    except Exception:
        traceback.print_exc()
        return False


def run():
    seen = set()
    ctx = mp.get_context("fork")
    pending = {}
    jobs = {}
    with ctx.Pool(5) as pool, ctx.Pool(18) as workers:
        while True:
            for k in sorted(O):
                if (
                    k not in seen
                    and (Path(".cache") / k).exists()
                    and not (audit / (k[:12] + ".json")).exists()
                ):
                    seen.add(k)
                    pending[k] = pool.apply_async(info, (k,))
            for k, z in list(pending.items()):
                if z.ready():
                    w = z.get()
                    del pending[k]
                    if w:
                        jobs[k] = [workers.apply_async(write, (t,)) for t in w]
            for k, z in list(jobs.items()):
                if all(x.ready() for x in z):
                    ok = all(x.get() for x in z)
                    i = k[:12]
                    c = json.loads((audit / (i + ".context")).read_text())
                    (audit / (i + ".json")).write_text(
                        json.dumps({**c, "status": "ready" if ok else "partial"})
                    )
                    print(i, "saved", len(z), c["selected"], ok, flush=True)
                    del jobs[k]
            if Path("logs/staged").exists() and not pending and not jobs:
                break
            time.sleep(2)


if __name__ == "__main__":
    run()
