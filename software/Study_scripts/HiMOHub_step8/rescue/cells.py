from stage import *
import numpy as np, scipy.sparse as sp, subprocess, tempfile, traceback

samples = defaultdict(dict)
for x in rows(inv / "geo_samples.tsv.gz"):
    samples[x["project"]][x["sample_id"]] = x
units = base / "units"
units.mkdir(exist_ok=True)


def project(k):
    p = sorted(set(files[k]["project"].split("|")) & proj.keys())
    return p[0]


def omit(msg):
    raise ValueError(msg)


def hsh(z):
    return hashlib.sha256(z.encode()).hexdigest()[:20]


def decode(k):
    a = files[k]
    p = project(k)
    n = a["name"]
    gsm = a["gsm"] or n.split("_")[0]
    x = samples[p].get(gsm, {})
    if x.get("organism") not in (None, "", "Homo sapiens", "human", "Human"):
        omit("non-human sample")
    if re.search(r"\b(mouse|murine|mm10|rattus)\b", n, re.I):
        omit("non-human file")
    defmode = (
        "nucleus"
        if re.search(r"nuclei|single[ -]nucle|snrna|sn-rna", proj[p]["title"] + " " + n, re.I)
        else "cell"
    )
    if p in ("GEO/GSE180759",):
        defmode = "nucleus"
    tissue = x.get("tissue", "") or ""
    if not tissue:
        tissues = set(y.get("tissue", "") for y in samples[p].values()) - {""}
        if len(tissues) == 1:
            tissue = tissues.pop()
    arm = {"case": "case", "healthy_label": "control", "healthy": "control"}.get(
        x.get("group_label", ""), ""
    )
    if p == "GEO/GSE114374":
        arm = "case" if "_UC_" in n else "control"
    return p, n, x.get("donor_code", ""), arm, tissue, defmode


def emit(
    k, X, genes, barcodes=None, id0=None, filtered=True, scale="counts", extras=None, source=""
):
    p, n, d0, a0, tissue, mode = decode(k)
    id0 = id0 or k
    folder = units / id0
    if (folder / "READY").exists():
        return
    X = X.tocsr()
    X.sum_duplicates()
    X.eliminate_zeros()
    genes = [g.strip('" \t\r\n') for g in genes]
    if len(genes) != X.shape[1] or len(genes) < 1000 or X.shape[0] < 30:
        omit("wrong_shape_" + str(X.shape))
    if barcodes is not None and len(barcodes) != X.shape[0]:
        omit("barcode_count_mismatch")
    if len(set(genes)) < 1000:
        omit("too few unique genes")
    if sum(g.startswith("ENSG") for g in genes) > 200:
        gid = "ENSG"
    elif sum(bool(re.match(r"^[A-Z][A-Z0-9_.-]*$", g)) for g in genes) > 800:
        gid = "symbol"
    else:
        omit("no human RNA feature identifiers")
    if not X.nnz:
        omit("empty")
    if scale == "counts":
        if X.dtype.kind == "f":
            for i in range(0, X.nnz, 4000000):
                a = X.data[i : i + 4000000]
                if not np.all(np.isfinite(a) & (a >= 0) & (a == np.floor(a))):
                    omit("noninteger_or_invalid")
        X.data = X.data.astype("i4", copy=False)
        if np.min(X.data) < 0:
            omit("negative")
        ix = np.flatnonzero((X.sum(1).A1 >= 500) & (np.diff(X.indptr) >= 200))
        if len(ix) < 30:
            omit("few_passing_cells")
        X = X[ix]
    else:
        ix = np.arange(X.shape[0])
    folder.mkdir(exist_ok=True)
    sp.save_npz(folder / "X.npz", X, compressed=False)
    save(folder / "genes.tsv", ({"gene": g} for g in genes))

    def obs():
        for j in ix:
            bc = barcodes[j] if barcodes is not None else ""
            d, a, l, t = d0, a0, "", tissue
            if p == "GEO/GSE171541":
                t = "lung"
                a = (
                    "control"
                    if bc.lower().startswith("ctl.")
                    else "case"
                    if bc.lower().startswith("copd")
                    else ""
                )
            if p == "GEO/GSE162183":
                t = "skin"
                a = "control" if bc.startswith("Ctrl") else "case" if bc.startswith("Psor") else ""
            if extras:
                if "arm" in extras:
                    a = extras["arm"][j]
                if "donor" in extras:
                    d = extras["donor"][j]
                if "label" in extras:
                    l = extras["label"][j]
                if "tissue" in extras:
                    t = extras["tissue"][j]
            yield dict(
                row=int(j),
                donor=d,
                arm=a,
                label=l,
                tissue=t,
                mode=mode,
                barcode=hsh(p + "|" + bc) if bc else "",
            )

    save(folder / "obs.tsv.gz", obs())
    md = dict(
        file_id=k,
        project=p,
        mode=mode,
        tissue=tissue,
        scale=scale,
        source_is_filtered=filtered,
        gene_id=gid,
        source_name=n,
        member=source,
        n=len(ix),
        n_input=len(barcodes) if barcodes is not None else None,
        features=X.shape[1],
    )
    (folder / "meta.json").write_text(json.dumps(md, ensure_ascii=False))
    (folder / "READY").touch()
    print("READY", p, n, id0[:10], len(ix), len(genes), mode, scale, flush=True)


def dense(k):
    file = loc(k)
    with gzip.open(file, "rt") as h:
        line = h.readline().rstrip("\r\n")
        spc = "\t" if "\t" in line else "," if "," in line else " "
        bc = [g.strip('"') for g in line.split(spc)]
    if len(bc) < 30:
        omit("short table")
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        s = tmp + "/arr"
        with subprocess.Popen(["gzip", "-dc", str(file)], stdout=subprocess.PIPE) as pr:
            r = subprocess.run(
                [str(cache / "sparser"), s, str(ord(spc))], stdin=pr.stdout, stdout=subprocess.PIPE
            )
            pr.stdout.close()
            if r.returncode:
                omit("dense_error_" + str(r.returncode))
            if pr.wait() != 0:
                omit("corrupt_archive")
        n, v = map(int, r.stdout.split())
        if len(bc) == n + 1:
            bc = bc[1:]
        genes = [g.strip().strip('"') for g in open(s + ".gene")]
        X = sp.csr_matrix(
            (
                np.fromfile(s + ".val", "<f4"),
                np.fromfile(s + ".ix", "<i4"),
                np.fromfile(s + ".ptr", "<i8"),
            ),
            shape=(len(genes), n),
        )
        assert X.nnz == v
        return X.T.tocsr(), genes, bc


def run(k):
    try:
        if (units / k / "READY").is_file():
            return
        X, g, c = dense(k)
        emit(k, X, g, c)
    except Exception as e:
        print("FAIL", k, files[k]["name"], str(e)[:120], flush=True)


if __name__ == "__main__":
    v = [
        k
        for k in files
        if project(k)
        in (
            "GEO/GSE171541",
            "GEO/GSE114374",
            "GEO/GSE116222",
            "GEO/GSE162183",
            "GEO/GSE127136",
            "GEO/GSE142582",
            "GEO/GSE235508",
            "GEO/GSE173706",
            "GEO/GSE133028",
        )
        and files[k]["format"] == "text_or_table"
        and int(files[k]["bytes"]) > 1e6
        and loc(k).exists()
    ]
    with cf.ProcessPoolExecutor(4) as e:
        list(e.map(run, sorted(v, key=lambda i: -int(files[i]["bytes"]))))
