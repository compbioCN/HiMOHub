from visits import *
from screen import root as expr
import glob, gzip, csv, time

A = ["FOXP3", "RTKN2", "CTLA4", "IL2RA", "IKZF2", "TIGIT"]
B = ["SLC4A10", "NCR3", "TRAV1-2", "IL18RAP", "RORC", "KLRB1"]
targets = set(M) - set(A + B)
allg = set(A + B) | targets


def paths(id):
    return glob.glob(expr.replace("GEO_*", f"GEO_GSE{id}"))[0]


def meta(id):
    names = {}
    with gzip.open(paths(id), "rt", errors="replace") as fi:
        for row in csv.reader(fi, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!Sample_geo_accession":
                names = row[1:]
                data = [{} for _ in names]
            if row[0] == "!Sample_characteristics_ch1":
                for dic, v in zip(data, row[1:]):
                    if ": " in v:
                        k, a = v.split(": ", 1)
                        dic[k.split(" (")[0].lower()] = a
            if row[0] == "!Sample_supplementary_file":
                for dic, v in zip(data, row[1:]):
                    dic["cel"] = v.split("/")[-1].split("_")[-1].removesuffix(".gz")
            if row[0] == "!series_matrix_table_begin":
                break
    return pd.DataFrame(data, index=names)


def probes():
    dest = H / "selected_probes.tsv"
    if dest.is_file():
        return read(dest)
    sel = []
    for line in gzip.open(H / "GPL17586.table.gz", "rt", errors="ignore"):
        if line.startswith("!platform_table_end"):
            break
        if not line.startswith("TC"):
            continue
        k = line.split("\t")
        if len(k) < 8:
            continue
        gs = {a.split(" // ")[1] for a in k[7].split(" /// ") if " // " in a} - {"---", ""}
        if len(gs) == 1 and (gs & allg):
            sel.append({"probe": k[0], "gene": next(iter(gs))})
    z = pd.DataFrame(sel)
    print(
        "probe coverage",
        len(z),
        z.gene.nunique(),
        len(targets),
        set(A + B) - set(z.gene),
        flush=True,
    )
    z.to_csv(dest, sep="\t", index=False)
    return z


def pull(id):
    t = meta(id)
    if "treatment" in t:
        print(pd.crosstab(t.time, t.treatment))
    else:
        print(t.groupby(["time", "batch", "group"]).size())
    sel = probes().set_index("probe").gene.to_dict()
    fn = glob.glob(str(Path(paths(id)).parent / "*preprocessed.txt.gz"))[0]
    print(id, len(t), len(t.cel.unique()), flush=True)
    rows = []
    with gzip.open(fn, "rt") as f:
        hdr = f.readline().strip().replace('"', "").split("\t")[1:]
        print("samples", len(hdr), len(set(hdr) & set(t.cel)))
        assert len(set(hdr)) == len(t) == len(set(t.cel)) and set(hdr) == set(t.cel)
        for line in f:
            g, v = line.split("\t", 1)
            g = g.strip('"').split(":")[0]
            if g in sel:
                rows.append(pd.Series(np.fromstring(v, dtype=float, sep="\t"), name=sel[g]))
    y = pd.DataFrame(rows).groupby(level=0).mean().T
    print(id, len(y.columns), set(A + B) - set(y.columns), flush=True)
    assert len(y.columns) >= 0.15 * len(targets)
    y.index = hdr
    y = y.loc[t.cel].reset_index(drop=True)
    # Only study scores, no identifiers exported.
    z = score(y)
    z.to_pickle(H / f"tmp_scores{id}.pkl")


def score(y):
    a = [g for g in A if g in y]
    b = [g for g in B if g in y]
    m = sorted(set(y) & targets)
    assert len(a) >= 4 and len(b) >= 4
    assert y.notna().all().all()
    z = (y - y.mean()) / y.std()
    out = pd.DataFrame(
        dict(
            Treg=z[a].mean(axis=1),
            MAIT=z[b].mean(axis=1),
            STAT1=z[m].mul(pd.Series({g: M[g] for g in m}), axis=1).mean(axis=1),
        )
    )
    out["Balance"] = out.Treg - out.MAIT
    return (out - out.mean()) / out.std()


if __name__ == "__main__":
    for id in [88886, 88885, 88884]:
        try:
            pull(id)
        except Exception as e:
            import traceback

            traceback.print_exc()
