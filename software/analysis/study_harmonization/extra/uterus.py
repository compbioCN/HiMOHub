from libs import *
import tarfile, concurrent.futures


def reader(row):
    r, s = row
    tag = r["file_id"]
    npz = cache / (tag + ".nuc.npz")
    ff = cache / (tag + ".features.json")
    if npz.exists() and ff.exists():
        return sp.load_npz(npz), json.loads(ff.read_text())
    raw = {}
    with tarfile.open(cp(tag), "r:*") as tf:
        for ft in tf.getmembers():
            if not ft.isfile() or ft.name.split("/")[-1].startswith((".", "_")):
                continue
            assert ft.size < 2e9
            k = ft.name.split("/")[-1].split(".")[0]
            assert k not in raw
            v = tf.extractfile(ft).read()
            raw[k] = gzip.decompress(v) if v.startswith(b"\x1f\x8b") else v
    lab = raw["barcodes"].decode().splitlines()
    f = [r.split("\t") for r in raw["features"].decode().splitlines()]
    z = mmread(io.BytesIO(raw["matrix"])).T.tocsr()
    assert (
        len(lab) == len(set(lab))
        and z.shape == (len(lab), len(f))
        and z.data.min() >= 0
        and z.data.max() < 2**30
        and np.all(z.data == np.floor(z.data))
    )
    idx = [j for j, v in enumerate(f) if len(v) == 2 or v[2] == "Gene Expression"]
    assert len(idx) > 15000
    z = z[:, idx]
    z.data = z.data.astype(np.int32)
    z.sort_indices()
    z.eliminate_zeros()
    f = [f[i][:2] for i in idx]
    sp.save_npz(npz, z, compressed=False)
    ff.write_text(json.dumps(f))
    return z, f


def sel(tech):
    k = "14039"
    items = {r["name"]: r for r in data(k)}
    for s in sdrf(k):
        d = s["Characteristics[individual]"]
        name = s["Source Name"]
        fn = s["Derived Array Data File"]
        p = s["Characteristics[menstrual_cycle_stage]"]
        if s["Characteristics[10x technology]"] != tech or p not in ["Proliferative", "Secretory"]:
            continue
        if fn != name + ".tar.gz" or d not in name:
            continue
        yield items[fn], s


def job(tech):
    k = "14039"
    a = Data(keys[k], tech == "snRNAseq")
    run = list(sel(tech))
    for r, s in run:
        if r["name"] in ("UA_Endo12449300_FX9027.tar.gz", "UA_Endo12865963_FX1087.tar.gz"):
            continue
        z, f = reader((r, s))
        d = s["Characteristics[individual]"]
        v = s["Characteristics[disease]"]
        p = s["Characteristics[menstrual_cycle_stage]"]
        b = tech + d
        print(r["name"], z.shape, len(f), flush=True)
        assert len(f) == len({q[0] for q in f})
        attrs = {b: dict(label=v, cycle=p, subject=donor(a.pr, d))}
        a.add(
            r["file_id"],
            [ann(k, "sdrf")],
            z,
            f,
            [b] * z.shape[0],
            attrs,
            ["All_captured"] * z.shape[0],
            {"All_captured": "All_captured"},
            r["name"],
        )
    a.save(
        "ENDO_" + tech + "_uterus",
        "07.05",
        "endometriosis",
        "endometrium",
        "endometriosis vs normal, matched file and subject labels; aggregate repeats by individual; proliferative or secretory phase only; shared across assay types",
        "cycle",
        "endometriosis",
        "normal",
    )


if __name__ == "__main__":
    if sys.argv[1] == "prepare":

        def f(row):
            try:
                z, ft = reader(row)
                return (row[0]["name"], z.shape, ft[0])
            except Exception as e:
                return ("ERROR", row[0]["name"], repr(e))

        with concurrent.futures.ThreadPoolExecutor(3) as pool:
            for v in pool.map(f, [*sel("snRNAseq"), *sel("scRNAseq")]):
                print(v, flush=True)
    else:
        job(sys.argv[1])
