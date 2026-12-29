"""Exploratory COMBAT cross-check. No observations enter the main analysis."""

import ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
from agg import *
import h5py

tag = "e4a43d"
r = single(tag)
pr = r["projects"]
fid = r["file_id"]
job = "COMBAT_Sepsis_exploratory"
p = cache / "combat.h5ad"
if p.exists():
    assert p.stat().st_size == int(r["expected_bytes"])
    h = hashlib.sha256()
    with p.open("rb") as f:
        while b := f.read(8 * 1024 * 1024):
            h.update(b)
    (cache / (fid + ".sha")).write_text(h.hexdigest())
else:
    p = cp(tag)
assert sha(tag) == "0e92df95813f4e04763a99b1a31f4a600afe2d678dcd46cead7088cc5e4ad6b7"
print("Input", sha(tag), flush=True)


def get(o):
    if isinstance(o, h5py.Group):
        ix = o["codes"][:]
        assert ix.min() >= 0
        return o["categories"][:][ix]
    return o[:]


def lin(t):
    if "monocyte" in t:
        return "MonoMac"
    if "T cell" in t or "thymocyte" in t or "T regulatory" in t:
        return "T"
    return {
        "B cell": "B",
        "plasmablast": "Plasma",
        "natural killer cell": "NK",
        "dendritic cell": "DC",
        "mast cell": "Mast",
        "hematopoietic stem cell": "Other",
        "blood cell": "Other",
        "megakaryocyte-erythroid progenitor cell": "Other",
        "enucleated reticulocyte": "Other",
    }[t]


with h5py.File(p, "r", locking=False) as f:
    o = f["obs"]
    source = get(o["Source"])
    did = get(o["donor_id"])
    sample = get(o["scRNASeq_sample_ID"])
    use = np.isin(source, [b"Sepsis", b"HV"])
    for k, v in [
        ("is_primary_data", True),
        ("Institute", b"Oxford"),
        ("tissue", b"blood"),
        ("suspension_type", b"cell"),
        ("assay", b"10x 5' v1"),
    ]:
        assert (get(o[k])[use] == v).all()
    full = get(o["disease"])
    attrs = {}
    design = []
    choice = set()
    age = get(o["Age"])
    sex = get(o["sex"])
    for src, expected, disease, n in [
        (b"Sepsis", "Sepsis", b"COVID-19", 23),
        (b"HV", "normal", b"normal", 10),
    ]:
        donors = set(did[source == src])
        manifest = {
            t[0].encode()
            for t in C.execute(
                "select distinct donor_id from hca_donors where project=? and disease_raw=?",
                (pr, expected),
            )
        }
        assert len(donors) == n and manifest == donors and (full[source == src] == disease).all()
        for d in sorted(donors):
            mask = did == d
            assert (source[mask] == src).all()
            codes = sorted(set(sample[mask]))
            choice.add(codes[0])
            assert all(s.startswith(d + b"-") for s in codes)
            (a,) = set(age[mask])
            (s,) = set(sex[mask])
            mid = sum(map(int, a.split(b"-"))) / 2
            attrs[d.decode()] = dict(label=src.decode(), age=mid, sex=s.decode())
            for i, code in enumerate(codes):
                design.append(
                    dict(
                        donor=donor(pr, d.decode()),
                        sample=donor(pr, code.decode()),
                        source=src.decode(),
                        manifest=expected,
                        disease_field=disease.decode(),
                        selected=int(i == 0),
                        code_order=code.split(b"-")[1].decode(),
                        cells=int((sample == code).sum()),
                    )
                )
    assert len(choice) == 33 and len(design) == 35 and len(attrs) == 33
    tab(here / "label_audit.tsv", design)
    select = use & np.isin(sample, list(choice))
    assert select.sum() == sum(x["cells"] for x in design if x["selected"])
    ids = np.array([z.decode() for z in did[select]], dtype=object)
    labels = np.array([z.decode() for z in get(o["cell_type"])[select]], dtype=object)
    mp = {z: lin(z) for z in set(labels)}
    a = f["raw/X"]
    v = f["raw/var"]
    genes = list(zip(v["gene_ids"].asstr()[:], [z.decode() for z in get(v["feature_name"])]))
    assert len(set(g[0] for g in genes)) == len(genes) == 37298
    n, m = a.attrs["shape"]
    assert n == len(did) == 836148 and len(genes) == m
    ix = a["indptr"][:]
    assert ix[0] == 0 and ix[-1] == len(a["data"]) == len(a["indices"]) and (np.diff(ix) >= 0).all()
    print("selection", int(use.sum()), int(select.sum()), mp, flush=True)
    blocks = []
    for i in range(0, n, 100000):
        j = min(i + 100000, n)
        u, v = ix[i], ix[j]
        dat = a["data"][u:v]
        idx = a["indices"][u:v]
        assert (
            np.all(np.isfinite(dat))
            and dat.min() >= 0
            and dat.max() < 2**28
            and np.all(dat == np.trunc(dat))
        )
        assert idx.min() >= 0 and idx.max() < m
        z = sp.csr_matrix((dat.astype("int32"), idx, ix[i : j + 1] - u), shape=(j - i, m))
        blocks.append(z[select[i:j]])
        print("checked raw rows", j, flush=True)
    M = sp.vstack(blocks, format="csr")
    del blocks
    M.sum_duplicates()
    M.eliminate_zeros()
    D = Data(pr)
    D.add(tag, [], M, genes, ids, attrs, labels, mp, "one library per donor")
    assert D.mt > 0
    D.save(
        job,
        "09.01",
        "sepsis",
        "blood",
        "Exploratory only. Oxford Source and HCA donor table agree, disease field conflicts. Lowest available specimen code per donor. Age band midpoint and sex adjusted.",
        "age+sex",
        "Sepsis",
        "HV",
    )
    q = here / "analysis" / job / "summary.tsv"
    with open(q) as fl:
        (record,) = list(csv.DictReader(fl, delimiter="\t"))
    record.update(
        layer="raw/X",
        primary=int(sum(get(o["is_primary_data"]).astype("int64"))),
        source_rows=int(n),
    )
    tab(q, [record])
