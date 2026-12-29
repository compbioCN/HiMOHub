"""Apply dual-label donor selection to already aggregated matrices and verify it after a raw rerun."""

from atlasio import *
from sources import cache
from scipy.sparse import load_npz, save_npz
import numpy as np, importlib, h5py
from collections import Counter

get = importlib.import_module("01_cells").get
with h5py.File(cache / "ae9020.h5ad", "r") as f:
    o = f["obs"]
    di = get(o["disease"])
    age = get(o["Age"])
    dd = get(o["donor_id"])
    ctrl = get(o["Control"]).astype(float)
    primary = get(o["is_primary_data"]) & (get(o["suspension_type"]) == "nucleus")
    for j, lo, hi, group in [("ADem_cortex", 65, 95, "AD"), ("Park_cortex", 72, 94, "PD")]:
        if j not in sys.argv[1:]:
            continue
        a = Path("analysis") / j
        (r,) = rows(a / "summary.tsv")
        subset = primary & (age >= lo) & (age <= hi)
        assert (get(o[group])[subset & (di == r["case_label"])].astype(float) == 1).all()
        invalid = subset & (di == "normal") & (ctrl != 1)
        wanted = subset & (((di == "normal") & (ctrl == 1)) | (di == r["case_label"]))
        key = lambda d: hashlib.sha256((r["source"] + "|" + d).encode()).hexdigest()[:20]
        units = {key(d): v for d, v in Counter(dd[wanted]).items()}
        qc = list(rows(a / "qc.tsv"))
        old = len(qc)
        qc = [x for x in qc if x["donor"] in units]
        assert len(qc) == len(units) and all(int(x["eligible"]) == units[x["donor"]] for x in qc)
        js(
            "logs/" + j + "_controls.json",
            dict(
                kept=len(qc),
                case=sum(x["arm"] == "case" for x in qc),
                controls=sum(x["arm"] == "control" for x in qc),
                ambiguous=len(set(dd[invalid])),
                ambiguous_nuclei=int(invalid.sum()),
            ),
        )
        if len(qc) == old:
            continue
        ctype = [x for x in rows(a / "cell_types.tsv") if x["donor"] in units]
        pb = list(rows(a / "pseudobulk.tsv"))
        ix = [i for i, x in enumerate(pb) if x["donor"] in units]
        pb = [pb[i] for i in ix]
        M = load_npz(a / "counts.npz")[ix]
        assert all(M.sum(axis=1).A1 == [int(x["umi"]) for x in pb])
        for k in ("eligible", "after_doublet", "kept"):
            r[k] = sum(int(x[k]) for x in qc)
        r.update(
            donors=len(qc),
            total_umi=int(M.sum()),
            cell_labels=len(set(x["cell_type"] for x in ctype)),
            lineages=len(set(x["lineage"] for x in ctype)),
        )
        from pack import export

        export(a / "counts.npz", M)
        for filename, items in [
            ("qc", qc),
            ("summary", [r]),
            ("cell_types", ctype),
            ("pseudobulk", pb),
        ]:
            save(a / (filename + ".tsv"), items)
        with open(cache / (j + ".bin"), "wb") as b:
            for i in range(0, M.shape[0], 64):
                M[i : i + 64].toarray().astype("<i4").tofile(b)
