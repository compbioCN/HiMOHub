from common import *
import numpy as np


def submit(
    job,
    p,
    mod,
    disease,
    tissue,
    contrast,
    unit,
    meta,
    features,
    values,
    adj="none",
    method="HC3",
    sym=None,
    note="",
    entity="participant code",
    paired=False,
):
    out = H / "input" / job
    out.mkdir(parents=True, exist_ok=True)
    y = np.asarray(values)
    assert (
        y.shape == (len(meta), len(features))
        and len(set(features)) == len(features)
        and np.isfinite(y).all()
    ), (job, y.shape)
    assert len(set(v["sample"] for v in meta)) == len(meta)
    assert all(r["arm"] in ("case", "control") for r in meta)
    a, b = [[r["donor"] for r in meta if r["arm"] == g] for g in ("case", "control")]
    assert len(a) == len(set(a)) and len(b) == len(set(b)) and min(len(a), len(b)) >= 3
    if paired:
        assert set(a) == set(b)
    else:
        assert not set(a) & set(b)
    if sym is None:
        sym = [""] * len(features)
    assert len(sym) == len(features)
    save(out / "design.tsv", meta)
    save(out / "features.tsv", [dict(feature=f, symbol=s) for f, s in zip(features, sym)])
    save(
        out / "model.tsv",
        [
            dict(
                job=job,
                project=acc(p),
                modality=mod,
                disease_id=disease,
                tissue=tissue,
                contrast=contrast,
                unit=unit,
                direction="case minus control",
                entity=entity,
                method=method,
                adjust=adj,
                n_case=len(a),
                n_control=len(b),
                paired=int(paired),
                note=note,
            )
        ],
    )
    with gzip.open(out / "matrix.tsv.gz", "wt") as f:
        np.savetxt(f, y.T, fmt="%d" if y.dtype.kind in "iu" else "%.12g", delimiter="\t")
    print(job, len(a), len(b), len(features), flush=True)
