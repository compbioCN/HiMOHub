"""Build a read-only donor-level input matrix and recompute every S367 estimate."""

from pathlib import Path
from hashlib import sha256
import csv, gzip, io, json, os, sys, zlib

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

D = Path(__file__).resolve().parent
sys.path.insert(0, str(D.parent))
from lineages367 import prepare as source
import lineages367 as previous
from ileum362 import prepare as base

FIELDS = (
    "total",
    "composition",
    "within",
    "one_sided",
    "sparse",
    "sensitive_composition",
    "sensitive_within",
)
TOL = 1.0e-12


def audit(full, counts, both, qual, one, observed, genes):
    """Independently form counterfactual contributions and remove each donor."""
    pct = counts / counts.sum(axis=2)[:, :, None]
    scale = counts.sum(axis=2)[:, :, None, None]
    contributed = full / scale
    delta = contributed[:, 1] - contributed[:, 0]
    mean = np.divide(
        full, counts[:, :, :, None], out=np.zeros_like(full), where=counts[:, :, :, None] > 0
    )
    c = ((pct[:, 1] - pct[:, 0]) / 2)[:, :, None] * (mean[:, 1] + mean[:, 0])
    w = ((pct[:, 1] + pct[:, 0]) / 2)[:, :, None] * (mean[:, 1] - mean[:, 0])
    sparse = both & ~qual
    parts = [
        delta,
        c * qual[:, :, None],
        w * qual[:, :, None],
        delta * one[:, :, None],
        delta * sparse[:, :, None],
        c * both[:, :, None],
        w * both[:, :, None],
    ]
    masks = [both | one, qual, qual, one, sparse, both, both]
    expected = np.concatenate(
        [
            np.frombuffer(previous._block(j), dtype="<f8").reshape(-1, len(observed), 8)
            for j in range(len(previous._index()[0]["offsets"]))
        ],
        axis=0,
    )
    err = 0.0
    for j, x in enumerate([contributed[:, 1], contributed[:, 0], *parts[1:]]):
        err = max(err, float(np.max(abs(x[:, observed, :].mean(0) - expected[:, :, j].T))))
    assert err < 1e-10
    rows = {}
    for field, x, mask in zip(FIELDS, parts, masks):
        vals = x.sum(1)
        point = vals.mean(0)
        loo = np.array([np.delete(vals, j, axis=0).mean(0) for j in range(len(vals))])
        detected = ((full.sum(1) > 0) & mask[:, :, None]).any(axis=1).sum(axis=0)
        upper = loo.max(0)
        lower = loo.min(0)
        flip = ((point > TOL) & (lower < -TOL)) | ((point < -TOL) & (upper > TOL))
        same = ((point > TOL) & (lower > TOL)) | ((point < -TOL) & (upper < -TOL))
        assert not np.any(same & flip)
        candidates = np.flatnonzero(flip)
        ranked = candidates[np.argsort(-np.minimum(abs(lower[candidates]), abs(upper[candidates])))]
        rows[field] = dict(
            support=int(mask.any(1).sum()),
            detected_at_least_two=int((detected > 1).sum()),
            reversals=int(flip.sum()),
            same_sign_all=int(same.sum()),
            other=int((~flip & ~same).sum()),
            examples=[genes[j] for j in ranked[:4]],
        )
    return err, rows


def release():
    known, genes, n, depth, full, minimum, direct = source.collect()
    prev = previous.summary()
    assert minimum == prev["min_observed_cell_depth"] and direct < 1e-10
    assert previous._index()[0]["genes"] == genes
    comp, detail, observed, stats, qual, both, one = source.composition(known, n, depth)
    assert comp == previous.composition() and base.table(detail) == previous.donors_tsv()
    assert stats["global_p"] == prev["global_p"] and list(base.ARMS) == ["adjacent", "inf"]
    err, results = audit(full, n, both, qual, one, observed, genes)
    classes = [list(known)[i] for i in observed]
    offsets = []
    data = bytearray()
    blocksize = 32
    for j in range(0, len(genes), blocksize):
        # Panel for each gene, then donor, observed class, inflamed and adjacent.
        x = full[:, ::-1, :, j : j + blocksize][:, :, observed].transpose(3, 0, 2, 1)
        blob = zlib.compress(x.astype("<f8", copy=False).tobytes(), level=6)
        offsets.append((len(data), len(blob), sha256(blob).hexdigest()))
        data.extend(blob)
    summary = dict(
        study=prev["study"],
        source=prev["source"],
        model="GSE266616_TI_inflamed_vs_adjacent_S371",
        parent_model=previous.KEY,
        donors=11,
        retained=10,
        profiles=prev["profiles"],
        profiles_1=prev["profiles_1"],
        profiles_2=prev["profiles_2"],
        case=prev["case"],
        ref=prev["ref"],
        min_profiles=20,
        min_counts=10000,
        tested_genes=len(genes),
        observed_lineages=len(classes),
        all_lineages=len(comp),
        unit=previous.UNIT,
        statistic="Range of mean contributions after omitting each donor pair in turn",
        tolerance=TOL,
        reference_error=err,
        all_genes=results,
    )
    index = dict(
        summary=summary,
        order=classes,
        terms=FIELDS,
        genes=genes,
        blocks=offsets,
        size=len(data),
        blocksize=blocksize,
    )
    print(json.dumps(results, indent=1), flush=True)
    return {
        "audit371.json": base.encode(summary),
        "index371.json.gz": gzip.compress(base.encode(index), compresslevel=6, mtime=0),
        "data371.bin": bytes(data),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert sys.argv[1:] in ([], ["--write"])
    for name, b in release().items():
        if sys.argv[1:] == ["--write"]:
            (D / name).write_bytes(b)
        assert (D / name).read_bytes() == b
        print(name, len(b), sha256(b).hexdigest())
