"""Internal source-removal check using measured single cells and nuclei from each project."""

import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import scipy.sparse as sp

from build_ref51 import REL, ROOT, S30, S47, read, study, summary
from engine51 import (
    MIN_MARKERS,
    MIN_SHARED,
    MIN_SIM,
    CLASS_GAP,
    SUBTYPE_GAP,
    _transform,
    _reference,
)

AUDIT = Path(__file__).resolve().parents[1] / "audit"


def sample():
    """Select one unit per project, weighted by named profiles, then a consecutive window."""
    rng = np.random.default_rng(510051)
    rows = np.load(REL / "analysis_rows.npy")
    assert len(rows) == 23031807 and (np.diff(rows) > 0).all()
    with np.load(S47 / "verify_aggregate.npz") as z:
        markers = z["ix"]
    with h5py.File(REL / "HiMOHub.h5ad") as f:
        a = f["X"]
        typ = f["obs/modality/codes"][:][rows]
        cl = f["obs/cluster/codes"][:][rows]
        code = f["obs/cluster/categories"].asstr()[:]
        mode = f["obs/modality/categories"].asstr()[:]
        project = f["obs/project/codes"][:][rows]
        units = list(csv.DictReader((study.H / "units.tsv").open(), delimiter="\t"))
        for i, study_units in enumerate(study._UNITS):
            sizes = np.asarray([n for u, t, n in study_units])
            uid, off, n = study_units[rng.choice(len(sizes), p=sizes / sizes.sum())]
            v = units[uid]
            lo = int(v["a"]) + rng.integers(max(1, n - 128 + 1))
            pos = np.arange(lo, lo + min(n, 128))
            assert pos[-1] < int(v["b"]) and np.all(project[pos] == i)
            pick = rows[pos]
            start, stop = int(pick[0]), int(pick[-1]) + 1
            ptr = a["indptr"][start : stop + 1]
            x = sp.csr_matrix(
                (a["data"][ptr[0] : ptr[-1]], a["indices"][ptr[0] : ptr[-1]], ptr - ptr[0]),
                shape=(len(ptr) - 1, len(study._GENES)),
            )
            values = x[pick - start, :][:, markers].toarray()
            measured = study._COVER[uid, markers]
            assert not np.any(values[:, ~measured]) and np.isfinite(values).all()
            yield i, uid, pick, code[cl[pos]], mode[typ[pos]], values, measured


def evaluate():
    ref, _ = _reference()
    codes = np.array([a["cluster"] for a in ref["atlas"]])
    names = np.array([a["subtype"] for a in ref["atlas"]])
    types = np.array([a["type"] for a in ref["atlas"]])
    key = {s: i for i, s in enumerate(codes)}
    with summary() as db:
        src = dict(db.execute("SELECT DISTINCT project,block FROM analysis_strata"))
    block = np.array([src[s["project"]] for s in study._STUDIES])
    mapping = {r["label"]: r["key"] for p in study._DISPLAY["projects"] for r in p["subtypes"]}
    labels = read(S30 / "labels.json")
    sel = [(j, i, key[mapping[s]]) for j, (i, kind, s, n) in enumerate(labels) if kind == "subtype"]
    col, proj, k = np.array(sel).T
    with np.load(S47 / "verify_aggregate.npz") as z:
        S, N, marker = z["S"], z["N"], z["ix"]
    mat = np.load(S30 / "data.npy", mmap_mode="r")[marker][:, col, :2].transpose(1, 0, 2)
    results = []
    for i, uid, rows, target, modes, x, measured in sample():
        sid = block[i]
        held = block[proj] == sid
        sums, den = S.copy(), N.copy()
        np.add.at(sums, k[held], -mat[held, :, 0])
        np.add.at(den, k[held], -mat[held, :, 1])
        usable = np.flatnonzero(np.any(den > 0, axis=1))
        shared = measured & np.all(den[usable] > 0, axis=0)
        assert len(set(types[usable])) > 1 and shared.sum() >= MIN_SHARED
        mu = (sums[usable][:, shared] / den[usable][:, shared]).astype("f4").astype(float)
        assert np.all(mu >= -1e-6)
        w = (mu.mean(axis=0) + 0.03) ** (-0.25)
        z = x[:, shared].astype(float)
        sim = _transform(z, w) @ _transform(mu, w).T
        top = usable[sim.argmax(axis=1)]
        peak = sim.max(axis=1)
        other = types[top, None] != types[None, usable]
        fine = names[top, None] != names[None, usable]
        gap = peak - np.where(other, sim, -np.inf).max(axis=1)
        subgap = peak - np.where(~other & fine, sim, -np.inf).max(axis=1)
        detected = np.count_nonzero(z, axis=1)
        for j, truth in enumerate(target):
            t = key[truth]
            match = top[j]
            status = (
                "Insufficient markers"
                if detected[j] < MIN_MARKERS
                else "Low similarity"
                if peak[j] < MIN_SIM
                else "Ambiguous class"
                if gap[j] < CLASS_GAP
                else "Ambiguous subtype"
                if subgap[j] < SUBTYPE_GAP
                else "Matched"
            )
            mapped = status in ("Matched", "Ambiguous class", "Ambiguous subtype")
            same = mapped and types[match] == types[t]
            results.append(
                dict(
                    project=i,
                    source=sid,
                    unit=uid,
                    archive_row=rows[j],
                    modality=modes[j],
                    cluster=truth,
                    type=types[t],
                    prediction=codes[match] if mapped else "",
                    shared=int(shared.sum()),
                    detected=int(detected[j]),
                    status=status,
                    similarity=round(peak[j], 6) if mapped else "",
                    sameType=int(same),
                    sameName=int(same and names[match] == names[t]),
                    sameCluster=int(mapped and t == match),
                    targetPresent=int(t in usable),
                )
            )
        if i % 50 == 0:
            print("Completed", i + 1, len(results), flush=True)
    assert len(set(r["archive_row"] for r in results)) == len(results)
    return results


def report(rows):
    def tally(subset):
        return dict(
            n=len(subset),
            projects=len({r["project"] for r in subset}),
            sources=len({r["source"] for r in subset}),
            mapped=sum(bool(r["prediction"]) for r in subset),
            **{k: sum(r[k] for r in subset) for k in ("sameType", "sameName", "sameCluster")},
        )

    def strata(key):
        return {
            k: tally([r for r in rows if r[key] == k]) for k in sorted(set(x[key] for x in rows))
        }

    res = dict(
        overall=tally(rows),
        mapped=tally([r for r in rows if r["prediction"]]),
        classResolved=tally([r for r in rows if r["status"] in ("Ambiguous subtype", "Matched")]),
        absent=tally([r for r in rows if not r["targetPresent"]]),
        status=strata("status"),
        modality=strata("modality"),
        types=strata("type"),
    )
    print({k: v for k, v in res.items() if k != "types"})
    with (AUDIT / "holdout51.tsv").open("w") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (AUDIT / "holdout51.json").write_text(json.dumps(res, indent=2) + "\n")


if __name__ == "__main__":
    report(evaluate())
