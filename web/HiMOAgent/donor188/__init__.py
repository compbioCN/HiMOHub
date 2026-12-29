"""Anonymous, study-local summaries of two-gene detection. No participant tokens leave this module."""

from pathlib import Path
import json
from hashlib import sha256
from functools import lru_cache
import numpy as np

_DIR = Path(__file__).resolve().parent
_ROOT = _DIR.parents[1]
_DATA = json.loads((_DIR / "audit.json").read_bytes())
_SC = _ROOT / "backend/sc30"
_PATHS = tuple(_ROOT / f"single_cell/markers/data/{i}/cell.npz" for i in range(260))
if (
    [r["id"] for r in _DATA] != list(range(260))
    or sum(r["profiles"] for r in _DATA) != 23031807
    or sum(r["linked"] for r in _DATA) != 15801573
    or sum(r["donor_codes"] for r in _DATA) != 3796
):
    raise ValueError("Invalid donor coverage manifest")


def _study(i):
    if type(i) is not int or not 0 <= i < len(_DATA):
        raise ValueError("Unknown study")
    return _DATA[i]


def _threshold(minimum):
    if type(minimum) is not int or not 1 <= minimum <= 23031807:
        raise ValueError("Minimum jointly measured profiles must be a positive integer")
    return minimum


def _verify(a, item, key):
    if (
        a.dtype.kind not in "iu"
        or a.shape != (item["profiles"],)
        or int(a.min()) < 0
        or int(a.max()) >= 27327813
        or sha256(a.astype("<i4", copy=False).tobytes()).hexdigest() != item[key + "_sha"]
    ):
        raise ValueError("Study row order or metadata changed. Rebuild the donor audit.")


@lru_cache(maxsize=260)
def _check_rows(i, path, stamp):
    with np.load(path, allow_pickle=False) as z:
        _verify(z["row"], _DATA[i], "row")


def _links(i):
    item = _study(i)
    p = _PATHS[i]
    st = p.stat()
    _check_rows(i, p, (st.st_dev, st.st_ino, st.st_mtime_ns, st.st_size))
    with np.load(_SC / f"qc/{i}.npz", allow_pickle=False) as z:
        donor = z["donor"]
    with np.load(_SC / f"clinical_final/{i}.npz", allow_pickle=False) as z:
        sample = z["sample"]
    _verify(donor, item, "donor")
    _verify(sample, item, "sample")
    return donor, sample


def validate(b, *, deep=False):
    """Verify against the active named study order. No service hooks are installed."""
    global _PATHS
    if len(b.S) != len(_DATA):
        raise ValueError("Study catalog changed")
    files = []
    for i, m in enumerate(_DATA):
        if b.S[i]["id"] != i or b.S[i]["n"] != m["profiles"]:
            raise ValueError("Study catalog changed")
        files.append(Path(b.sc.path(i)) / "cell.npz")
    _PATHS = tuple(files)
    if deep:
        for i in range(len(files)):
            _links(i)
    return True


def _rates(counts, totals):
    percent = 100.0 * counts / totals
    q = np.quantile(percent, [0.25, 0.5, 0.75])
    return dict(
        detecting_donors=int(np.count_nonzero(counts)),
        mean_pct=round(float(percent.mean()), 8),
        q25_pct=round(float(q[0]), 8),
        median_pct=round(float(q[1]), 8),
        q75_pct=round(float(q[2]), 8),
    )


def _summarize(mask, values, donor, sample, status, source, minimum):
    measured = mask & np.isfinite(values[:, 0]) & np.isfinite(values[:, 1])
    x = values[measured, 0] > 0
    y = values[measured, 1] > 0
    d = donor[measured]
    s = sample[measured]
    sample_only = (d == 0) & (s > 0)
    missing = (d == 0) & (s == 0)
    checked = status == "verified"
    linked = (d > 0) & checked
    totals = np.bincount(d, minlength=1)
    eligible = (totals >= minimum) & checked
    eligible[0] = False
    k = int(eligible.sum())
    sizes = totals[eligible]
    distribution = None
    if k >= 3:
        distribution = {
            name: _rates(np.bincount(d[flag], minlength=len(totals))[eligible], sizes)
            for name, flag in [("x", x), ("y", y), ("both", x & y)]
        }
    reason = (
        "empty_selection"
        if not mask.any()
        else "not_jointly_measured"
        if len(d) == 0
        else "donor_source_not_verified"
        if not checked and (d > 0).any()
        else "no_linked_donors"
        if not linked.any()
        else "below_minimum"
        if not k
        else "fewer_than_three"
        if k < 3
        else ""
    )
    result = dict(
        profiles=int(mask.sum()),
        measured=len(d),
        positive_x=int(x.sum()),
        positive_y=int(y.sum()),
        both=int((x & y).sum()),
        status=status,
        source=source,
        donors=int(np.count_nonzero(totals[1:])) if checked else 0,
        linked_profiles=int(linked.sum()),
        linked_with_sample=int(np.count_nonzero(linked & (s > 0))),
        samples=int(np.count_nonzero(np.bincount(s)[1:])),
        sample_only_profiles=int(sample_only.sum()),
        sample_only_count=int(np.count_nonzero(np.bincount(s[sample_only])[1:])),
        unverified_profiles=0 if checked else int((d > 0).sum()),
        missing_profiles=int(missing.sum()),
        minimum=minimum,
        qualified_donors=k,
        qualified_profiles=int(sizes.sum()),
        distribution=distribution,
        reason=reason,
    )
    if sum(
        result[t]
        for t in (
            "linked_profiles",
            "unverified_profiles",
            "sample_only_profiles",
            "missing_profiles",
        )
    ) != len(d):
        raise ValueError("Incomplete profile partition")
    return result


def coverage(i, mask, values, minimum=1):
    """Use the unmodified case selection selected mask and b.sc.values(i,[x,y]) array in study order."""
    item = _study(i)
    _threshold(minimum)
    n = item["profiles"]
    if (
        not isinstance(mask, np.ndarray)
        or mask.dtype != np.bool_
        or mask.shape != (n,)
        or not isinstance(values, np.ndarray)
        or values.shape != (n, 2)
        or values.dtype.kind not in "fiu"
    ):
        raise ValueError("Expected a named-study selection and two aligned expression columns")
    donor, sample = _links(i)
    return _summarize(mask, values, donor, sample, item["status"], item["source"], minimum)


def _select(b, engine, i, dx, group, lin, site):
    import case181, healthy184, cells177
    from engine81 import service42, _codes

    provider = {"case": case181, "healthy": healthy184}.get(group)
    if provider is None:
        raise ValueError("Choose case or healthy")
    if not provider.coverage(i, dx)["registered"]:
        raise ValueError("Study outside diagnosis registry")
    mask = provider.mask(i, dx)
    study = engine._studies[i]
    n = study["n"]
    if n != len(mask):
        raise ValueError("Study size changed")
    if lin and lin not in b.S[i]["lineage"]:
        raise ValueError("Unknown cell class")
    if not (site or lin):
        return mask
    with np.load(b.sc.path(i) / "layout.npz", allow_pickle=False) as f:
        if site:
            sites = cells177.sites(engine)
            if site not in sites:
                raise ValueError("Unknown tissue")
            ix = sites[site].get(i, ())
            if not ix:
                return np.zeros_like(mask)
            if study["basis"] == "SingleCell.tissue":
                tissue = _codes(f["tissue"], study["counts"], n)
            elif study["basis"] == "ClinicalGroups.r_site":
                with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as g:
                    code = _codes(
                        g["r_site"], [0] + service42.registry[i]["fields"]["r_site"]["totals"], n
                    )
                    tissue = _codes(study["remap"][code], study["counts"], n)
            else:
                raise ValueError("Study tissue annotation changed")
            mask &= np.isin(tissue, ix)
        if lin:
            labels = study["fields"]["lineage"]
            j = b.S[i]["lineage"].index(lin)
            if labels[j]["label"] != lin:
                raise ValueError("Study population order changed")
            mask &= _codes(f["lineage"], [r["n"] for r in labels], n) == j
    return mask


def query(b, engine, d, minimum=1):
    """Optional reference adapter. Prefer coverage() when mask and values are available."""
    _threshold(minimum)
    i = d.get("id")
    if type(i) is str and i.isascii() and i.isdecimal():
        i = int(i)
    m = _study(i)
    pair = b.parse(d)
    if len(pair) != 2 or len(set(pair)) != 2 or str(d.get("pair172", "")) != "1":
        raise ValueError("Specify two different genes for grouped analysis")
    with b._partner_lock:
        mask = _select(
            b,
            engine,
            i,
            d.get("dx", ""),
            d.get("group181", ""),
            d.get("lineage", ""),
            d.get("tissue177", ""),
        )
        values = b.sc.values(i, pair) if mask.any() else np.broadcast_to(np.nan, (m["profiles"], 2))
        return coverage(i, mask, values, minimum)
