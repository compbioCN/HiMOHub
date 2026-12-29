"""Public sensitivity to complete follow-up. Read only, no per-request persistence."""

from functools import lru_cache
from pathlib import Path
import json, math
import numpy as np
import long396 as src
from ._checksum import SHA, BASE

D = Path(__file__).resolve().parent
METRICS = src.METRICS
META = (
    "project",
    "key",
    "idx",
    "platform",
    "pmid",
    "code",
    "population",
    "arm",
    "maintenance",
    "tissue",
    "first_label",
    "second_label",
    "direction_of_difference",
    "scale",
    "main_n",
    "fixed_n",
    "excluded_n",
    "same_set",
    "visits",
    "main_method",
    "fixed_method",
    "original",
    "adjustment",
    "main_tested",
    "fixed_tested",
    "source_url",
    "source_sha256",
    "linked_project",
)
STATS = (
    "row",
    "gene",
    "status",
    *("main_" + k for k in METRICS),
    *("fixed_" + k for k in METRICS),
    "effect_shift",
    "direction",
)
PEER = (
    "code",
    "label",
    "main_n",
    "fixed_n",
    "shared_donors",
    "shared_arrays",
    "fixed_shared_donors",
    "fixed_shared_arrays",
)
PERSON = (
    "donor",
    "retained",
    "missing_visits",
    "sample_first",
    "sample_second",
    "value_first",
    "value_second",
    "difference",
)


@lru_cache(maxsize=1)
def _catalog():
    if src.SHA != BASE:
        raise ValueError("The longitudinal study release changed. Refresh the fixed-visit audit.")
    path = D / "catalog.json"
    src._audit(path, SHA)
    return json.loads(path.read_bytes())


def supports(key, idx=None):
    return src.supports(key, idx) and key in _catalog()


def _select(d):
    md, plan = src._pick(d)
    sets = _catalog().get(md["key"])
    if not sets or plan["code"] not in sets["plans"]:
        raise ValueError("Choose a registered longitudinal comparison.")
    fixed = sets["plans"][plan["code"]]
    if fixed["main_n"] != plan["paired"] or fixed["fixed_n"] != len(fixed["ids"]):
        raise ValueError("Check visit counts and study release.")
    return md, plan, sets, fixed


@lru_cache(maxsize=15)
def _archive(key, code):
    md, plan, sets, fixed = _select(dict(key=key, code=code))
    if fixed["same_set"]:
        return src._results(key, code)
    path = D / "tests" / (key + "_" + code + ".npy")
    src._audit(path, fixed["sha256"])
    data = np.load(path, mmap_mode="r", allow_pickle=False)
    if data.shape != (md["gene_count"], 5) or not np.isfinite(data).all():
        raise ValueError("Check fixed-visit estimates.")
    return data


def _meta(md, r, s, f):
    primary = src._safe(r)
    return dict(
        **src._meta(md),
        code=r["code"],
        first_label=r["first"],
        second_label=r["second"],
        label=primary["label"],
        direction_of_difference="first minus second",
        population=r["population"],
        arm=r["arm"],
        maintenance=r["maintenance"],
        original=r["original"],
        main_n=f["main_n"],
        fixed_n=f["fixed_n"],
        excluded_n=f["excluded_n"],
        same_set=f["same_set"],
        main_method=r["method"],
        fixed_method=f["method"],
        main_tested=r["tested"],
        fixed_tested=f["summary"]["tested"],
        adjustment="BH across genes separately in each fitted comparison",
        visits=list(s["visits"]),
        visit_codes=list(s["visit_codes"]),
        summary=dict(f["summary"]),
        refit=f["refit"],
    )


def options(key=None, idx=None):
    if isinstance(key, dict):
        key, idx = key.get("key"), key.get("idx")
    if key is None:
        return [options(k) for k in _catalog() if supports(k, idx)]
    md = src._item(key, idx)
    return dict(
        **src._meta(md),
        comparisons=[_meta(*_select(dict(key=key, code=r["code"]))) for r in md["comparisons"]],
    )


def _direction(left, right):
    if min(abs(left), abs(right)) <= 1e-12:
        return "zero"
    return "same" if (left > 0) == (right > 0) else "reversed"


def _report(meta, fixed, values=None):
    which = "fixed" if fixed else "main"
    columns = dict.fromkeys(METRICS) if values is None else dict(zip(METRICS, map(float, values)))
    return dict(
        n=0 if values is None else meta[which + "_n"],
        method=meta[which + "_method"],
        tested=meta[which + "_tested"],
        **columns,
    )


def query(d):
    """One gene and contrast. 'direction' compares signed estimates, never significance."""
    md, r, s, f = _select(d)
    out = _meta(md, r, s, f)
    out.update(
        overlap=[dict(p) for p in f["overlap"]],
        effect_shift=None,
        direction=None,
        excluded_mean=None,
        pairs=[],
    )
    source = src.query(d)
    for k in ("status", "gene", "row", "study_url", "saved_url"):
        out[k] = source[k]
    if not source["gene"]:
        out.update(main=_report(out, False), fixed=_report(out, True))
        return out
    if source["n"] != f["main_n"] or source["status"] != "tested":
        raise ValueError("Check this gene against the complete matrix audit.")
    main = [source[k] for k in METRICS]
    fixed = _archive(md["key"], r["code"])[source["row"] - 1]
    out.update(
        main=_report(out, False, main),
        fixed=_report(out, True, fixed),
        effect_shift=float(fixed[0] - main[0]),
        direction=_direction(main[0], fixed[0]),
    )
    chosen = {"D%03d" % d for d in f["ids"]}
    removed = []
    for t in source["pairs"]:
        keep = t["donor"] in chosen
        missing = [] if keep else list(f["missing"][str(int(t["donor"][1:]))])
        out["pairs"].append(dict(**t, retained=keep, missing_visits=missing))
        if not keep:
            removed.append(t["difference"])
    if len(removed) != f["excluded_n"]:
        raise ValueError("Check the paired donor list.")
    if removed:
        out["excluded_mean"] = math.fsum(removed) / len(removed)
    return out


def _field(v):
    return " | ".join(v) if isinstance(v, list) else v


def _encoded(obj, keys):
    return src._line(_field(obj[t]) for t in keys)


def _genes(meta, names, primary, fixed):
    yield src._line((*META, *STATS))
    prefix = _encoded(meta, META)[:-1] + b"\t"
    buf = []
    for i, (name, a, b) in enumerate(zip(names, primary, fixed, strict=True)):
        buf.append(
            prefix
            + src._line(
                (
                    i + 1,
                    name,
                    "tested",
                    *map(float, a),
                    *map(float, b),
                    float(b[0] - a[0]),
                    _direction(a[0], b[0]),
                )
            )
        )
        if len(buf) == 128:
            yield b"".join(buf)
            buf = []
    if buf:
        yield b"".join(buf)


def _pairs(z):
    yield src._line((*META, *STATS, *PERSON))
    prefix = (
        _encoded(z, META)[:-1]
        + b"\t"
        + src._line(
            (
                z["row"],
                z["gene"],
                z["status"],
                *(z[s][k] for s in ("main", "fixed") for k in METRICS),
                z["effect_shift"],
                z["direction"],
            )
        )[:-1]
        + b"\t"
    )
    for row in z["pairs"]:
        yield prefix + _encoded(row, PERSON)


def _peers(meta, peers):
    yield src._line(
        (*META, *("peer_" + k if k in ("code", "label", "main_n", "fixed_n") else k for k in PEER))
    )
    prefix = _encoded(meta, META)[:-1] + b"\t"
    for row in peers:
        yield prefix + _encoded(row, PEER)


def download(d, kind="pairs"):
    """Three public streamed exports. Only pairs requires a measured gene."""
    md, r, s, f = _select(d)
    key = md["key"]
    code = r["code"]
    meta = _meta(md, r, s, f)
    file = "HiMOHub_fixed_" + key + "_" + code
    if kind == "pairs":
        z = query(d)
        if not z["gene"]:
            raise ValueError("Choose a measured gene for this study.")
        stream = _pairs(z)
        file += "_" + str(z["row"])
    elif kind == "genes":
        names = src._matrix(key)[0]
        stream = _genes(meta, names, src._results(key, code), _archive(key, code))
    elif kind == "overlap":
        stream = _peers(meta, f["overlap"])
    else:
        raise ValueError("Choose genes, pairs or overlap.")
    return file + "_" + kind + ".tsv", "text/tab-separated-values; charset=utf-8", stream


def tsv(d, kind="pairs"):
    return b"".join(download(d, kind)[2])
