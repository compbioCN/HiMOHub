"""Local-only masks of explicitly healthy controls within matching disease projects."""

import json, hashlib, zlib
from copy import deepcopy
from pathlib import Path
import numpy as np
import case181

_HERE = Path(__file__).resolve().parent
_DATA = case181._normalize_sources(json.loads((_HERE / "counts.json").read_bytes()))
_ROWS = _DATA["projects"]
_DX = _DATA["diseases"]
_BLOB = (_HERE / "masks.bin").read_bytes()
if (
    _DATA["version"] != 184
    or len(_ROWS) != 260
    or sum(x["n"] for x in _ROWS) != 23_031_807
    or hashlib.sha256(_BLOB).hexdigest() != _DATA["sha256"]
):
    raise ValueError("Invalid healthy-control release")


def _entry(i, dx_code):
    if type(i) is not int or not 0 <= i < len(_ROWS):
        raise ValueError("Unknown study")
    if type(dx_code) is not str or dx_code not in _DX:
        raise ValueError("Choose a single disease ID.")
    item = _ROWS[i]
    reference = case181.coverage(i, dx_code)
    if (
        item["id"] != i
        or item["project"] != reference["project"]
        or item["source"] != reference["source"]
        or item["n"] != reference["profiles"]
        or item["cases"].get(dx_code, 0) != reference["matched"]
        or (dx_code in item["codes"]) != reference["registered"]
    ):
        raise ValueError("Case and control indices differ. Rebuild the control release.")
    return item, reference


def validate(b, *, deep=False):
    """Check shared per-study indices and optional full on-disk row-order digests."""
    case181.validate(b, deep=deep)
    for i, item in enumerate(_ROWS):
        if item["rows_sha256"] != case181._ROWS[i]["rows_sha256"]:
            raise ValueError("Different case and healthy-control row orders")
        for code in item["codes"]:
            _entry(i, code)
    return True


def mask(i, dx_code):
    """Return a fresh healthy-only bool vector. No same-disease case gives no controls."""
    item, reference = _entry(i, dx_code)
    n = item["n"]
    if not reference["matched"] or not item["matched"]:
        return np.zeros(n, dtype=bool)
    if item["rows_sha256"] != case181._ROWS[i]["rows_sha256"]:
        raise ValueError("Mismatched control index")
    case181._verify(i, case181._FILES[i])
    start = item["offset"]
    raw = zlib.decompress(_BLOB[start : start + item["length"]])
    if len(raw) != (n + 7) // 8:
        raise ValueError("Invalid healthy-control bitmap length")
    value = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little", count=n).view(bool)
    if np.count_nonzero(value) != item["matched"]:
        raise ValueError("Invalid healthy-control count")
    return value


def coverage(i, dx_code):
    """Project totals before tissue, cell or measurement restrictions."""
    item, reference = _entry(i, dx_code)
    cases = reference["matched"]
    n = item["matched"] if cases else 0
    if n:
        status = "covered"
    elif not reference["registered"]:
        status = "outside_registry"
    elif not cases:
        status = "no_verified_cases"
    elif not item["controls"]:
        status = "no_study_controls"
    else:
        status = "no_verified_healthy"
    return dict(
        id=i,
        project=item["project"],
        source=item["source"],
        registered=reference["registered"],
        profiles=item["n"],
        disease_id=dx_code,
        disease=_DX[dx_code],
        status=status,
        case_profiles=reference["case_profiles"],
        case_matched=cases,
        control_profiles=item["controls"],
        matched=n,
        reference_atlas=n if i == 68 else 0,
        clinical_groups=n if i != 68 else 0,
        basis=item["basis"] if n else "",
        metadata_source=item["metadata_source"] if n else "",
        labels=list(item["labels"]) if n else [],
        excluded=dict(item["excluded"]) if cases else {},
    )


def summary(dx_code):
    """Include all registered rows, but total case and healthy counts only over common projects."""
    if type(dx_code) is not str or dx_code not in _DX:
        raise ValueError("Choose a single disease ID.")
    rows = [coverage(i, dx_code) for i, item in enumerate(_ROWS) if dx_code in item["codes"]]
    eligible = [r for r in rows if r["matched"]]
    return dict(
        disease_id=dx_code,
        disease=_DX[dx_code],
        projects=len(rows),
        case_projects=sum(r["case_matched"] > 0 for r in rows),
        eligible_projects=len(eligible),
        sources=len({r["source"] for r in eligible}),
        ids=[r["id"] for r in eligible],
        rows=rows,
        **{
            key: sum(r[key] for r in eligible)
            for key in ("case_matched", "control_profiles", "matched", "reference_atlas", "clinical_groups")
        },
    )


def totals():
    """Count each healthy profile once, even in a project with several diagnoses."""
    return deepcopy(_DATA["totals"])
