"""Local, per-project explicit case masks. Only coverage summaries may be serialized."""

from pathlib import Path
from functools import lru_cache
from copy import deepcopy
import json, hashlib, zlib
import numpy as np

_HERE = Path(__file__).resolve().parent

def _normalize_sources(data):
    """Resolve source aliases from the diagnosis fields in each frozen index."""
    origins = {"diagnosis": "reference_atlas", "diagnosis_code": "reference_atlas",
               "r_diagnosis": "clinical_groups"}
    aliases = {}
    records = []
    for row in data["projects"]:
        for item in row["matches"].values() if "matches" in row else (row,):
            if not item["basis"]:
                continue
            labels = []
            for label in item["basis"].split(" + "):
                prefix, field = label.split(".", 1)
                origin = origins[field]
                if aliases.setdefault(prefix.lower(), origin) != origin:
                    raise ValueError("Conflicting diagnosis sources")
                labels.append(origin + "." + field)
            item["basis"] = " + ".join(labels)
            if item["metadata_source"].startswith("Step "):
                item["metadata_source"] = "Reference atlas diagnosis"
            records.append(item)
    for item in [*records, data["totals"]]:
        for old, origin in aliases.items():
            for suffix in ("", "_projects"):
                key = old + suffix
                target = origin + suffix
                if key in item and key != target:
                    value = item.pop(key)
                    if item.setdefault(target, value) != value:
                        raise ValueError("Conflicting source totals")
        if "reference_atlas" in item or "clinical_groups" in item:
            if item["reference_atlas"] + item["clinical_groups"] != item["matched"]:
                raise ValueError("Inconsistent source totals")
    return data


_DATA = _normalize_sources(json.loads((_HERE / "counts.json").read_bytes()))
_ROWS = _DATA["projects"]
_DX = _DATA["diseases"]
_BLOB = (_HERE / "masks.bin").read_bytes()
if (
    _DATA["version"] != 181
    or len(_ROWS) != 260
    or sum(r["n"] for r in _ROWS) != 23_031_807
    or [r["id"] for r in _ROWS] != list(range(260))
    or hashlib.sha256(_BLOB).hexdigest() != _DATA["sha256"]
):
    raise ValueError("Invalid case index release")
_FILES = tuple(_HERE.parents[1] / f"single_cell/markers/data/{i}/cell.npz" for i in range(260))


def _code(dx_code):
    if type(dx_code) is not str or dx_code not in _DX:
        raise ValueError("Choose a single disease ID.")
    return dx_code


def _row(i):
    if type(i) is not int or not 0 <= i < len(_ROWS):
        raise ValueError("Unknown study")
    return _ROWS[i]


@lru_cache(maxsize=260)
def _check_order(i, path, fingerprint):
    item = _ROWS[i]
    with np.load(path, allow_pickle=False) as archive:
        rows = archive["row"]
    if (
        rows.shape != (item["n"],)
        or rows.dtype.kind not in "iu"
        or rows.min() < 0
        or rows.max() >= 27_327_813
        or hashlib.sha256(rows.astype("<i4", copy=False).tobytes()).hexdigest()
        != item["rows_sha256"]
    ):
        raise ValueError("Selected study row order changed. Rebuild the case index.")


def _verify(i, path):
    stat = path.stat()
    _check_order(i, path, (stat.st_dev, stat.st_ino, stat.st_mtime_ns, stat.st_size))


def validate(b, *, deep=False):
    """Call at installation. Deep mode checks all 260 row orders immediately."""
    global _FILES
    if len(b.S) != len(_ROWS):
        raise ValueError("Study count changed")
    files = []
    for i, (study, item) in enumerate(zip(b.S, _ROWS)):
        raw = b.ROWS[study["idx"]]
        if (
            study["id"] != i
            or study["n"] != item["n"]
            or study["source"] != item["source"]
            or raw["project"] != item["project"]
            or set(raw["codes"]) != set(item["codes"])
        ):
            raise ValueError("Study catalog changed. Rebuild the case index.")
        path = Path(b.sc.path(i)) / "cell.npz"
        if deep:
            _verify(i, path)
        files.append(path)
    _FILES = tuple(files)
    return True


def mask(i, dx_code):
    """Fresh bool vector in the exact selected project order. Never send this array to clients."""
    item = _row(i)
    part = item["matches"].get(_code(dx_code))
    n = item["n"]
    if part is None:
        return np.zeros(n, dtype=bool)
    _verify(i, _FILES[i])
    start = part["offset"]
    raw = zlib.decompress(_BLOB[start : start + part["length"]])
    if len(raw) != (n + 7) // 8:
        raise ValueError("Invalid case bitmap length")
    value = np.unpackbits(np.frombuffer(raw, dtype=np.uint8), bitorder="little", count=n).view(bool)
    if np.count_nonzero(value) != part["matched"]:
        raise ValueError("Invalid case bitmap count")
    return value


def coverage(i, dx_code):
    """Project-level counts before tissue, population or gene availability filtering."""
    item = _row(i)
    code = _code(dx_code)
    part = item["matches"].get(code, {})
    registered = code in item["codes"]
    if part:
        status = "covered"
    elif not registered:
        status = "outside_registry"
    elif not item["case_profiles"]:
        status = "no_cases"
    else:
        status = "no_verified_cases"
    return dict(
        id=i,
        project=item["project"],
        source=item["source"],
        disease_id=code,
        disease=_DX[code],
        registered=registered,
        profiles=item["n"],
        case_profiles=item["case_profiles"],
        matched=part.get("matched", 0),
        reference_atlas=part.get("reference_atlas", 0),
        clinical_groups=part.get("clinical_groups", 0),
        basis=part.get("basis", ""),
        labels=list(part.get("labels", ())),
        metadata_source=part.get("metadata_source", ""),
        status=status,
        other_matched=sum(p["matched"] for dx, p in item["matches"].items() if dx != code),
        excluded=dict(item["excluded"]),
    )


def summary(dx_code):
    """Summarize explicit cases in the same disease-associated projects as the portal."""
    code = _code(dx_code)
    rows = [coverage(i, code) for i, item in enumerate(_ROWS) if code in item["codes"]]
    hits = [r for r in rows if r["matched"]]
    return dict(
        disease_id=code,
        disease=_DX[code],
        projects=len(rows),
        eligible_projects=len(hits),
        sources=len({r["source"] for r in hits}),
        rows=rows,
        **{
            key: sum(r[key] for r in rows)
            for key in ("case_profiles", "matched", "reference_atlas", "clinical_groups")
        },
    )


def totals():
    """Unique counts across diseases without repeating projects carrying several registry codes."""
    return deepcopy(_DATA["totals"])
