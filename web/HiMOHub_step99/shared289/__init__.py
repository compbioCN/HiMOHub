"""Aggregate, within-study donor reuse for the S286 intestinal gene comparisons."""

import base64
import gzip
import hashlib
import json
import struct
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parent / "shared289.json.gz"
FIELDS = (
    "nLeft",
    "nRight",
    "union",
    "shared",
    "left1",
    "left2",
    "right1",
    "right2",
    "shared1",
    "shared2",
    "switched",
    "changed",
    "disjoint",
    "repeatToSingle",
    "singleToRepeat",
    "biopsiesLeft",
    "biopsiesRight",
    "biopsiesShared",
)
SIZE = struct.Struct("<" + "B" * len(FIELDS))


def assignment(study, current):
    """Verify the project-local donor partition across the exact columns in these comparisons."""
    donors = current["donors"]
    groups = current["fields"]
    selected = {j for f, a, b in study["fields"] for arm in (a, b) for j in groups[f][arm]}
    per_code = {}
    for j in sorted(selected):
        code = donors[j - 1]
        if not code:
            raise RuntimeError("Incomplete donor assignment in the intestinal series.")
        per_code.setdefault(code, []).append(j)
    return hashlib.sha256(
        json.dumps(sorted(per_code.values()), separators=(",", ":")).encode()
    ).hexdigest()


@lru_cache(maxsize=1)
def _studies():
    import effects286

    index = json.loads(gzip.decompress(DATA.read_bytes()))
    if (
        index["version"] != 1
        or tuple(index["fields"]) != FIELDS
        or index["source"] != hashlib.sha256(effects286.INDEX.read_bytes()).hexdigest()
    ):
        raise RuntimeError("The comparison index changed. Refresh the study overlap summary.")
    for study in index["studies"]:
        buf = base64.b64decode(study.pop("payload"), validate=True)
        if len(buf) != study["patterns"] * len(study["pairs"]) * SIZE.size:
            raise RuntimeError("Incomplete study overlap summary.")
        study["buf"] = buf
    return index["studies"]


def _counts(study, pattern, pair, reverse):
    offset = (pattern * len(study["pairs"]) + pair) * SIZE.size
    out = dict(zip(FIELDS, SIZE.unpack_from(study["buf"], offset)))
    if reverse:
        for key in ("left", "right", "shared"):
            a, b = key + "1", key + "2"
            out[a], out[b] = out[b], out[a]
    return out


def annotate(result):
    """Add overlaps to a complete effects286.lookup result. Preserve its rows and ordering."""
    rows = result["rows"]
    reverse = result["reverse"]
    overlaps = []
    start = 0
    for study in _studies():
        end = start + len(study["fields"])
        group = rows[start:end]
        if len(group) != len(study["fields"]):
            raise ValueError("Use the full comparison result before filtering.")
        gene_row = group[0]["gene_row"]
        for r, (field, a, b) in zip(group, study["fields"]):
            if reverse:
                a, b = b, a
            if (r["key"], r["field"], r["a"], r["b"], r["gene_row"]) != (
                study["key"],
                field,
                a,
                b,
                gene_row,
            ):
                raise ValueError("Use one full gene comparison result in its original order.")
        pattern = None if gene_row is None else study["where"].get(str(gene_row), 0)
        for number, (i, j) in enumerate(study["pairs"]):
            observed = None if pattern is None else _counts(study, pattern, number, reverse)
            design = _counts(study, 0, number, reverse)
            tested = group[i]["status"] == group[j]["status"] == "tested"
            for counts, key in [(observed, "n"), (design, "donors")]:
                if counts is None:
                    continue
                for side, row in [("left", group[i]), ("right", group[j])]:
                    if any(counts[side + num] != row[key + num] for num in ("1", "2")):
                        raise ValueError(
                            "Gene or group coverage changed. Reload the study comparisons."
                        )
            overlaps.append(
                dict(
                    left=start + i,
                    right=start + j,
                    design=design,
                    observed=observed,
                    testedBoth=tested,
                )
            )
        start = end
    if len(rows) != start:
        raise ValueError("Unexpected comparison rows.")
    return dict(result, overlaps=overlaps)


def install(cached):
    """Register after effects286.install(cached). Do not modify other views or exports."""
    if getattr(cached, "shared289", False):
        return
    if not getattr(cached, "effects286", False):
        raise RuntimeError("Install effects286 before shared289.")
    for study in _studies():
        if assignment(study, cached.svc.INDEX[study["key"]]) != study["assignment"]:
            raise RuntimeError("Study donor assignments changed. Rebuild the overlap summary.")
    previous = cached.query

    def query(d):
        out = previous(d)
        return annotate(out) if d.get("view") == "effects286" else out

    cached.query = query
    cached.shared289 = True
