"""Supplement a colored UMAP from its own score vector, only for absent groups."""

from contextvars import ContextVar
from functools import wraps
from pathlib import Path
import hashlib
import json
import math
import re

from overlap import rare73


_INDICES = Path(__file__).with_name("rare_indices.json")
_INDEX_HASH = "9a15467e62b2f2b717f95225aae86d6143b952c9fda7333f7092c77c766be368"
_COORD_HASH = "c146a6ff0b18c5cb4bc5cb10729550e50dec2d06df3336f502e8628f90ed90cb"
_active = ContextVar("focus77", default=None)
_sc = None
_source = None
_missing = {}


def _value(v):
    """Use preview precision without incorrectly making a detection zero."""
    if not math.isfinite(v):
        return None
    raw = float(v)
    rounded = round(raw, 4)
    return raw if raw > 0 and rounded == 0 else rounded


def _load(sc, preview):
    """Load only verified project-local offsets. Never expose the offsets."""
    raw = _INDICES.read_bytes()
    if (
        hashlib.sha256(raw).hexdigest() != _INDEX_HASH
        or hashlib.sha256((rare73.ROOT / "rare.json").read_bytes()).hexdigest() != _COORD_HASH
    ):
        raise RuntimeError("Supplemental map assets do not match the verified release.")
    table = json.loads(raw)
    result = {}
    for i, meta in enumerate(preview):
        info = sc.info(i)
        for k in rare73.LEVELS:
            for j, (shown, _) in enumerate(meta[k]):
                if shown:
                    continue
                pos = table.pop(f"{i}/{k}/{j}")
                xy = rare73.points(i, k, j)
                if (
                    not xy
                    or len(pos) != info["fields"][k][j]["n"]
                    or len(xy["x"]) != len(pos)
                    or len(xy["y"]) != len(pos)
                    or pos != sorted(set(pos))
                    or pos[0] < 0
                    or pos[-1] >= info["n"]
                ):
                    raise RuntimeError("A supplemental group does not match the study.")
                result.setdefault((i, k), {})[j] = tuple(pos)
    if table:
        raise RuntimeError("The preview no longer matches the supplemental map.")
    return result


def install(c):
    """Install once after the response engine overlay. The ordinary score is unchanged."""
    global _sc, _source, _missing
    sc = c["b"].sc
    if _sc is sc:
        return
    if _sc is not None:
        raise RuntimeError("Another atlas is already bound.")
    groups = _load(sc, c["atlas73"].preview)
    score = sc.score

    @wraps(score)
    def score77(i, idx):
        vector = score(i, idx)
        ctx = _active.get()
        if ctx is not None and ctx["id"] == i and ctx["genes"] == tuple(idx):
            if "values" in ctx or len(vector) != sc.info(i)["n"]:
                raise ValueError("Unexpected study score output.")
            # Keep only the absent populations, never the per-study score vector.
            ctx["values"] = {
                j: [_value(vector[r]) for r in rows] for j, rows in ctx["groups"].items()
            }
        return vector

    _sc, _source, _missing = sc, score, groups
    sc.score = score77


def uninstall():
    global _sc, _source, _missing
    if _sc is not None:
        _sc.score = _source
    _sc, _source, _missing = None, None, {}


def _selection(d):
    if d.get("view") != "map" or d.get("group") not in rare73.LEVELS:
        return None
    raw = d.get("id")
    if type(raw) not in (str, int) or not re.fullmatch(r"0|[1-9][0-9]{0,2}", str(raw)):
        return None
    i = int(raw)
    gene = d.get("gene", "").strip()
    program = d.get("program", "").strip()
    if i >= 260 or bool(gene) == bool(program):
        return None
    if gene:
        j = _sc._GENEMAP.get(gene.upper()) if gene.isascii() else None
        if j is not None:
            return i, _sc._GENES[j], (j,)
    elif program in _sc.programs(i):
        return i, program, tuple(_sc.programs(i)[program])
    return None


def query(d):
    """Delegate the normal query exactly once. Only a single map feature qualifies."""
    selected = _selection(d)
    if selected is None:
        return _sc.query(d)
    i, title, genes = selected
    k = d["group"]
    groups = _missing.get((i, k))
    if not groups:
        return dict(_sc.query(d), focus77={})
    ctx = dict(id=i, genes=genes, groups=groups)
    token = _active.set(ctx)
    try:
        result = _sc.query(d)
    finally:
        _active.reset(token)
    if (
        "values" not in ctx
        or result.get("gene") != title
        or not groups.keys().isdisjoint(result["group"])
    ):
        raise ValueError("This map no longer matches its full-study scores.")
    focus = {
        str(j): dict(**rare73.points(i, k, j), values=values) for j, values in ctx["values"].items()
    }
    return dict(result, focus77=focus)
