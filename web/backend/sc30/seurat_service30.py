"""Read-only verified study-level Seurat v5 objects. IDs are zero based."""

from pathlib import Path
import re
import json

_W = Path(__file__).resolve().parent / "seurat30"


def _get(i):
    key = str(i)
    if not re.fullmatch(r"0|[1-9][0-9]{0,2}", key) or int(key) >= 260:
        raise ValueError("Invalid project id.")
    try:
        check = json.loads((_W / "checks" / f"{key}.json").read_bytes())
        if check["id"] != int(key) or not check["verified"]:
            raise ValueError
        p = _W / "results" / (key + (".zip" if len(check["parts"]) > 1 else ".rds"))
        s = p.stat()
        if s.st_size != check["bytes"] or s.st_mtime_ns != check["mtime_ns"]:
            raise ValueError
        return p, int(s.st_size)
    except (KeyError, ValueError, OSError, TypeError):
        raise ValueError("The Seurat export has not passed release checks.") from None


def path(i):
    return _get(i)[0]


def status():
    result = {}
    for c in (_W / "checks").glob("*.json"):
        try:
            result[c.stem] = _get(c.stem)[1]
        except ValueError:
            continue
    return result


def formats():
    """Extension per released project, for filename labels in the browser."""
    return {k: path(k).suffix[1:] for k in status()}
