"""Validate the public model catalog and select the original stored gene rows."""

from hashlib import sha256
from functools import lru_cache
from pathlib import Path
import json, math


def digest(value):
    return sha256(
        json.dumps(
            value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def stat(path):
    t = path.stat()
    return (t.st_dev, t.st_ino, t.st_size, t.st_mtime_ns, t.st_ctime_ns)


@lru_cache(maxsize=280)
def _file_hash(path, stamp):
    value = sha256(path.read_bytes()).hexdigest()
    if stamp != stat(path):
        raise ValueError("File changed while reading.")
    return value


def fingerprint(path):
    return _file_hash(path, stat(path))


def release():
    import clinical70

    return {
        n: fingerprint(clinical70.DONORS / n)
        for n in ("catalog.json", "clinical_groups.zip", "keys.json")
    }


def universe(rows):
    return digest([(r["id"], r["key"]) for r in rows])


def model(b, row):
    """Look up by public study and model ID, never by user-provided file name."""
    from differential import service as de
    import agent70

    i = row["id"]
    key = row["key"]
    public = b.ROWS[b.S[i]["idx"]]
    if b.S[i]["id"] != i or row["idx"] != b.S[i]["idx"] or public["project"] != row["project"]:
        raise ValueError("Different public study identifier")
    args = dict(id=i, model=key)
    project = de.project(args, de.getdata())
    c, m, path = de.getmodel(args, project)
    if project["project"] != row["project"] or c["key"] != row["cid"] or m["key"] != key:
        raise ValueError("Different treatment contrast")
    if not c["paired"] or not row["paired"] or not row["n_donors"] or not agent70.therapy(row):
        raise ValueError("Missing paired visit")
    if any(c[k] != row[k] for k in ("case", "ref", "tissue", "mode", "source")) or any(
        m[k] != row[k]
        for k in (
            "n_case",
            "n_ref",
            "n_donors",
            "level",
            "cluster",
            "label",
            "genes",
            "hits",
            "profiles",
        )
    ):
        raise ValueError("Clinical model metadata mismatch")
    return path, digest(
        dict(
            clinical=row,
            drug=agent70.therapy(row),
            model=m,
            contrast={k: v for k, v in c.items() if k != "models"},
            study=dict(id=i, idx=row["idx"], project=public["project"]),
        )
    )


def collect(b, row):
    from differential import service as de

    path, meta = model(b, row)
    stamp = fingerprint(path)
    data = de._gene_rows(path)
    if len(data) != row["genes"] or not data or len({r[0] for r in data}) != len(data):
        raise ValueError(("Inconsistent test universe", row["key"]))
    if any(not all(map(math.isfinite, v[1:6])) or not 0 <= v[4] <= v[5] <= 1 for v in data):
        raise ValueError(("Invalid or incomplete test", row["key"]))
    if data != sorted(data, key=lambda r: (r[5], r[4], r[0])):
        raise ValueError("Order drift")
    sig = [v for v in data if v[5] < 0.05]
    positive = [v for v in sig if v[1] > 0]
    negative = [v for v in sig if v[1] < 0]
    if len(positive) + len(negative) != len(sig) or len(sig) != row["hits"]:
        raise ValueError(("Unexpected number passing BH", row["key"], row["hits"], len(sig)))

    def top(xs):
        return [dict(zip(("gene", "effect", "lo", "hi", "p", "q"), v[:6])) for v in xs[:3]]

    if fingerprint(path) != stamp:
        raise ValueError("Changed during release")
    return dict(
        sha256=stamp,
        meta=meta,
        tested=len(data),
        higher=len(positive),
        lower=len(negative),
        minimum_q=data[0][5],
        higher_genes=top(positive),
        lower_genes=top(negative),
    )
