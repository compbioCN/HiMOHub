"""Within-arm serial microarray evidence. Read-only, no request logs or network access."""

from pathlib import Path
from functools import lru_cache
from urllib.parse import urlencode
import gzip, hashlib, json, math, re
import numpy as np
from ._checksum import SHA

D = Path(__file__).resolve().parent
DATA = D.parents[1] / "HiMOHub_step59/data"
OBJECTS = (
    "key",
    "idx",
    "project",
    "platform",
    "pmid",
    "gene_count",
    "columns",
    "scale",
    "example",
    "code_field",
    "source_url",
    "source_sha256",
    "tissue",
    "case_measurements",
    "case_donors",
    "external_controls",
    "unique_paired_donors",
    "reuse_block",
    "linked_project",
)
METRICS = ("effect", "lo", "hi", "p", "q")
META = (
    "project",
    "key",
    "platform",
    "pmid",
    "code",
    "population",
    "first_label",
    "second_label",
    "method",
    "scale",
    "donors",
    "paired",
    "tested",
    "ambiguous",
    "duplicate_side",
    "missing_side",
    "omitted_unlinked",
    "code_field",
    "source_field",
    "original",
    "note",
    "source_url",
    "tissue",
    "arm_field",
    "arm",
    "maintenance_field",
    "maintenance",
    "visit_first",
    "visit_second",
    "n_first",
    "n_second",
    "only_first",
    "only_second",
    "neither",
    "case_measurements",
    "case_donors",
    "unique_paired_donors",
    "external_controls",
    "reuse_block",
    "linked_project",
    "source_sha256",
    "direction",
    "adjustment",
)
STATS = ("row", "gene", "status", "n", *METRICS)


def _audit(path, digest):
    with path.open("rb") as f:
        current = hashlib.file_digest(f, "sha256").hexdigest()
    if current != digest:
        raise ValueError("The archived matrix or paired result changed. Refresh the source audit.")


@lru_cache(maxsize=1)
def _catalog():
    path = D / "catalog.json"
    _audit(path, SHA)
    return json.loads(path.read_bytes())


def supports(key, idx=None):
    return (
        isinstance(key, str)
        and key in _catalog()
        and (idx is None or str(_catalog()[key]["idx"]) == str(idx))
    )


def _item(key, idx=None):
    if not supports(key, idx):
        raise ValueError("Choose a verified matrix from this study.")
    return _catalog()[key]


def _safe(plan):
    out = {k: v for k, v in plan.items() if k not in ("pairs", "sha256")}
    out["label"] = plan["first"] + " − " + plan["second"] + " · " + plan["population"]
    out["first_label"] = plan["first"]
    out["second_label"] = plan["second"]
    out["direction"] = "first minus second"
    out["adjustment"] = "BH across all tested genes in this contrast only"
    return out


def _meta(md):
    return {k: md[k] for k in OBJECTS}


def options(key=None, idx=None):
    """Available source comparisons. A matrix key returns one dict, no key a list."""
    if isinstance(key, dict):
        key, idx = key.get("key"), key.get("idx")
    if key is None:
        return [options(k) for k in _catalog() if supports(k, idx)]
    md = _item(key, idx)
    return dict(
        _meta(md),
        comparisons=[_safe(r) for r in md["comparisons"]],
        unavailable=[dict(v) for v in md["unavailable"]],
        saved=list(md["saved"]),
    )


def _pick(d):
    if not isinstance(d, dict):
        raise ValueError("Choose a verified study and comparison.")
    md = _item(d.get("key"), d.get("idx"))
    code = d.get("code")
    for plan in md["comparisons"]:
        if plan["code"] == code:
            return md, plan
    raise ValueError("Choose a verified paired comparison for this matrix.")


@lru_cache(maxsize=3)
def _matrix(key):
    # Cache only public data, never user-provided symbols or responses.
    md = _item(key)
    matrix = (D if md["local_values"] else DATA) / (key + ".npy")
    genes = DATA / (key + ".genes.gz")
    _audit(matrix, md["data_sha256"])
    _audit(genes, md["metadata_sha256"])
    x = np.load(matrix, mmap_mode="r", allow_pickle=False)
    with gzip.open(genes, "rt") as fp:
        names = tuple(s.split("\t", 1)[0].strip() for s in fp)
    index = {s.upper(): i for i, s in enumerate(names)}
    if (
        len(index) != len(names)
        or len(names) != md["gene_count"]
        or x.shape != (len(names), md["columns"])
    ):
        raise ValueError("Check gene indexing and sample order.")
    return names, index, x


@lru_cache(maxsize=8)
def _results(key, code):
    md, plan = _pick(dict(key=key, code=code))
    path = D / "tests" / (key + "_" + code + ".npz")
    _audit(path, plan["sha256"])
    with np.load(path, allow_pickle=False) as fp:
        stats = fp["stats"]
    if (
        stats.shape != (md["gene_count"], 5)
        or int(np.isfinite(stats[:, 3]).sum()) != plan["tested"]
    ):
        raise ValueError("Check the original paired family.")
    stats.flags.writeable = False
    return stats


@lru_cache(maxsize=1)
def _aliases():
    # The shipped S387 vocabulary is read locally and never reassigns a native feature.
    path = D.parent / "arrayalias387"
    table = json.loads((path / "terms.json").read_bytes())
    keys = json.loads((path / "index.json").read_bytes())["keys"]
    return table, {k: set(keys[k][3]) for k in _catalog()}


def _lookup(k, gene, index):
    if (
        not isinstance(gene, str)
        or len(gene) > 96
        or not gene.strip()
        or any(ord(c) < 32 for c in gene)
    ):
        raise ValueError("Enter one gene symbol.")
    text = gene.strip().upper()
    if text in index:
        return index[text]
    alias, native = _aliases()
    x = text.translate(
        str.maketrans(
            {
                **{i: i - 0xFEE0 for i in range(0xFF01, 0xFF5F)},
                **{ord(c): "-" for c in "‐‑‒–−"},
                0x3000: 32,
            }
        )
    ).upper()
    if x in alias["groups"]:
        raise ValueError("Select one measured gene symbol for this family.")
    if not re.fullmatch(r"[0-9A-Z][0-9A-Z_. -]{0,95}", x):
        raise ValueError("Enter one gene symbol.")
    # A native feature identifier must never be silently reassigned as a gene alias.
    if x in alias["alias"] and x not in native[k]:
        x = alias["alias"][x]
    return index.get(x)


def _num(v):
    return float(v) if np.isfinite(v) else None


def _n(x, plan):
    sides = np.asarray(plan["pairs"])[:, 1:]
    return (np.isfinite(x[:, sides[:, 0]]) & np.isfinite(x[:, sides[:, 1]])).sum(axis=1)


def _status(n, p):
    if p is not None:
        return "tested"
    return "fewer_than_three_complete_pairs" if n < 3 else "no_test"


def query(d):
    """One public gene, one prespecified pair family. No input-derived persistence."""
    md, r = _pick(d)
    key = md["key"]
    names, index, x = _matrix(key)
    i = _lookup(key, d.get("gene"), index)
    out = dict(_meta(md), **{k: v for k, v in _safe(r).items() if k != "scale"})
    out.update(
        scale=r["scale"],
        matrix_scale=md["scale"],
        status="not_measured",
        gene=None,
        row=None,
        n=0,
        pairs=[],
        mean_first=None,
        mean_second=None,
        mean_difference=None,
        higher=0,
        lower=0,
        equal=0,
        study_url="/assay?" + urlencode(dict(idx=md["idx"], key=key)),
        saved_url=None,
        **dict.fromkeys(METRICS),
    )
    if i is None:
        return out
    out.update(gene=names[i], row=i + 1)
    if r["original"]:
        out["saved_url"] = (
            out["study_url"]
            + "#review267?"
            + urlencode(dict(section="de", de=r["original"], term=names[i]))
        )
    for ident, j, k in r["pairs"]:
        a, b = _num(x[i, j]), _num(x[i, k])
        delta = a - b if None not in (a, b) else None
        out["pairs"].append(
            dict(
                donor="D%03d" % ident,
                stratum=r["population"],
                sample_first=md["samples"][j],
                sample_second=md["samples"][k],
                value_first=a,
                value_second=b,
                difference=delta,
                complete=delta is not None,
            )
        )
    paired = [t for t in out["pairs"] if t["complete"]]
    n = len(paired)
    if n:
        for field, name in [
            ("value_first", "mean_first"),
            ("value_second", "mean_second"),
            ("difference", "mean_difference"),
        ]:
            out[name] = math.fsum(t[field] for t in paired) / n
        for t in paired:
            out[
                "higher" if t["difference"] > 0 else "lower" if t["difference"] < 0 else "equal"
            ] += 1
    out.update(zip(METRICS, map(_num, _results(key, r["code"])[i])))
    out.update(n=n, status=_status(n, out["p"]))
    return out


def _public(x):
    if x is None:
        return ""
    if isinstance(x, (int, float, bool, np.number)):
        return str(x)
    out = str(x).replace("\r", " ").replace("\n", " ").replace("\t", " ")
    return "'" + out if out.startswith(("=", "+", "-", "@")) else out


def _line(values):
    return ("\t".join(map(_public, values)) + "\n").encode()


def _stream(md, r, names, stats, n):
    # Bounded chunks for a whole prespecified family, including untested genes.
    current = {**_meta(md), **_safe(r)}
    prefix = _line(current[k] for k in META)[:-1] + b"\t"
    yield _line((*META, *STATS))
    buf = []
    for i, gene in enumerate(names):
        values = [_num(v) for v in stats[i]]
        buf.append(prefix + _line((i + 1, gene, _status(n[i], values[3]), int(n[i]), *values)))
        if len(buf) == 128:
            yield b"".join(buf)
            buf = []
    if buf:
        yield b"".join(buf)


def download(d, kind="pairs"):
    """Return (public filename, content type, byte iterator) for Handler30.stream."""
    md, r = _pick(d)
    key = md["key"]
    name = "HiMOHub_serial_" + key + "_" + r["code"]
    if kind == "genes":
        names, _, x = _matrix(key)
        it = _stream(md, r, names, _results(key, r["code"]), _n(x, r))
    elif kind == "pairs":
        z = query(d)
        if not z["gene"]:
            raise ValueError("No measured gene is available for this paired comparison.")
        fields = (
            "donor",
            "stratum",
            "sample_first",
            "sample_second",
            "value_first",
            "value_second",
            "difference",
            "complete",
        )
        cols = (*META, *STATS, "matrix_scale", *fields)
        lines = [_line(cols)]
        for pair in z["pairs"]:
            record = {**z, **pair}
            lines.append(_line(record[k] for k in cols))
        it = iter(lines)
        name += "_" + str(z["row"])
    else:
        raise ValueError("Select a paired result or gene table.")
    return name + "_" + kind + ".tsv", "text/tab-separated-values; charset=utf-8", it


def tsv(d, kind="pairs"):
    """Small byte response convenience. Prefer download(d,'genes') for large tables."""
    return b"".join(download(d, kind)[2])
