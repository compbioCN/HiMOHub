"""Initial expression among complete vs incomplete scheduled records in each original pair."""

from functools import lru_cache
from pathlib import Path
from urllib.parse import urlencode
import json
import numpy as np
import long396 as src
import fixed399 as prior
from ._checksum import SHA, SOURCE, FIXED, COLUMNS, MINIMUM

D = Path(__file__).resolve().parent
COUNTS = (
    "main_n",
    "complete_n",
    "incomplete_n",
    "baseline_n",
    "incomplete_observed",
    "missing_baseline",
    "tested",
    "nominal",
    "bh05",
)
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
    "baseline_label",
    "baseline_code",
    "visits",
    "scale",
    "direction",
    *COUNTS,
    "method",
    "minimum",
    "adjustment",
    "leave_one_rule",
    "code_field",
    "source_url",
    "source_sha256",
    "linked_project",
)
STATS = ("row", "gene", "status", *COLUMNS)
PERSON = (
    "donor",
    "retained",
    "group",
    "missing_visits",
    "sample_first",
    "sample_second",
    "baseline_sample",
    "baseline_value",
)
PEER = (
    "code",
    "label",
    "peer_status",
    "shared_donors",
    "shared_baseline_arrays",
    "shared_complete",
    "shared_incomplete_observed",
    "shared_missing_baseline",
)
METHOD = {
    "tested": "Two-sided Welch t test",
    "descriptive_only": "Descriptive only",
    "no_incomplete": "No incomplete group",
    "missing_baseline": "No initial baseline in the incomplete group",
}


@lru_cache(maxsize=1)
def _catalog():
    if src.SHA != SOURCE or prior.SHA != FIXED:
        raise ValueError("Recheck the reference cohorts after a release change.")
    path = D / "catalog.json"
    src._audit(path, SHA)
    return json.loads(path.read_bytes())


def supports(key, idx=None):
    return prior.supports(key, idx) and key in _catalog()


def _select(d):
    md, r, s, f = prior._select(d)
    cohort = _catalog()[md["key"]]
    plan = cohort["plans"][r["code"]]
    if (
        plan["main_n"] != r["paired"]
        or plan["complete_n"] != f["fixed_n"]
        or plan["incomplete_n"] != f["excluded_n"]
    ):
        raise ValueError("The follow-up denominator changed.")
    return md, r, cohort, plan


@lru_cache(maxsize=8)
def _stats(key, code):
    md, r, cohort, p = _select(dict(key=key, code=code))
    path = D / "tests" / (key + "_" + code + ".npz")
    src._audit(path, p["sha256"])
    with np.load(path, allow_pickle=False) as z:
        values = z["stats"]
    if (
        values.shape != (md["gene_count"], len(COLUMNS))
        or np.isfinite(values[:, 5]).sum() != p["tested"]
    ):
        raise ValueError("Check the measure count for this baseline comparison.")
    values.flags.writeable = False
    return values


def _meta(md, r, c, p):
    test = p["design_status"] == "tested"
    return dict(
        **src._meta(md),
        code=r["code"],
        first_label=r["first"],
        second_label=r["second"],
        label=src._safe(r)["label"],
        population=r["population"],
        arm=r["arm"],
        maintenance=r["maintenance"],
        baseline_label=c["baseline_label"],
        baseline_code=c["baseline_code"],
        visits=list(c["visits"]),
        visit_codes=list(c["visit_codes"]),
        design_status=p["design_status"],
        **{k: p[k] for k in COUNTS},
        minimum=MINIMUM,
        method=METHOD[p["design_status"]],
        direction="Complete minus incomplete, among those with an initial baseline",
        adjustment="BH across measured genes in this comparison only" if test else None,
        leave_one_rule="Range after excluding one incomplete record at a time" if test else None,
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


def query(d):
    """S396 d. Absent baseline, absent gene and insufficient group size remain distinct."""
    md, r, c, p = _select(d)
    key = md["key"]
    names, index, x = src._matrix(key)
    idx = src._lookup(key, d.get("gene"), index)
    z = _meta(md, r, c, p)
    z.update(
        status="not_measured",
        row=None,
        gene=None,
        pairs=[],
        patterns=[dict(n=t["n"], missing_visits=list(t["missing_visits"])) for t in p["patterns"]],
        context=[dict(t) for t in p["context"]],
        overlap=[dict(t) for t in p["overlap"]],
        study_url="/assay?" + urlencode(dict(idx=md["idx"], key=key)),
        **dict.fromkeys(COLUMNS),
    )
    if idx is None:
        return z
    z.update(status=p["design_status"], row=idx + 1, gene=names[idx])
    z.update(zip(COLUMNS, map(src._num, _stats(key, r["code"])[idx])))
    samples = md["samples"]
    for (ident, col, group, missing), (source, a, b) in zip(p["pairs"], r["pairs"], strict=True):
        if ident != source:
            raise ValueError("The donor order changed.")
        z["pairs"].append(
            dict(
                donor="D%03d" % ident,
                retained=group == "complete",
                group=group,
                missing_visits=list(missing),
                sample_first=samples[a],
                sample_second=samples[b],
                baseline_sample=samples[col] if col is not None else None,
                baseline_value=src._num(x[idx, col]) if col is not None else None,
            )
        )
    return z


def _encode(row, keys):
    return src._line(" | ".join(row[k]) if isinstance(row[k], list) else row[k] for k in keys)


def _genes(meta, names, stats):
    yield src._line((*META, *STATS))
    prefix = _encode(meta, META)[:-1] + b"\t"
    buf = []
    for i, (name, v) in enumerate(zip(names, stats, strict=True)):
        buf.append(prefix + src._line((i + 1, name, meta["design_status"], *map(src._num, v))))
        if len(buf) == 128:
            yield b"".join(buf)
            buf = []
    if buf:
        yield b"".join(buf)


def _pairs(z):
    yield src._line((*META, *STATS, *PERSON))
    prefix = _encode(z, (*META, *STATS))[:-1] + b"\t"
    for row in z["pairs"]:
        yield prefix + _encode(row, PERSON)


def _overlap(meta, peers):
    yield src._line((*META, "peer_code", "peer_label", *PEER[2:]))
    prefix = _encode(meta, META)[:-1] + b"\t"
    for t in peers:
        yield prefix + _encode(t, PEER)


def download(d, kind="pairs"):
    """Handler30.stream compatible. Metadata-only requests never record a query gene."""
    md, r, c, p = _select(d)
    key = md["key"]
    code = r["code"]
    meta = _meta(md, r, c, p)
    name = "HiMOHub_baseline_" + key + "_" + code
    if kind == "pairs":
        z = query(d)
        if not z["gene"]:
            raise ValueError("Choose one measured gene.")
        stream = _pairs(z)
        name += "_" + str(z["row"])
    elif kind == "genes":
        stream = _genes(meta, src._matrix(key)[0], _stats(key, code))
    elif kind == "overlap":
        stream = _overlap(meta, p["overlap"])
    else:
        raise ValueError("Choose pairs, genes or overlap.")
    return name + "_" + kind + ".tsv", "text/tab-separated-values; charset=utf-8", stream


def tsv(d, kind="pairs"):
    return b"".join(download(d, kind)[2])
