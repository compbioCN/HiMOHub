"""S401 sensitivity using the exact rank-sum allocation distribution conditional on ties."""

from pathlib import Path
from functools import lru_cache
import json
import numpy as np
import long396 as src
import fixed399 as fixed
import retention401 as base
from ._checksum import SHA, SOURCE, FIXED, BASE

D = Path(__file__).resolve().parent
SCORES = (
    "wins",
    "losses",
    "ties",
    "u",
    "probability",
    "delta",
    "ties_pooled",
    "tie_blocks",
    "largest_block",
    "tail_count",
    "min_count",
    "min_p",
    "p",
    "q",
    "welch_effect",
    "welch_lo",
    "welch_hi",
    "welch_p",
    "welch_q",
)
META = (
    "project",
    "key",
    "idx",
    "code",
    "population",
    "arm",
    "maintenance",
    "tissue",
    "first_label",
    "second_label",
    "baseline_label",
    "baseline_code",
    "scale",
    "n_complete",
    "n_incomplete",
    "method",
    "comparison",
    "canonical",
    "assignment_rule",
    "allocations",
    "no_tie_floor",
    "n_tested",
    "adjustment",
    "source_url",
    "source_sha256",
)
COLUMNS = ("row", "gene", "status", *SCORES)
DONOR = (
    "donor",
    "group",
    "baseline_sample",
    "baseline_value",
    "rank",
    "block_size",
    "cross_group_tie",
)


@lru_cache(maxsize=1)
def _catalog():
    if (src.SHA, fixed.SHA, base.SHA) != (SOURCE, FIXED, BASE):
        raise ValueError("Refresh the published baseline design first.")
    path = D / "catalog.json"
    src._audit(path, SHA)
    return json.loads(path.read_bytes())


def supports(key, idx=None, code=None):
    if isinstance(key, dict):
        key, idx, code = key.get("key"), key.get("idx"), key.get("code")
    return (
        base.supports(key, idx)
        and key in _catalog()
        and (code is None or isinstance(code, str) and code in _catalog()[key])
    )


def _select(d):
    md, r, c, p = base._select(d)
    rank = _catalog().get(md["key"], {}).get(r["code"])
    if rank is not None:
        if p["design_status"] != "tested" or (p["complete_n"], p["incomplete_observed"]) != (
            rank["n_complete"],
            rank["n_incomplete"],
        ):
            raise ValueError("Review the archived complete and incomplete groups.")
    return md, r, c, p, rank


def _meta(md, r, c, p, rank):
    obj = base._meta(md, r, c, p)
    data = {
        k: obj[k]
        for k in (
            "project",
            "key",
            "idx",
            "code",
            "population",
            "arm",
            "maintenance",
            "tissue",
            "label",
            "first_label",
            "second_label",
            "baseline_label",
            "baseline_code",
            "scale",
            "source_url",
            "source_sha256",
            "design_status",
            "platform",
            "pmid",
            "example",
            "main_n",
            "missing_baseline",
        )
    }
    data.update(
        n_complete=p["complete_n"],
        n_incomplete=p["incomplete_observed"],
        available=rank is not None,
    )
    if rank is None:
        return data
    data.update({k: v for k, v in rank.items() if k != "sha256"})
    data.update(
        method="Exact two-sided Wilcoxon rank sum with midranks",
        comparison="Complete versus incomplete. Delta = (wins minus losses) / all cross-group donor pairs",
        assignment_rule="Absolute distance of U from its null mean, inclusive, conditional on pooled ties",
        adjustment="BH across genes separately for each test and comparison",
    )
    return data


def options(key=None, idx=None):
    if isinstance(key, dict):
        key, idx = key.get("key"), key.get("idx")
    if key is None:
        return [options(k) for k in _catalog() if supports(k, idx)]
    md = src._item(key, idx)
    return dict(
        **src._meta(md),
        comparisons=[_meta(*_select(dict(key=key, code=code))) for code in _catalog().get(key, {})],
    )


@lru_cache(maxsize=5)
def _stats(key, code):
    md, r, c, p, meta = _select(dict(key=key, code=code))
    if not meta:
        raise ValueError("This comparison has no baseline rank test.")
    path = D / "tests" / (key + "_" + code + ".npz")
    src._audit(path, meta["sha256"])
    with np.load(path, allow_pickle=False) as fp:
        counts = fp["counts"]
        q = fp["q"]
    if (
        counts.shape != (meta["n_tested"], 7)
        or q.shape != (len(counts),)
        or not np.isfinite(q).all()
    ):
        raise ValueError("Check the exact baseline rank table.")
    counts.flags.writeable = False
    q.flags.writeable = False
    return counts, q, base._stats(key, code)


def _values(meta, stats, i):
    counts, q, welch = stats
    wins, ties, tail, minimum, pooled, blocks, longest = map(int, counts[i])
    n = meta["n_complete"] * meta["n_incomplete"]
    total = int(meta["allocations"])
    losses = n - wins - ties
    u = wins + 0.5 * ties
    return (
        wins,
        losses,
        ties,
        u,
        u / n,
        (wins - losses) / n,
        pooled,
        blocks,
        longest,
        str(tail),
        str(minimum),
        minimum / total,
        tail / total,
        float(q[i]),
        *map(float, welch[i, 2:7]),
    )


def query(d):
    """One public gene on S401's actual baseline groups. No cache of user queries."""
    md, r, c, p, test = _select(d)
    key = md["key"]
    z = _meta(md, r, c, p, test)
    names, index, x = src._matrix(key)
    i = src._lookup(key, d.get("gene"), index)
    z.update(status="not_measured", row=None, gene=None, pairs=[], **dict.fromkeys(SCORES))
    if i is None:
        return z
    z.update(row=i + 1, gene=names[i])
    if test is None:
        z["status"] = "unavailable"
        return z
    z.update(status="tested")
    z.update(zip(SCORES, _values(z, _stats(key, r["code"]), i), strict=True))
    cols = [col for d0, col, group, absent in p["pairs"]]
    values = x[i, cols]
    scores = np.rint(values * 1e5).astype(np.int64) if test["canonical"] == "decimal_5" else values
    a = np.array([status == "complete" for _, _, status, _ in p["pairs"]])
    group_scores = set(scores[a]) & set(scores[~a])
    order = np.sort(scores)
    left = np.searchsorted(order, scores, side="left")
    right = np.searchsorted(order, scores, side="right")
    for j, (ident, col, group, absent) in enumerate(p["pairs"]):
        z["pairs"].append(
            dict(
                donor="D%03d" % ident,
                group=group,
                baseline_sample=md["samples"][col],
                baseline_value=float(values[j]),
                rank=float((left[j] + right[j] + 1) * 0.5),
                block_size=int(right[j] - left[j]),
                cross_group_tie=scores[j] in group_scores,
            )
        )
    return z


def _line(obj, keys):
    return src._line(obj[k] for k in keys)


def _genes(meta, names, stats):
    yield src._line((*META, *COLUMNS))
    prefix = _line(meta, META)[:-1] + b"\t"
    buf = []
    for i, name in enumerate(names):
        buf.append(prefix + src._line((i + 1, name, "tested", *_values(meta, stats, i))))
        if len(buf) == 128:
            yield b"".join(buf)
            buf = []
    if buf:
        yield b"".join(buf)


def _pairs(z):
    yield src._line((*META, *COLUMNS, *DONOR))
    prefix = _line(z, (*META, *COLUMNS))[:-1] + b"\t"
    for row in z["pairs"]:
        yield prefix + _line(row, DONOR)


def download(d, kind="genes"):
    """A bounded public stream for all genes or the chosen gene's pooled donor ranks."""
    md, r, c, p, test = _select(d)
    if test is None:
        raise ValueError("This comparison has no baseline rank test.")
    header = _meta(md, r, c, p, test)
    k = md["key"]
    code = r["code"]
    file = "HiMOHub_ranks_" + k + "_" + code
    if kind == "genes":
        names = src._matrix(k)[0]
        stream = _genes(header, names, _stats(k, code))
    elif kind == "pairs":
        z = query(d)
        if z["status"] != "tested":
            raise ValueError("Select a measured gene.")
        stream = _pairs(z)
        file += "_" + str(z["row"])
    else:
        raise ValueError("Select genes or pairs.")
    return file + "_" + kind + ".tsv", "text/tab-separated-values; charset=utf-8", stream


def tsv(d, kind="genes"):
    return b"".join(download(d, kind)[2])
