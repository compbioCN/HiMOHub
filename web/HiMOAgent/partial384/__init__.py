"""Read-only donor accounting for the 11 audited public microarray matrices.

No global patches or persistent user input. 'source' uses only matching local
GEO characteristics. Within one arm, a donor contributes a single mean.
"""

from copy import deepcopy
from functools import lru_cache
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import csv, io, json, math, statistics
import numpy as np
from scipy import special
from ._digest import SHA

if __package__ and "." in __package__:
    from ..tissue274 import ranks274
else:
    from tissue274 import ranks274

D = Path(__file__).resolve().parent
MODES = ("current", "known", "source")


def _read(name):
    data = (D / name).read_bytes()
    if sha256(data).hexdigest() != SHA[name]:
        raise ValueError("Unexpected donor audit data.")
    return data


@lru_cache(maxsize=1)
def _catalog():
    # Only anonymous assignments of already public matrices are retained.
    return json.loads(_read("catalog384.json"))


def audit_tsv():
    return _read("audit384.tsv")


def summary():
    return dict(_catalog()["summary"])


def supports(key, field):
    return (
        isinstance(key, str)
        and isinstance(field, str)
        and field in _catalog()["matrices"].get(key, {}).get("fields", {})
    )


def _select(key, field):
    if not supports(key, field):
        raise ValueError("Choose one of the audited matrix groupings.")
    metadata = _catalog()["matrices"][key]
    return metadata, metadata["fields"][field]


def _info(meta, field, spec):
    out = {k: v for k, v in meta.items() if k not in ("current_codes", "source_codes", "fields")}
    out.update(
        field=field,
        population=spec["population"],
        focus=deepcopy(spec["focus"]),
        outside_groups=meta["columns"] - sum(len(ix) for ix in spec["arms"].values()),
    )
    return out


def _counts(meta, arm, ix):
    def get(mode):
        v = [meta[mode + "_codes"][j] for j in ix]
        return len(set(v) - {0}), v.count(0)

    n, u = get("current")
    s, z = get("source")
    return dict(
        arm=arm,
        source_n=len(ix),
        known_donors=n,
        unlinked=u,
        recovered=u - z,
        source_donors=s,
        unresolved=z,
        current_single_n=n + u,
        current_correlation_n=n if n else u,
        current_correlation_unit="donor" if n else "measurement",
        source_repeated=len(ix) - z - s,
        source_eligible=s >= 3,
    )


def design(key, field):
    """Column counts, unaffected by gene-specific missing measurements."""
    meta, spec = _select(key, field)
    result = _info(meta, field, spec)
    result["arms"] = [_counts(meta, label, ix) for label, ix in spec["arms"].items()]
    return result


def _validate(svc, key, field, idx):
    from review48 import display

    meta, spec = _select(key, field)
    if str(idx) != str(meta["idx"]):
        raise ValueError("Study and matrix differ.")
    r = svc.INDEX[key]
    reg, k, m = svc.bulk.resolve(dict(idx=str(idx), key=key))
    if (
        k != key
        or reg.get("project") != meta["project"]
        or r["n"] != meta["columns"]
        or m["units"] != meta["scale"]
        or m["platform"] != meta["platform"]
        or len(m["samples"]) != meta["columns"]
    ):
        raise ValueError("Matrix identity changed.")
    code = {}
    old = [code.setdefault(x, len(code) + 1) if x else 0 for x in r["donors"]]
    groups = {display(a): [i - 1 for i in ix] for a, ix in r["fields"][field].items()}
    if (
        groups != spec["arms"]
        or list(groups) != list(m["fields"][field])
        or old != meta["current_codes"]
        or any(
            set(ix) != {i for i, row in enumerate(m["samples"]) if row.get(field) == a}
            for a, ix in groups.items()
        )
    ):
        raise ValueError("Source group or donor assignments changed. Re-audit this matrix.")
    return meta, spec, m


def _units(meta, ix, mode, pair):
    codes = meta["source_codes" if mode == "source" else "current_codes"]
    linked = any(codes[j] for j in ix)
    include = mode == "current" and (not pair or not linked)
    bins = defaultdict(list)
    for j in ix:
        code = codes[j]
        if code:
            bins[code].append(j)
        elif include:
            bins[-j - 1].append(j)
    unit = (
        "measurement"
        if not linked and include
        else "mixed"
        if include and any(not codes[j] for j in ix)
        else "donor"
    )
    return unit, list(bins.values())


def _aggregate(meta, ix, mode, series):
    pair = len(series) == 2
    unit, bins = _units(meta, ix, mode, pair)
    values = []
    used = donors = 0
    for group in bins:
        valid = [j for j in group if all(v[j] is not None and math.isfinite(v[j]) for v in series)]
        if not valid:
            continue
        used += len(valid)
        donors += int(bool(meta["source_codes" if mode == "source" else "current_codes"][valid[0]]))
        if pair:
            values.append(tuple(statistics.fmean(float(v[j]) for j in valid) for v in series))
        else:
            values.append(float(np.mean([series[0][i] for i in valid], dtype="float64")))
    assigned = sum(map(len, bins))
    info = dict(
        unit=unit,
        eligible_n=len(bins),
        n=len(values),
        columns_omitted=len(ix) - assigned,
        columns_missing=assigned - used,
        columns_used=used,
        donors_used=donors,
        unlinked_used=len(values) - donors,
    )
    if values:
        info["constant_x"] = len({t[0] if pair else t for t in values}) == 1
        if pair:
            info["constant_y"] = len({t[1] for t in values}) == 1
    if not pair:
        info["mean"] = float(np.mean(values)) if values else None
    return info, values


def _welch(a, b):
    x, y = map(lambda v: np.asarray(v, dtype=float), (a, b))
    out = dict(
        n1=len(x),
        n2=len(y),
        status="untested",
        reason=None,
        effect=None,
        lo=None,
        hi=None,
        p=None,
        holm=None,
    )
    if min(len(x), len(y)) < 3:
        out["reason"] = "fewer_than_three_finite_units"
        return out
    u, v = (np.var(z, ddof=1) / len(z) for z in (x, y))
    if not np.isfinite(u + v) or u + v <= 0:
        out["reason"] = "zero_or_invalid_standard_error"
        return out
    se = math.sqrt(u + v)
    df = (u + v) ** 2 / (u * u / (len(x) - 1) + v * v / (len(y) - 1))
    effect = float(x.mean() - y.mean())
    half = float(special.stdtrit(df, 0.975) * se)
    p = float(2 * special.stdtr(df, -abs(effect / se)))
    if not all(math.isfinite(z) for z in (effect, df, half, p)):
        out["reason"] = "invalid_estimate"
        return out
    out.update(status="tested", effect=effect, lo=effect - half, hi=effect + half, p=p)
    return out


def _spearman(points):
    out = dict(status="untested", reason=None, rho=None, p=None, holm=None)
    if len(points) < 3:
        return dict(out, reason="fewer_than_three_joint_units")
    test = ranks274.test(points)
    if not test:
        return dict(out, reason="constant_profile")
    return dict(out, status="tested", **test)


def _score(meta, spec, field, labels, series):
    if (
        len(series) not in (1, 2)
        or len(series) != len(labels)
        or any(len(v) != meta["columns"] for v in series)
    ):
        raise ValueError("Public profiles have incompatible dimensions.")
    pair = len(series) == 2
    out = _info(meta, field, spec)
    out.update(
        labels=list(labels),
        kind="correlation" if pair else "single",
        method="Two-sided permutation of absolute Spearman rho"
        if pair
        else "Two-sided Welch t test",
        adjustment="Holm within grouping and mode",
        families={},
    )
    arms = {a: _counts(meta, a, ix) for a, ix in spec["arms"].items()}
    contrasts = (
        {}
        if pair
        else {
            (a, b): dict(a=a, b=b, mixed_arm=[a, b] in spec["focus"])
            for a, b in combinations(arms, 2)
        }
    )
    out["arms"] = list(arms.values())
    out["pairs"] = list(contrasts.values())
    # Do not repeat an identical permutation test within one public trace.
    rank_checks = {}
    for mode in MODES:
        points = {}
        for a, ix in spec["arms"].items():
            arm = arms[a]
            arm[mode], points[a] = _aggregate(meta, ix, mode, series)
            if pair:
                key = tuple(points[a])
                if key not in rank_checks:
                    rank_checks[key] = _spearman(points[a])
                arm[mode].update(rank_checks[key])
        for (a, b), rec in contrasts.items():
            rec[mode] = _welch(points[a], points[b])
        tests = [t[mode] for t in out["arms" if pair else "pairs"]]
        ranks274.adjust(tests)
        out["families"][mode] = sum(row["p"] is not None for row in tests)
    return out


def query(svc, d):
    """Read only original public trace values through the current service module."""
    key, field, idx = d.get("key"), d.get("field"), d.get("idx")
    meta, spec, m = _validate(svc, key, field, idx)
    args = dict(idx=str(idx), key=key, view="trace", field=field)
    for k in ("gene", "gene2"):
        x = d.get(k, "")
        if not isinstance(x, str) or len(x) > 100:
            raise ValueError("Invalid target.")
        x = x.strip()
        if k == "gene" and not x:
            raise ValueError("Choose a gene.")
        if x:
            args[k] = x
    raw = svc.bulk.trace(key, m, args)
    if len(raw["series"]) != 1 + ("gene2" in args):
        raise ValueError("Unexpected number of profiles.")
    return _score(meta, spec, field, raw["labels"], raw["series"])


def tsv(svc, d):
    """One row per mode and contrast or correlation arm, without individual IDs."""
    z = query(svc, d)
    rows = []
    by_arm = {a["arm"]: a for a in z["arms"]}
    for mode in MODES:
        for target in z["pairs"] or z["arms"]:
            row = {
                k: z[k]
                for k in (
                    "project",
                    "idx",
                    "key",
                    "platform",
                    "scale",
                    "source_url",
                    "field",
                    "population",
                )
            }
            row.update(
                x=z["labels"][0],
                y=z["labels"][1] if len(z["labels"]) > 1 else "",
                mode=mode,
                method=z["method"],
                adjustment=z["adjustment"],
                family=z["families"][mode],
            )
            arms = [by_arm[target[k]] for k in ("a", "b")] if z["pairs"] else [target]
            for i, arm in enumerate(arms, 1):
                for k in (
                    "arm",
                    "source_n",
                    "known_donors",
                    "unlinked",
                    "recovered",
                    "source_donors",
                    "unresolved",
                ):
                    row[k + "_" + str(i)] = arm[k]
                for k in (
                    "unit",
                    "eligible_n",
                    "n",
                    "donors_used",
                    "unlinked_used",
                    "columns_omitted",
                    "columns_missing",
                    "columns_used",
                    "constant_x",
                    "constant_y",
                    "mean",
                ):
                    row[k + "_" + str(i)] = arm[mode].get(k)
            for k in (
                "status",
                "reason",
                "effect",
                "lo",
                "hi",
                "rho",
                "p",
                "holm",
                "exact",
                "trials",
                "extreme",
                "seed",
            ):
                row[k] = target[mode].get(k)
            row.update(
                direction="first minus second" if z["pairs"] else "within group",
                interval="95% CI" if z["pairs"] else "",
                annotation=z["annotation"],
            )
            rows.append(row)
    output = io.StringIO()
    w = csv.DictWriter(output, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return output.getvalue().encode()
