"""On-demand within-donor co-detection in two *separate* ileal studies."""

from collections import namedtuple
from functools import lru_cache
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from statistics import median
import io, json, math, re
import numpy as np
from ._digests import DIGEST

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
STORAGE = ROOT / "single_cell/markers/data"
GENES = ROOT / "cellular_landscape/perstudy/genes.txt"
CONTRASTS = {
    51: dict(
        id=51,
        project="GSE266616",
        site="Terminal ileum biopsy",
        case="Inflamed",
        ref="Adjacent to inflamed",
        n_case=28896,
        n_ref=31953,
        n_pairs=11,
        excluded_pairs=[],
        selection="Matched terminal ileum biopsies only. No healthy or non-inflamed samples.",
    ),
    44: dict(
        id=44,
        project="GSE134809",
        site="Ileum resection, lamina propria",
        case="Ileal Involved",
        ref="Ileal Uninvolved",
        n_case=25276,
        n_ref=19335,
        n_pairs=10,
        excluded_pairs=["M08"],
        selection="Martin2019 subset only. M08 excluded on both sides for conflicting site labels.",
    ),
}
METHODS = dict(
    measure="Both transcripts detected (>0) in the same named cell / cells with both genes measured, %",
    contrast="Mean of donor percentages in case minus reference, in percentage points",
    inclusion="At least one jointly measured cell in each region. Sensitivity requires >=20 such cells and >=10000 mapped counts in each region.",
    denominators="Arm totals include one-sided observations. Paired totals and donor means require both regions.",
    test="Exact two-sided within-donor region swaps for at least two complete pairs, ties included",
    adjustment="Holm across both studies and all eligible populations for this gene pair only",
    interpretation="Exploratory regional co-detection. Do not pool studies or infer interaction.",
)
Unit = namedtuple("Unit", "codes ptr rows values")
Study = namedtuple("Study", "pairs units coverage digest depth totals")
Index = namedtuple("Index", "genes names order labels studies")


class SourceError(RuntimeError):
    pass


def require(flag):
    if not flag:
        raise SourceError("Frozen source index mismatch.")


def frozen(a):
    a.flags.writeable = False
    return a


def source(path):
    b = (D / path).read_bytes()
    require(sha256(b).hexdigest() == DIGEST[path])
    return b


def array_header(path, length, dtype):
    # Read the header only. Never retain maps of expression matrices.
    a = np.load(path, mmap_mode="r", allow_pickle=False)
    require(a.shape == (length,) and a.dtype == np.dtype(dtype))
    return (path, a.offset)


def load_unit(i, u, z):
    name = str(u["unit"])
    loc = STORAGE / str(i) / name
    code = frozen(z["u" + name])
    ptr = frozen(np.load(loc / "ptr.npy", allow_pickle=False))
    require(code.shape == (u["n"],) and code.dtype == np.dtype("<u2"))
    require(ptr.shape == (25871,) and sha256(ptr.tobytes()).hexdigest() == u["ptr"])
    return Unit(
        code,
        ptr,
        array_header(loc / "row.npy", ptr[-1], "<i4"),
        array_header(loc / "value.npy", ptr[-1], "<f4"),
    )


@lru_cache(maxsize=1)
def index():
    m = json.loads(source("index388.json"))
    genes = GENES.read_bytes()
    require(sha256(genes).hexdigest() == m["genes_sha256"])
    symbols = tuple(genes.decode().splitlines())
    names = {g.upper(): i for i, g in enumerate(symbols)}
    order = tuple(m["order"])
    require(len(names) == len(symbols) == 25870 and len(order) == 33)
    studies = {}
    with np.load(io.BytesIO(source("cohorts388.npz")), allow_pickle=False) as z:
        for i, meta in CONTRASTS.items():
            key = str(i)
            item = m["index"][key]
            pairs = tuple(item["pairs"])
            units = tuple(load_unit(i, u, z) for u in item["units"])
            coverage = frozen(np.unpackbits(z["coverage" + key])[: len(symbols)].astype(bool))
            dig = frozen(z["rows" + key])
            require(
                len(pairs) == meta["n_pairs"]
                and "M08" not in pairs
                and int(coverage.sum()) == item["measured"]
            )
            totals = np.bincount(
                np.concatenate([u.codes for u in units]), minlength=1 + len(pairs) * 66
            )[1:].reshape(len(pairs), 2, 33)
            require(
                totals.sum(axis=(0, 2)).tolist() == [meta["n_case"], meta["n_ref"]]
                and totals.sum() == item["n"]
            )
            depth = frozen(z["depth" + key])
            require(depth.shape == totals.shape and np.all((depth > 0) == (totals > 0)))
            studies[i] = Study(pairs, units, coverage, dig, depth, frozen(totals))
    return Index(symbols, names, order, m["lineages"], studies)


def symbol(name):
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,24}", name):
        raise ValueError
    k = index().names.get(name.upper())
    if k is None:
        raise LookupError
    return k


def population(key):
    if not isinstance(key, str) or not key.isascii():
        raise ValueError
    if key.lower() == "all":
        return "all"
    for k in index().order:
        if k.lower() == key.lower():
            return k
    raise ValueError


def slices(location, ranges, dtype):
    # Two short reads per unit, memory bounded by local selected-gene rows.
    path, offset = location
    result = []
    with path.open("rb") as f:
        for a, b in ranges:
            size = 4 * (b - a)
            if not size:
                result.append(np.empty(0, dtype))
                continue
            f.seek(offset + 4 * a)
            buf = f.read(size)
            require(len(buf) == size)
            result.append(np.frombuffer(buf, dtype=dtype))
    return result


def histogram(study, genes):
    # 0 neither, 1 Y only, 2 X only, 3 both. Coverage is applied
    # separately before any zero is exposed to a caller.
    counts = np.zeros((1 + len(study.pairs) * 66) * 4, dtype="i8")
    fingerprints = [sha256(), sha256()]
    for u in study.units:
        ranges = [(int(u.ptr[k]), int(u.ptr[k + 1])) for k in genes]
        state = u.codes * 4
        row = slices(u.rows, ranges, "<i4")
        value = slices(u.values, ranges, "<f4")
        for j, block in enumerate(row):
            fingerprints[j].update(block)
            if len(block):
                require(
                    study.coverage[genes[j]]
                    and 0 <= block[0]
                    and block[-1] < len(state)
                    and (block[1:] > block[:-1]).all()
                    and np.isfinite(value[j]).all()
                    and (value[j] > 0).all()
                )
                state[block] |= 2 - j
        counts += np.bincount(state, minlength=len(counts))
    for j, k in enumerate(genes):
        require(fingerprints[j].digest() == study.digest[k].tobytes())
    counts = counts[4:].reshape(len(study.pairs), 2, 33, 4)
    require(np.array_equal(counts.sum(-1), study.totals))
    return counts


def describe(c, coverage, depth):
    neither, only_y, only_x, both = map(int, c)
    n = neither + only_y + only_x + both
    mx, my = (n if covered else 0 for covered in coverage)
    joint = min(mx, my)  # The two panels were each verified constant over their own units.
    status = (
        "no_profiles"
        if not n
        else "unmeasured"
        if not joint
        else "zero_both"
        if not both
        else "detected"
    )
    return dict(
        status=status,
        profiles=n,
        mapped_counts=int(depth),
        x_measured=mx,
        y_measured=my,
        joint=joint,
        x_positive=only_x + both if mx else None,
        y_positive=only_y + both if my else None,
        x_only=only_x if joint else None,
        y_only=only_y if joint else None,
        neither=neither if joint else None,
        both=both if joint else None,
        pct=100 * both / joint if joint else None,
    )


def exact(deltas):
    # Integers give exact ties even for small denominators or cancellation.
    den = math.lcm(*(d.denominator for d in deltas))
    v = [d.numerator * (den // d.denominator) for d in deltas]
    limit = abs(sum(v))
    totals = [0]
    for d in v:
        totals = [t + d for t in totals] + [t - d for t in totals]
    n = sum(abs(s) >= limit for s in totals)
    return n, len(totals), n / len(totals)


def mean(v):
    return float(sum(v) / len(v)) if v else None


def analyze(pairs, c, coverage, depth):
    records = []
    first = []
    second = []
    changes = []
    sensitivity = []
    for key, (a, b), (d1, d2) in zip(pairs, c, depth):
        ca, cb = describe(a, coverage, d1), describe(b, coverage, d2)
        entry = dict(
            pair=key,
            case=ca,
            ref=cb,
            delta_pp=None,
            complete=False,
            supported=False,
            omit_delta_pp=None,
        )
        if ca["joint"] and cb["joint"]:
            first.append(Fraction(100 * ca["both"], ca["joint"]))
            second.append(Fraction(100 * cb["both"], cb["joint"]))
            diff = first[-1] - second[-1]
            changes.append(diff)
            entry.update(complete=True, delta_pp=float(diff))
            if min(ca["joint"], cb["joint"]) >= 20 and min(d1, d2) >= 10000:
                sensitivity.append(diff)
                entry["supported"] = True
        records.append(entry)
    n = len(changes)
    omit = []
    tail = swaps = p = None
    if n >= 2:
        tail, swaps, p = exact(changes)
        total = sum(changes)
        for entry, d in zip((r for r in records if r["complete"]), changes):
            v = float((total - d) / (n - 1))
            entry["omit_delta_pp"] = v
            omit.append(v)
    totals = [describe(v, coverage, t) for v, t in zip(c.sum(0), depth.sum(0))]
    status = (
        "unmeasured"
        if not all(coverage)
        else "no_profiles"
        if not c.sum()
        else "no_complete_pairs"
        if not n
        else "one_pair"
        if n == 1
        else "tested"
    )
    result = dict(
        status=status,
        n_pairs=len(pairs),
        complete=n,
        mean_case_pct=mean(first),
        mean_ref_pct=mean(second),
        mean_delta_pp=mean(changes),
        median_delta_pp=float(median(changes)) if n else None,
        higher=sum(d > 0 for d in changes),
        lower=sum(d < 0 for d in changes),
        tied=changes.count(0),
        supported=len(sensitivity),
        supported_delta_pp=mean(sensitivity),
        omit_min_pp=min(omit, default=None),
        omit_max_pp=max(omit, default=None),
        extreme=tail,
        swaps=swaps,
        p=p,
        holm=None,
    )
    for side in ("case", "ref"):
        for what in ("joint", "both"):
            key = "paired_" + side + "_" + what
            result[key] = (
                sum(r[side][what] for r in records if r["complete"])
                if n or what == "joint"
                else None
            )
    return dict(summary=result, case_total=totals[0], ref_total=totals[1], pairs=records)


def study_info(i):
    d = dict(CONTRASTS[i])
    d["excluded_pairs"] = d["excluded_pairs"].copy()
    d["source_url"] = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + d["project"]
    d["panel_size"] = int(index().studies[i].coverage.sum())
    return d


def catalog():
    d = index()
    return dict(
        release="S388",
        lineages={"all": "All named cells", **{k: d.labels[k] for k in d.order}},
        studies=[study_info(i) for i in CONTRASTS],
        method=METHODS.copy(),
        indexed=len(d.genes),
        common_panel=int((d.studies[44].coverage & d.studies[51].coverage).sum()),
    )


def family(x, y):
    genes = symbol(x), symbol(y)
    if genes[0] == genes[1]:
        raise ValueError
    d = index()
    sx, sy = (d.genes[k] for k in genes)
    labels = catalog()["lineages"]
    rows = []
    for i, study in d.studies.items():
        details = study_info(i)
        cov = tuple(bool(study.coverage[g]) for g in genes)
        missing = [key for key, b in zip((sx, sy), cov) if not b]
        h = histogram(study, genes)
        for j, key in enumerate(labels):
            counts = h.sum(axis=2) if j == 0 else h[:, :, j - 1]
            depth = study.depth.sum(axis=2) if j == 0 else study.depth[:, :, j - 1]
            block = analyze(study.pairs, counts, cov, depth)
            rows.append(
                dict(
                    details,
                    excluded_pairs=details["excluded_pairs"].copy(),
                    lineage=key,
                    label=labels[key],
                    unmeasured=missing.copy(),
                    **block,
                )
            )
    tested = sorted(
        (r["summary"] for r in rows if r["summary"]["p"] is not None), key=lambda s: s["p"]
    )
    prev = 0.0
    for j, summary in enumerate(tested):
        prev = max(prev, min(1.0, summary["p"] * (len(tested) - j)))
        summary["holm"] = prev
    return dict(
        release="S388", x=sx, y=sy, holm_tests=len(tested), method=METHODS.copy(), studies=rows
    )


def query(x, y, lineage="all"):
    key = population(lineage)
    d = family(x, y)
    d["lineage"] = key
    d["studies"] = [r for r in d["studies"] if r["lineage"] == key]
    return d
