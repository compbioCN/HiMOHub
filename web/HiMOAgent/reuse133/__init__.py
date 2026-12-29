"""One project's reference atlas measured-profile detection in exact published groups.

These percentages describe pooled measured profiles. They do not estimate
independent donor effects, diagnosis, unrecorded sampling sites or paired changes.
"""

from copy import deepcopy
from fractions import Fraction
from collections import OrderedDict, namedtuple
from weakref import ref
from threading import Lock
from urllib.parse import parse_qs

import numpy as np
import service42

_LOCKS = tuple(Lock() for _ in range(8))
_EXTENT = ("disease_extension", "disease_location_or_extension")


def _project(engine, i):
    if type(i) is not int or not 0 <= i < len(engine._studies):
        raise ValueError("Select a valid atlas project.")
    study = engine._studies[i]
    if study["id"] != i or service42.registry[i]["fields"]["all"]["totals"] != [study["n"]]:
        raise ValueError("Study and group index do not match.")
    return study


def _allowed(m):
    # Do not confuse disease location/extent with a sampled compartment.
    return m["role"] in ("clinical", "site") and not m["source"].endswith(_EXTENT)


def fields(engine, i):
    """Published clinical or sampling fields only, with original labels and sources."""
    _project(engine, i)
    return {k: deepcopy(m) for k, m in service42.registry[i]["fields"].items() if _allowed(m)}


def _validate(engine, i, gene, filters, site):
    study = _project(engine, i)
    if (
        type(gene) is not str
        or not gene.isascii()
        or len(gene) > 64
        or gene.upper() not in engine.b.sc._GENEMAP
    ):
        raise ValueError("Select one atlas gene.")
    if type(site) is not str or site and site not in engine._index:
        raise ValueError("Select a recognized tissue or leave site empty.")
    if filters is None:
        filters = {}
    if not isinstance(filters, dict):
        raise ValueError("Provide a field-to-label mapping.")
    registry = service42.registry[i]["fields"]
    for k, v in filters.items():
        if type(k) is not str or k not in registry or not _allowed(registry[k]):
            raise ValueError("Unknown or unsupported group field in this study.")
        if type(v) is not str or v not in registry[k]["labels"]:
            raise ValueError("Use the exact published group label for this field.")
    return study, engine.b.sc._GENEMAP[gene.upper()], tuple(sorted(filters.items()))


def _codes(vector, n, totals):
    if (
        vector.shape != (n,)
        or vector.dtype.kind not in "iu"
        or int(vector.min()) < 0
        or int(vector.max()) >= len(totals)
        or not np.array_equal(np.bincount(vector, minlength=len(totals)), totals)
    ):
        raise ValueError("Recorded labels and reference atlas rows do not agree.")
    return vector


def _reference(engine, study, g):
    ref = engine._reference(study, g)
    return tuple((label, *map(int, ref[ix].sum(axis=0))) for label, ix in study["parent"].items())


_MAX_BINS = 4096

_Stats = namedtuple("CountCache", "hits misses maxsize currsize projections nbytes")


class _CountCache:
    """Share precisely measured group counts, never individual expression arrays."""

    def __init__(self, load):
        self.load = load
        self.lock = Lock()
        self.epoch = 0
        self.cache_clear()

    def cache_clear(self):
        with self.lock:
            self.epoch += 1
            self.tables = OrderedDict()
            self.hits = self.misses = self.projections = self.nbytes = 0

    def cache_info(self):
        with self.lock:
            return _Stats(
                self.hits, self.misses, 64, len(self.tables), self.projections, self.nbytes
            )

    def __call__(self, engine, i, g, keys, compact):
        token = (ref(engine), i, g)
        key = (token, keys, compact)
        axes = ()
        with self.lock:
            epoch = self.epoch
            if key in self.tables:
                self.hits += 1
                self.tables.move_to_end(key)
                return self.tables[key]
            parent = None
            if not compact:
                # Only a dense cube preserves every category, including missing
                # code zero. Never undo a filter using a collapsed partition.
                parent = min(
                    (
                        k
                        for k in self.tables
                        if k[0] == token
                        and not k[2]
                        and len(k[1]) > len(keys)
                        and all(x in k[1] for x in keys)
                    ),
                    key=lambda k: self.tables[k].size,
                    default=None,
                )
            if parent is None:
                self.misses += 1
            else:
                self.hits += 1
                self.projections += 1
                self.tables.move_to_end(parent)
                source = self.tables[parent]
                # Axis zero is the physical tissue. Last two axes are lineage and counts.
                axes = tuple(j for j, k in enumerate(parent[1], 1) if k not in keys)
        if axes:
            table = source.sum(axis=axes, dtype=np.int64)
            table.setflags(write=False)
        else:
            table = self.load(engine, i, g, keys, compact)
        if table.flags.writeable or table.dtype.kind not in "iu" or table.nbytes > 4096 * 3 * 8:
            raise ValueError("Invalid aggregate cache entry.")
        with self.lock:
            if self.epoch == epoch and key not in self.tables:
                self.tables[key] = table
                self.nbytes += table.nbytes
                while len(self.tables) > 64 or self.nbytes > 6 * 1024**2:
                    self.nbytes -= self.tables.popitem(last=False)[1].nbytes
        return table


@_CountCache
def _cube(engine, i, g, keys, compact):
    """At most 6 MiB of integer counts. Keep neither profile vectors nor user text."""
    study = _project(engine, i)
    sc = engine.b.sc
    n = study["n"]
    labels = study["fields"]["lineage"]
    registry = service42.registry[i]["fields"]
    with (
        np.load(sc.path(i) / "layout.npz", allow_pickle=False) as layout,
        np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as groups,
    ):

        def column(k):
            m = registry[k]
            return _codes(groups[k], n, [m["omitted"]] + m["totals"])

        if study["basis"] == "SingleCell.tissue":
            tissue = layout["tissue"]
        elif study["basis"] == "ClinicalGroups.r_site":
            tissue = study["remap"][column("r_site")]
        else:
            raise ValueError("Unrecognized tissue source.")
        tissue = _codes(tissue, n, study["counts"])
        expected = study["counts"]
        if compact:
            # Four disjoint states preserve every group label without a large
            # Cartesian product. No extra gene read is needed for a new label.
            indexes, split, picks = compact
            include = np.zeros(len(expected), bool)
            include[list(indexes)] = True
            within = include[tissue]
            known = within.copy()
            selected = within.copy()
            for k, v in zip(keys, picks, strict=True):
                field = column(k)
                known &= field != 0
                selected &= field == v
            # 0 outside, 1 missing filter, 2 known nonmatch, 3 selected.
            code = within.astype(np.int32)
            code += known
            code += selected
            inside = sum(expected[j] for j in indexes)
            expected = [
                n - inside,
                inside - int(known.sum()),
                int(known.sum()) - int(selected.sum()),
                int(selected.sum()),
            ]
            del within, known, selected
            width = len(registry[split]["labels"]) + 1 if split else 1
            shape = [4, width]
            if split:
                code *= width
                code += column(split)
        else:
            code = tissue.astype(np.int32)
            shape = [len(study["labels"])]
            for k in keys:
                size = len(registry[k]["labels"]) + 1
                code *= size
                code += column(k)
                shape.append(size)
        code *= len(labels)
        code += _codes(layout["lineage"], n, [r["n"] for r in labels])
        shape.append(len(labels))
    size = int(np.prod(shape))
    if size > _MAX_BINS:
        raise ValueError("Group index exceeds memory limit.")
    values = sc.values(i, [g])[:, 0]
    if values.shape != (n,) or np.isinf(values).any() or (values < 0).any():
        raise ValueError("Invalid expression column.")
    profiles = np.bincount(code, minlength=size)
    valid = np.isfinite(values)
    measured = profiles if valid.all() else np.bincount(code[valid], minlength=size)
    positive = np.bincount(code[values > 0], minlength=size)
    cube = np.stack((profiles, measured, positive), axis=1).reshape((*shape, 3))
    whole = {k: (t, a, h) for k, t, a, h in _reference(engine, study, g)}
    if not np.array_equal(
        cube.reshape(-1, len(labels), 3).sum(axis=0), [whole[r["label"]] for r in labels]
    ) or not np.array_equal(cube[..., 0].reshape(shape[0], -1).sum(axis=1), expected):
        raise ValueError("Measured profiles differ from the published atlas index.")
    cube.setflags(write=False)
    return cube


def _partition(engine, i, g, pairs, site, split):
    """Compute total and all split groups together. Missing labels use original code zero."""
    study = engine._studies[i]
    n = study["n"]
    indexes = (
        tuple(dict(engine._index[site]).get(i, ())) if site else tuple(range(len(study["labels"])))
    )
    labels = study["fields"]["lineage"]
    registry = service42.registry[i]["fields"]
    tag_count = len(registry[split]["labels"]) if split else 0
    if not indexes:
        empty = ((), n, 0, 0)
        return empty, [empty] * tag_count
    if not pairs and not split and len(indexes) == len(study["labels"]):
        return (_reference(engine, study, g), 0, 0, 0), []
    keys = tuple(k for k, _ in pairs)
    picks = tuple(registry[k]["labels"].index(v) + 1 for k, v in pairs)
    allkeys = tuple(sorted(keys + (split,))) if split else keys
    width = len(study["labels"]) * len(labels)
    for k in allkeys:
        width *= len(registry[k]["labels"]) + 1
    compact = (indexes, split, picks) if width > _MAX_BINS else ()
    dimensions = keys if compact else allkeys
    with _LOCKS[hash((i, g)) % len(_LOCKS)]:
        cube = _cube(engine, i, g, dimensions, compact)
    within = sum(study["counts"][j] for j in indexes)
    if compact:
        # For a label-specific row, missing split labels must be excluded
        # even among rows that miss an additional filter by a known value.
        known = int(cube[2:, ..., 0].sum())
        labeled = int(cube[2:, 1:, ..., 0].sum())
        strata = cube[3]
    else:
        region = cube[list(indexes)].sum(axis=0)
        if split:
            region = np.moveaxis(region, allkeys.index(split), 0)
        else:
            region = region[None, ...]
        known_rows = region[(slice(None),) + (slice(1, None),) * len(keys)]
        known = int(known_rows[..., 0].sum())
        labeled = int(known_rows[1:, ..., 0].sum())
        strata = region[(slice(None),) + picks]

    def pack(table, available):
        rows = tuple(
            (r["label"], int(t), int(a), int(h))
            for r, (t, a, h) in zip(labels, table, strict=True)
            if t
        )
        mismatch = available - int(table[:, 0].sum())
        if (
            mismatch < 0
            or not 0 <= available <= within <= n
            or any(not 0 <= h <= a <= t for _, t, a, h in rows)
        ):
            raise ValueError("Invalid profile counts after grouping.")
        return rows, n - within, within - available, mismatch

    # The unfiltered project total follows the reference index's subtype-parent
    # order. Every within-group breakdown follows the project's lineage order.
    total = (
        (_reference(engine, study, g), 0, 0, 0)
        if not pairs and within == n
        else pack(strata.sum(axis=0), known)
    )
    return total, [pack(table, labeled) for table in strata[1:]]


def _summarize(engine, i, g, population, pairs, site, minimum, counts):
    study = engine._studies[i]
    rows, outside, missing, mismatch = counts
    classes = []
    rates = {}
    target = (0, 0, 0, None)
    for label, t, a, h in rows:
        pct = float(Fraction(100 * h, a)) if a else None
        classes.append(
            dict(
                population=label, profiles=t, measured=a, detected=h, pct=pct, eligible=a >= minimum
            )
        )
        if label == population:
            target = t, a, h, pct
        elif a >= minimum:
            rates[label] = Fraction(h, a)
    t, a, h, pct = target
    status = (
        "empty"
        if not rows
        else "absent"
        if not t
        else "unmeasured"
        if not a
        else "few_target"
        if a < minimum
        else "no_comparator"
        if not rates
        else "ok"
    )
    result = dict(
        id=i,
        project=study["project"],
        source=study["source"],
        site=site,
        site_source=study["basis"] if site else "",
        filters=dict(pairs),
        gene=engine.b.sc._GENES[g],
        population=population,
        minimum=minimum,
        project_profiles=study["n"],
        selected_profiles=study["n"] - outside - missing - mismatch,
        excluded=dict(outside_site=outside, missing=missing, other=mismatch),
        profiles=t,
        measured=a,
        detected=h,
        pct=pct,
        classes=classes,
        status=status,
        others=len(rates),
        other_positive=sum(r > 0 for r in rates.values()),
        comparator=None,
        comparator_ties=0,
        comparator_labels=[],
        other_measured=None,
        other_detected=None,
        other_pct=None,
        gap_pp=None,
        highest=None,
        tied=None,
        only=None,
        shared=None,
        both_zero=None,
    )
    if status != "ok":
        return result
    own = Fraction(h, a)
    top = max(rates.values())
    ties = sorted(k for k, v in rates.items() if v == top)
    counts = {key: (n, hits) for key, _, n, hits in rows}
    comp = min(ties, key=lambda k: (-counts[k][0], k))
    result.update(
        comparator=comp,
        comparator_ties=len(ties),
        comparator_labels=ties,
        other_measured=counts[comp][0],
        other_detected=counts[comp][1],
        other_pct=float(100 * top),
        gap_pp=float(100 * (own - top)),
        highest=own > top,
        tied=own == top,
        only=own > 0 and not top,
        shared=own > 0 and top > 0,
        both_zero=own == top == 0,
    )
    return result


def _batch(engine, i, gene, population, filters, site, minimum, split):
    _, g, pairs = _validate(engine, i, gene, filters, site)
    if type(population) is not str or population not in engine._lineages:
        raise ValueError("Use one named atlas cell class.")
    if type(minimum) is not int or minimum < 1:
        raise ValueError("Choose a positive minimum measured profile count.")
    total, parts = _partition(engine, i, g, pairs, site, split)
    summary = _summarize(engine, i, g, population, pairs, site, minimum, total)
    rows = []
    if split:
        for name, counts in zip(
            service42.registry[i]["fields"][split]["labels"], parts, strict=True
        ):
            criteria = tuple(sorted(pairs + ((split, name),)))
            row = _summarize(engine, i, g, population, criteria, site, minimum, counts)
            row["label"] = name
            rows.append(row)
    return summary, rows


def compare(engine, i, gene, population, filters=None, site="", minimum=20):
    return _batch(engine, i, gene, population, filters, site, minimum, "")[0]


def value(text):
    if not text.isascii() or not text.isdigit() or len(text) > 4:
        raise ValueError("Invalid numeric parameter")
    return int(text)


def grouping(e, query):
    q = parse_qs(query, max_num_fields=14, strict_parsing=True, keep_blank_values=True)
    if any(len(v) != 1 for v in q.values()):
        raise ValueError("Use one value per filter.")
    raw = {k: v[0] for k, v in q.items()}
    required = {"id", "population", "gene", "minimum"}
    if not required.issubset(raw):
        raise ValueError("A project, cell class, gene and minimum are required.")
    idx = value(raw.pop("id"))
    if idx >= len(e._studies):
        raise ValueError("Invalid project.")
    pop = raw.pop("population")
    gene = raw.pop("gene")
    site = raw.pop("site", "")
    minimum = value(raw.pop("minimum"))
    if minimum not in (1, 20, 50):
        raise ValueError("Use minimum 1, 20 or 50.")
    offered = fields(e, idx)
    split = raw.pop("by", next(iter(offered), ""))
    if (offered or split) and split not in offered:
        raise ValueError("Unknown category.")
    if any(not k.startswith("f.") or k[2:] == split or k[2:] not in offered for k in raw):
        raise ValueError("Use a different field for grouping and filtering.")
    filters = {k[2:]: v for k, v in raw.items()}
    overall, groups = _batch(e, idx, gene, pop, filters, site, minimum, split)
    missing = (
        overall["selected_profiles"] - sum(r["selected_profiles"] for r in groups) if split else 0
    )
    if missing < 0:
        raise ValueError("Subgroups are not disjoint.")
    return dict(
        study=idx,
        gene=gene,
        population=pop,
        site=site,
        minimum=minimum,
        fields=offered,
        by=split,
        filters=filters,
        total=overall,
        groups=groups,
        unlabeled=missing,
    )
