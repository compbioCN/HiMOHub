"""One project read per donor request. Only anonymous aggregate results enter the short cache."""

from collections import OrderedDict
from copy import deepcopy
from functools import wraps
from hashlib import blake2b
import secrets
import threading
import time
import numpy as np
import donor188
import within172

LEVELS = ("1", "10", "20", "50", "100")
ARMS = ("case", "healthy")


def _thresholds(mask, values, d, s, meta, stats):
    """Reduce the jointly measured profiles once, then work on per-code counts in memory."""
    _, n, nx, ny, both, _ = stats
    measured = mask & np.isfinite(values[:, 0]) & np.isfinite(values[:, 1])
    x = values[measured, 0] > 0
    y = values[measured, 1] > 0
    donor = d[measured]
    sample = s[measured]
    sample_only = (donor == 0) & (sample > 0)
    verified = meta["status"] == "verified"
    known = donor > 0
    linked = known & verified
    sizes = np.bincount(donor, minlength=1)[1:]
    counts = {
        key: np.bincount(donor[flag], minlength=len(sizes) + 1)[1:]
        for key, flag in (("x", x), ("y", y), ("both", x & y))
    }
    result = dict(
        profiles=int(mask.sum()),
        measured=n,
        positive_x=nx,
        positive_y=ny,
        both=both,
        status=meta["status"],
        source=meta["source"],
        donors=int(np.count_nonzero(sizes)) if verified else 0,
        linked_profiles=int(linked.sum()),
        linked_with_sample=int(np.count_nonzero(linked & (sample > 0))),
        samples=int(np.count_nonzero(np.bincount(sample)[1:])),
        sample_only_profiles=int(sample_only.sum()),
        sample_only_count=int(np.count_nonzero(np.bincount(sample[sample_only])[1:])),
        unverified_profiles=0 if verified else int(known.sum()),
        missing_profiles=int(np.count_nonzero((donor == 0) & (sample == 0))),
    )
    partition = sum(
        result[k]
        for k in (
            "linked_profiles",
            "sample_only_profiles",
            "unverified_profiles",
            "missing_profiles",
        )
    )
    if (partition, nx, ny, both) != (n, int(x.sum()), int(y.sum()), int((x & y).sum())):
        raise ValueError("Group counts changed. Recheck annotation version.")
    reason = (
        "empty_selection"
        if not result["profiles"]
        else "not_jointly_measured"
        if not n
        else "donor_source_not_verified"
        if result["unverified_profiles"]
        else "no_linked_donors"
        if not result["linked_profiles"]
        else ""
    )
    options = {}
    rates = {}
    for level in LEVELS:
        minimum = int(level)
        keep = (sizes >= minimum) & verified
        k = int(keep.sum())
        # Eligible codes are nested. Equal cardinality means identical profile sets.
        if k >= 3 and k not in rates:
            rates[k] = {key: donor188._rates(a[keep], sizes[keep]) for key, a in counts.items()}
        options[level] = dict(
            result,
            minimum=minimum,
            qualified_donors=k,
            qualified_profiles=int(sizes[keep].sum()),
            distribution=rates.get(k),
            reason=reason or ("below_minimum" if not k else "fewer_than_three" if k < 3 else ""),
        )
    return options


def _scope(b, i, study, site, ix, lin):
    from engine81 import service42, _codes

    n = study["n"]
    if site and not ix:
        return np.zeros(n, bool)
    if not (site or lin):
        return None
    with np.load(b.sc.path(i) / "layout.npz", allow_pickle=False) as f:
        mask = None
        if site:
            if study["basis"] == "SingleCell.tissue":
                tissue = _codes(f["tissue"], study["counts"], n)
            elif study["basis"] == "ClinicalGroups.r_site":
                with np.load(service42.OUT / f"{i}.npz", allow_pickle=False) as g:
                    code = _codes(
                        g["r_site"], [0] + service42.registry[i]["fields"]["r_site"]["totals"], n
                    )
                    tissue = _codes(study["remap"][code], study["counts"], n)
            else:
                raise ValueError("Study annotation changed")
            mask = np.isin(tissue, ix)
        if lin:
            field = study["fields"]["lineage"]
            j = b.S[i]["lineage"].index(lin)
            if field[j]["label"] != lin:
                raise ValueError("Study population order changed")
            choose = _codes(f["lineage"], [r["n"] for r in field], n) == j
            if mask is None:
                mask = choose
            else:
                mask &= choose
    return mask


def _compute(b, i, study, site, ix, lin, dx, arms, pair):
    meta = donor188._study(i)
    n = meta["profiles"]
    if n != study["n"]:
        raise ValueError("Profile order changed")
    scope = _scope(b, i, study, site, ix, lin)
    masks = {}
    for arm in arms:
        mask = b._strata181[arm].mask(i, dx)
        if mask.shape != (n,) or mask.dtype != np.bool_:
            raise ValueError("Study group changed")
        if scope is not None:
            mask &= scope
        masks[arm] = mask
    if len(arms) == 2 and np.any(masks["case"] & masks["healthy"]):
        raise ValueError("Study groups overlap")
    values = (
        b.sc.values(i, list(pair))
        if any(a.any() for a in masks.values())
        else np.broadcast_to(np.nan, (n, 2))
    )
    if values.shape != (n, 2) or values.dtype.kind not in "fiu":
        raise ValueError("Invalid study matrix")
    donor, sample = donor188._links(i)
    out = {}
    for arm, mask in masks.items():
        stats = (
            within172._statistics(values, b.sc._UNITS[i], mask)
            if mask.any()
            else (0, 0, 0, 0, 0, None)
        )
        out[arm] = (stats, _thresholds(mask, values, donor, sample, meta, stats))
    return out


def install(b, engine):
    """Replace coverage188.install after strata181 and paired184. Old calls stay on their original route."""
    if getattr(b, "_batch192", None):
        return
    import cells177

    if not all(key in b._strata181 for key in ARMS):
        raise ValueError("Install both study group providers first")
    donor188.validate(b, deep=True)
    labels = cells177.sites(engine)
    old = b.partners
    cache = OrderedDict()
    lock = threading.Lock()
    salt = secrets.token_bytes(32)
    gates = [threading.Lock() for _ in range(64)]

    def clear():
        with lock:
            cache.clear()

    def fetch(i, study, site, ix, lin, dx, arms, pair):
        # A random process-specific digest keeps raw request fields out of the cache.
        # Entries are anonymous counts and rates only. Expire by insertion time.
        key = blake2b(
            repr((i, site, lin, dx, arms, pair)).encode(), key=salt, digest_size=32
        ).digest()
        # Coalesce simultaneous requests without retaining a query or per-user lock.
        with gates[key[0] % len(gates)]:
            with lock:
                now = time.monotonic()
                while cache and next(iter(cache.values()))[0] <= now:
                    cache.popitem(last=False)
                if key in cache:
                    return cache[key][1]
            with b._partner_lock:
                result = _compute(b, i, study, site, ix, lin, dx, arms, pair)
            with lock:
                if key not in cache:
                    cache[key] = (time.monotonic() + 30.0, result)
                    if len(cache) > 128:
                        cache.popitem(last=False)
            return result

    @wraps(old)
    def partners(d):
        minimum = d.get("donor188", "")
        batch = str(d.get("batch192", ""))
        if batch not in ("", "1"):
            raise ValueError("Use batch192=1 for all five donor thresholds.")
        if not minimum and not batch:
            return old(d)
        group = d.get("group181", "")
        if group not in (*ARMS, "matched"):
            raise ValueError("Choose an explicit study group for donor coverage.")
        level = str(minimum)
        if level not in LEVELS:
            raise ValueError("Choose a minimum of 1, 10, 20, 50 or 100 profiles per donor.")
        arms = ARMS if group == "matched" else (group,)
        i = int(d["id"])
        dx = d.get("dx", "")
        info = {arm: b._strata181[arm].coverage(i, dx) for arm in arms}
        if not all(m["registered"] for m in info.values()):
            raise ValueError("Project outside disease selection")
        site = d.get("tissue177", "")
        lin = d.get("lineage", "")
        if lin and lin not in b.S[i]["lineage"]:
            raise ValueError("Unknown cell class")
        if site and site not in labels:
            raise ValueError("Unknown tissue")
        pair = tuple(b.parse(d))
        if len(pair) != 2 or len(set(pair)) != 2 or str(d.get("pair172", "")) != "1":
            raise ValueError("Specify two different genes for grouped analysis")
        x, y = pair
        study = engine._studies[i]
        ix = labels[site].get(i, ()) if site else ()
        basis = study["basis"] if site else ""
        results = fetch(i, study, site, ix, lin, dx, arms, pair)
        groups = {}
        for arm in arms:
            meta = info[arm]
            (m, n, nx, ny, both, r), options = results[arm]
            total = options[level]["profiles"]
            reason = (
                within172._explain(b.sym[x], b.sym[y], n, nx, ny, r)
                if total
                else (
                    "No verified profiles in this study group"
                    if not meta["matched"]
                    else "No profiles matching all filters"
                )
            )
            row = dict(
                id=i,
                eligible=None,
                measured=m,
                paired172=dict(measured=n, positive_x=nx, positive_y=ny, both=both, reason=reason),
                rows=[] if r is None else [dict(gene=b.sym[y], r=r, measured=n, both=both)],
                scope177=dict(
                    tissue=site,
                    labels=[study["labels"][j] for j in ix],
                    annotation=basis,
                    profiles=total,
                ),
                group181=dict(
                    group=arm,
                    dx=dx,
                    project_profiles=meta["matched"],
                    basis=meta["basis"],
                    status=meta["status"],
                ),
                donor188=deepcopy(options[level]),
            )
            if batch:
                row["thresholds192"] = {k: deepcopy(v) for k, v in options.items()}
            groups[arm] = row
        if group != "matched":
            return groups[group]
        return dict(
            id=i,
            groups184=groups,
            eligible=all(v["paired172"]["measured"] > 0 for v in groups.values()),
        )

    def get(i, dx, arm, site, lin, gene, minimum):
        return partners(
            dict(
                id=i,
                dx=dx,
                group181=arm,
                tissue177=site,
                lineage=lin,
                gene=gene,
                pair172="1",
                donor188=minimum,
            )
        )["donor188"]

    get.cache_clear = clear
    b._coverage188 = get
    b._batch192 = clear
    b.partners = partners
