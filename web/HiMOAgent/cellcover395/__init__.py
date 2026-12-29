"""Resolve only S390's shared terms, within the requested atlas lineage.

No candidate is selected automatically. Statistics on the same measured
profiles are marginal detections, never simultaneous positivity.
"""

from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from urllib.parse import parse_qsl
import json, re
import numpy as np
import unialias390 as registry
from ._digest import SHA256

D = Path(__file__).resolve().parent
ROUTE = "/api/browse30/cellcover395"


class InvalidSource(RuntimeError):
    pass


def require(condition):
    if not condition:
        raise InvalidSource("Atlas or alias registry changed.")


def term390(word):
    if (
        not isinstance(word, str)
        or not 1 <= len(word) <= 55
        or any(ord(ch) < 32 or ord(ch) == 127 for ch in word)
    ):
        raise ValueError("Choose a shared alias.")
    value = " ".join(word.translate(registry.DASH).upper().split())
    if len(registry.CHOICES.get(value, ())) < 2:
        raise ValueError("Choose a shared alias.")
    return value


@lru_cache(maxsize=1)
def _frozen(b):
    blob = (D / "shared395.json").read_bytes()
    require(sha256(blob).hexdigest() == SHA256)
    meta = json.loads(blob)
    require(meta["release"] == "S395" and meta["terms"] == registry.CHOICES)
    require(
        len(b.S) == 260
        and len(b.C["lineages"]) == 33
        and set(meta["codes"].values()) == set(b.C["lineages"])
    )
    packed = []
    counts = np.zeros(260, "i8")
    positions = {k: [] for k in b.C["lineages"]}
    for j, (i, level, label, n) in enumerate(b.labels):
        if level != "lineage":
            continue
        packed.append([j, i, label, n])
        counts[i] += n
        positions[label].append((j, i, n))
    encoded = (json.dumps(packed, ensure_ascii=False, separators=(",", ":")) + "\n").encode()
    require(len(packed) == 3429 and sha256(encoded).hexdigest() == meta["labels_hash"])
    require(counts.sum() == 23031807 and counts.tolist() == [v["n"] for v in b.S])
    require(all(i == s["id"] for i, s in enumerate(b.S)))
    return meta, positions


@lru_cache(maxsize=297)
def _matrix(b, term, lineage):
    # At most 9 terms x 33 lineages. The cache contains no user filters.
    table, positions = _frozen(b)
    genes = registry.CHOICES[term]
    ix = b.parse({"gene": ",".join(genes)})
    require([b.sym[k] for k in ix] == genes)
    rows, study_ids, profiles = map(np.asarray, zip(*positions[lineage]))
    a = b.data[np.ix_(ix, rows)][:, :, 1:]
    raw = a.astype("<i8")
    require(
        np.array_equal(a, raw)
        and sha256(raw.tobytes()).hexdigest() == table["hashes"][lineage][term]
    )
    measured = raw[:, :, 0]
    detected = raw[:, :, 1]
    require((detected >= 0).all() and (detected <= measured).all() and (measured <= profiles).all())
    # A fully measured lineage shares all named cells. If any gene is absent,
    # no cells qualify. Intermediate cases need the verified unit-level counts.
    complete = (measured == profiles).all(axis=0)
    common = np.where(complete, profiles, 0)
    shared = np.where(complete, detected, 0)
    for j in np.flatnonzero(~complete & (measured > 0).all(axis=0)):
        v = table["exceptions"][term].get(str(rows[j]))
        require(v is not None and len(v) == len(genes) + 1)
        common[j] = v[0]
        shared[:, j] = v[1:]
    require(
        (
            (common >= 0)
            & (common <= measured)
            & (shared >= 0)
            & (shared <= common)
            & (shared <= detected)
        ).all()
    )
    require(((detected - shared) <= (measured - common)).all())
    values = study_ids, profiles, measured, detected, common, shared
    for a in values:
        a.flags.writeable = False
    return values


def _ids(b, ids, dx, tech, has):
    if dx and dx not in {item["disease_id"] for item in b.C["diseases"]}:
        raise ValueError("Unknown disease.")
    if tech not in ("", "cell", "nucleus"):
        raise ValueError("Unknown study technology.")
    if has and has not in b.C["lineages"]:
        raise ValueError("Unknown study cell type.")
    if ids == "":
        return []  # An explicitly empty picker selection must never widen to all projects.
    if ids is not None:
        if not isinstance(ids, str):
            raise ValueError
        fields = ids.split(",")
        if (
            len(fields) > 260
            or len(set(fields)) != len(fields)
            or any(not re.fullmatch("0|[1-9][0-9]{0,2}", v) or int(v) >= 260 for v in fields)
        ):
            raise ValueError("Invalid study list.")
    return sorted(b.ids(dict(ids=ids or "", dx=dx, tech=tech, has=has)))


def _rate(detected, measured):
    return round(100 * detected / measured, 6) if measured else None


def query(b, term, lineage, *, ids=None, dx="", tech="", has=""):
    key = term390(term)
    if not lineage or not isinstance(lineage, str):
        raise ValueError("Select one cell type.")
    data, _ = _frozen(b)
    label = data["codes"].get(lineage, lineage)
    if label not in b.C["lineages"]:
        raise ValueError("Select one cell type.")
    projects = _ids(b, ids, dx, tech, has)
    index = tuple(b.S[i]["id"] for i in projects if label in b.S[i]["lineage"])
    profiles = joint = common_projects = 0
    genes = registry.CHOICES[key]
    info = [(0, 0, 0, 0, 0) for _ in genes]
    if index:
        study_ids, size, m, d, c, s = _matrix(b, key, label)
        take = np.isin(study_ids, projects)
        require(tuple(study_ids[take]) == index)
        profiles = int(size[take].sum())
        joint = int(c[take].sum())
        common_projects = int(np.count_nonzero(c[take]))
        info = zip(
            m[:, take].sum(1),
            d[:, take].sum(1),
            s[:, take].sum(1),
            np.count_nonzero(m[:, take], axis=1),
            np.count_nonzero(d[:, take], axis=1),
        )
    result = dict(
        term=key,
        lineage=label,
        ids=projects,
        projects=len(projects),
        annotated_projects=len(index),
        profiles=profiles,
        shared_measured=joint,
        shared_projects=common_projects,
        rows=[],
    )
    for gene, values in zip(genes, info, strict=True):
        measured, detected, common_d, nm, nd = map(int, values)
        status = (
            "no_matching_projects"
            if not projects
            else "no_matching_annotation"
            if not profiles
            else "gene_unmeasured"
            if not measured
            else "measured_zero_detected"
            if not detected
            else "detected"
        )
        result["rows"].append(
            dict(
                gene=gene,
                status=status,
                measured=measured,
                detected=detected if measured else None,
                pct=_rate(detected, measured),
                measured_projects=nm,
                detected_projects=nd if measured else None,
                shared_detected=common_d if joint else None,
                shared_pct=_rate(common_d, joint),
            )
        )
    return result


def resolve(b, raw):
    if len(raw) > 2300:
        raise ValueError("Long candidate request.")
    pairs = parse_qsl(
        raw, strict_parsing=True, keep_blank_values=True, max_num_fields=6, errors="strict"
    )
    d = dict(pairs)
    if len(d) != len(pairs) or not {"term", "lineage"} <= d.keys() <= {
        "term",
        "lineage",
        "ids",
        "dx",
        "tech",
        "has",
    }:
        raise ValueError("Choose one shared alias and one cell type.")
    return query(b, **d)


def reply(h, b, u, web):
    if h.command != "GET":
        return h.send(405, "Use GET.")
    if u.fragment:
        return h.send(400, "Invalid candidate request.")
    try:
        result = resolve(b, u.query)
    except ValueError:
        return h.send(400, "Choose one shared alias, a cell type and valid studies.")
    except (InvalidSource, OSError):
        return h.send(503, "Candidate measurements unavailable.")
    return web.deliver(h, web.object_data(web.encode(result)), "application/json")


def server_patch(src, once):
    tag = "    if p=='/api/browse30/dual385':"
    return once(
        src,
        tag,
        "    if p=='/api/browse30/cellcover395':\n     import cellcover395\n     return cellcover395.reply(self,b,u,web69)\n"
        + tag,
    )
