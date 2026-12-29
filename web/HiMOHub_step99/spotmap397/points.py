"""Read two source columns and the retained spatial lattice for one S394 record."""

import csv, gzip, io, json
from urllib.parse import parse_qsl
import numpy as np
import multi325
import spacepair394 as base
from spacepair394.engine import clean, observe
from spacepair394.schema import registry, validate, public, require, SourceError

PREFIX = "/api/spotmap397/"
STATES = ("neither", "x_only", "y_only", "both")


def record(sp, id, x, y):
    keys = clean(x), clean(y)
    if keys[0] == keys[1] or not isinstance(id, str):
        raise ValueError
    project = registry()[1].get(id)
    if not project:
        raise ValueError
    with multi325.gate:
        study = validate(sp, project)
        meta = sp.META[id]
        unit = study["records"][id]
        n = unit["n"]
        size = public(study)["panel_size"]
        labels, index = sp.features(min(study["records"]))
        require(len(labels) == len(index) == size)
        cols = [index.get(g) for g in keys]
        names = [str(labels[j]) if j is not None else g for j, g in zip(cols, keys)]
        require([s.upper() for s in names] == list(keys))
        absent = [g for j, g in zip(cols, keys) if j is None]
        counts = observe(sp, id, n, cols, size)
        path = sp.DATA / id
        # S30 and S31 retained rows have exactly one lattice location each.
        # Use the actual stored values, not the three-decimal preview coordinates.
        with np.load(path / "map.npz", allow_pickle=False) as table:
            xy = table["display"]
            require(
                xy.shape == (n, 2) and np.isfinite(xy).all() and np.array_equal(xy, table["xy"])
            )
        require(meta["grid"] in ("hex", "square") and not meta["image"])
        values = []
        if any(c is not None for c in cols):
            data, ind, ptr = sp.sparse(path)
            require(data.dtype.kind in "iu" and data.dtype.itemsize <= 4)
        for j in cols:
            if j is None:
                values.append([None] * n)
                continue
            a, b = map(int, ptr[j : j + 2])
            vec = np.zeros(n, dtype=data.dtype)
            vec[ind[a:b]] = data[a:b]
            values.append(vec.tolist())
        xs, ys = values
        bins = {k: counts[k] for k in STATES}
        if not absent:
            observed = [0] * 4
            for a, b in zip(xs, ys):
                observed[(a > 0) + 2 * (b > 0)] += 1
            require(observed == list(bins.values()))
        return dict(
            id=id,
            project=project,
            record_type=study["record_type"],
            donor=unit["donor"],
            condition=unit["condition"],
            source=unit["source"],
            sample=unit.get("sample"),
            grid=meta["grid"],
            coordinate_system=meta["source"],
            x=names[0],
            y=names[1],
            unmeasured=absent,
            n_spots=n,
            jointly_measured=counts["jointly_measured"],
            bins=bins,
            fields=["x_coord", "y_coord", "x_count", "y_count"],
            positions=[[u, v, a, b] for (u, v), a, b in zip(xy.tolist(), xs, ys)],
        )


def export(r):
    out = io.StringIO()
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    header = (
        "project",
        "id",
        "source",
        "donor",
        "sample",
        "condition",
        "coordinate_system",
        "grid",
        "x",
        "y",
    )
    w.writerow([*header, "spot_row", *r["fields"], "detection", "unmeasured"])
    prefix = [r[k] for k in header]
    absent = ",".join(r["unmeasured"])
    for i, (u, v, a, b) in enumerate(r["positions"], 1):
        flag = "not_measured" if absent else STATES[(a > 0) + 2 * (b > 0)]
        w.writerow([*prefix, i, u, v, a, b, flag, absent])
    return out.getvalue().encode("utf-8")


def response(sp, u):
    if not u.path.startswith(PREFIX) or u.fragment or len(u.query) > 520:
        raise ValueError
    mode = u.path[len(PREFIX) :]
    if mode not in ("pairs.json", "record.json", "spots.tsv"):
        raise ValueError
    args = dict(
        parse_qsl(
            u.query, max_num_fields=3, strict_parsing=True, keep_blank_values=True, errors="strict"
        )
    )
    if args.keys() != {"id", "x", "y"}:
        raise ValueError
    item = record(sp, **args)
    if mode == "spots.tsv":
        return export(item), "spatial_" + item["id"] + "_spots.tsv"
    if mode == "pairs.json":
        combined = base.query(sp, **args)
        match = next(s for s in combined["sections"] if s["id"] == item["id"])
        require(
            all(combined[k] == item[k] for k in ("project", "x", "y", "id", "unmeasured"))
            and all(
                match[k] == item[k] for k in ("n_spots", "jointly_measured", "condition", "donor")
            )
            and all(match[k] == item["bins"][k] for k in STATES)
        )
        combined["record397"] = item
        item = combined
    return json.dumps(item, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode(
        "utf-8"
    ), None


def endpoint(h, sp, u, quality):
    if h.command != "GET":
        return h.send(405, "Use GET.")
    zipped, plain = quality(h.headers)
    if not (zipped or plain):
        return h.send(406, "No accepted encoding.")
    try:
        with h.server.throttle:
            raw, filename = response(sp, u)
    except (SourceError, KeyError, IndexError, OSError, EOFError):
        return h.send(503, "Check spatial coordinates and counts.")
    except ValueError:
        return h.send(400, "Select a covered study record and two different symbols.")
    body = gzip.compress(raw, compresslevel=2, mtime=0) if zipped else raw
    h.send_response(200)
    if filename:
        h.attach(filename, "text/tab-separated-values; charset=utf-8")
    else:
        h.send_header("Content-Type", "application/json; charset=utf-8")
        h.send_header("Cache-Control", "no-store")
        h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Vary", "Accept-Encoding")
    h.send_header("Content-Length", str(len(body)))
    if zipped:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True
