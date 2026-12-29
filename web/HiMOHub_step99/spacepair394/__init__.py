"""Read-only within-panel detection on spatial spots. No new persistent query data."""

import csv, gzip, io, json
from urllib.parse import parse_qsl
from .engine import query, ARMS, FIELDS
from .schema import catalog, SourceError

PREFIX = "/api/spacepair394/"
TABLES = ("sections", "summary", "donors", "blocks")
UNITS = (
    "ids",
    "n_records",
    "n_units",
    "n_measured",
    "n_spots",
    "jointly_measured",
    "both",
) + FIELDS


def units(prefix, d):
    return {prefix + k: ",".join(d[k]) if d and k == "ids" else d[k] if d else None for k in UNITS}


def records(data, table):
    base = {
        key: data[key]
        for key in (
            "release",
            "project",
            "site",
            "platform",
            "record_type",
            "x",
            "y",
            "panel_size",
            "donor_field",
            "source_url",
        )
    }
    base["unmeasured"] = ",".join(data["unmeasured"])
    if table == "sections":
        for s in data["sections"]:
            yield {**base, **s}
    elif table == "blocks":
        if not data["has_blocks"]:
            raise ValueError("No verified block key in this study.")
        for b in data["blocks"]:
            yield dict(**base, block=b["block"], donor=b["donor"], arm=b["arm"], **units("", b))
    elif table in ("summary", "donors"):
        for g in data["groups"]:
            header = {
                **base,
                **{
                    key: g[key]
                    for key in (
                        "name",
                        "design",
                        "weighting",
                        "case",
                        "ref",
                        "n_donors",
                        "eligible_pairs",
                    )
                },
            }
            if table == "summary":
                for side in ARMS:
                    for key, n in g["counts"][side].items():
                        header[side + "_" + key] = n
                for k, metric in g["metrics"].items():
                    yield dict(**header, metric=k, **metric)
            else:
                for p in g["donors"]:
                    deltas = p.get("deltas_pp", {})
                    yield dict(
                        **header,
                        donor=p["donor"],
                        status=p["status"],
                        **units("case_", p["case"]),
                        **units("ref_", p["ref"]),
                        **{
                            "delta_"
                            + k.removesuffix("_pct").removesuffix("_pp")
                            + "_pp": deltas.get(k)
                            for k in FIELDS
                        },
                        omit_joint_delta_pp=p["omit_delta_pp"],
                    )
    else:
        raise ValueError("Choose a supported export.")


def export(data, table):
    rows = records(data, table)
    first = next(rows)
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=tuple(first), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(rows)
    return output.getvalue().encode("utf-8")


def response(sp, u):
    if not u.path.startswith(PREFIX) or u.fragment or len(u.query) > 520:
        raise ValueError
    suffix = u.path[len(PREFIX) :]
    values = parse_qsl(
        u.query, max_num_fields=3, strict_parsing=True, keep_blank_values=True, errors="strict"
    )
    if suffix == "catalog.json" and not values:
        payload = catalog(sp)
    else:
        args = dict(values)
        if len(values) != 3 or args.keys() != {"id", "x", "y"}:
            raise ValueError
        if suffix != "pairs.json" and suffix not in {key + ".tsv" for key in TABLES}:
            raise ValueError
        payload = query(sp, **args)
        if suffix.endswith(".tsv"):
            return export(payload, suffix[:-4]), "spatial_" + payload["id"] + "_" + suffix
    return json.dumps(payload, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode(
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
        return h.send(503, "Check spatial measurements and study links.")
    except ValueError:
        return h.send(
            400, "Select a covered study record, two distinct symbols and an available output."
        )
    body = gzip.compress(raw, compresslevel=2, mtime=0) if zipped else raw
    h.send_response(200)
    if filename:
        h.attach(filename, "text/tab-separated-values; charset=utf-8")
    else:
        h.send_header("Content-Type", "application/json; charset=utf-8")
        h.send_header("X-Content-Type-Options", "nosniff")
        h.send_header("Cache-Control", "no-store")
    h.send_header("Vary", "Accept-Encoding")
    h.send_header("Content-Length", str(len(body)))
    if zipped:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True


def server_patch(src, once):
    marker = "   if p.startswith('/api/codetect388/'):"
    return once(
        src,
        marker,
        "   if p.startswith('/api/spacepair394/'):\n    import spacepair394, spatial_service30 as sp394\n    return spacepair394.endpoint(self,sp394,u,quality252)\n"
        + marker,
    )
