"""Keep the exact registered donor tables; a screen on opposite signs is not a heterogeneity test."""

from pathlib import Path
from hashlib import sha256
from functools import lru_cache
from urllib.parse import parse_qsl
import csv, gzip, json
import agreement348 as api
from serve347 import stamp

D = Path(__file__).resolve().parent
PATH = "/api/opposing356.json"


def pack(dx, cell):
    raw = api.download(dx, cell)
    with raw.open() as f:
        rd = csv.DictReader(f, delimiter="\t")
        keys = rd.fieldnames
        rows = []
        common = 0
        for r in rd:
            if r["common"] != "1":
                continue
            common += 1
            a, b = map(float, (r["effect_1"], r["effect_2"]))
            if a * b >= 0:
                continue
            assert r["direction"] == "opposite" and r["concordant"] == "0"
            p = max(float(r["p_1"]), float(r["p_2"])) < 0.05
            q = max(float(r["q_1"]), float(r["q_2"])) < 0.05
            assert not q or p
            r.update(
                opposite_q=str(int(q)),
                opposite_p=str(int(p)),
                opposite_p_only=str(int(p and not q)),
                opposite="1",
                first_direction="up" if a > 0 else "down",
            )
            rows.append(r)
    keys = keys + ["opposite_q", "opposite_p", "opposite_p_only", "opposite", "first_direction"]
    fixed = {k: rows[0][k] for k in keys if len({r[k] for r in rows}) == 1}
    fields = [k for k in keys if k not in fixed]
    meta = api.query(dx, cell, limit=1)
    assert len(rows) + meta["concordant"] == common == meta["common"]
    sub = {}
    for crit, k in [
        ("same", "opposite"),
        ("q", "opposite_q"),
        ("p", "opposite_p"),
        ("p_only", "opposite_p_only"),
    ]:
        picked = [r for r in rows if r[k] == "1"]
        use = "q" if crit == "q" else "p"
        if crit != "same":
            picked.sort(key=lambda r: max(float(r[use + "_1"]), float(r[use + "_2"])))
        sub[crit] = dict(
            matches=len(picked),
            up=sum(r["first_direction"] == "up" for r in picked),
            examples=[r["gene"] for r in picked[:5]],
        )
    packet = gzip.compress(
        json.dumps(
            dict(
                format=1,
                disease=dx,
                cell=cell,
                keys=keys,
                fields=fields,
                fixed=fixed,
                rows=[[r[k] for k in fields] for r in rows],
                common=common,
            ),
            separators=(",", ":"),
            allow_nan=False,
        ).encode(),
        mtime=0,
    )
    (D / (raw.name + ".gz")).write_bytes(packet)
    return dict(
        source=sha256(raw.read_bytes()).hexdigest(),
        sha=sha256(packet).hexdigest(),
        total=common,
        criteria=sub,
    )


def compile_tables():
    info = {api.download(*x).name: pack(*x) for x in sorted(api.PAIRS)}
    (D / "meta.json").write_text(json.dumps(info, indent=2))


@lru_cache(maxsize=4)
def _static(src, ss, path, ps):
    item = json.loads((D / "meta.json").read_text())[src.name]
    body = path.read_bytes()
    if (
        sha256(src.read_bytes()).hexdigest() != item["source"]
        or sha256(body).hexdigest() != item["sha"]
    ):
        raise ValueError("Comparison changed.")
    return item, body


def available(disease, cell):
    src = api.download(disease, cell)
    p = D / (src.name + ".gz")
    if p.is_symlink():
        raise ValueError
    return _static(src, stamp(src), p, stamp(p))


def endpoint(h, u, quality):
    if h.command != "GET":
        return h.send(405, "GET required.")
    try:
        args = parse_qsl(u.query, keep_blank_values=True, strict_parsing=True, max_num_fields=2)
        if (
            u.path != PATH
            or u.fragment
            or len(args) != 2
            or set(dict(args)) != {"disease", "cell"}
            or (dict(args)["disease"], dict(args)["cell"]) not in api.PAIRS
        ):
            raise ValueError
    except ValueError:
        return h.send(400, "Select an available population.")
    compressed, plain = quality(h.headers)
    if not compressed and not plain:
        return h.send(406, "No accepted encoding.")
    try:
        meta, body = available(**dict(args))
        if not compressed:
            body = gzip.decompress(body)
    except (OSError, ValueError, KeyError):
        return h.send(503, "Comparison temporarily unavailable.")
    h.send_response(200)
    h.send_header("Content-Type", "application/json;charset=utf-8")
    h.send_header("Cache-Control", "no-store")
    h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Content-Length", str(len(body)))
    h.send_header("Vary", "Accept-Encoding")
    if compressed:
        h.send_header("Content-Encoding", "gzip")
    h.end_headers()
    try:
        h.wfile.write(body)
    except (BrokenPipeError, ConnectionResetError, TimeoutError):
        h.close_connection = True
