"""Clinical views read only public donor contrasts. No submitted matrices or chat logs."""

from urllib.parse import parse_qs
import gzip, json, re


def install(agent, release):
    import agent70, perf70

    agent70.install(agent)
    perf70.install(release)


def frame(path, body):
    if path not in ("/study", "/gene", "/program-compare"):
        return body
    return body.replace(
        b"</head>",
        b'<link rel="stylesheet" href="/v30/donor70.css"><script src="/v30/donor70.js"></script></head>',
        1,
    )


def donors(h, u):
    import clinical70

    args = parse_qs(u.query, max_num_fields=3, keep_blank_values=True)
    if not args.keys() <= set(("dx", "site", "gene")) or any(len(a) != 1 for a in args.values()):
        raise ValueError("Choose one disease, tissue and gene.")
    dx, site, gene = [args.get(key, [""])[0].strip() for key in ("dx", "site", "gene")]
    if dx and not re.fullmatch(r"[0-9]{2}\.[0-9]{2}", dx):
        raise ValueError("Check the disease code.")
    if len(site) > 80 or len(gene) > 64:
        raise ValueError("Check the tissue and gene.")
    with h.server.throttle:
        data = clinical70.query(dx, site, gene.upper())
        body = json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False).encode()
        gz = len(body) > 900 and "gzip" in [
            s.strip().lower() for s in h.headers.get("Accept-Encoding", "").split(",")
        ]
        if gz:
            body = gzip.compress(body, compresslevel=3)
    h.send_response(200)
    h.send_header("Content-Type", "application/json; charset=utf-8")
    h.send_header("Cache-Control", "private, no-store")
    h.send_header("Content-Security-Policy", "default-src 'none'; frame-ancestors 'none'")
    h.send_header("X-Content-Type-Options", "nosniff")
    h.send_header("Vary", "Accept-Encoding")
    if gz:
        h.send_header("Content-Encoding", "gzip")
    h.send_header("Content-Length", str(len(body)))
    h.end_headers()
    h.wfile.write(body)
