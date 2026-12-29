"""Public regional expression summaries for the verified cell atlas."""

from urllib.parse import parse_qs, urlencode

FIELDS = {"gene", "population", "level", "sites", "filter"}
FILTERS = {
    "all": {},
    "lesional": {"lesional": True},
    "inflamed": {"inflamed": True},
    "mucosa": {"mucosa": True},
    "inflamed_mucosa": {"inflamed": True, "mucosa": True},
}


def frame(body):
    return body.replace(
        b"</head>",
        b'<link rel="stylesheet" href="/v30/view71.css"><script src="/v30/view71.js"></script><link rel="stylesheet" href="/v30/tissue81.css"><script src="/v30/tissue81.js"></script></head>',
        1,
    )


def selection(gene, population, sites, level="lineage", filt="all"):
    return dict(gene=gene, population=population, sites=",".join(sites), level=level, filter=filt)


def link(query):
    return "/analysis?" + urlencode(dict(tool="tissue", **query))


def parse(query):
    if (
        set(query) != FIELDS
        or any(type(x) is not str or not 0 < len(x) <= 180 for x in query.values())
        or query["filter"] not in FILTERS
    ):
        raise ValueError("Choose the gene, population and tissue labels.")
    return (
        query["gene"],
        query["sites"].split(","),
        query["population"],
        query["level"],
        FILTERS[query["filter"]],
    )


def get(engine, query):
    gene, sites, pop, level, flags = parse(query)
    return engine.resolve(gene, sites, pop, level, **flags)


def endpoint(h, u, engine):
    parts = parse_qs(u.query, max_num_fields=5, keep_blank_values=True)
    if any(len(v) != 1 for v in parts.values()):
        raise ValueError("Choose a single value for each field.")
    with h.server.throttle:
        result = get(engine, {k: t[0] for k, t in parts.items()})
    return h.js(result)
