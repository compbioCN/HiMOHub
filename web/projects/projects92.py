"""Join donor evidence to its original repository via project AND local study ID."""

from urllib.parse import urlsplit, parse_qs
from collections import Counter

HOSTS = {
    "www.ncbi.nlm.nih.gov",
    "cellxgene.cziscience.com",
    "explore.data.humancellatlas.org",
    "www.ebi.ac.uk",
    "ddbj.nig.ac.jp",
    "ngdc.cncb.ac.cn",
}


def index(rows):
    pairs = [(str(t["sc"]), t["project"]) for t in rows if t.get("sc") is not None]
    count = Counter(pairs)
    data = {}
    for t in rows:
        if t.get("sc") is None:
            continue
        sc, key = str(t["sc"]), t["project"]
        dest = urlsplit(t.get("url") or "")
        if count[sc, key] != 1 or dest.scheme != "https" or dest.netloc not in HOSTS:
            continue
        title = " ".join((t.get("title") or "").split())
        scope = (
            "collection"
            if dest.netloc == "cellxgene.cziscience.com" and dest.path.startswith("/collections/")
            else "record"
        )
        data[sc, key] = dict(
            scope=scope, study_id=sc, title=title, url=t["url"], repository=key.partition("/")[0]
        )
    return data


def join(rows, known):
    result = {}
    for card in rows:
        m = card.get("model") or card.get("stats")
        if not isinstance(m, dict) or not m.get("key") or not m.get("project"):
            continue
        url = card.get("url", "")
        if not isinstance(url, str) or not url.startswith("/study?"):
            continue
        v = parse_qs(urlsplit(url).query, keep_blank_values=True)
        if len(v.get("id", [])) != 1 or v.get("model") != [m["key"]]:
            continue
        key = m["project"]
        if not isinstance(key, str):
            continue
        item = known.get((v["id"][0], key))
        if item:
            result[key] = item
    return result


def install(agent):
    if getattr(agent, "_projects92", False):
        return
    known = index(list(agent.byid.values()))
    old = agent.run

    def run(*args, **kw):
        d = old(*args, **kw)
        projects = join(d.get("records") or [], known)
        return dict(d, projects92=projects) if projects else d

    agent.run = run
    agent._projects92 = True
