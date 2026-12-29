"""Bounded, read-only retrieval for HiMOAgent.

The caller constructs a keyword string from public atlas entities, never raw
questions or uploads. Retrieved text is untrusted citation data, not instructions.
No keys or queries are written to disk. Queries never supply hosts or API syntax.
"""

from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from datetime import datetime, timezone
from html import unescape
import json
import re
import threading
import time
import unicodedata
from urllib.parse import urlencode, quote
from urllib.request import Request, build_opener, HTTPRedirectHandler
import xml.etree.ElementTree as ET


PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
CROSSREF = "https://api.crossref.org/works"
POOL = ThreadPoolExecutor(max_workers=4, thread_name_prefix="literature")
LOCK = threading.Lock()
PENDING, CACHE = {}, OrderedDict()
RATE_LOCK = threading.Lock()
NEXT = {"pubmed": 0.0, "crossref": 0.0}
TIME_LIMIT = 7.5
MAX_BYTES = 1_500_000


class _NoRedirects(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def _read(url, params, deadline):
    provider = "pubmed" if url.startswith(PUBMED) else "crossref"
    with RATE_LOCK:
        now = time.monotonic()
        delay = max(0.0, NEXT[provider] - now)
        if now + delay + 0.25 >= deadline:
            raise TimeoutError()
        NEXT[provider] = now + delay + (0.40 if provider == "pubmed" else 1.1)
    if delay:
        time.sleep(delay)
    req = Request(
        url + "?" + urlencode(params),
        headers={"User-Agent": "HiMOHub/1.0 (literature search)", "Accept-Encoding": "identity"},
    )
    remaining = deadline - time.monotonic()
    timeout = min(3.0, remaining) if provider == "pubmed" else remaining
    with build_opener(_NoRedirects).open(req, timeout=max(0.1, timeout)) as r:
        body = r.read(MAX_BYTES + 1)
    if len(body) > MAX_BYTES or time.monotonic() > deadline:
        raise ValueError("Exceeded retrieval budget")
    return body


def _text(value):
    if not isinstance(value, str):
        return ""
    # Preserve scientific comparisons such as "p < 0.05 and OR > 2".
    return " ".join(
        re.sub(r"</?[A-Za-z][\w:.-]*(?:\s[^>]{0,250})?/?>", "", unescape(value)).split()
    )


def _node(node):
    return _text("".join(node.itertext())) if node is not None else ""


def _doi(value):
    return value if re.fullmatch(r"10\.[0-9]{4,9}/[A-Za-z0-9._;/():+-]{1,180}", value) else ""


def _words(s):
    return set(re.findall("[a-z0-9]+", s.lower()))


def _snippet(article, terms, focal):
    # A single short, complete sentence in context, not a generated conclusion.
    candidates = []
    for node in article.findall("Abstract/AbstractText"):
        for s in re.split(r"(?<=[?!.])\s+(?=[A-Z])", _node(node)):
            hits = terms & _words(s)
            if (
                not hits
                or (focal and not focal & hits)
                or len(s) > 180
                or not 6 <= len(s.split()) <= 21
                or s[-1:] not in (".", "!", "?")
                or "://" in s
                or "@" in s
            ):
                continue
            candidates.append(
                ((len(hits), node.get("NlmCategory") in ("RESULTS", "CONCLUSIONS")), s)
            )
    return max(candidates, key=lambda x: x[0])[1] if candidates else ""


def _pubmed(query, limit, deadline):
    params = dict(db="pubmed", tool="HiMOHub")
    doc = json.loads(
        _read(
            PUBMED + "esearch.fcgi",
            dict(params, term=query, retmode="json", sort="relevance", retmax=limit + 4),
            deadline,
        )
    )["esearchresult"]
    if not int(doc["count"]):
        return []
    ids = [i for i in doc["idlist"] if re.fullmatch(r"[1-9][0-9]{0,9}", i)][: limit + 4]
    if not ids:
        raise ValueError("Missing PubMed IDs")
    raw = _read(PUBMED + "efetch.fcgi", dict(params, id=",".join(ids), retmode="xml"), deadline)
    if b"<!ENTITY" in raw.upper() or b"\x00" in raw:
        raise ValueError("Unexpected XML content")
    root = ET.fromstring(raw)
    if root.tag != "PubmedArticleSet" or not root.findall("PubmedArticle"):
        raise ValueError("Missing PubMed records")
    terms = _words(query)
    focal = {
        w.lower()
        for w in re.findall(r"[a-zA-Z0-9]+", query)
        if len(w) > 2 and (w.isupper() or (not w.isnumeric() and any(c.isdigit() for c in w)))
    }
    hits, rank = {}, {}
    for record in root.findall("PubmedArticle"):
        cite = record.find("MedlineCitation")
        if cite is None:
            continue
        pmid = _node(cite.find("PMID"))
        article = cite.find("Article")
        if pmid not in ids or article is None:
            continue
        kinds = {_node(t) for t in article.findall("PublicationTypeList/PublicationType")}
        refs = {
            n.get("RefType") for n in cite.findall("CommentsCorrectionsList/CommentsCorrections")
        }
        if kinds & {
            "Retracted Publication",
            "Retraction of Publication",
            "Expression of Concern",
            "Published Erratum",
        } or refs & {"RetractionIn", "ExpressionOfConcernIn", "RetractionOf"}:
            continue
        title = _node(article.find("ArticleTitle"))
        if not title or re.match(r"(?i)^(retracted|retraction|correction|erratum)\b", title):
            continue
        date = _node(article.find("Journal/JournalIssue/PubDate"))
        date = (
            _node(article.find("Journal/JournalIssue/PubDate/Year"))
            or _node(article.find("ArticleDate/Year"))
            or date
        )
        year = re.search(r"(?:19|20)\d{2}", date)
        doi = _doi(_node(record.find("PubmedData/ArticleIdList/ArticleId[@IdType='doi']")))
        title_terms = terms & _words(title)
        abstract = " ".join(_node(n) for n in article.findall("Abstract/AbstractText"))
        all_terms = title_terms | (terms & _words(abstract))
        # Retain PubMed's order within tiers. MeSH-only matches rank after papers
        # that mention the actual gene and condition in the title or abstract.
        rank[pmid] = (
            terms <= all_terms,
            len(focal & all_terms),
            len(all_terms),
            len(focal & title_terms),
            len(title_terms),
        )
        hits[pmid] = dict(
            title=title[:650],
            url="https://pubmed.ncbi.nlm.nih.gov/" + pmid + "/",
            source="PubMed",
            year=year.group() if year else "",
            journal=_node(article.find("Journal/Title"))[:200],
            pmid=pmid,
            doi=doi,
            snippet=_snippet(article, terms, focal),
        )
    ordered = sorted((i for i in ids if i in hits), key=rank.get, reverse=True)
    return [hits[i] for i in ordered][:limit]


def _crossref(query, limit, deadline):
    # Crossref title search has fuzzy semantics. Require ALL words in the title.
    data = json.loads(
        _read(
            CROSSREF,
            {
                "query.title": query,
                "rows": 10,
                "filter": "type:journal-article",
                "select": "title,DOI,published,container-title",
            },
            deadline,
        )
    )
    words = _words(query)
    items = []
    for row in data["message"]["items"]:
        title = _text((row.get("title") or [""])[0])
        doi = _doi(_text(row.get("DOI")))
        if not doi or not words <= _words(title) or any(x["doi"] == doi for x in items):
            continue
        if re.search(
            r"(?i)\b(retracted|retraction|correction|erratum|expression of concern)\b", title
        ):
            continue
        date = row.get("published", {}).get("date-parts") or [[]]
        year = str(date[0][0]) if date[0] else ""
        items.append(
            dict(
                source="Crossref",
                url="https://doi.org/" + quote(doi, safe="/"),
                title=title[:650],
                journal=_text((row.get("container-title") or [""])[0])[:200],
                doi=doi,
                year=year if re.fullmatch(r"\d{4}", year) else "",
                pmid="",
                snippet="",
            )
        )
    return items[:limit]


def _result(status, query="", source="", items=None):
    return dict(
        status=status,
        query=query,
        source=source,
        items=items or [],
        cached=False,
        retrieved_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        url="https://pubmed.ncbi.nlm.nih.gov/?" + urlencode({"term": query}) if query else "",
    )


def _retrieve(query, limit, deadline):
    for provider, method in [("PubMed", _pubmed), ("Crossref", _crossref)]:
        if time.monotonic() >= deadline:
            break
        try:
            hits = method(query, limit, deadline)
            return _result("ok" if hits else "empty", query, provider, hits)
        except Exception:
            # Never expose backend URLs, proxy details or untrusted error bodies.
            continue
    return _result("unavailable", query)


def _complete(key, future):
    try:
        response = future.result()
    except Exception:
        response = _result("unavailable", key[0])
    with LOCK:
        PENDING.pop(key, None)
        ttl = {"ok": 1800, "empty": 300}.get(response["status"], 15)
        CACHE[key] = time.monotonic() + ttl, response
        if len(CACHE) > 256:
            CACHE.popitem(last=False)


def search(query, limit=5):
    """Return up to eight citations for public keywords, JSON serializable."""
    if not isinstance(query, str) or len(query) > 180:
        return _result("invalid")
    query = "".join(c for c in unicodedata.normalize("NFKD", query) if not unicodedata.combining(c))
    query = (
        query.replace("–", "-")
        .replace("‑", "-")
        .replace("‐", "-")
        .replace("’s", "")
        .replace("'s", "")
    )
    if not re.fullmatch(r"[A-Za-z0-9. -]+", query):
        return _result("invalid")
    query = " ".join(query.split())
    if (
        not re.search("[A-Za-z]", query)
        or len(query.split()) > 18
        or re.search(
            r"(?i)\b(and|not|or|https?|www|ftp|localhost)\b|\.[A-Za-z]|\d{11,}|\.\.", query
        )
    ):
        return _result("invalid")
    try:
        limit = min(8, max(1, int(limit)))
    except (TypeError, ValueError, OverflowError):
        return _result("invalid")
    key = query, limit
    deadline = time.monotonic() + TIME_LIMIT
    submitted = False
    with LOCK:
        if key in CACHE:
            until, item = CACHE[key]
            if until > time.monotonic():
                CACHE.move_to_end(key)
                return dict(deepcopy(item), cached=True)
            CACHE.pop(key)
        future = PENDING.get(key)
        if future is None:
            if len(PENDING) >= 4:
                return _result("unavailable", query)
            future = POOL.submit(_retrieve, query, limit, deadline)
            PENDING[key] = future
            submitted = True
    # Keep slow socket/DNS requests counted against the pool limit even when
    # the web request has already timed out.
    if submitted:
        future.add_done_callback(lambda f: _complete(key, f))
    try:
        response = future.result(timeout=max(0.0, deadline - time.monotonic()))
    except Exception:
        response = _result("unavailable", query)
    return deepcopy(response)
