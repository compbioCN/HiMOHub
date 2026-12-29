"""Build study cards from a fixed registry, public study records and named-profile releases only."""

from pathlib import Path
import csv, json, html, re, collections, xml.etree.ElementTree as ET
from urllib.parse import quote

base = Path(__file__).resolve().parent
home = base.parents[1]
cache = base / "cache"
release = home / "HiMOHub_step30"
catalog = json.loads((release / "index/catalog.json").read_text())
visible = json.loads((base.parent / "counts/visible_idx.json").read_text())
labels = {d["disease_id"]: d["label"] for d in catalog["diseases"]}


def tab(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def read(name, default=None):
    path = cache / name
    return json.loads(path.read_text()) if path.is_file() else default or {}


def plain(s):
    s = html.unescape(str(s or "")).replace("\ufeff", "")
    s = re.sub(
        r"<sub>(\d+)</sub>",
        lambda m: m[1].translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")),
        s,
        flags=re.I,
    )
    s = re.sub(r"</?[a-zA-Z]+\b[^>]*>", " ", s)
    s = re.sub(r"\b[\w.+-]+@[\w.-]+\.[a-zA-Z]{2,}\b", "", s)
    s = re.sub(r"\s+", " ", s).replace(" .", ".").replace(" ,", ",").strip(" *")
    return s


def brief(s, n=300):
    s = plain(s)
    if len(s) <= n:
        return s
    chunks = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9])", s)
    out = ""
    for chunk in chunks:
        if len(out) + len(chunk) > n:
            break
        out = (out + " " + chunk).strip()
    if len(out) > 50:
        return out
    return s[: n - 1].rsplit(" ", 1)[0].rstrip(",;:.") + "…"


def dx(s):
    s = re.sub("^https?://(dx[.])?doi.org/", "", str(s or "").strip(), flags=re.I)
    return s if re.fullmatch('10[.]\\d{4,9}/[^ <>"]+', s) else ""


def pm(s):
    s = str(s or "")
    return s if re.fullmatch(r"\d{6,9}", s) else ""


geo = json.loads((base / "geo_series.json").read_text())
ev = collections.defaultdict(list)
for e in tab(home / "HiMOHub_phase1/tables/study_evidence.tsv"):
    ev[e["project"]].append(e)
atlas = {a["project"]: a for a in tab(release / "release/HiMOHub30_projects.tsv")}
assert sum(int(a["profiles"]) for a in atlas.values()) == 23031807 and len(atlas) == 260
spatial = {
    a["project"]: a
    for a in tab(release / "spatial30/spatial_registry.tsv")
    if a["status"] == "Mapped"
}
mat = collections.defaultdict(list)
for a in tab(release / "release31/matrices.tsv"):
    mat[int(a["idx"])].append([a["title"], int(a["n"]), a["unit"]])
for t in json.loads((release / "release31/inventory.json").read_text()):
    if t["api"] == "bk31":
        mat[int(t["idx"])].append([t["title"].strip(), int(t["n"]), "expression columns"])
by_pmid, by_doi = {}, {}
for p in sorted(cache.glob("pub*")):
    for t in read(p.name)["resultList"]["result"]:
        if pm(t.get("pmid")):
            by_pmid[t["pmid"]] = t
        if dx(t.get("doi")):
            by_doi[dx(t["doi"]).lower()] = t
exact = collections.defaultdict(set)


def normalize_title(s):
    return re.sub(r"\W", "", plain(s).lower())


for p in sorted(cache.glob("title*")):
    for t in read(p.name)["resultList"]["result"]:
        if pm(t.get("pmid")):
            exact[normalize_title(t["title"])].add(t["pmid"])
            by_pmid[t["pmid"]] = t
read_gw = json.loads((base / "gw_urls.json").read_text())
manual = json.loads((base / "curated.json").read_text())


def records(row):
    idx = row["idx"]
    name = row["project"]
    source, acc = name.split("/", 1)
    title = row["title"]
    disease = " / ".join(labels[k] for k in row["codes"])
    platform = ", ".join(row["platform"])
    tissue = summary = design = note = ""
    counts = []
    sources = []
    papers = []
    data_url = row["url"].replace("http://", "https://")
    report = ev[name]
    evidence = report[0]

    def count(label, n):
        if str(n).isdigit() and int(n) > 0 and [label, int(n)] not in counts:
            counts.append([label, int(n)])

    def paper(p="", d="", title=""):
        p, d = pm(p), dx(d)
        if not p and not d:
            return
        if d.lower().startswith(("10.6019/", "10.5281/", "10.15154/")):
            return
        a = by_pmid.get(p, {}) if p else by_doi.get(d.lower(), {})
        p = p or pm(a.get("pmid"))
        d = dx(a.get("doi")) or d
        if any((p and x["pmid"] == p) or (d and x["doi"].lower() == d.lower()) for x in papers):
            return
        papers.append(
            dict(
                pmid=p,
                doi=d,
                title=plain(a.get("title") or title),
                journal=a.get("journalTitle", ""),
                year=a.get("pubYear", ""),
                pmcid=a.get("pmcid", ""),
            )
        )

    for p in row["pmid"]:
        paper(p)
    if not row["pmid"]:
        for d in row["doi"].split("|"):
            paper(d=d)
    if source == "GEO":
        h = geo[name]
        summary = brief(" ".join(h["summary"]), 350)
        design = brief(" ".join(h.get("overall_design", [])), 340)
        if "For data usage terms and conditions" in summary:
            summary = summary.split("For data usage terms and conditions")[0].strip()
        if re.fullmatch(r"https?://www[.]encodeproject[.]org/ENCSR[A-Z0-9]+/?", design):
            key = design.strip("/").rsplit("/", 1)[-1]
            sources.append(["ENCODE " + key, "https://www.encodeproject.org/" + key + "/"])
            design = "Chromatin immunoprecipitation sequencing · " + key
            if not summary:
                summary = (
                    "This ENCODE experiment profiles chromatin in "
                    + title.split(" from ")[-1].split(" (ENCSR")[0]
                    + "."
                )
        for p in h.get("pubmed_id", []):
            paper(p=p)
        count("GEO samples (GSM)", row["gsm"])
        platform = " · ".join(h["type"]) + (" · " + platform if platform else "")
    elif source == "GWAS Catalog":
        m = re.search("发现样本原文 (.*?)；复现样本原文 (.*)", evidence["review_note"])
        discovery, replication = m.groups() if m else ("", "")
        title = "Genome-wide association study of " + title
        a = read(acc)
        if a.get("publicationInfo"):
            paper(a["publicationInfo"].get("pubmedId"))
        if discovery in ("not yet curated", "", "NR"):
            discovery = a.get("initial_sample_size") or ""
            if a.get("pubmed_id"):
                paper(a["pubmed_id"])
            meta = (cache / (acc + ".yaml")).read_text()
            sizes = re.findall(r"sample_size: (\d+)", meta)
            if len(sizes) == 1 and not discovery:
                discovery = f"{int(sizes[0]):,} in the deposited sample description."
            sources.append(["Sample metadata", read_gw[acc + ".yaml"]])
        summary = (
            "Discovery sample · " + discovery
            if discovery and discovery != "not yet curated"
            else "Genetic association summary statistics for " + disease + "."
        )
        if replication and replication not in ("not yet curated", "NR", "NA", "N/A", "-"):
            design = "Replication sample · " + replication
        if summary.endswith(disease + "."):
            note = "The GWAS Catalog does not report a discovery sample size in this record."
    elif source in ("ArrayExpress", "BioImage Archive"):
        a = read(acc)["section"]
        attrs = {x["name"]: x.get("value") for x in a["attributes"]}
        title = attrs["Title"]
        summary = brief(attrs.get("Description"))
        platform = attrs.get("Study type", "")
        for group in a.get("subsections", []):
            for item in group if isinstance(group, list) else [group]:
                attrs = {x["name"]: x.get("value") for x in item.get("attributes", [])}
                if item["type"] == "Publication":
                    paper(item.get("accno"), attrs.get("DOI"), attrs.get("Title"))
                if item["type"] == "Samples":
                    count("Repository samples", attrs.get("Sample count"))
                    design = " · ".join(
                        dict.fromkeys(
                            x["value"]
                            for x in item["attributes"]
                            if x["name"] in ("Experimental Designs", "Experimental Factors")
                        )
                    )
    elif source == "CELLxGENE":
        a = read(data_url.rsplit("/", 1)[-1])
        paper(d=a.get("doi"), title=a.get("name"))
        summary = brief(a.get("description"))
        for x in a.get("datasets", []):
            if x.get("dataset_id") != acc:
                continue
            platform = ", ".join(m["label"] for m in x.get("assay", []) if m.get("label"))
            tissue = ", ".join(m["label"] for m in x.get("tissue", []) if m.get("label"))
        if a.get("name") and a["name"] != title:
            design = "Collection · " + a["name"]
    elif source == "HCA":
        a = read(acc)["projects"][0]
        summary = brief(a["projectDescription"])
        for p in a["publications"]:
            paper(d=p.get("doi") or p.get("publicationUrl"), title=p.get("publicationTitle"))
    elif source == "DDBJ GEA":
        a = read(acc)
        summary = brief(a.get("description"))
        for p in a.get("publication", []):
            paper(p["id"], p["id"])
    elif source == "ENA":
        a = ET.parse(cache / acc).find("PROJECT")
        title = a.findtext("TITLE") or title
        summary, _, design = (a.findtext("DESCRIPTION") or "").partition("Overall design:")
        summary = brief(summary)
        design = brief(design)
        for x in a.findall(".//XREF_LINK"):
            if x.findtext("DB") == "PUBMED":
                paper(x.findtext("ID"))
    elif source in ("PRIDE", "MassIVE", "iProX", "jPOST"):
        a = read(acc)
        if a:
            title = a["title"]
            summary = brief(a["projectDescription"])
            for p in a.get("references", []):
                paper(p.get("pubmedID"), p.get("doi"))
            platform = ", ".join(x.get("name", "") for x in a.get("instruments", []))
        else:
            xml = (cache / (acc + ".xml")).read_text()
            for x in re.findall('name="PubMed identifier" value="(.*?)"', xml):
                paper(x)
            summary = brief(re.search("<Description>(.*?)</Description>", xml, re.S)[1])
        if source == "PRIDE":
            data_url = "https://www.ebi.ac.uk/pride/archive/projects/" + acc
        if source == "MassIVE":
            sources.append(["PRIDE " + acc, "https://www.ebi.ac.uk/pride/archive/projects/" + acc])
    elif source == "MetaboLights":
        a = read(acc)["isaInvestigation"]["studies"][0]
        title = a["title"]
        summary = brief(a["description"])
        for p in a["publications"]:
            paper(p.get("pubMedID"), p.get("doi"))
        data_url = "https://www.ebi.ac.uk/metabolights/" + acc
        count("Study sample IDs", evidence["n_reported"])
    elif source == "Workbench":
        a = read(acc)
        b = read(acc + "ext")
        d = b[0] if isinstance(b, list) else b
        summary = brief(d.get("STUDY", {}).get("STUDY_SUMMARY"))
        count("Workbench samples", a["number_of_samples"])
        platform = a.get("analysis_type")
        tissue = d.get("COLLECTION", {}).get("SAMPLE_TYPE", "")
    elif source == "OMIX":
        text = (cache / (acc + ".html")).read_text(errors="replace")
        m = re.search(r">Description</th>\s*<td[^>]*>(.*?)</td>", text, re.S)
        if m:
            summary = brief(m[1])
        for doi in re.findall(r'href="https://doi.org/([^"]+)"', text):
            paper(d=doi)
    if source in ("HCA", "CELLxGENE", "DDBJ GEA", "ENA") or source == "ArrayExpress" and not counts:
        for e in report:
            if e["disease_id"] not in row["codes"]:
                continue
            label = {
                "specimen": "specimens",
                "biosample": "BioSamples",
                "source_name": "sample labels",
            }.get(e["unit_type"])
            if label:
                count(labels[e["disease_id"]] + " · " + label, e["n_reported"])
    if row["sc"] is not None:
        a = atlas[name]
        assert int(a["id"]) == row["sc"]
        tissue = a["tissue"]
        count("Sample IDs in atlas", a["samples"])
        count("Donor IDs in atlas", a["donors"])
        count("Single cells", a["cells"])
        count("Nuclei", a["nuclei"])
        if int(a["samples"]) and int(a["sample_profiles"]) != int(a["profiles"]):
            note = f"Sample IDs cover {int(a['sample_profiles']):,} of {int(a['profiles']):,} atlas profiles."
    if row["assay"] == "Spatial RNA" and name in spatial:
        a = spatial[name]
        count("Sections or regions", a["regions"])
        count("Mapped " + a["position_type"], a["positions"])
    if row["assay"] != "sc/snRNA" and idx != 1794:
        for unit in dict.fromkeys(x[2] for x in mat[idx]):
            ns = sorted(set(x[1] for x in mat[idx] if x[2] == unit))
            if len(ns) == 1:
                count(unit[:1].upper() + unit[1:], ns[0])
            else:
                counts.append(
                    [unit[:1].upper() + unit[1:] + " per matrix", f"{ns[0]:,}–{ns[-1]:,}"]
                )
    m = manual.get(str(idx), {})
    title = m.get("title", title)
    summary = m.get("summary", summary)
    design = m.get("design", design)
    note = m.get("note", note)
    for label, n in reversed(m.get("counts", [])):
        if [label, n] not in counts:
            counts.insert(0, [label, n])
    if m.get("doi") or m.get("pmid"):
        paper(m.get("pmid"), m.get("doi"))
    match = exact.get(normalize_title(title), set())
    if not papers and len(match) == 1 and len(title.split()) >= 7:
        paper(next(iter(match)))
        if papers:
            papers[0]["same_title"] = True
    if row["assay"] != "GWAS" and not summary:
        summary = disease + " · " + row["assay"] + (" · " + tissue if tissue else "")
    if summary == design:
        design = ""
    if (
        row["assay"] == "GWAS"
        and "not yet curated" in evidence["review_note"]
        and (cache / (acc + ".yaml")).exists()
        and not read(acc)
    ):
        sources = sources or [["Sample metadata", read_gw[acc + ".yaml"]]]
    label = {
        "专题资源": acc,
        "论文定量补表": "Article supplements",
        "ImmunAID paper supplement": "ImmunAID supplement",
        "MassIVE": "MassIVE",
        "CELLxGENE": "CELLxGENE collection",
        "HCA": "Human Cell Atlas",
    }.get(source, source + " " + acc if source != "Allen Institute" else "Allen Institute")
    sources.insert(0, [label, data_url])
    sources.extend(m.get("sources", []))
    if not design and row["assay"] != "GWAS":
        design = (
            " · ".join(dict.fromkeys([row["assay"], disease])) if row["assay"] != "GWAS" else ""
        )
    return dict(
        idx=idx,
        title=plain(title),
        summary=plain(summary),
        design=plain(design),
        note=plain(note),
        counts=counts,
        platform=plain(platform),
        tissue=plain(tissue),
        sources=sources,
        papers=papers,
        matrices=mat[idx],
        search="https://pubmed.ncbi.nlm.nih.gov/?term="
        + quote(acc if source in ("GEO", "PRIDE") else title, safe=""),
    )


out = {i: records(catalog["rows"][i]) for i in visible}
for idx, r in out.items():
    assert r["title"] and r["summary"] and r["sources"], idx
    assert all(url.startswith("https://") for _, url in r["sources"]), idx
(base / "metadata44.json").write_text(json.dumps(out, ensure_ascii=False, separators=(",", ":")))
print(
    "Records",
    len(out),
    "linked publication",
    sum(bool(r["papers"]) for r in out.values()),
    "with DOI",
    sum(any(x["doi"] for x in r["papers"]) for r in out.values()),
)
print(
    "No counts excluding GWAS",
    [i for i, r in out.items() if not r["counts"] and catalog["rows"][i]["assay"] != "GWAS"],
)
print(
    "Review CJK",
    [i for i, r in out.items() if re.search("[\u4e00-\u9fff]", json.dumps(r, ensure_ascii=False))][
        :50
    ],
)
