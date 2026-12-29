"""Rebuild the public HiMOHub workbook and compatible TSV downloads from verified study products."""

import csv, json, os, re, sys, zipfile, tempfile
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from urllib.parse import urlencode, urlsplit
from openpyxl import Workbook, load_workbook
from openpyxl.utils import get_column_letter
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE

BASE = Path(__file__).resolve().parent
STEP = BASE.parents[1] / "study_models"
sys.path.insert(0, str(STEP))
HERE = STEP.parent / "matrix_catalog"
HOME = HERE.parent
W = HOME / "backend"
OLD = W / "release31"
OUT = BASE / "release"
URL = os.getenv("HIMOHUB_URL", "http://127.0.0.1:8765").rstrip("/")
assert urlsplit(URL).scheme in ("http", "https") and urlsplit(URL).netloc
sys.dont_write_bytecode = True
sys.path[:0] = [str(HERE / "matrix"), str(W), str(W / "bulk31")]
from service_matrix44 import design, INDEX
import design46

design46.apply(INDEX)
sys.path[:0] = [
    str(BASE.parents[1] / "matrix_workspace/groups"),
    str(BASE.parents[1] / "matrix_workspace/extra47"),
]
from groups47 import patch

patch(INDEX)
from more47 import patch as more

more(INDEX)
from review48 import patch as fix

fix(INDEX)


def read(path):
    with path.open(encoding="utf-8") as f:
        return json.load(f)


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def text(x):
    if not isinstance(x, str):
        return x
    return " ".join(ILLEGAL_CHARACTERS_RE.sub("", x).split())


def safely(x):
    value = text(x)
    return (
        "'" + value if isinstance(value, str) and value.startswith(("=", "+", "-", "@")) else value
    )


def tsv(path, data):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(data[0])
        for item in data:
            assert list(item) == list(data[0])
            writer.writerow([safely(v) for v in item.values()])


def join(series):
    return " | ".join(str(x) for x in series if x is not None and x != "")


def number(x):
    return int(x) if x != "" else ""


def article(p):
    return (
        "https://doi.org/" + p["doi"]
        if p["doi"]
        else "https://pubmed.ncbi.nlm.nih.gov/" + p["pmid"] + "/"
    )


visible = set(read(HERE / "counts/visible_idx.json"))
ledger = {int(r["idx"]): r for r in rows(HERE / "counts/registry.tsv") if int(r["idx"]) in visible}
metadata = {int(k): v for k, v in read(HERE / "meta/metadata44.json").items() if int(k) in visible}
old = {int(r["idx"]): r for r in rows(OLD / "coverage.tsv") if int(r["idx"]) in visible}
summary = read(BASE / "audit44.json")
totals = summary["totals"]
assert set(ledger) == set(metadata) == set(old) == visible and len(visible) == totals["visible"]
assert ledger[439]["project"] == "GEO/GSE127773" and ledger[439]["visible_assay"] == "Microarray"
metadata[439]["platform"] = "Expression profiling by array · GPL21185"
cat = read(W / "index/catalog.json")
sc = {x["idx"]: x for x in cat["studies"]}
assert set(sc) == {i for i in visible if ledger[i]["visible_assay"] == "sc/snRNA"}
sccov = {int(x["id"]): x for x in rows(W / "sc30/coverage.tsv")}
clinical = {int(x["id"]): x for x in rows(STEP / "clinical/coverage.tsv")}
projects = read(HOME / "cellular_landscape/differential/catalog.json")["projects"]
for extra in read(HOME / "clinical_groups/clinical/additional.json")["projects"]:
    parent = projects[str(extra["id"])]
    assert parent["project"] == extra["project"] and not parent["contrasts"]
    parent.update(extra)
for key, extra in read(STEP / "clinical/models.json")["projects"].items():
    parent = projects[key]
    assert parent["project"] == extra["project"] and not parent["contrasts"]
    parent.update(extra)
clinical_index = read(STEP / "clinical/index/registry.json")
stats46 = read(STEP / "clinical/stats.json")
protein = read(STEP / "spatial/projects.json")["projects"]
omics = read(STEP / "omics/audit.json")["scope"]
for i, t in sc.items():
    sid = t["id"]
    linked = clinical_index[sid]["fields"].get("donor")
    if linked:
        t["linked"] = sum(linked["totals"])
        assert len(linked["labels"]) == int(clinical[sid]["donor_codes"])
    qty = int(clinical[sid]["donor_codes"])
    counts = [v for v in metadata[i]["counts"] if v[0] != "Donor IDs in atlas"]
    if qty:
        counts.append(["Donor IDs in atlas", qty])
    metadata[i]["counts"] = counts
    if clinical[sid]["matched_healthy_control"]:
        for c in projects[str(sid)]["contrasts"]:
            if c["ref"] == "Study controls":
                c["ref"] = "Healthy controls"
for study in protein:
    i = study["idx"]
    assert study["registration"] == ledger[i]["registration"] and ledger[i]["project"].endswith(
        "/" + study["project"]
    )
    metadata[i]["counts"].extend(
        [
            ["Protein fields", study["fields"]],
            ["Protein-channel cells", study["cells"]],
            ["Protein specimens", study["specimens"]],
        ]
    )
fixed = Counter(int(x["id"]) for x in rows(HOME / "cellular_landscape/cellstate/path_index.tsv"))
maps = {r["project"]: i for i, r in ledger.items() if int(r["fields"])}
spatial = rows(W / "spatial31/coverage.tsv")
assert set(maps) == {r["project"] for r in spatial}
status = {
    int(r["idx"]): r["evidence"]
    for r in rows(HERE / "meta/publication_status.tsv")
    if int(r["idx"]) in visible
}
evidence = {
    "record": "Study-linked",
    "same_title": "PubMed title match",
    "search_only": "Literature search",
}
# Recalculate with the same donor assignments and sample exclusions as the live service.
gx = {}
for k, rec in INDEX.items():
    i = rec["idx"]
    fieldmap = rec["fields"]
    for arms in fieldmap.values():
        cols = [c for v in arms.values() for c in v]
        assert min(cols) >= 1 and max(cols) <= rec["n"] and len(set(cols)) == len(cols)
    gx[k] = dict(
        idx=i,
        project=ledger[i]["project"],
        assay=ledger[i]["visible_assay"],
        key=k,
        kind=rec["kind"],
        columns=rec["n"],
        categories="|".join(fieldmap),
        groups=sum(len(a) for a in fieldmap.values()),
        candidate_pairs=sum(len(a) * (len(a) - 1) // 2 for a in fieldmap.values()),
        eligible_pairs=0,
        paired_tests=0,
        source=rec["source"],
    )
assert list(next(iter(gx.values()))) == list(rows(HERE / "matrix/coverage44.tsv")[0])
cache = read(OUT / "contrasts.json")
checked = {(x["key"], x["field"], x["a"], x["b"]): x for x in cache}
assert len(cache) == len(checked)
mx = {r["key"]: r for r in rows(OLD / "matrices.tsv") if int(r["idx"]) in visible}
bk = {
    m["key"]: m
    for i, d in read(W / "bulk31/index.json").items()
    if int(i) in visible
    for m in d["matrices"]
}
inv = [r for r in read(OLD / "inventory.json") if int(r["idx"]) in visible]
assert {r["key"] for r in inv} == set(mx) | set(bk) and len(inv) == len(mx) + len(bk)
assert set(gx).issubset(set(mx) | set(bk))


def ident(i):
    r = ledger[i]
    return dict(
        registration=r["registration"], idx=i, project=r["project"], assay=r["visible_assay"]
    )


matrices = []
byidx = defaultdict(list)
pairs = []
for m in sorted(inv, key=lambda v: (v["idx"], v["key"])):
    k = m["key"]
    i = int(m["idx"])
    g = gx.get(k)
    assert m["project"] == ledger[i]["project"] and m["m"] and m["n"]
    link = URL + "/assay?" + urlencode(dict(idx=i, **{"key" if k in bk else "matrix": k}))
    v = mx.get(k, {})
    if k in bk:
        assert m["n"] == bk[k]["n"] and m["m"] == bk[k]["measured"]
    else:
        assert m["n"] == int(v["n"]) and m["m"] == int(v["m"])
    labels = ""
    arm_count = eligible = paired = 0
    if g:
        rec = INDEX[k]
        assert i == rec["idx"] == int(g["idx"]) and rec["n"] == m["n"] == int(g["columns"])
        for field, arms in rec["fields"].items():
            arm_count += len(arms)
            for a, b in combinations(arms, 2):
                try:
                    left, right, info = design(rec, dict(field=field, a=a, b=b))
                except ValueError:
                    continue
                match = checked.pop((k, field, a, b))
                assert match["design"] == design46.canonical(k, left, right, info["paired"])
                assert (
                    match["n1"],
                    match["n2"],
                    match["paired"],
                    match["missing"],
                    match["unmatched"],
                ) == tuple(info[x] for x in ("n1", "n2", "paired", "missingDonor", "unmatched"))
                eligible += 1
                paired += int(info["paired"])
                pairs.append(
                    dict(
                        **ident(i),
                        key=k,
                        category=field,
                        group_1=a,
                        group_2=b,
                        columns_1=info["columns1"],
                        columns_2=info["columns2"],
                        units_1=info["n1"],
                        units_2=info["n2"],
                        design="Paired"
                        if info["paired"]
                        else "Sample IDs"
                        if k in ("m1431_61768d71e580", "3148_genus")
                        else "Independent units",
                        columns_without_donor_id=info["missingDonor"],
                        unmatched_units=info["unmatched"],
                        scale=match["scale"],
                        grouped_replicates="Yes" if info["collapsed"] else "No",
                        tested_features=match["tested"],
                        bh_hits=match["hits"],
                        design_id=match["design"],
                        open=link
                        + "&"
                        + urlencode(dict(mode="contrast", selected=k, field=field, a=a, b=b)),
                    )
                )
        assert g["groups"] == arm_count and paired <= eligible <= g["candidate_pairs"]
        g.update(eligible_pairs=eligible, paired_tests=paired)
        labels = " | ".join(rec["fields"])
    r = dict(
        idx=i,
        key=k,
        project=m["project"],
        assay=ledger[i]["visible_assay"],
        title=m["title"],
        scale=m["scale"],
        unit=v.get("unit", "expression columns"),
        origin=v.get("origin", m["type"]),
        notes=v.get("notes", ""),
        m=m["m"],
        n=m["n"],
        pc_features=number(v.get("pc_features", "")),
        values=number(v.get("values", "")),
        open=link,
        empty_columns=number(v.get("empty_columns", "")),
        duplicate_labels=number(v.get("duplicate_labels", "")),
        generated_labels=number(v.get("generated_labels", "")),
        registration=ledger[i]["registration"],
        api=m["api"],
        matrix_type=m["type"],
        mapped_genes=bk.get(k, {}).get("mapped_genes", ""),
        compare_groups="Source groups"
        if eligible
        else ("Custom selection" if g and INDEX[k].get("manual", True) else ""),
        categories=labels,
        groups=arm_count,
        eligible_pairs=eligible,
        paired_tests=paired,
        grouping_source=g["source"] if g else "",
    )
    matrices.append(r)
    byidx[i].append(r)

assert not checked and len(pairs) == 4449
studies = []
units = []
sources = []
refs = []
atlas = []
contrasts = []
fields = []
designs = []
for i in sorted(visible):
    base = old[i]
    r = ledger[i]
    d = metadata[i]
    ids = ident(i)
    assert base["project"] == r["project"] and r["status"] == base["status"]
    assert int(base["bulk_sources"]) + int(base["bulk_subsets"]) + int(
        base["other_matrices"]
    ) == len(byidx[i])
    link = URL + base["open"].split("8765", 1)[1]
    entry = ids.copy()
    for col in (
        "diseases",
        "status",
        "named_profiles",
        "spatial_fields",
        "bulk_sources",
        "bulk_subsets",
        "bulk_comparisons",
        "other_matrices",
        "linked_result_sets",
    ):
        entry[col] = base[col] if col in ("diseases", "status") else int(base[col])
    if ids["assay"] == "Spatial RNA" and not entry["spatial_fields"]:
        entry["status"] = "Sample expression" if i in (1721, 1735, 1759) else "Regional expression"
    scope = base["scope"]
    if entry["status"] == "Sample expression":
        scope = "Sample-level expression from a spatial study."
    if entry["status"] == "Regional expression":
        scope = "Regional or segment-level expression from a spatial study."
    if i == 439:
        scope = "Expression microarray on GPL21185."
    entry.update(
        scope=scope,
        open=link,
        title=d["title"],
        platform=d["platform"],
        tissue=d["tissue"],
        source_counts=join(f"{name} = {qty}" for name, qty in d["counts"]),
        count_note=d["note"],
        source_url=d["sources"][0][1],
        publication_evidence=evidence[status[i]],
        publications=len(d["papers"]),
        pmid=join(p["pmid"] for p in d["papers"]),
        doi=join(p["doi"] for p in d["papers"]),
        paper_url=article(d["papers"][0]) if d["papers"] else "",
        search_url="" if d["papers"] else d["search"],
        single_cells="",
        nuclei="",
        atlas_donor_codes="",
        donor_contrasts="",
        donor_gene_models="",
        proportion_tests="",
        state_paths="",
        comparison_matrices=sum(bool(v["compare_groups"]) for v in byidx[i]),
        matrices_with_groups=sum(v["eligible_pairs"] > 0 for v in byidx[i]),
        eligible_matrix_pairs=sum(v["eligible_pairs"] for v in byidx[i]),
        paired_matrix_tests=sum(v["paired_tests"] for v in byidx[i]),
    )
    assert bool(d["papers"]) == (status[i] != "search_only")
    for name, qty in d["counts"]:
        units.append(
            dict(
                **ids, unit=name, reported_count=qty, note=d["note"], source_url=d["sources"][0][1]
            )
        )
    for name, url in d["sources"]:
        sources.append(dict(**ids, source=name, source_url=url))
    for p in d["papers"]:
        refs.append(
            dict(
                **ids,
                evidence="PubMed title match" if p.get("same_title") else "Study-linked",
                title=p["title"],
                journal=p["journal"],
                year=p["year"],
                pmid=p["pmid"],
                doi=p["doi"],
                pmcid=p["pmcid"],
                paper_url=article(p),
                pubmed_url="https://pubmed.ncbi.nlm.nih.gov/" + p["pmid"] + "/"
                if p["pmid"]
                else "",
                full_text="https://pmc.ncbi.nlm.nih.gov/articles/" + p["pmcid"] + "/"
                if p["pmcid"]
                else "",
            )
        )
    designs.append(
        dict(
            **ids,
            title=d["title"],
            study_summary=d["summary"],
            study_design=d["design"],
            source_url=entry["source_url"],
            paper_url=entry["paper_url"],
            search_url=entry["search_url"],
        )
    )
    if i in sc:
        at = sc[i]
        sid = at["id"]
        a = sccov[sid]
        c = clinical[sid]
        pp = projects[str(sid)]
        assert a["project"] == c["project"] == ids["project"] == pp["project"]
        assert (
            int(a["cells"]) + int(a["nuclei"])
            == entry["named_profiles"]
            == at["n"]
            == int(c["profiles"])
        )
        paths = len(read(HERE / f"analysis/paths/{sid}.json"))
        assert int(c["donor_contrasts"]) == len(pp["contrasts"])
        assert int(c["gene_models"]) == sum(len(v["models"]) for v in pp["contrasts"])
        assert int(c["abundance_tests"]) == sum(v["prop_n"] for v in pp["contrasts"])
        entry.update(
            single_cells=int(a["cells"]),
            nuclei=int(a["nuclei"]),
            atlas_donor_codes=int(c["donor_codes"]),
            donor_contrasts=len(pp["contrasts"]),
            donor_gene_models=int(c["gene_models"]),
            proportion_tests=int(c["abundance_tests"]),
            state_paths=paths,
        )
        atlas.append(
            dict(
                **ids,
                study_id=sid,
                diseases=base["diseases"],
                profiles=at["n"],
                single_cells=int(a["cells"]),
                nuclei=int(a["nuclei"]),
                donor_codes=int(c["donor_codes"]),
                profiles_with_donor=at["linked"],
                **{
                    f: int(a[f])
                    for f in [
                        "measured_genes",
                        "local_groups",
                        "lineage_groups",
                        "subtype_groups",
                        "local_tests",
                        "lineage_tests",
                        "subtype_tests",
                    ]
                },
                donor_contrasts=len(pp["contrasts"]),
                donor_gene_models=int(c["gene_models"]),
                proportion_tests=int(c["abundance_tests"]),
                group_fields=c["available"],
                state_paths=paths,
                fixed_paths=fixed[sid],
                open=link,
            )
        )
        # Reproduce comparisonMenu44 label ordering, including multiple paired visits
        # in one menu. A model key alone can otherwise fall back to its first pair.
        menus = []
        for v in pp["contrasts"]:
            both = v["case"] + " " + v["ref"]
            category = (
                "Treatment"
                if re.search("baseline|post-treatment", both, re.I)
                else "Tissue status"
                if re.search("inflamed|lesion|white matter", both, re.I)
                else "Disease"
            )
            title = (category, v["tissue"], v["mode"])
            pair = (v["case"], v["ref"])
            menu = next((o for o in menus if o["title"] == title and pair not in o["pairs"]), None)
            if menu is None:
                menu = dict(title=title, key="fit." + v["key"], labels=[], pairs=[])
                menus.append(menu)
            menu["pairs"].append(pair)
            for name in pair:
                if name not in menu["labels"]:
                    menu["labels"].append(name)
            a, b = (menu["labels"].index(name) for name in pair)
            contrasts.append(
                dict(
                    **ids,
                    model_set=v["key"],
                    group_1=v["case"],
                    group_2=v["ref"],
                    tissue=v["tissue"],
                    modality=v["mode"],
                    donors_1=v["n_case"],
                    donors_2=v["n_ref"],
                    donor_codes=v["n_donors"],
                    design="Paired" if v["paired"] else "Independent groups",
                    profiles=v["profiles"],
                    gene_models=len(v["models"]),
                    proportion_tests=v["prop_n"],
                    gene_tests=sum(m["genes"] for m in v["models"]),
                    evidence=v["evidence"],
                    note=clinical_index[sid]["note"],
                    open=URL
                    + "/study?"
                    + urlencode(
                        dict(
                            id=sid,
                            tab="genes",
                            by=menu["key"],
                            a=a,
                            b=b,
                            model=v["models"][0]["key"],
                        )
                    ),
                )
            )
    entry.update(
        clinical_groups="",
        donor_gene_tests="",
        profiles_with_donor="",
        donor_model_note="",
        protein_fields="",
        protein_cells="",
        protein_specimens="",
    )
    if i in sc:
        entry.update(
            clinical_groups="Yes" if c["clinical"] == "True" else "No",
            donor_gene_tests=pp["genes"],
            profiles_with_donor=at["linked"],
            donor_model_note=c["reason"],
        )
        atlas[-1].update(
            clinical_groups=entry["clinical_groups"],
            default_field=c["default_split"],
            donor_gene_tests=pp["genes"],
            donor_model_note=c["reason"],
        )
    for sp in protein:
        if sp["idx"] == i:
            entry.update(
                protein_fields=sp["fields"],
                protein_cells=sp["cells"],
                protein_specimens=sp["specimens"],
            )
    studies.append(entry)
for v in spatial:
    i = maps[v["project"]]
    fields.append(
        dict(
            **ident(i),
            field_id=v["id"],
            tissue=v["tissue"],
            positions=int(v["n"]),
            unit=v["unit"],
            measured_genes=int(v["genes"]),
            domains=int(v["domain_count"]),
            spatial_gene_tests=int(v["svg"]),
            image="Yes" if int(v["image"]) else "No",
            open=URL + old[i]["open"].split("8765", 1)[1],
        )
    )


def positive(data, k):
    return sum(bool(r[k]) for r in data)


def total(data, k):
    return sum(r[k] for r in data)


def distinct(data, k):
    return len({r[k] for r in data})


paper = rows(BASE / "paper.tsv")
assert len(paper) == totals["paper"] == len({(r["assay"], r["project"]) for r in paper})
assert distinct(paper, "project") == totals["paper_projects"]
assert distinct(studies, "project") == totals["visible_projects"]
assert total(atlas, "profiles") == totals["named_profiles"]
assert total(atlas, "single_cells") == totals["scRNA"]
assert total(atlas, "nuclei") == totals["snRNA"]
assert len(fields) == total(studies, "spatial_fields")
assert len(pairs) == total(studies, "eligible_matrix_pairs")
assert distinct(pairs, "idx") == positive(studies, "matrices_with_groups")
assert len(contrasts) == total(atlas, "donor_contrasts") == stats46["contrasts"]
assert (
    total(atlas, "donor_gene_models") == stats46["models"]
    and total(atlas, "donor_gene_tests") == stats46["gene_tests"]
)
assert total(atlas, "proportion_tests") == stats46["abundance_tests"]
assert (
    positive(atlas, "donor_contrasts") == stats46["de"]
    and positive(atlas, "donor_codes") == stats46["donor_projects"]
)
assert sum(r["clinical_groups"] == "Yes" for r in atlas) == stats46["grouped"]
assert all(
    sum(v["gene_tests"] for v in contrasts if v["idx"] == t["idx"]) == t["donor_gene_tests"]
    for t in atlas
)
assert {r["idx"] for r in refs} == {r["idx"] for r in studies if r["publications"]}
assert all(v["source_url"].startswith(("http://", "https://")) for v in sources)
assert len(studies) == len({r["idx"] for r in studies})
assays = []
for row in summary["assays"]:
    key = row["assay"]
    data = [v for v in studies if v["assay"] == key]
    pp = [v for v in paper if v["assay"] == key]
    count = sum(
        v["status"] in ("Published contrasts", "Summary features", "Result tables") for v in data
    )
    assert len(pp) == row["paper"] and len(data) == row["visible"] and count == row["result_only"]
    assays.append(
        dict(
            assay=key,
            paper_project_assays=len(pp),
            portal_entries=len(data),
            matrix_or_map=len(data) - count,
            summary_results=count,
            entries_with_source_groups=positive(data, "matrices_with_groups"),
            source_group_matrices=total(data, "matrices_with_groups"),
            eligible_matrix_pairs=total(data, "eligible_matrix_pairs"),
            paired_matrix_tests=total(data, "paired_matrix_tests"),
            atlas_contrast_entries=positive(data, "donor_contrasts"),
            spatial_fields=total(data, "spatial_fields"),
            study_linked_papers=sum(status[v["idx"]] == "record" for v in data),
            title_match_entries=sum(status[v["idx"]] == "same_title" for v in data),
        )
    )
assays.append({k: "Total" if k == "assay" else total(assays, k) for k in assays[0]})

overview = []


def note(topic, value, unit, description):
    overview.append(dict(measure=topic, count=value, unit=unit, interpretation=description))


note(
    "Manuscript",
    len(paper),
    "Project–assay pairs",
    f"{totals['paper_assays']} assay categories contributed to the atlas or analyses in the current manuscript and supplements.",
)
note(
    "Manuscript projects",
    distinct(paper, "project"),
    "Project keys",
    "One source may supply several assays. This count does not establish the number of independent cohorts.",
)
note(
    "Portal",
    len(studies),
    "Dataset entries",
    f"{totals['visible_assays']} assay categories across {totals['visible_disease_categories']} disease categories. Open Studies and filter by disease or assay.",
)
note(
    "Portal projects",
    distinct(studies, "project"),
    "Project keys",
    "The portal includes data for exploration beyond the manuscript. Its project list and the manuscript source list overlap.",
)
note(
    "Matrices and maps",
    totals["matrix_or_map"],
    "Dataset entries",
    "Atlas profiles, expression matrices, spatial maps and other quantitative matrices. The unit depends on the assay.",
)
note(
    "Summary results",
    totals["result_only"],
    "Dataset entries",
    "Published contrasts, summary tables or aggregate features, including GWAS results.",
)
note(
    "Named atlas",
    len(atlas),
    "Projects",
    f"{totals['source_groups']} source groups. The same named set is used for major lineages and subtypes.",
)
note(
    "Atlas size",
    total(atlas, "profiles"),
    "Profiles",
    "Each record represents a single cell or a nucleus.",
)
note(
    "Single cells",
    total(atlas, "single_cells"),
    "Cells",
    f"{positive(atlas, 'single_cells')} projects include cells. Two projects include both cells and nuclei.",
)
note(
    "Nuclei",
    total(atlas, "nuclei"),
    "Nuclei",
    f"{positive(atlas, 'nuclei')} projects include nuclei.",
)
note(
    "Clinical groups",
    stats46["grouped"],
    "Atlas projects",
    "Documented clinical fields include diagnosis, symptoms, treatment, visits and lesion status. Tissue and technical groups alone do not count.",
)
note(
    "Donor linkage",
    total(atlas, "profiles_with_donor"),
    "Profiles",
    f"{positive(atlas, 'donor_codes')} atlas projects include donor codes. Codes are project-specific.",
)
note(
    "Donor comparisons",
    len(contrasts),
    "Precomputed contrasts",
    f"{positive(atlas, 'donor_contrasts')} projects and {total(atlas, 'donor_gene_models'):,} expression models. Other group selections may support descriptive summaries.",
)
note(
    "Cell proportions",
    total(atlas, "proportion_tests"),
    "Precomputed tests",
    f"{positive(atlas, 'proportion_tests')} projects include donor-level proportion tests.",
)
note(
    "State ordering",
    total(atlas, "state_paths"),
    "Population panels",
    f"{positive(atlas, 'state_paths')} projects have within-lineage paths. Graph distance is a relative cell-state ordering.",
)
note(
    "Spatial RNA maps",
    len(fields),
    "Fields",
    f"{len(maps)} spatial projects with {total(fields, 'positions'):,} measured positions. Positions are spots or cells, recorded separately on Spatial fields.",
)
note(
    "Spatial protein",
    len(protein),
    "Additional project–assay pairs",
    f"{total(protein, 'fields'):,} fields and {total(protein, 'cells'):,} segmented cells across {total(protein, 'specimens')} specimens. The three projects also have spatial RNA registrations.",
)
note(
    "Project–assay pairs",
    len(studies) + len(protein),
    "Including spatial protein",
    "The study registry keeps one entry per original registration. Spatial protein uses three of these project keys.",
)
note(
    "Regional expression",
    sum(v["status"] == "Regional expression" for v in studies),
    "Spatial RNA entries",
    "Expression summarized by segment or assay region.",
)
note(
    "Sample expression",
    sum(v["status"] == "Sample expression" for v in studies),
    "Spatial RNA entries",
    "Expression summarized by sample.",
)
note(
    "Matrix directory",
    len(matrices),
    "Matrix keys",
    "Includes bulk expression sources, model subsets and additional assay matrices. Atlas studies and spatial fields have their own sheets.",
)
note(
    "Group comparison",
    len(gx),
    "Matrix keys",
    f"{positive(studies, 'comparison_matrices'):,} entries offer a group comparison tool. Custom groups require biologically interpretable, independent sample columns.",
)
note(
    "Linked groups",
    positive(matrices, "eligible_pairs"),
    "Matrix keys",
    f"{distinct(pairs, 'idx'):,} entries have source-linked group pairs meeting design and sample size checks.",
)
note(
    "Group pairs",
    len(pairs),
    "Unordered contrasts",
    f"{total(matrices, 'paired_tests'):,} paired designs. Categories, matrices and sample subsets may overlap. Counts describe selectable designs before feature-level filtering.",
)
note(
    "Distinct matrix designs",
    distinct(pairs, "design_id"),
    "Within-matrix assignments",
    "Repeated categories with the same grouping and donor pairing count once per matrix. Related matrices can still share specimens.",
)
note(
    "Precomputed feature tests",
    total(pairs, "tested_features"),
    "Tests across group pairs",
    "Feature tests are counted once per selectable pair. See Matrix contrasts for measured features and adjusted significance counts.",
)
note(
    "Study publications",
    sum(s == "record" for s in status.values()),
    "Dataset entries",
    "A study record or curated source links the dataset to a paper or preprint. Publications lists all linked articles.",
)
note(
    "Title matches",
    sum(s == "same_title" for s in status.values()),
    "Dataset entries",
    "The indexed publication has a unique matching title in PubMed. Check the article before citing.",
)
note(
    "Literature search",
    sum(s == "search_only" for s in status.values()),
    "Dataset entries",
    "The Studies sheet provides a PubMed search link where an article identifier was unavailable.",
)

guides = [
    (
        "Assays",
        "Counting units",
        "Paper project–assay pairs count each project once per modality used. Portal entries are individual catalogue records. Some manuscript sources span multiple assays or were analysed outside the platform.",
    ),
    (
        "Assays",
        "Spatial protein",
        "Three spatial RNA entries also provide CD45 fluorescence measurements under Spatial protein. The Assays sheet retains original registration counts. The Overview lists both totals.",
    ),
    (
        "Assays",
        "Genetics",
        "The GWAS directory provides study-level results for exploration. The manuscript used published colocalization evidence in the eQTL analysis.",
    ),
    (
        "Assays",
        "Publication counts",
        "Study-linked papers and PubMed title matches count entries with at least one article in the indicated category. The same article can describe several datasets.",
    ),
    (
        "Studies",
        "Keys",
        "The HI accession and numeric idx identify a portal entry. Numeric study_id in the atlas refers to its own 260-project index. Join sheets by HI accession or idx.",
    ),
    (
        "Studies",
        "Links",
        "Open leads to the interactive portal. Source URL leads to the repository. The first linked article is listed under paper URL. All links are also listed in Sources and Publications.",
    ),
    (
        "Study design",
        "Source text",
        "Study descriptions and design details use source annotations. GWAS discovery and replication populations are described separately when available.",
    ),
    (
        "Sample units",
        "Counts",
        "Sample accessions may represent libraries, cells, sections or specimens. Counts may overlap across categories. A range reports per-matrix column counts. Never sum these rows to estimate participants.",
    ),
    (
        "Cell atlas",
        "Marker tests",
        "Local, lineage and subtype tests compare groups with remaining profiles. These are cell-level tests. Clinical donor comparisons are listed separately.",
    ),
    (
        "Cell atlas",
        "State paths",
        "Exploratory nearest-neighbour paths compare states within a lineage, tissue and modality. Fixed paths refer to preselected state comparisons. Both can use the same cells.",
    ),
    (
        "Donor contrasts",
        "Replication",
        "Counts refer to project-local donor codes with coverage for each comparison. Individual cell populations may have fewer donors.",
    ),
    (
        "Donor contrasts",
        "New donor models",
        "Added exploratory models use shared count genes, TMM and limma-voom. At least 20 profiles and 10,000 counts per donor are required. Independent groups need three donors per arm. Paired models need five complete pairs and include donor fixed effects.",
    ),
    (
        "Donor contrasts",
        "Interpretation",
        "Gene tests use BH correction within population and contrast. Donor proportions use a separate correction per contrast. The same project can contribute multiple overlapping comparisons.",
    ),
    (
        "Spatial protein",
        "Signal",
        "Cells and fields come from segmented fluorescence data. Protein and spatial RNA selections have separate denominators. Study-specific channels are listed here.",
    ),
    (
        "Spatial fields",
        "Position units",
        "A field contains spots or segmented cells. Mapped positions do not contribute to the single-cell and single-nucleus atlas total.",
    ),
    (
        "Matrices",
        "Rows and columns",
        "m counts features and n counts columns. Bulk model subsets can use observations from a source matrix. Other matrices may contain tracks, ratios, assay channels or summary statistics.",
    ),
    (
        "Matrices",
        "Availability",
        "Source groups opens a menu of eligible comparisons. Custom columns lets users define groups manually. A blank comparison field means the matrix has another intended use.",
    ),
    (
        "Matrix contrasts",
        "Study groups",
        "Each row lists one unordered source-defined pair under a category. Group 1 minus group 2 gives the signed difference on the displayed scale. Reverse the order on the portal to change direction.",
    ),
    (
        "Matrix contrasts",
        "Independent units",
        "Replicates with the same donor code are averaged within an arm. Columns without donor IDs are treated as separate units. Check the study design before interpreting these as independent samples.",
    ),
    (
        "Matrix contrasts",
        "Paired design",
        "Where donor codes overlap, the comparison uses complete pairs. At least three paired donors or three units per independent group are required.",
    ),
    (
        "Matrix contrasts",
        "16S and GSE77361",
        "Study-specific 16S models use a log₂ centered log ratio after adding 0.5 to eligible counts. RA and IBDome models use HC3 standard errors for adjusted mean differences. E-MTAB-14061 uses paired tests. Whole-tissue GSE77361 compares log₂(intensity + 1) per probe. C23_2 may repeat C23. A second menu omits C23_2.",
    ),
    (
        "Matrix contrasts",
        "Other feature tests",
        "Two-sided paired or Welch t tests use finite observations and require a positive standard error. Benjamini–Hochberg correction covers testable features in the selected set.",
    ),
    (
        "Matrix contrasts",
        "Exclusions",
        "Source-defined exclusions in GSE66890 apply to every predefined category. Newly linked donor codes are used to collapse replicates and determine complete pairs.",
    ),
    (
        "Matrix contrasts",
        "Design ID",
        "The identifier collapses the same groups in reverse order within one matrix. Donor pairs and replicate assignments are preserved. BH hits count features with q below 0.05.",
    ),
    (
        "Matrix contrasts",
        "Reading the counts",
        "Eligible pairs count group choices before missing observations and variance are assessed per feature. Some studies supply multiple assays or multiple overlapping group assignments.",
    ),
]
guide = [dict(sheet=s, topic=t, interpretation=v) for s, t, v in guides]
protein_rows = [
    dict(
        registration=x["registration"],
        idx=x["idx"],
        project="GEO/" + x["project"],
        title=x["title"],
        unit=x["unit"],
        analysis_units=x["units"],
        specimens=x["specimens"],
        fields=x["fields"],
        cells=x["cells"],
        channels=join(x["channels"]),
        source_url=x["url"],
        paper_url=x["paper_url"],
        open=URL + "/spatial-protein?" + urlencode(dict(project=x["project"])),
    )
    for x in protein
]
tool_names = {
    "methylation": "Methylation regions",
    "atac": "ATAC motif accessibility",
    "metabolism": "Metabolic pathways",
    "coloc": "Regional colocalization",
}
tool_rows = [
    dict(
        tool=tool_names[k],
        projects=x["projects"],
        contrasts_or_models=x["contrasts"],
        result_rows=x["rows"],
        open=URL + "/tools?" + urlencode(dict(view=k)),
    )
    for k, x in omics.items()
]
sheet_data = {
    "Overview": overview,
    "Assays": assays,
    "Guide": guide,
    "Studies": studies,
    "Study design": designs,
    "Sample units": units,
    "Publications": refs,
    "Sources": sources,
    "Cell atlas": atlas,
    "Donor contrasts": contrasts,
    "Spatial fields": fields,
    "Matrices": matrices,
    "Matrix contrasts": pairs,
    "Spatial protein": protein_rows,
    "Molecular tools": tool_rows,
}


def make_book(path):
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.cell.cell import Cell
    from openpyxl.worksheet.dimensions import ColumnDimension

    wb = Workbook(write_only=True)
    wb.properties.title = "HiMOHub | Study data and analysis coverage"
    wb.properties.creator = "HiMOHub"

    def style(bg, fg, bold=False, wrap=False, num=False, link=False):
        t = Cell(wb.worksheets[0])
        t.font = Font(
            name="Arial", size=11, bold=bold, color=fg, underline="single" if link else None
        )
        t.fill = PatternFill("solid", fgColor=bg)
        t.alignment = Alignment(
            vertical="center", horizontal="right" if num else "left", wrap_text=wrap, indent=1
        )
        if num:
            t.number_format = "#,##0"
        return t._style

    for sheet_no, (name, data) in enumerate(sheet_data.items()):
        ws = wb.create_sheet(name)
        ws.sheet_view.showGridLines = False
        ws.sheet_properties.pageSetUpPr.fitToPage = True
        ws.sheet_properties.tabColor = [
            "194F7E",
            "007C81",
            "194F7E",
            "1D5B8B",
            "1D5B8B",
            "1D5B8B",
            "1D5B8B",
            "1D5B8B",
            "007C81",
            "007C81",
            "007C81",
            "844B73",
            "844B73",
            "007C81",
            "844B73",
        ][sheet_no]
        ws.freeze_panes = "B2" if sheet_no <= 2 else "C2"
        ws.auto_filter.ref = "A1:" + get_column_letter(len(data[0])) + str(len(data) + 1)
        ws.sheet_format.defaultRowHeight = {
            "Overview": 46,
            "Assays": 30,
            "Guide": 53,
            "Studies": 36,
            "Study design": 104,
            "Publications": 53,
            "Matrices": 45,
            "Matrix contrasts": 42,
            "Cell atlas": 55,
            "Donor contrasts": 58,
        }.get(name, 28)
        ws.row_dimensions[1].height = 45
        if not sheet_no:
            head = style("153C64", "FFFFFF", True, True)
            styles = {}
            for j, bg in enumerate(["FFFFFF", "F1F7FC", "D7EBF0"]):
                styles[j, "text"] = style(bg, "102742", bold=j == 2)
                styles[j, "important"] = style(bg, "143F6C", True, True)
                styles[j, "long"] = style(bg, "102742", bold=j == 2, wrap=True)
                styles[j, "number"] = style(bg, "102742", bold=j == 2, num=True)
                styles[j, "url"] = style(bg, "085995", link=True)
        wide = {
            "measure": 30,
            "count": 18,
            "unit": 30,
            "sheet": 23,
            "topic": 27,
            "interpretation": 98,
            "registration": 17,
            "idx": 10,
            "project": 39,
            "assay": 23,
            "diseases": 37,
            "source": 34,
            "platform": 38,
            "tissue": 36,
            "scope": 55,
            "status": 31,
            "source_counts": 64,
            "count_note": 36,
            "title": 64,
            "study_summary": 88,
            "study_design": 65,
            "journal": 32,
            "doi": 42,
            "pmid": 20,
            "key": 28,
            "notes": 56,
            "scale": 32,
            "matrix_type": 26,
            "grouping_source": 52,
            "tool": 34,
            "donor_model_note": 65,
            "channels": 50,
            "design_id": 33,
            "group_fields": 58,
            "categories": 43,
            "category": 27,
            "group_1": 35,
            "group_2": 35,
            "design": 24,
            "model_set": 31,
            "origin": 30,
            "publication_evidence": 29,
            "compare_groups": 24,
            "evidence": 26,
            "reported_count": 21,
            "note": 48,
        }
        for index, key in enumerate(data[0], 1):
            ws.column_dimensions[get_column_letter(index)].width = wide.get(
                key,
                34
                if key.endswith("_url") or key == "open"
                else min(29, max(15, len(key) * 0.91 + 4)),
            )
        labels = {
            "idx": "Index",
            "registration": "Entry ID",
            "m": "Features (m)",
            "n": "Columns (n)",
            "pmid": "PMID",
            "pmcid": "PMCID",
            "doi": "DOI",
            "api": "API",
            "paper_project_assays": "Manuscript project–assay pairs",
            "study_linked_papers": "Study-linked article entries",
            "matrix_or_map": "Matrix or map",
            "source_group_matrices": "Matrices with linked comparisons",
            "genes": "Genes",
        }
        cells = []
        for key in data[0]:
            t = WriteOnlyCell(
                ws,
                value=labels.get(key, key.replace("_", " ").capitalize().replace(" url", " URL")),
            )
            t._style = head
            cells.append(t)
        ws.append(cells)
        for z, item in enumerate(data):
            assert list(item) == list(data[0])
            shade = 2 if name == "Assays" and item["assay"] == "Total" else z % 2
            cells = []
            for index, (key, x) in enumerate(item.items()):
                if x is None or x == "":
                    cells.append(None)
                    continue
                x = text(x)
                if isinstance(x, str):
                    assert len(x) <= 32767
                    t = WriteOnlyCell(ws, value=x)
                    t.data_type = "s"
                    if (key.endswith("_url") or key in ("open", "full_text")) and x.startswith(
                        ("https://", "http://")
                    ):
                        t.hyperlink = x
                        kind = "url"
                    elif not index:
                        kind = "important"
                    elif key in wide and key not in ("project", "doi", "pmid", "key"):
                        kind = "long"
                    else:
                        kind = "text"
                else:
                    t = WriteOnlyCell(ws, value=x)
                    kind = (
                        "number"
                        if type(x) == int and key not in ("idx", "year", "study_id")
                        else "text"
                    )
                t._style = styles[shade, kind]
                cells.append(t)
            ws.append(cells)
    wb.save(path)


def build():
    OUT.mkdir(exist_ok=True)
    private = {
        r["registration"]
        for r in rows(HERE / "counts/registry.tsv")
        if int(r["idx"]) not in visible
    }
    forbidden = re.compile(
        r"\b(?:"
        + "|".join(sorted(private))
        + r")\b|noatlas|other single.cell registrations|no separate atlas matrix|[/]storage/|[/]home/[^/]+/|without own product",
        re.I,
    )
    for name, dataset in sheet_data.items():
        for row in dataset:
            if "idx" in row:
                assert row["idx"] in visible
            assert not forbidden.search(" ".join(map(str, row.values()))), (name, row.get("idx"))
        print(name, len(dataset), flush=True)
    with tempfile.TemporaryDirectory(dir=OUT) as directory:
        t = Path(directory)
        tempfile.tempdir = str(t)
        tsv(t / "coverage.tsv", studies)
        tsv(t / "matrices.tsv", matrices)
        tsv(t / "design46.tsv", list(gx.values()))
        make_book(t / "HiMOHub31.xlsx")
        assert {int(r["idx"]) for r in rows(t / "coverage.tsv")} == visible
        assert {r["key"] for r in rows(t / "matrices.tsv")} == {r["key"] for r in inv}
        with zipfile.ZipFile(t / "HiMOHub31.xlsx") as z:
            assert z.testzip() is None
            for i, (name, data) in enumerate(sheet_data.items(), 1):
                xml = z.read("xl/worksheets/sheet%d.xml" % i)
                assert xml.count(b"<row ") == len(data) + 1 and b"<f>" not in xml
        wb = load_workbook(t / "HiMOHub31.xlsx", read_only=True, data_only=True)
        assert wb.sheetnames == list(sheet_data)
        assert list(wb["Overview"].values)[1][1] == totals["paper"]
        assert list(wb["Assays"].values)[-1][2] == totals["visible"]
        wb.close()
        print(
            "Matrix design",
            len(gx),
            len(pairs),
            distinct(pairs, "design_id"),
            distinct(pairs, "idx"),
            total(matrices, "paired_tests"),
        )
        print(
            "Clinical groups",
            stats46["grouped"],
            "donor contrasts",
            len(contrasts),
            "gene tests",
            total(atlas, "donor_gene_tests"),
        )
        for file in ("HiMOHub31.xlsx", "coverage.tsv", "matrices.tsv", "design46.tsv"):
            (t / file).replace(OUT / file)
        tempfile.tempdir = None
    print("Validated public catalogue", OUT, flush=True)


if __name__ == "__main__":
    build()
