"""Audit the model catalogue and selected skin contrasts against local study data.

Run once with --write to populate the eight aggregate tables in a writable
build tree. Subsequent runs compare every table byte for byte. The screening
rules do not pool studies or link donors between projects.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import io
from itertools import combinations
import json
from pathlib import Path
import re
import sys
from zipfile import ZipFile
import numpy as np

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
RELEASE = ROOT / "reference_atlas/release"
POPULATION = ROOT / "program_discovery/discovery/population"
LANDSCAPE = ROOT / "cellular_landscape"
CLINICAL = ROOT / "study_models/clinical"
DONORS = ROOT / "single_cell/donors"
sys.path[:0] = [str(D.parent), str(RELEASE)]
from open_atlas import summary
import rnacatalog296

# Selected by clinical question, before opening gene result files.
PAIRS = [
    (
        "PsO",
        "c46_72_0",
        "c46_248_0",
        ("T", "DC"),
        "IL17A IFNG IL23A CXCL9 ISG15 CCL20".split(),
        "Paired baseline lesional vs non-lesional skin before index risankizumab",
        "Immune isolation vs biopsy protocols differ. No comparison of treatment response or healthy skin.",
    ),
    (
        "SSc",
        "x075_075_case",
        "x250_100_dx0105",
        ("Fibroblast", "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10"),
        "COL1A1 COL3A1 POSTN IL6 TGFB1 ISG15 CXCL9".split(),
        "Skin by diagnosis vs explicitly healthy controls. Exposure status unresolved",
        "Mixed preparations vs forearm whole skin. Batch unadjusted. No inference about untreated disease.",
    ),
]
REASONS = {
    (
        11,
        36,
    ): "RA blood models include distinct clinical subsets. Neither a common treatment window nor matching case mix established.",
    (
        42,
        67,
    ): "IPF controls differ. GSE159354 uses transplant rejection explants. A generic control label is insufficient.",
    (
        48,
        257,
    ): "Already in S300 at whole-profile level. Lesion scope and preparation need separate checks for cell-specific reuse.",
    (72, 248): "Paired baseline skin only. Review T cells and dendritic cells separately.",
    (
        75,
        250,
    ): "Case-control skin only. Check preparations, subtype keys, batch and unrecorded treatment.",
}


def tsv(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load(path):
    return json.loads(path.read_bytes())


def render(rows):
    text = io.StringIO()
    out = csv.DictWriter(text, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    return text.getvalue().encode()


def directory():
    with ZipFile(D.parent / "study217/HiMOHub_study_model_counts.zip") as z:

        def records(name):
            return list(
                csv.DictReader(
                    io.StringIO(z.read(name + ".tsv").decode("utf-8-sig")), delimiter="\t"
                )
            )

        st = records("studies")
        rows = records("expression_models")
    studies = {int(r["study_id"]): r for r in st}
    published = {r["model_key"]: r for r in rows}
    assert len(studies) == len(st) == 260 and len(rows) == len(published) == 2399
    db = summary()
    try:
        assert db.execute(
            "select count(*),sum(n),sum(cell),sum(nucleus),sum(clusters) from analysis_lineages"
        ).fetchone() == (33, 23031807, 18770949, 4260858, 258)
        totals = {
            p: (n, c, u)
            for p, n, c, u in db.execute(
                "select project,profiles,cell,nucleus from analysis_projects"
            )
        }
        assert len(totals) == 260
    finally:
        db.close()
    fitted = {r["key"]: r for r in tsv(DONORS / "models.tsv")}
    assert set(fitted) == set(published)
    keys = load(DONORS / "keys.json")
    assert len(keys) == len(set(keys)) == 2399 and set(keys) == set(published)
    positions = {k: i for i, k in enumerate(keys)}
    s300 = {r["key"] for r in rnacatalog296._catalog()[1]}
    assert len(s300) == 14 and s300 <= set(published)
    projects = load(DONORS / "catalog.json")["projects"]
    contrasts = {}
    allmodels = {}
    for i, s in studies.items():
        p = projects[str(i)]
        assert totals[s["project"]] == tuple(
            int(s[k]) for k in ("profiles", "single_cells", "nuclei")
        )
        assert p["project"] == s["project"] and p["models"] == int(s["expression_models"])
        for c in p["contrasts"]:
            cid = c["key"]
            assert c["id"] == i and c["source"] == s["source_group"] and cid not in contrasts
            assert c["models"][0]["level"] == "all"
            for m in c["models"]:
                k = m["key"]
                r, f = published[k], fitted[k]
                assert (
                    r["project"] == p["project"]
                    and int(r["study_id"]) == i
                    and r["contrast_key"] == cid == f["cid"]
                )
                assert r["population"] == m["label"] and f["cluster"] == m["cluster"]
                assert (
                    r["level"] == m["level"] == f["level"]
                    and f["adjustment"] == m["adjustment"]
                )
                assert r["design"] == ("paired" if c["paired"] else "independent") and int(
                    f["paired"]
                ) == int(c["paired"])
                assert (
                    r["modality"] == c["mode"]
                    and r["tissue"] == c["tissue"]
                    and r["group_1"] == c["case"]
                )
                assert r["group_2"] == c["ref"] or (r["group_2"], c["ref"]) == (
                    "Healthy controls",
                    "Study controls",
                )
                for target, column in [
                    ("n_case", "n_1"),
                    ("n_ref", "n_2"),
                    ("n_donors", "donors"),
                    ("profiles", "profiles"),
                ]:
                    assert (
                        int(r["model_" + column])
                        == m[target]
                        <= c[target]
                        == int(r["contrast_" + column])
                    )
                    if target != "n_donors":
                        assert int(f[target]) == m[target]
                assert m["n_donors"] == (
                    m["n_case"] if c["paired"] else m["n_case"] + m["n_ref"]
                )
                assert int(r["tested_genes"]) == m["genes"]
                assert k not in allmodels
                allmodels[k] = dict(
                    m, position=positions[k], refit=int(f["refit"]), path=r["path"]
                )
            t = allmodels[c["models"][0]["key"]]
            contrasts[cid] = dict(
                study_id=i,
                project=s["project"],
                registered_source=c["source"],
                contrast=cid,
                project_diseases=s["diseases"],
                tissue=c["tissue"],
                modality=c["mode"],
                design=published[t["key"]]["design"],
                group_1=c["case"],
                group_2=published[t["key"]]["group_2"],
                original_ref=c["ref"],
                unit="donor",
                donor_code_source=s["donor_code_source"],
                tier=c["tier"],
                contrast_donors=c["n_donors"],
                all_model=t["key"],
                all_fitted_1=t["n_case"],
                all_fitted_2=t["n_ref"],
                all_fitted_distinct=t["n_donors"],
                all_profiles=t["profiles"],
                all_adjustment=t["adjustment"],
                all_tested=t["genes"],
                cell_models=len(c["models"]) - 1,
                all_in_s300=int(t["key"] in s300),
                path=t["path"],
            )
    assert len(contrasts) == 131 and len(allmodels) == 2399
    assert Counter(m["level"] for m in allmodels.values()) == dict(
        all=131, **{"class": 703, "subtype": 1565}
    )
    return studies, contrasts, allmodels, published


def screen(contrasts):
    rows = []
    for a, b in combinations(contrasts.values(), 2):
        if any(a[k] != b[k] for k in ("group_1", "group_2", "tissue", "modality", "design")):
            continue
        pair = (a["study_id"], b["study_id"])
        if a["registered_source"] == b["registered_source"]:
            status = "shared_source"
            reason = "Same registered source. Person overlap unresolved. Do not count two independent cohorts."
        elif set(pair) <= {30, 31, 32}:
            status = "exclude"
            reason = "Visit labels in mixed autoimmune subgroups do not establish aligned treatment or separate recruitment."
        else:
            reason = REASONS[pair]
            status = {
                (72, 248): "baseline_only",
                (75, 250): "diagnosis_only",
                (48, 257): "S300",
            }.get(pair, "exclude")
        rows.append(
            dict(
                left=a["contrast"],
                right=b["contrast"],
                left_project=a["project"],
                right_project=b["project"],
                group_1=a["group_1"],
                group_2=a["group_2"],
                tissue=a["tissue"],
                modality=a["modality"],
                design=a["design"],
                same_source=int(a["registered_source"] == b["registered_source"]),
                decision=status,
                reason=reason,
            )
        )
    assert len(rows) == 13
    return rows


def geo(studies):
    wanted = {studies[i]["project"] for i in [72, 248, 75, 250, 67]}
    files = {}
    headers = defaultdict(dict)
    designs = defaultdict(set)
    with (ROOT / "source_registry/tables/manifest.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            project = r["projects"]
            if project not in wanted:
                continue
            hit = re.search("GSM[0-9]+", r["name"])
            if hit:
                files[r["file_id"]] = hit[0]
            if not r["name"].endswith("series_matrix.txt.gz"):
                continue
            with gzip.open(r["path"], "rt", errors="replace") as fp:
                samples = None
                fields = []
                for row in csv.reader(fp, delimiter="\t"):
                    if not row:
                        continue
                    if row[0] == "!series_matrix_table_begin":
                        break
                    if row[0] == "!Series_overall_design":
                        designs[project].add(row[1].lower())
                    if row[0] == "!Sample_geo_accession":
                        samples = row[1:]
                    if row[0] == "!Sample_characteristics_ch1":
                        fields.append(row[1:])
                assert samples and all(len(v) == len(samples) for v in fields)
                for j, key in enumerate(samples):
                    assert key not in headers[project]
                    headers[project][key] = {x[j].lower() for x in fields}
    for i, words in [
        (67, ["transplant rejection controls"]),
        (75, ["healthy controls", "scleroderma"]),
        (250, ["forearm", "ssc", "hc"]),
        (72, ["risankizumab", "pretreatment", "immune cells"]),
        (248, ["risankizumab", "day 0", "non-lesional"]),
    ]:
        assert all(any(w in s for s in designs[studies[i]["project"]]) for w in words)
    return files, headers


def groups(i, studies, files, headers):
    """Check the selected atlas rows, GEO linkage and arm labels within one project."""
    s = studies[i]
    project = s["project"]
    selected = np.load(RELEASE / "analysis_rows.npy", mmap_mode="r")
    assert len(selected) == 23031807
    names = load(POPULATION / "categories.json")
    raw = {
        k: np.load(POPULATION / (k + ".npy"), mmap_mode="r")
        for k in ("donor", "cluster", "archive_row", "lineage", "unit")
    }
    with np.load(DONORS.parent / "markers/data" / str(i) / "cell.npz") as f:
        cell = {
            k: f[k]
            for k in ("row", "cluster", "lineage", "modality", "unit", "tissue", "treatment")
        }
    n = int(s["profiles"])
    assert all(len(v) == n for v in cell.values())
    assert {names["modality"][j] for j in np.unique(cell["modality"])} == {"cell"}
    assert {names["tissue"][j] for j in np.unique(cell["tissue"])} == {"skin"}
    meta = load(CLINICAL / "index/registry.json")[i]["fields"]
    loc = CLINICAL / "index" / f"{i}.npz"
    if not loc.exists():
        loc = ROOT / "clinical_groups/clinical/index" / f"{i}.npz"
    with np.load(loc) as f:
        data = {
            k: f[k]
            for k in ("donor", "r_lesion", "r_visit", "disease", "r_diagnosis", "reference")
            if k in f
        }
    assert all(len(v) == n for v in data.values())

    def flag(k, v):
        return data[k] == meta[k]["labels"].index(v) + 1

    if i in (72, 248):
        first = flag("r_lesion", "Lesional")
        second = flag("r_lesion", "Non-lesional")
        baseline = flag("r_visit", "Baseline")
        codes = data["donor"].astype(str)
        assert np.all(data["donor"] > 0)
        assert np.all(first ^ second)
        spec = "Baseline before index risankizumab"
    else:
        first = flag("reference", "Case")
        second = flag("reference", "Study control")
        assert np.all(first ^ second)
        assert np.array_equal(
            first,
            flag("r_diagnosis", "SSc") if i == 75 else flag("disease", "systemic sclerosis"),
        )
        assert np.array_equal(
            second,
            flag("r_diagnosis", "Healthy control") if i == 75 else flag("disease", "healthy"),
        )
        assert not any(names["treatment"][j] for j in np.unique(cell["treatment"]))
        baseline = np.ones(n, dtype=bool)
        codes = np.empty(n, dtype=object)
        spec = "Treatment status unresolved"
    seen = 0
    used = set()
    prep = Counter()
    arms = defaultdict(set)
    for u in tsv(LANDSCAPE / "perstudy/units.tsv"):
        if int(u["id"]) != i or not int(u["keep"]):
            continue
        a, b, offset = map(int, (u["a"], u["b"], u["local"]))
        sl = slice(offset, offset + b - a)
        assert offset == seen and b - a == int(u["keep"])
        assert (
            u["scale"] == "counts"
            and u["block"] == s["source_group"]
            and u["project"] == project
        )
        assert np.array_equal(cell["row"][sl], selected[a:b]) and np.array_equal(
            raw["archive_row"][a:b], selected[a:b]
        )
        for field in ("cluster", "lineage", "unit"):
            assert np.array_equal(cell[field][sl], raw[field][a:b])
        assert {names["unit"][v] for v in np.unique(cell["unit"][sl])} == {u["unit"]}
        gsm = files[u["file_id"]]
        assert gsm not in used
        used.add(gsm)
        lab = headers[project][gsm]
        if i in (75, 250):
            donors = {names["donor"][v] for v in np.unique(raw["donor"][a:b])}
            assert len(donors) == 1 and "" not in donors
            codes[sl] = next(iter(donors))
        assert all(len(np.unique(x[sl])) == 1 for x in [codes, first, second, baseline])
        case = bool(first[offset])
        base = bool(baseline[offset])
        if i == 72:
            assert ("tissue type: ls" if case else "tissue type: nl") in lab
            assert (
                "timeline: baseline"
                if base
                else "timeline: 7 months after the first risankizumab injection"
            ) in lab
            assert base or case
            field = "Baseline LS" if case and base else "Baseline NL" if base else "Month 7 LS"
        elif i == 248:
            field = next(x for x in lab if x.startswith("disease state: "))
            assert ("non lesional" in field) == (not case) and ("baseline" in field) == base
            if not base:
                assert case
                day = "Day 3" if flag("r_visit", "Day 3")[offset] else "Day 14"
                assert day.lower() in field
            field = "Baseline LS" if case and base else "Baseline NL" if base else day + " LS"
        elif i == 75:
            field = next(x.split(": ")[1] for x in lab if x.startswith("cell type: "))
            field = ("SSc " if case else "HC ") + field
        elif i == 250:
            assert ("disease: ssc" if case else "disease: hc") in lab
            field = ("SSc " if case else "HC ") + next(
                x for x in lab if x.startswith("batch: ")
            )
        prep[field] += 1
        arms[field].add(codes[offset])
        seen += b - a
    assert n == seen
    if i == 75:
        assert len(used) == 11 and len(headers[project]) == 12
        assert prep["HC immune cells"] == prep["HC mesenchymal cells"] == 1
        assert arms["HC immune cells"] == arms["HC mesenchymal cells"]
    if i == 250:
        assert len(used) == 15 and len(prep) == 4
    if i in (72, 248):
        assert len(used) == len(headers[project])
    rows = [
        dict(
            study_id=i,
            project=project,
            geo_records=len(headers[project]),
            linked_records=len(used),
            stratum=k,
            records=v,
            local_donor_codes=len(arms[k]),
            exposure=spec,
            geo="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + project.split("/")[1],
        )
        for k, v in sorted(prep.items())
    ]
    return rows, dict(
        arm=np.where(baseline, first.astype("i1"), -1),
        codes=codes,
        cluster=np.array(names["cluster"])[cell["cluster"]],
        lineage=np.array(names["lineage"])[cell["lineage"]],
    )


def membership(cid, m, g):
    """Count eligible profiles for donors retained by the model."""
    if m["refit"]:
        path = DONORS / "models" / (m["key"] + ".donors")
        tests = DONORS / "tests"
    else:
        source = CLINICAL if cid.startswith("c46_") else LANDSCAPE / "differential"
        path = source / "matrices" / cid / (m["cluster"] + ".donors")
        tests = source / "tests"
    records = tsv(path)
    a, b = [{r["donor"] for r in records if r["group"] == v} for v in ("1", "0")]
    assert len(records) == len(a) + len(b) and (len(a), len(b), len(a | b)) == (
        m["n_case"],
        m["n_ref"],
        m["n_donors"],
    )
    assert a == b if cid.startswith("c46_") else a.isdisjoint(b)
    arm = g["arm"]
    if m["level"] == "class":
        target = g["lineage"] == m["cluster"]
    elif m["level"] == "subtype":
        target = np.isin(g["cluster"], m["cluster"].split("_"))
    else:
        target = np.ones(len(arm), dtype=bool)
    groups = []
    for v, fit in [(1, a), (0, b)]:
        counts = Counter(g["codes"][(arm == v) & target])
        assert fit <= set(counts) and min(counts[x] for x in fit) >= 20
        groups.append(sum(counts[x] for x in fit))
    assert sum(groups) == m["profiles"], (cid, m["cluster"], groups, m["profiles"])
    return groups, tests / (m["key"] + ".de.tsv.gz")


def verify_genes(m, genes, path):
    """Compare all five indexed quantities exactly with the original published test file."""
    originals = {}
    with gzip.open(path, "rt") as f:
        n = 0
        for row in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE):
            n += 1
            gene = row["gene"].upper()
            if gene in genes:
                assert gene not in originals
                originals[gene] = [
                    float(row[k]) for k in ("logFC", "CI.L", "CI.R", "P.Value", "adj.P.Val")
                ]
        assert n == m["genes"]
    tests = []
    for gene in genes:
        indexed = rnacatalog296._donor(dict(position=m["position"], url=m["path"]), gene)
        scores = [indexed[k] for k in rnacatalog296.SCORES]
        tested = gene in originals
        assert (indexed["status"] == "tested") == tested
        if tested:
            assert scores == originals[gene] and np.isfinite(scores).all()
            assert 0 <= scores[3] <= scores[4] <= 1 and scores[1] <= scores[0] <= scores[2]
        else:
            assert scores == [None] * 5
        tests.append(
            dict(
                gene=gene,
                status=indexed["status"],
                logFC=scores[0],
                CI_L=scores[1],
                CI_R=scores[2],
                P=scores[3],
                adj_P=scores[4],
                path=indexed["url"],
            )
        )
    return tests


def review(studies, contrasts, allmodels, published):
    files, headers = geo(studies)
    prep = []
    pairs = []
    fitted = []
    values = []
    for dx, l, r, wanted, genes, scope, limitation in PAIRS:
        a, b = contrasts[l], contrasts[r]
        assert (
            a["registered_source"] != b["registered_source"]
            and not a["all_in_s300"]
            and not b["all_in_s300"]
        )
        assert all(a[k] == b[k] for k in ("group_1", "group_2", "tissue", "modality", "design"))
        assert a["tissue"] == "skin" and a["modality"] == "cell"
        both = []
        for c in [a, b]:
            i = c["study_id"]
            rows, g = groups(i, studies, files, headers)
            prep += rows
            models = {
                (m["level"], m["label"]): m
                for k, m in allmodels.items()
                if published[k]["contrast_key"] == c["contrast"]
            }
            both.append(models)
            for m in models.values():
                if m["cluster"] not in ("Total", *wanted):
                    continue
                counts, tests = membership(c["contrast"], m, g)
                row = dict(
                    disease=dx,
                    study_id=i,
                    project=c["project"],
                    registered_source=c["registered_source"],
                    group_1=c["group_1"],
                    group_2=c["group_2"],
                    design=c["design"],
                    modality=c["modality"],
                    tissue=c["tissue"],
                    model=m["key"],
                    level=m["level"],
                    population=m["label"],
                    clusters=m["cluster"],
                    fitted_1=m["n_case"],
                    fitted_2=m["n_ref"],
                    distinct_donors=m["n_donors"],
                    profiles_1=counts[0],
                    profiles_2=counts[1],
                    tested_genes=m["genes"],
                    adjustment=m["adjustment"],
                    scope=scope,
                    caveat=limitation,
                    use="denominator_only" if m["level"] == "all" else "separate_study_records",
                    path=m["path"],
                )
                fitted.append(row)
                if m["level"] == "all":
                    continue
                for effect in verify_genes(m, genes, tests):
                    values.append(
                        dict(
                            disease=dx,
                            project=c["project"],
                            model=m["key"],
                            population=m["label"],
                            fitted_1=m["n_case"],
                            fitted_2=m["n_ref"],
                            design=c["design"],
                            **effect,
                        )
                    )
        for k in sorted(both[0].keys() | both[1].keys()):
            x, y = [u.get(k, {}) for u in both]
            if not x or not y:
                status = "missing_model"
            elif x["cluster"] != y["cluster"]:
                status = "different_cluster_keys"
            elif x["adjustment"] != y["adjustment"]:
                status = "different_adjustment"
            elif x["level"] == "all":
                status = "whole_preparation_mismatch"
            elif x["cluster"] in wanted:
                status = "review_separately"
            else:
                status = "not_prioritized"
            pairs.append(
                dict(
                    disease=dx,
                    left=l,
                    right=r,
                    level=k[0],
                    population=k[1],
                    left_keys=x.get("cluster", ""),
                    right_keys=y.get("cluster", ""),
                    left_model=x.get("key", ""),
                    right_model=y.get("key", ""),
                    decision=status,
                )
            )
    assert Counter(x["decision"] for x in pairs)["review_separately"] == 4
    assert len(fitted) == 12 and len(values) == 52
    return prep, pairs, fitted, values


def exclusions(contrasts):
    cases = [
        (
            "c46_72_1",
            "c46_248_1",
            "Timing",
            "Month 7 versus day 14. Different post-treatment windows.",
        ),
        (
            "c46_72_1",
            "c46_248_2",
            "Timing",
            "Month 7 versus day 3. Different post-treatment windows.",
        ),
        (
            "c46_248_1",
            "c46_248_2",
            "Shared baseline",
            "Two follow-up visits in one study are not two replication cohorts.",
        ),
        (
            "c46_72_0",
            "x257_105_dx0601",
            "Comparator and unit",
            "Within-person non-lesional skin is not healthy donor skin.",
        ),
        (
            "x075_075_case",
            "x067_067_group1",
            "Site and comparator",
            "Skin vs SSc-ILD lung. Lung controls are transplant rejection explants.",
        ),
        (
            "x049_043_case",
            "x049_044_case",
            "Modality and source",
            "Cells and nuclei under the same project cannot establish independent replication.",
        ),
        (
            "x044_019_dx0202",
            "x044_020_dx0202",
            "Tissue compartment and source",
            "Colon and colonic epithelium are different scopes of one registered source.",
        ),
        (
            "x257_105_dx0601",
            "x257_105_dx0602",
            "Diagnosis and source",
            "Different diagnoses with a shared healthy arm.",
        ),
        (
            "x045_039_group0",
            "x045_039_group1",
            "Subtype and source",
            "Distinct emphysema strata from the same study are not separate replication cohorts.",
        ),
    ]
    out = []
    for l, r, dim, reason in cases:
        a, b = contrasts[l], contrasts[r]
        out.append(
            dict(
                left=l,
                right=r,
                dimension=dim,
                left_project=a["project"],
                right_project=b["project"],
                same_source=int(a["registered_source"] == b["registered_source"]),
                reason=reason,
                left_path=a["path"],
                right_path=b["path"],
            )
        )
    return out


def main(write=False):
    if not __debug__:
        raise RuntimeError("Enable assertions for audit.")
    studies, c, m, p = directory()
    matches = screen(c)
    prep, pairs, fitted, values = review(studies, c, m, p)
    scope = Counter(x["decision"] for x in matches)
    stats = [
        (
            "named_profiles",
            sum(int(r["profiles"]) for r in studies.values()),
            "Selected rows only. 33 lineages, 258 numbered clusters.",
        ),
        ("projects", len(studies), "Includes projects without fitted donor models."),
        (
            "model_projects",
            len({x["project"] for x in c.values()}),
            "Public donor expression model projects.",
        ),
        (
            "model_sources",
            len({x["registered_source"] for x in c.values()}),
            "Registry source blocks. No claim of donor independence between blocks.",
        ),
        (
            "donor_contrasts",
            len(c),
            "Each has one all-named-profile model. Clinical eligibility can exceed fitted counts.",
        ),
        (
            "donor_models",
            len(m),
            "Includes class and named subtype models. These overlap and cannot be summed as samples.",
        ),
        (
            "depleted_all_models",
            sum(r["contrast_donors"] != r["all_fitted_distinct"] for r in c.values()),
            "Whole model distinct donors differ from contrast eligibility.",
        ),
        (
            "S300_donor_models",
            sum(x["all_in_s300"] for x in c.values()),
            "Donor component only, excludes bulk and arrays.",
        ),
        (
            "outside_S300",
            len(m) - sum(x["all_in_s300"] for x in c.values()),
            "Includes distinct populations within S300 studies. Not a count of new cohorts.",
        ),
        (
            "exact_label_pairs",
            len(matches),
            "Identical arm labels, tissue, modality and design, before clinical review. Not exhaustive.",
        ),
        (
            "same_source_among_exact",
            scope["shared_source"],
            "Registry source reuse does not establish same-person overlap.",
        ),
        (
            "clinical_examples",
            2,
            "PsO baseline paired skin and SSc skin by diagnosis. No aggregation, causal inference or treatment effect.",
        ),
        (
            "population_examples",
            4,
            "Two per diagnosis. Parent class and nested subtypes are not independent.",
        ),
        (
            "original_gene_tests",
            sum(x["status"] == "tested" for x in values),
            "Unmodified original model logFC, intervals, P and model-adjusted P. No new tests or pooling.",
        ),
        (
            "untested_examples",
            sum(x["status"] == "untested" for x in values),
            "Blank numeric fields denote no test, not zero or non-significance.",
        ),
    ]
    tables = {
        "summary.tsv": [dict(metric=a, count=b, scope=d) for a, b, d in stats],
        "contrasts.tsv": list(c.values()),
        "exact_pairs.tsv": matches,
        "other_exclusions.tsv": exclusions(c),
        "geo_design.tsv": prep,
        "population_alignment.tsv": pairs,
        "models.tsv": fitted,
        "original_results.tsv": values,
    }
    for name, rows in tables.items():
        data = render(rows)
        assert not re.search(rb"GSM[0-9]+", data)
        if write:
            (D / name).write_bytes(data)
        else:
            assert (D / name).read_bytes() == data, name
        print(name, len(rows))
    print("original_result_status", dict(Counter(x["status"] for x in values)))


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    main(arg.parse_args().write)
