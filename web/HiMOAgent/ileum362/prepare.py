"""GSE266616. Verify one terminal-ileum contrast before allowing a paired fit.
No identifiers or donor-level counts are retained outside a temporary work folder.
"""

from pathlib import Path
import argparse, csv, gzip, hashlib, io, json, os, re, subprocess, sys, tempfile
from collections import Counter, defaultdict
from itertools import combinations

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
from scipy import sparse as sp

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
S8 = ROOT / "reference_atlas"
S9 = ROOT / "program_discovery/discovery"
S27 = ROOT / "cellular_landscape"
S42 = ROOT / "clinical_groups"
S46 = ROOT / "study_models/clinical"
S67 = ROOT / "single_cell"
sys.path.insert(0, str(S8 / "release"))
from open_atlas import summary
from figure_selection import allowed_clusters

PROJECT = "GEO/GSE266616"
NAME = "GSE266616_TI_inflamed_vs_adjacent_S362"
TI = "terminal_ileum"
AC = "ascending_colon"
ARMS = ("adjacent", "inf")  # coefficient for inflamed minus adjacent
LABELS = {
    "inf": "Inflamed",
    "non": "Non-inflamed",
    "control": "Healthy control",
    "adjacent": "Adjacent to inflamed",
}
TREAT = {
    "anti_TNFalpha": "Anti-TNF",
    "anti-TNF": "Anti-TNF",
    "anti_IL12_IL23": "Anti-IL-12/23",
    "no": "No biologic recorded",
}
SOURCE = "sc_43c9f860acfa5b0d579d"
SEED = "S362 paired library order"


def load(path):
    return json.loads(path.read_bytes())


def rows(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(records):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    return f.getvalue().encode()


def encode(d):
    return (
        json.dumps(d, indent=1, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n"
    ).encode()


def inventory():
    db = summary()
    try:
        assert db.execute(
            "select count(*),sum(n),sum(cell),sum(nucleus),sum(clusters) from analysis_lineages"
        ).fetchone() == (33, 23031807, 18770949, 4260858, 258)
        assert db.execute(
            "select profiles,cell,nucleus,donor_codes from analysis_projects where project=?",
            (PROJECT,),
        ).fetchone() == (227413, 227413, 0, 49)
    finally:
        db.close()
    expected = {"new51_ileum": ("ileum", 20, 16, 139678), "new51_colon": ("colon", 17, 17, 87735)}
    for file in (
        S27 / "differential/catalog.json",
        S42 / "clinical/additional.json",
        S46 / "models.json",
        S67 / "donors/catalog.json",
    ):
        q = load(file)["projects"]
        projects = q.values() if isinstance(q, dict) else q
        contrasts = [r for p in projects if p["project"] == PROJECT for r in p["contrasts"]]
        if file in (S27 / "differential/catalog.json", S46 / "models.json"):
            assert not contrasts
            continue
        assert {r["key"] for r in contrasts} == set(expected)
        for r in contrasts:
            assert (
                r["source"] == SOURCE
                and r["case"] == "CD"
                and r["ref"] == "control"
                and not r["paired"]
            )
            assert (r["tissue"], r["n_case"], r["n_ref"], r["profiles"]) == expected[r["key"]]
            assert all(m["level"] in ("all", "class", "subtype") for m in r["models"])
    assert sum(len(r["models"]) for r in contrasts) == 60
    public = [r for r in rows(S46 / "comparisons.tsv") if r["project"] == PROJECT]
    assert len(public) == 2 and all(
        r["paired"] == "0" and r["contrast"] in expected for r in public
    )


def primary():
    gsms = {}
    files = {}
    hashes = {}
    with (ROOT / "source_registry/tables/manifest.tsv").open() as fp:
        for m in csv.DictReader(fp, delimiter="\t"):
            if PROJECT not in m["projects"].split("|"):
                continue
            if m["role"] == "processed_sample_archive":
                g = re.search(r"GSM\d+", m["name"])[0]
                assert g not in files.values() and m["file_id"] not in files
                files[m["file_id"]] = g
                continue
            assert m["name"].endswith("series_matrix.txt.gz")
            hashes[m["name"]] = hashlib.sha256(Path(m["path"]).read_bytes()).hexdigest()
            a = {}
            with gzip.open(m["path"], "rt", errors="strict") as f:
                for r in csv.reader(f, delimiter="\t"):
                    if not r:
                        continue
                    k, v = r[0], r[1:]
                    if k == "!series_matrix_table_begin":
                        break
                    if k == "!Series_overall_design":
                        assert "79 gut biopsies" in v[0] and "17" in v[0] and "32" in v[0]
                    if k == "!Sample_characteristics_ch1":
                        field = v[0].split(": ")[0]
                        assert field not in a and all(z.startswith(field + ": ") for z in v)
                        a[field] = [z.split(": ", 1)[1] for z in v]
                    if k in (
                        "!Sample_geo_accession",
                        "!Sample_platform_id",
                        "!Sample_title",
                        "!Sample_submission_date",
                        "!Sample_source_name_ch1",
                        "!Sample_organism_ch1",
                    ):
                        a[k[8:]] = v
                    if k == "!Sample_treatment_protocol_ch1":
                        assert set(v) == {"No treatment"}
            assert set(a) == set(
                "geo_accession platform_id title submission_date source_name_ch1 organism_ch1 patient condition age race history tissue".split()
            ) | {"treatment (biological)", "sample region"}
            assert len(set(map(len, a.values()))) == 1
            for j, gsm in enumerate(a["geo_accession"]):
                assert gsm not in gsms
                s = {k: v[j] for k, v in a.items()}
                dx = s["condition"]
                site = s["tissue"]
                p = s["patient"]
                region = s["sample region"]
                assert p and region in LABELS and site in (TI, AC)
                assert s["source_name_ch1"] == site and s["organism_ch1"] == "Homo sapiens"
                assert dx == ("control" if region == "control" else "CD")
                assert (s["history"] == "no_IBD") == (dx == "control")
                assert s["platform_id"] in ("GPL18573", "GPL24676")
                title = s["title"]
                suffix = ("TI" if site == TI else "AC") + {
                    "control": "",
                    "adjacent": "_ad",
                    "non": "_non",
                    "inf": "_inf",
                }[region]
                assert title.endswith(suffix)
                s.update(
                    region=region,
                    platform=s["platform_id"],
                    exposure=TREAT[s["treatment (biological)"]],
                    matches=title == p + suffix,
                )
                assert s["matches"] == (s["submission_date"] == "May 05 2024")
                if not s["matches"]:
                    assert site == AC and s["submission_date"] == "Nov 22 2024"
                gsms[gsm] = s
    assert len(hashes) == 2 and len(gsms) == 85 and set(gsms) == set(files.values())
    assert sum(s["matches"] for s in gsms.values()) == 79
    assert len({s["patient"] for s in gsms.values() if not s["matches"]}) == 6
    assert len({s["title"].split("_")[0] for s in gsms.values() if not s["matches"]}) == 3
    people = defaultdict(list)
    for s in gsms.values():
        people[s["patient"]].append(s)
    for group in people.values():
        for k in ("age", "history", "race", "condition", "treatment (biological)"):
            assert len({s[k] for s in group}) == 1
        assert len({(s["tissue"], s["region"]) for s in group}) == len(group)
    assert len(people) == 49
    return files, gsms, hashes


def match_units(files, gsms):
    names = load(S9 / "population/categories.json")
    selected = np.load(S8 / "release/analysis_rows.npy", mmap_mode="r")
    assert len(selected) == 23031807
    allowed = set(allowed_clusters())
    raw = {
        k: np.load(S9 / "population" / (k + ".npy"), mmap_mode="r")
        for k in (
            "archive_row",
            "source_index",
            "donor",
            "project",
            "cluster",
            "unit",
            "lineage",
            "scale",
            "tissue",
            "modality",
            "total",
        )
    }
    registry = load(S46 / "index/registry.json")[51]["fields"]
    path = S46 / "index/51.npz"
    if not path.is_file():
        path = S42 / "clinical/index/51.npz"
    with np.load(path) as f:
        alias = f["donor"]
        assert np.array_equal(alias, np.load(ROOT / "backend/sc30/qc/51.npz")["donor"])
        clinical = {
            k: np.array(["", *registry[k]["labels"]])[f[k]]
            for k in ("r_diagnosis", "r_lesion", "r_therapy", "tissue")
        }
    with np.load(S67 / "markers/data/51/cell.npz") as f:
        cells = {k: f[k] for k in ("row", "cluster", "unit", "lineage", "tissue", "modality")}
    seen = 0
    people = {}
    linked = set()
    used = set()
    for u in rows(S27 / "perstudy/units.tsv"):
        if u["id"] != "51":
            continue
        unit = u["unit"]
        assert u["project"] == PROJECT and u["scale"] == "counts" and u["block"] == SOURCE
        a, b, offset = map(int, (u["a"], u["b"], u["local"]))
        assert offset == seen and b - a == int(u["keep"]) > 0
        seen += b - a
        sl = slice(offset, seen)
        assert np.array_equal(cells["row"][sl], selected[a:b]) and np.array_equal(
            raw["archive_row"][a:b], selected[a:b]
        )
        for k in ("cluster", "lineage", "unit", "tissue", "modality"):
            assert np.array_equal(cells[k][sl], raw[k][a:b])

        def vals(k):
            return {names[k][j] for j in np.unique(raw[k][a:b])}

        assert vals("cluster") <= allowed and vals("unit") == {unit}
        assert (
            vals("project") == {PROJECT}
            and vals("modality") == {"cell"}
            and vals("scale") == {"counts"}
        )
        gsm = files[u["file_id"]]
        assert gsm not in linked and unit not in used
        linked.add(gsm)
        used.add(unit)
        s = gsms[gsm]
        site = "ileum" if s["tissue"] == TI else "colon"
        assert vals("tissue") == {site}
        assert set(clinical["tissue"][sl]) == {site}
        assert set(clinical["r_diagnosis"][sl]) == {s["condition"]}
        assert set(clinical["r_lesion"][sl]) == {
            {
                "adjacent": "Adjacent",
                "inf": "Inflamed",
                "control": "Control",
                "non": "Non-inflamed",
            }[s["region"]]
        }
        assert set(clinical["r_therapy"][sl]) == {
            {
                "Anti-TNF": "anti-TNF",
                "Anti-IL-12/23": "anti IL12 IL23",
                "No biologic recorded": "no",
            }[s["exposure"]]
        }
        assert len(vals("donor")) == 1 and "" not in vals("donor")
        assert alias[offset] > 0 and np.all(alias[sl] == alias[offset])
        code = next(iter(vals("donor")))
        donor = str(alias[offset])
        assert people.setdefault(s["patient"], (code, donor)) == (code, donor)
        s.update(
            n=b - a,
            code=code,
            donor=donor,
            unit=unit,
            matrix=S8 / u["matrix"],
            ix=raw["source_index"][a:b],
            totals=raw["total"][a:b],
            clusters=raw["cluster"][a:b],
        )
    assert seen == 227413 == len(alias) == len(cells["row"]) and linked == gsms.keys()
    assert (
        len(people)
        == len({v[0] for v in people.values()})
        == len({v[1] for v in people.values()})
        == 49
    )
    return names


def strata(gsms):
    ti = [s for s in gsms.values() if s["tissue"] == TI]
    assert len(ti) == 48 and sum(s["n"] for s in ti) == 139678 and all(s["matches"] for s in ti)
    group = defaultdict(dict)
    for s in ti:
        group[s["patient"]][s["region"]] = s
    assert len(group) == 36 and len([g for g in group.values() if "control" in g]) == 16
    pairs = [v for v in group.values() if all(k in v for k in ARMS)]
    assert len(pairs) == 11 and all(set(g) == set(ARMS) for g in pairs)
    # Content-derived deterministic order. Donor codes are local to GSE266616.
    pairs.sort(key=lambda v: hashlib.sha256((SEED + v["inf"]["unit"]).encode()).digest())
    for g in pairs:
        for k in (
            "platform",
            "condition",
            "patient",
            "age",
            "history",
            "race",
            "donor",
            "code",
            "exposure",
            "tissue",
        ):
            assert g["inf"][k] == g["adjacent"][k]
        assert g["inf"]["condition"] == "CD"
        assert (
            g["inf"]["geo_accession"] != g["adjacent"]["geo_accession"]
            and g["inf"]["unit"] != g["adjacent"]["unit"]
        )
    assert Counter(v["inf"]["platform"] for v in pairs) == {"GPL24676": 10, "GPL18573": 1}
    assert [sum(g[arm]["n"] for g in pairs) for arm in ARMS] == [31953, 28896]
    by_region = []
    for label in (*ARMS, "non", "control", "CD_all", "CD_paired"):
        data = (
            [g[arm] for arm in ARMS for g in pairs]
            if label == "CD_paired"
            else [
                s
                for s in ti
                if (s["condition"] == "CD" if label == "CD_all" else s["region"] == label)
            ]
        )
        for exp in ["All", *dict.fromkeys(TREAT.values())]:
            rows = [s for s in data if exp in ("All", s["exposure"])]
            if label == "control" and exp != "All":
                continue
            by_region.append(
                dict(
                    site="Terminal ileum",
                    group=LABELS.get(label, label),
                    exposure=exp,
                    records=len(rows),
                    donors=len({s["patient"] for s in rows}),
                    named_profiles=sum(s["n"] for s in rows),
                )
            )
    by_pair = []
    for a, b in combinations(("inf", "adjacent", "non"), 2):
        for exp in ["All", *dict.fromkeys(TREAT.values())]:
            data = [s for s in ti if exp in ("All", s["exposure"])]
            aa, bb = ({s["patient"]: s for s in data if s["region"] == r} for r in (a, b))
            same = set(aa) & set(bb)
            by_pair.append(
                dict(
                    site="Terminal ileum",
                    first=LABELS[a],
                    second=LABELS[b],
                    exposure=exp,
                    first_donors=len(aa),
                    second_donors=len(bb),
                    paired_donors=len(same),
                    first_only=len(aa) - len(same),
                    second_only=len(bb) - len(same),
                    paired_profiles_1=sum(aa[p]["n"] for p in same),
                    paired_profiles_2=sum(bb[p]["n"] for p in same),
                )
            )
    assert [r["paired_donors"] for r in by_pair if r["exposure"] == "All"] == [11, 0, 1]
    return pairs, by_region, by_pair


def read_library(s, names, genes):
    key = s["unit"]
    ix = s["ix"]
    assert len(ix) == s["n"] == len(np.unique(ix)) and ix.min() >= 0
    assert s["matrix"].is_file()
    x = sp.load_npz(s["matrix"]).tocsr()
    assert np.issubdtype(x.dtype, np.integer) and ix.max() < x.shape[0]
    # Restrict to selected rows before accessing any values for aggregation.
    z = x[ix]
    del x
    assert z.data.min() >= 0 and np.array_equal(z.sum(axis=1, dtype="i8").A1, s["totals"])
    mapping = np.load(S8 / "core/units" / key / "genes.npy")
    assert z.shape[1] == len(mapping)
    good = np.flatnonzero(mapping >= 0)
    assert mapping[good].max() < len(genes)
    coverage = np.zeros(len(genes), dtype=bool)
    coverage[mapping[good]] = True
    summed = z.sum(axis=0, dtype="i8").A1
    counts = np.zeros(len(genes), dtype="i8")
    np.add.at(counts, mapping[good], summed[good])
    block = S9 / "pseudobulk" / key
    original = sp.load_npz(str(block) + ".npz")
    meta = rows(Path(str(block) + ".tsv"))
    assert all(
        r["project"] == PROJECT
        and r["modality"] == "cell"
        and r["unit"] == key
        and r["donor"] == s["code"]
        and r["scale"] == "counts"
        and r["block"] == SOURCE
        and r["tissue"] == "ileum"
        and int(r["unit_row"]) == j
        for j, r in enumerate(meta)
    )
    bycluster = Counter()
    for r in meta:
        bycluster[r["cluster"]] += int(r["n"])
    assert bycluster == Counter(names["cluster"][v] for v in s["clusters"])
    assert sum(float(r["total"]) for r in meta) == summed.sum()
    assert original.shape == (len(meta), len(genes)) and np.issubdtype(original.dtype, np.integer)
    assert np.array_equal(counts, original.sum(axis=0, dtype="i8").A1)
    return counts, coverage


def verify_counts(pairs, names):
    labels = np.array([s["gene"] for s in rows(S8 / "core/genes.tsv")])
    assert len(labels) == len(set(labels)) == 25870 and len(set(np.char.upper(labels))) == len(
        labels
    )
    full = S42 / "newde/matrices/new51_ileum"
    basegenes = np.array([s["gene"] for s in rows(full / "genes.tsv")])
    mask = np.isin(labels, basegenes)
    assert np.array_equal(labels[mask], basegenes)
    basecounts = np.fromfile(full / "Total.bin", dtype="<i4").reshape(36, len(basegenes))
    base = {
        s["donor"]: basecounts[j]
        for j, s in enumerate(rows(full / "Total.donors"))
        if s["group"] == "1"
    }
    assert len(base) == 20
    cov = np.ones(len(labels), bool)
    arrays = []
    qc = []
    for j, pair in enumerate(pairs):
        for g, arm in enumerate(ARMS):
            s = pair[arm]
            counts, covered = read_library(s, names, labels)
            assert np.all(counts >= 0) and counts.max() < 2**31 and counts.sum() >= 10000
            arrays.append(counts)
            cov &= covered
            qc.append(
                dict(
                    pair=j + 1,
                    group=g,
                    region=LABELS[arm],
                    profiles=s["n"],
                    mapped_genes=int(covered.sum()),
                )
            )
        assert np.array_equal((arrays[-2] + arrays[-1])[mask], base[pair["inf"]["donor"]])
    assert np.all(cov[mask]) and int(cov.sum()) > 0
    matrix = np.asarray(arrays, dtype="<i4")[:, cov]
    assert min(matrix.sum(1)) >= 10000 and min(s["profiles"] for s in qc) >= 20 and len(pairs) >= 5
    for r, v in zip(qc, matrix.sum(1)):
        r["depth"] = int(v)
    return labels, cov, matrix, qc


def metadata(gsms, pairs):
    ileum = [s for s in gsms.values() if s["tissue"] == TI]
    pair_records = [s for group in pairs for s in group.values()]
    assert len(pair_records) == 22 and all(s["matches"] for s in pair_records)

    def observed(s, k):
        return s[k].strip().casefold() not in ("", "na", "n/a", "unknown", "missing")

    keys = {
        "condition": "Diagnosis, not disease activity or treatment response",
        "sample region": "Endoscopic region category only, no ordinal severity assumption",
        "treatment (biological)": "Reported biologic exposure. The no label cannot establish treatment-naive disease",
        "history": "Reported disease location history, not a severity scale",
        "age": "Within-donor consistency check, not modeled separately",
        "race": "Contains unknown entries, not modeled",
        "platform": "Ten pairs on GPL24676 and one on GPL18573, no mixed-platform pair",
    }
    rows = []
    for k, usage in keys.items():
        ti = [s for s in ileum if observed(s, k)]
        pr = [s for s in pair_records if observed(s, k)]
        rows.append(
            dict(
                field=k,
                ileum_records=len(ti),
                ileum_donors=len({s["patient"] for s in ti}),
                paired_records=len(pr),
                paired_donors=len({s["patient"] for s in pr}),
                pairs_with_different_values=sum(g["inf"][k] != g["adjacent"][k] for g in pairs),
                evidence=usage,
            )
        )
    # primary() asserts the complete list of characteristic fields in both headers.
    for k in [
        "Numeric endoscopic score",
        "Histology grade",
        "Visit or treatment time",
        "Biologic response",
        "Sex",
    ]:
        rows.append(
            dict(
                field=k,
                ileum_records=0,
                ileum_donors=0,
                paired_records=0,
                paired_donors=0,
                pairs_with_different_values="",
                evidence="Not in the two archived GEO sample characteristic tables",
            )
        )
    return rows


def audit():
    inventory()
    files, gsms, hashes = primary()
    names = match_units(files, gsms)
    pairs, byregion, bypair = strata(gsms)
    genes, cov, mat, qc = verify_counts(pairs, names)
    summary = dict(
        study=PROJECT,
        source=SOURCE,
        study_id=51,
        model=NAME,
        site="Terminal ileum",
        population="All named profiles",
        original_series="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE266616",
        geo_headers_sha256=hashes,
        geo_design_biopsies=79,
        geo_records=85,
        title_mismatch_records_in_ascending_colon=6,
        title_mismatch_records_in_terminal_ileum=0,
        geo_first_79="2024-05-05",
        geo_additional_6="2024-11-22",
        project_named_profiles=227413,
        ileum_records=48,
        ileum_named_profiles=139678,
        existing_models=["new51_ileum__Total", "new51_colon__Total"],
        existing_paired_region_model=False,
        paired_donors=11,
        profiles_1=28896,
        profiles_2=31953,
        named_profiles=60849,
        control_donors_used=0,
        pair_platforms=dict(Counter(g["inf"]["platform"] for g in pairs)),
        pair_exposure=dict(Counter(g["inf"]["exposure"] for g in pairs)),
        same_platform_pairs=11,
        raw_integer_matches_is_discovery=22,
        sum_by_donor_matches_original_cd_arm=11,
        eligibility_minimum_donor_arm_profiles=20,
        eligibility_minimum_donor_arm_counts=10000,
        min_profiles=min(r["profiles"] for r in qc),
        max_profiles=max(r["profiles"] for r in qc),
        min_depth=min(r["depth"] for r in qc),
        max_depth=max(r["depth"] for r in qc),
        index_genes=len(genes),
        jointly_measured=int(cov.sum()),
        input_counts_sha256=hashlib.sha256(mat.tobytes()).hexdigest(),
    )
    artifacts = {
        "audit362.json": encode(summary),
        "region362.tsv": table(byregion),
        "pairing362.tsv": table(bypair),
        "metadata362.tsv": table(metadata(gsms, pairs)),
    }
    return genes, cov, mat, qc, artifacts


def fit(genes, cov, mat, qc):
    # Only anonymous pairing ordinals and counts enter R. No patient identifiers.
    with tempfile.TemporaryDirectory(prefix="private_", dir=D) as tmp:
        work = Path(tmp)
        env = {**os.environ, "TMPDIR": tmp, "R_USER": tmp}
        (work / "qc.tsv").write_bytes(table(qc))
        (work / "genes.txt").write_text("".join(g + "\n" for g in genes[cov]))
        mat.tofile(work / "matrix.bin")
        subprocess.run(["Rscript", "--vanilla", str(D / "paired.R")], cwd=tmp, env=env, check=True)
        meta = rows(work / "fit.tsv")[0]
        tests = rows(work / "tested.tsv")
        excluded = set((work / "filtered.txt").read_text().splitlines())
        assert len(excluded) == int(meta["filtered"])
        indexed = {r["gene"]: r for r in tests}
        assert len(indexed) == len(tests) == int(meta["tested"])
        assert not set(indexed) & excluded and set(indexed) | excluded == set(genes[cov])
        assert all(
            float(t["lo"]) <= float(t["effect"]) <= float(t["hi"])
            and 0 <= float(t["p"]) <= float(t["q"]) <= 1
            for t in tests
        )
        # All 25,870 index rows. Missing numeric values are empty, never zero.
        complete = []
        for g in genes:
            if g in indexed:
                continue
            reason = "filtered_by_expression" if g in excluded else "outside_common_measurements"
            complete.append(dict(gene=g, reason=reason))
        info = {
            k: v if k in ("r", "limma", "edgeR") else int(v) if v.isnumeric() else float(v)
            for k, v in meta.items()
        }
        info.update(
            model=NAME,
            effect="Inflamed minus adjacent to inflamed",
            scale="log2 fold change",
            paired=True,
            adjustment="Donor fixed effects",
            tested_unit="donors",
            measurement="RNA pseudobulk counts",
            workflow="edgeR filterByExpr and TMM, limma-voom with empirical Bayes moderation",
            correction="BH within the paired model",
            ci=0.95,
            all_named_profiles=True,
            missing_common_measurements=int((~cov).sum()),
            status="exploratory",
            paired_donors=11,
            sign_counts="Within-pair direction of normalized logCPM differences before weighting",
        )
        return {
            "model362.json": encode(info),
            "pair_logcpm362.bin": (work / "pairs.bin").read_bytes(),
            "tests362.tsv.gz": gzip.compress(table(tests), compresslevel=6, mtime=0),
            "missing362.tsv.gz": gzip.compress(table(complete), compresslevel=6, mtime=0),
        }


def main():
    if not __debug__:
        raise RuntimeError("The study audit requires assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument(
        "--fit", action="store_true", help="Reproduce the single paired exploratory contrast"
    )
    args = parser.parse_args()
    genes, cov, mat, qc, artifacts = audit()
    print(
        "Passed 22 integer profiles-by-gene sums and 11 donor sums. Complete pairs 11. Common features",
        int(cov.sum()),
        flush=True,
    )
    if args.fit:
        artifacts.update(fit(genes, cov, mat, qc))
    for name, data in artifacts.items():
        if args.write:
            (D / name).write_bytes(data)
        if name.endswith(".gz"):
            assert gzip.decompress((D / name).read_bytes()) == gzip.decompress(data)
        else:
            assert (D / name).read_bytes() == data
        print(name, hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
