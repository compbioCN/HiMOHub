"""Rebuild the six public source examples from the frozen HiMOHub matrices.

Run python -B site_templates/build_sources50.py [--out NEW_DIRECTORY]
Without arguments this creates a unique subdirectory alongside this file.
An explicit destination must be new. Existing examples are never overwritten.
Requires NumPy and the local backend, matrix catalog, study model and workspace study releases.
"""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MULTI = ROOT / "backend/multi31/mat"
BULK = ROOT / "backend/bulk31/sources"
GROUPS = ROOT / "matrix_workspace/groups"


def read(file):
    return json.loads(file.read_text(encoding="utf-8"))


def tsv(file, header, rows):
    with file.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def build(out=None):
    if out is None:
        out = Path(tempfile.mkdtemp(dir=HERE, prefix="rebuilt_samples_"))
    else:
        out = Path(out).expanduser().resolve()
        out.mkdir(mode=0o700, parents=True, exist_ok=False)
    print("New output directory", out)
    records = read(ROOT / "matrix_catalog/matrix/groups.json")
    for key, donors in read(ROOT / "study_models/donor_overlay.json").items():
        records[key]["donors"] = donors
    for key, patch in read(GROUPS / "overlay.json").items():
        records[key].update(patch)
    catalog = {r["idx"]: r for r in read(ROOT / "backend/index/catalog.json")["rows"]}
    info = {}
    notes = [
        "# Public examples for local analysis",
        "Each matrix has features in rows and matching sample codes across columns. "
        "Use its companion group table for a two-group comparison. The optional donor column "
        "links repeated measurements of the same participant. Identifiers are assigned anew "
        "within each example and have no meaning across files.",
        "These teaching examples use selected records from public studies. The displayed tests "
        "apply to the files here. The full studies can use different populations, feature "
        "filters, covariate adjustments or test families. Missing measurements are marked NA.",
    ]

    def save(
        kind,
        key,
        title,
        accession,
        description,
        unit,
        feature_type,
        names,
        values,
        arms,
        explanation,
        *,
        donors=True,
        paired=False,
    ):
        r = records[key]
        ids = r.get("donors") or []
        groups = []
        lookup = {}
        cols = []
        for name, indices in arms.items():
            for j in indices:
                assert 1 <= j <= r["n"]
                cols.append(j - 1)
                entry = [f"S{len(cols):03d}", name]
                if donors:
                    assert ids[j - 1]
                    code = lookup.setdefault(ids[j - 1], f"D{len(lookup) + 1:03d}")
                    entry.append(code)
                groups.append(entry)
        assert len(cols) == len(set(cols))
        assert len(arms) == 2 and min(map(len, arms.values())) >= 3
        if donors:
            assert len({(g, d) for _, g, d in groups}) == len(groups)
            assert set(Counter(d for _, _, d in groups).values()) == {2 if paired else 1}
        assert values.shape == (len(names), r["n"])
        assert len(set(names)) == len(names)
        assert all(s and len(s) <= 200 and s.strip() == s and s[0] not in "=+@-" for s in names)
        selected = values[:, cols]
        integer = kind in ("counts", "microbe")
        if integer:
            assert np.isfinite(selected).all() and (selected >= 0).all()
            assert (selected == np.rint(selected)).all() and (selected.sum(axis=0) > 0).all()
        if kind == "beta":
            assert np.nanmin(selected) >= 0 and np.nanmax(selected) <= 1
        assert not np.isinf(selected).any()
        assert np.isfinite(selected).any(axis=0).all()

        def stringify(row):
            if integer:
                return [str(int(v)) for v in row]
            return [format(v, ".9g") if np.isfinite(v) else "NA" for v in row]

        tsv(
            out / f"{kind}.tsv",
            [feature_type] + [g[0] for g in groups],
            ([n, *stringify(row)] for n, row in zip(names, selected)),
        )
        tsv(out / f"{kind}-groups.tsv", ["sample", "group"] + (["donor"] if donors else []), groups)
        entry = catalog[r["idx"]]
        info[kind] = dict(
            title=title,
            accession=accession,
            idx=r["idx"],
            description=description,
            synthetic=False,
            unit=unit,
        )
        sizes = " and ".join(f"{g} (n = {len(v)})" for g, v in arms.items())
        notes.extend(
            [
                f"## {title}",
                f"[{accession}]({entry['url']}) · {key} · {kind}.tsv",
                f"The matrix contains {len(names):,} features for {sizes}. {explanation}",
            ]
        )
        print(kind, entry["idx"], selected.shape, sizes)

    def matrix(key):
        src = MULTI / key
        return (
            (src / "names.txt").read_text().splitlines(),
            np.load(src / "matrix.npy", allow_pickle=False, mmap_mode="r"),
        )

    key = "m419_3b920d329531"
    r = records[key]
    x = np.load(BULK / (key + ".npy"), allow_pickle=False, mmap_mode="r")
    pairs = [s.split("\t") for s in (BULK / (key + ".txt")).read_text().splitlines()]
    names = [symbol.upper() or f"ENTREZ_{uid}" for uid, symbol in pairs]
    assert len(names) == 39376
    groups = r["fields"]["Study contrast br77"]
    save(
        "counts",
        key,
        "Paired T cell populations in lupus",
        "GSE109843",
        "10 paired donors · 20 RNA libraries",
        "Gene counts",
        "Gene",
        names,
        x,
        {"PD1POS": groups["SLE PD1POS"], "Tfh": groups["SLE Tfh"]},
        "GEO dataset 2 contains two blood T cell populations from each donor with systemic lupus "
        "erythematosus. The deposited NCBI count matrix retains every row, including zero counts. "
        "ENTREZ_ prefixes identify unmapped gene IDs. The browser computes log₂(CPM + 1) with "
        "the full library as denominator and uses the paired design.",
        paired=True,
    )

    key = "1794_main"
    names, x = matrix(key)
    r = records[key]
    occurrences = Counter(r["donors"])
    arms = {
        g: [i for i in r["fields"]["Disease"][g] if occurrences[r["donors"][i - 1]] == 1]
        for g in ["Crohn's disease", "non-IBD"]
    }
    assert list(map(len, arms.values())) == [134, 34]
    save(
        "protein",
        key,
        "Serum proteins in Crohn’s disease",
        "IBDome",
        "92 Olink proteins · 168 donors",
        "Olink NPX",
        "Protein",
        names,
        x,
        arms,
        "Only donors with a single Olink sample were included. The comparison group has no IBD "
        "diagnosis and may have other conditions. The source NPX values are already on a log₂ scale. "
        "No extra transformation was applied.",
    )

    key = "1979_s67aaf127d"
    names, x = matrix(key)
    arms = records[key]["fields"]["Cell type"]
    assert list(map(len, arms.values())) == [20, 20]
    panel = np.array([i for i, name in enumerate(names) if name.startswith("cg")])
    panel = panel[np.linspace(0, len(panel) - 1, 2000, dtype=int)]
    save(
        "beta",
        key,
        "Duodenal epithelium and leukocytes",
        "GSE84743",
        "2,000 CpG probes · 20 paired donors",
        "Methylation β",
        "CpG",
        [names[i] for i in panel],
        x[panel],
        arms,
        "Sorted epithelial and leukocyte fractions from the same biopsy are paired by donor. "
        "The example pools disease and control specimens to compare fractions. Whole biopsies "
        "are excluded. The panel consists of 2,000 evenly spaced cg probe IDs in matrix order, "
        "selected without using group differences. Multiple testing correction applies to this panel.",
        paired=True,
    )

    key = "3133_m5051ddf71"
    names, x = matrix(key)
    g = records[key]["fields"]["Study group"]
    arms = {"Ulcerative colitis": g["Type:Ulcerative Colitis"], "Control": g["Type:Control"]}
    idx = [i - 1 for arm in arms.values() for i in arm]
    observed = np.isfinite(x[:, idx]).any(axis=1)
    assert len(names) == 311 and observed.sum() == 309
    names = [name for name, keep in zip(names, observed) if keep]
    assert np.nanmin(x) > 0
    y = np.log2(x[observed])
    y -= np.nanmedian(y, axis=0, keepdims=True)
    save(
        "metabolite",
        key,
        "Serum metabolites in ulcerative colitis",
        "ST000899",
        "309 metabolites · 40 samples",
        "Median-centered log₂ area",
        "Metabolite",
        names,
        y,
        arms,
        "Metabolomics Workbench assay AN001464 contains negative-mode peak areas. Two features "
        "with missing values in all 40 specimens were omitted. Each sample "
        "was log₂ transformed and centered on its median across measured metabolites. "
        "The group table uses specimens because independent donor identifiers are unavailable.",
        donors=False,
    )

    key = "3148_genus"
    names, x = matrix(key)
    r = records[key]
    regions, months = read(GROUPS / "covariates.json")[key]["Disease"]
    arms = {
        g: [j for j in cols if months[j - 1] == "2015.12" and regions[j - 1] == "Beijing"]
        for g, cols in r["fields"]["Disease · Beijing"].items()
    }
    assert list(map(len, arms.values())) == [112, 44]
    save(
        "microbe",
        key,
        "Gut microbiota in rheumatoid arthritis",
        "CRA003232",
        "410 genera · 156 stool samples",
        "16S counts",
        "Genus",
        names,
        x,
        arms,
        "All RA and healthy samples from Beijing in December 2015 were selected to keep the "
        "region and month of collection fixed. Sample IDs are the analysis units. All genera are "
        "retained. The browser centers log₂(count + 0.5) across this panel for each sample. "
        "The complete study analysis uses a prevalence filter and adjusts for covariates.",
        donors=False,
    )

    key = "1829_main"
    names, x = matrix(key)
    g = records[key]["fields"]["Disease"]
    assert np.nanmin(x) >= 0 and np.nanmax(x) <= 100
    save(
        "other",
        key,
        "Immune cell frequencies in Still’s disease",
        "ImmunAID",
        "208 flow cytometry measures · 92 donors",
        "Cell frequency (%)",
        "Population",
        names,
        x,
        {k: g[k] for k in ["Still's disease", "Healthy"]},
        "ImmunAID supplementary spreadsheet 3 reports flow cytometry populations as percentages "
        "within their respective parent gates. The disease comparison includes all treatment groups. "
        "No further transformation was applied.",
    )

    with (out / "info.json").open("x", encoding="utf-8") as fp:
        fp.write(json.dumps(info, ensure_ascii=False, indent=2) + "\n")
    with (out / "README.md").open("x", encoding="utf-8") as fp:
        fp.write("\n\n".join(notes) + "\n")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="New output directory")
    try:
        build(parser.parse_args().out)
    except FileExistsError as e:
        parser.error(f"Existing path protected. Select a new path instead of {e.filename}.")
