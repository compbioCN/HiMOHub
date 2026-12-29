"""Independently verify a single original cohort within reference atlas study 44."""

from pathlib import Path
import csv, gzip, json, hashlib, re, sys
from collections import Counter, defaultdict
import h5py, openpyxl, numpy as np
from scipy import sparse as sp
from scipy.io import mmread
from threadpoolctl import threadpool_limits

if __package__:
    from . import signals as S
else:
    import signals as S
D = Path(__file__).resolve().parent
HCA = "HCA/504e0cee-1688-40fa-b936-361c4a831f87"
CELLS = "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b"
CASE = "Ileal Involved"
REF = "Ileal Uninvolved"
LABELS = {
    CASE: ("Inflamed", "Crohn disease", "crohns_disease"),
    REF: ("Neighbouring_inflamed", "normal", "control"),
}
TAGS = [
    "sample_category",
    "sample_type",
    "sample_retrieval",
    "study",
    "donor_disease",
    "sampleID",
    "sourceID",
    "tissue_fraction",
    "cell_sorting",
    "cell_fraction_unified",
    "donorID_unified",
    "organ_unified",
    "control_vs_disease",
    "assay",
]


def study():
    raw = next(r for r in S.rows(S.P1 / "studies.tsv") if r["project"] == HCA)
    assert "GSE134809" in raw["aliases"] and HCA not in S.IDS
    assert S.PROJECTS[44] == CELLS
    assert all(i == 44 or S.project_key(i) != S.project_key(44) for i in S.PROJECTS)
    assert not any("GSE134809" in str(r) for r in S.STUDY.values())
    with (S.P1 / "manifest.tsv").open() as f:
        files = [r for r in csv.DictReader(f, delimiter="\t") if HCA in r["projects"].split("|")]
    (path,) = [Path(r["path"]) for r in files if r["name"].endswith(".xlsx")]
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)

    def rows(k):
        return list(book[k].values)[5:]

    (paper,) = rows("Project - Publications")
    assert paper[2] == "10.1016/j.cell.2019.08.008" and str(paper[3]) == "31474370"
    collection = {r[1]: r for r in rows("Collection protocol")}
    donors = {r[1]: r for r in rows("Donor organism")}
    specimens = {r[1]: r for r in rows("Specimen from organism")}
    libraries = {r[1]: r[2] for r in rows("Library preparation protocol")}
    analysis = {r[1]: r for r in rows("Analysis file")}
    extra = {r["name"]: r for r in files if r["name"] in analysis}
    assert len(analysis) == len(extra) == 93
    by_sample = defaultdict(dict)
    for name, row in analysis.items():
        assert row[3] == "GEO"
        code = name.split("_")[0]
        kind = name.split("_")[-1].split(".")[0]
        by_sample[code][kind] = row
    assert len(by_sample) == 31
    info = {}
    people = defaultdict(set)
    excluded = 0
    for row in rows("Cell suspension"):
        gsm = row[2]
        part = specimens[row[19]]
        assert part[0] == row[20] and donors[part[24]][0] == part[25]
        if row[9] == "peripheral blood mononuclear cell":
            excluded += 1
            continue
        assert (
            row[9] == "lamina propria cell"
            and part[11] == "ileum"
            and part[14] == "ileal Crohn's disease"
        )
        procedure = collection[part[22]]
        assert procedure[4] == "surgical resection" and "1st surgical resection" in procedure[3]
        region = row[3].rsplit(" ", 1)[0]
        assert region in LABELS
        components = by_sample[gsm]
        assert set(components) == {"matrix", "genes", "barcodes"}
        assert all(v[15] == row[1] and v[16] == row[0] for v in components.values())
        (prep,) = {v[11] for v in components.values()}
        chemistry = libraries[prep].split(" ")[1]
        assert chemistry in ("v1", "v2")
        people[part[24]].add((part[1], chemistry, region))
        info[gsm] = dict(
            chemistry=chemistry,
            region=region,
            donor=part[24],
            specimen=part[1],
            files={k: Path(extra[v[1]]["path"]) for k, v in components.items()},
        )
    assert len(people) == 11 and len(info) == 22 and excluded == 9
    for v in people.values():
        assert {r[2] for r in v} == set(LABELS) and len({(r[0], r[1]) for r in v}) == 1
    assert set(info).isdisjoint(S.series(51)[1])
    return info, hashlib.sha256(path.read_bytes()).hexdigest()


def data():
    info, digest = study()
    d, context = S.h5ad(44, TAGS)
    assert "10.1038/s41586-024-07571-1" in context["citation"]
    use = d["study"] == "Martin2019"
    assert use.sum() == 50962 and set(d["sampleID"][use]) == set(info)
    for field, expected in dict(
        sourceID="GSE134809",
        donor_disease="CD",
        sample_type="Live_resection",
        sample_retrieval="Surgery",
        organ_unified="ileum",
        tissue="ileum",
        tissue_fraction="Mucosa",
        cell_sorting="MACS",
        cell_fraction_unified="Live_MACS",
    ).items():
        assert set(d[field][use]) == {expected}
    donor = S.selected_ids(44, "donor")
    identities = set()
    for gsm, g in info.items():
        ok = use & (d["sampleID"] == gsm)
        values = tuple(
            next(iter(set(d[k][ok]))) for k in ("sample_category", "disease", "control_vs_disease")
        )
        assert values == LABELS[g["region"]], (gsm, g["region"], values)
        assert all(
            len(set(d[k][ok])) == 1
            for k in (
                "sample_category",
                "disease",
                "control_vs_disease",
                "donor_id",
                "donorID_unified",
                "assay",
            )
        )
        assert set(d["assay"][ok]) == {"10x 3' " + g["chemistry"]}
        identities.update(
            zip([g["donor"]] * sum(ok), d["donor_id"][ok], d["donorID_unified"][ok], donor[ok])
        )
        g["n"] = int(ok.sum())
    assert len(identities) == 11 and all(len(set(vals)) == 11 for vals in zip(*identities))
    return info, d, use, digest


def raw_inputs():
    info, d, use, digest = data()
    crossrows = S.orig_rows(44)
    (file,) = S.files(44).values()
    with h5py.File(file["path"], "r") as h:
        var = h["raw/var"]
        ensembl = var[var.attrs["_index"]].asstr()[:]
        assert len(set(ensembl)) == len(ensembl) == 18370
        names = var["feature_name/categories"].asstr()[:][var["feature_name/codes"][:]]
        codes = h["obs/index"].asstr()[:][crossrows[use]]
    assert len(set(codes)) == 50962
    assert all(x.endswith("-" + g) for x, g in zip(codes, d["sampleID"][use]))
    for gsm, meta in info.items():
        meta["barcodes"] = [s.rsplit("-", 1)[0] + "-1" for s in codes[d["sampleID"][use] == gsm]]
    offset = 0
    mapping = None
    blocks = []
    verified = np.zeros((11, 25870), dtype="i8")
    key = S.selected_ids(44, "donor")
    dn = sorted(set(key[use]))
    original = np.zeros_like(verified)
    totals = S.selected_ids(44, "total")
    for u in S.UNITS[44]:
        start, end = int(u["a"]), int(u["b"])
        assert u["scale"] == "counts" and u["file_id"] == file["file_id"]
        sl = slice(offset, offset + end - start)
        offset += end - start
        take = use[sl]
        if not take.any():
            continue
        matrix = S.S8 / u["matrix"]
        assert S.load(matrix.parent / "meta.json")["layer"] == "raw/X"
        assert list(names) == [r["gene"] for r in S.rows(matrix.parent / "genes.tsv")]
        ix = S.RAW["source_index"][start:end][take]
        m = sp.load_npz(matrix).tocsr()[ix]
        assert m.data.min() >= 0 and np.all(m.data == np.rint(m.data))
        m = m.astype("i8")
        assert np.array_equal(m.sum(axis=1).A1, totals[sl][take])
        blocks.append(m)
        # Exact check against every selected donor's archived pseudobulk per unit.
        path = S.S9 / "pseudobulk" / u["unit"]
        src = sp.load_npz(str(path) + ".npz")
        details = S.rows(Path(str(path) + ".tsv"))
        for j, code in enumerate(dn):
            wi = key[sl][take] == code
            rows = [r for r in details if r["donor"] == S.NAMES["donor"][code]]
            assert sum(int(r["n"]) for r in rows) == int(wi.sum())
            if rows:
                original[j] += src[[int(r["unit_row"]) for r in rows]].sum(0).A1.astype("i8")
        cols = np.load(S.S8 / "core/units" / u["unit"] / "genes.npy")
        if mapping is None:
            mapping = cols
        assert np.array_equal(mapping, cols)
    matrix = sp.vstack(blocks, format="csr")
    assert offset == len(use) and matrix.shape == (50962, 18370)
    labels = np.array([r["gene"] for r in S.rows(S.S8 / "core/genes.tsv")])
    valid = np.flatnonzero(mapping >= 0)
    collapse = sp.csr_matrix(
        (np.ones(len(valid), "i8"), (valid, mapping[valid])), shape=(matrix.shape[1], len(labels))
    )
    raw = matrix @ collapse
    assert np.all(raw.sum(1).A1 > 0)
    for j, code in enumerate(dn):
        verified[j] = raw[key[use] == code].sum(0).A1
    assert np.array_equal(original, verified)
    common = np.zeros(len(labels), bool)
    common[mapping[valid]] = True
    assert set(("IL1B", "S100A8", "S100A9")) <= set(labels[common])
    summary = []
    sums = []
    people = sorted(
        (
            sorted(k for k, w in info.items() if w["donor"] == p)
            for p in set(v["donor"] for v in info.values())
        )
    )
    for pid, ids in enumerate(people, start=1):
        assert len(ids) == 2
        for gsm in sorted(ids, key=lambda k: info[k]["region"] == CASE):
            g = info[gsm]
            sel = d["sampleID"][use] == gsm
            x = raw[sel].sum(0).A1
            sums.append(x[common])
            size = int(x.sum())
            assert g["n"] == sel.sum() and g["n"] >= 20 and size >= 10000
            summary.append(
                dict(
                    pair=f"M{pid:02d}",
                    sample=gsm,
                    region=g["region"],
                    profiles=g["n"],
                    counts=size,
                    chemistry=g["chemistry"],
                    mapped_genes=int(common.sum()),
                    panel=int(len(ensembl)),
                )
            )
    return (
        info,
        summary,
        ensembl,
        matrix,
        d["sampleID"][use],
        digest,
        (labels, common, np.array(sums), mapping),
    )


def compare_library(info, g, t, genes, raw, labels):
    ref = raw[labels == g]
    files = info[g]["files"]
    with gzip.open(files["genes"], "rt") as f:
        features = [r.split("\t")[0] for r in f]
    assert len(features) == len(set(features))
    by_name = {x: i for i, x in enumerate(features)}
    v = np.array([by_name.get(k, -1) for k in genes])
    common = v >= 0
    wanted = set(info[g]["barcodes"]) | set(info[t]["barcodes"])
    with gzip.open(files["barcodes"], "rt") as f:
        ix = {code: j for j, line in enumerate(f) if (code := line.strip()) in wanted}
    assert wanted == ix.keys()
    with threadpool_limits(limits=3):
        mat = mmread(files["matrix"], spmatrix=True).tocsc()
    measures = {}
    for condition, q in [("own", g), ("opposite", t)]:
        keep = [ix[c] for c in info[q]["barcodes"]]
        data = mat[:, keep].T.tocsr()
        assert data.shape == (len(keep), len(features)) and data.data.min() >= 0
        a = raw[labels == q][:, common]
        b = data[:, v[common]]
        if q == g:
            counts = b.sum(0).A1
        cos = a.multiply(b).sum(1).A1 / np.maximum(
            1, np.sqrt(a.multiply(a).sum(1).A1 * b.multiply(b).sum(1).A1)
        )
        measures[condition + "_r"] = float(np.corrcoef(a.sum(1).A1, b.sum(1).A1)[0, 1])
        measures[condition + "_median_cosine"] = float(np.median(cos))
        measures[condition + "_min_cosine"] = float(cos.min())
    return common, counts, measures


def full():
    S.audit_population()
    info, samples, genes, raw, labels, digest, base = raw_inputs()
    atlas, common, sums, mapping = base
    back = []
    source = None
    assert int(common.sum()) == 18089
    for i, row in enumerate(samples):
        g = row["sample"]
        alt = samples[i ^ 1]
        assert row["pair"] == alt["pair"] and alt["region"] != row["region"]
        mask, count, m = compare_library(info, g, alt["sample"], genes, raw, labels)
        if source is None:
            source = mask
        assert np.array_equal(source, mask)
        back.append(count)
        row.update(m)

        # Check support with same-GSM and opposite-GSM barcodes.
        # These data-driven checks describe the observed barcode match.
        # Require clear superiority over the opposite library, which may
        # contain ambient signal on barcodes of unselected droplets.
        def dominates(a, b):
            return all(
                m[a + "_" + k] > 0.95 and m[a + "_" + k] - m[b + "_" + k] > 0.5
                for k in ("r", "median_cosine")
            )

        ok = dominates("own", "opposite")
        swapped = dominates("opposite", "own")
        row["status"] = "aligned" if ok else "conflicting" if swapped else "unverified"
        print(g, row["region"], row["status"], [round(v, 4) for v in m.values()], flush=True)
    assert {r["sample"] for r in samples if r["status"] == "conflicting"} == {
        "GSM3972023",
        "GSM3972024",
    }
    assert all(r["status"] in ("aligned", "conflicting") for r in samples)
    keep = np.array([r["status"] == "aligned" for r in samples])
    assert np.array_equal(keep[::2], keep[1::2])
    assert keep.sum() == 20
    valid = mapping[source] >= 0
    pos = mapping[source][valid]
    panel = np.zeros(len(atlas), bool)
    panel[pos] = True
    assert (common >= panel).all() and int(source.sum()) == 18333
    source_full = np.zeros((22, len(atlas)), dtype="i8")
    for j, counts in enumerate(back):
        np.add.at(source_full[j], pos, counts[valid])
    raw_secondary = source_full[keep][:, panel]
    assert raw_secondary.min() >= 0 and raw_secondary.sum(1).min() > 10000
    assert all(
        np.array_equal([u["region"] for u in samples[i : i + 2]], [REF, CASE])
        for i in range(0, 22, 2)
    )
    print("Measurements on ReferenceAtlas and GEO", int(common.sum()), int(panel.sum()))
    return samples, digest, atlas, common, sums[keep], panel, raw_secondary


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    full()
